#!/usr/bin/env python3
"""Download NCBI RefSeq Embryophyta (211 target) annotation/proteome files via FTP.

Strictly downloads ONLY compact annotation & protein files (NO genomic FASTAs, NO CDS):
  Required:
    - _assembly_report.txt
    - _feature_count.txt
    - _feature_table.txt.gz
    - _genomic.gff.gz
    - _protein.faa.gz
  Optional (fetched when present on RefSeq FTP):
    - _gene_ontology.gaf.gz

Features:
  - Resumable, MD5-verified downloads via md5checksums.txt
  - Capped concurrency (--workers, default 4) respecting NCBI FTP rate etiquette
  - Pilot mode (--accessions / --limit) for benchmarking before full 211 run
  - Writes data/refseq_raw/download_manifest.json with byte counts & provenance

Standard library only (Python 3.10+).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
import threading
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
TARGETS_TSV = DATA_DIR / "refseq_211_targets.tsv"
RS_JSONL = DATA_DIR / "raw" / "ncbi_embryophyta_refseq.jsonl"
RAW_DIR = DATA_DIR / "refseq_raw"
MANIFEST_OUT = RAW_DIR / "download_manifest.json"

FTP_BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all"
UA = "OpenPlants/0.1 (https://github.com/OpenLifeAtlas/openplants)"

REQUIRED_SUFFIXES = (
    "_feature_table.txt.gz",
    "_genomic.gff.gz",
    "_protein.faa.gz",
)
OPTIONAL_SUFFIXES = (
    "_assembly_report.txt",
    "_feature_count.txt",
    "_gene_ontology.gaf.gz",
)

print_lock = threading.Lock()


def log(msg: str) -> None:
    with print_lock:
        print(msg, flush=True)


def http_get_text(url: str, timeout: int = 30) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def download_with_md5(url: str, dest: Path, expected_md5: str | None, retries: int = 3) -> int:
    if dest.exists() and dest.stat().st_size > 0:
        if expected_md5 is None or md5_file(dest) == expected_md5:
            return dest.stat().st_size

    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=300) as resp, tmp.open("wb") as out:
                while True:
                    chunk = resp.read(1024 * 1024)
                    if not chunk:
                        break
                    out.write(chunk)
            if expected_md5 is not None:
                actual = md5_file(tmp)
                if actual != expected_md5:
                    raise ValueError(f"MD5 mismatch for {dest.name}: expected {expected_md5}, got {actual}")
            tmp.replace(dest)
            return dest.stat().st_size
        except Exception as exc:
            last_err = exc
            tmp.unlink(missing_ok=True)
            if attempt < retries:
                time.sleep(2.5 * attempt)
    raise RuntimeError(f"Failed downloading {url}: {last_err}")


def ftp_parent_url(acc: str) -> str:
    m = re.match(r"^(GCF)_(\d{3})(\d{3})(\d{3})\.\d+$", acc)
    if not m:
        raise ValueError(f"Unexpected RefSeq accession format: {acc}")
    return f"{FTP_BASE}/{m.group(1)}/{m.group(2)}/{m.group(3)}/{m.group(4)}"


def resolve_ftp_folder(acc: str, asm_name: str | None) -> tuple[str, str]:
    parent = ftp_parent_url(acc)
    html = http_get_text(parent + "/", timeout=30)
    dirs = sorted(set(re.findall(rf"({re.escape(acc)}_[^\"/<>]+)", html)))
    if not dirs:
        raise RuntimeError(f"No FTP directory found for {acc} under {parent}/")
    folder = dirs[0]
    if asm_name:
        expected = f"{acc}_{asm_name}".replace(" ", "_")
        for d in dirs:
            if d == expected:
                folder = d
                break
    return f"{parent}/{folder}", folder


def parse_md5checksums(text: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        parts = line.split(None, 1)
        if len(parts) == 2:
            out[parts[1].lstrip("./")] = parts[0]
    return out


def load_assembly_names() -> dict[str, str]:
    names: dict[str, str] = {}
    if RS_JSONL.exists():
        for line in RS_JSONL.open(encoding="utf-8"):
            if not line.strip():
                continue
            r = json.loads(line)
            acc = (r.get("accession") or "").strip()
            nm = ((r.get("assembly_info") or {}).get("assembly_name") or "").strip()
            if acc and nm:
                names[acc] = nm
    return names


def fetch_one(row: dict[str, str], asm_name: str | None, retries: int = 3) -> dict[str, Any]:
    acc = row["assembly_accession"]
    t0 = time.monotonic()
    dest_dir = RAW_DIR / acc
    dest_dir.mkdir(parents=True, exist_ok=True)

    folder_url, folder_name = resolve_ftp_folder(acc, asm_name)
    md5_text = http_get_text(f"{folder_url}/md5checksums.txt", timeout=30)
    md5_map = parse_md5checksums(md5_text)

    files_info: dict[str, dict[str, Any]] = {}
    total_bytes = 0
    for suffix in REQUIRED_SUFFIXES:
        fname = f"{folder_name}{suffix}"
        if fname not in md5_map:
            # Try fallback matching suffix in md5_map
            matches = [k for k in md5_map if k.endswith(suffix)]
            if not matches:
                raise RuntimeError(f"Missing required file {suffix} in {folder_url}/md5checksums.txt")
            fname = matches[0]
        nbytes = download_with_md5(f"{folder_url}/{fname}", dest_dir / fname, md5_map[fname], retries=retries)
        files_info[suffix.lstrip("_")] = {"filename": fname, "bytes": nbytes, "md5": md5_map[fname]}
        total_bytes += nbytes

    for suffix in OPTIONAL_SUFFIXES:
        matches = [k for k in md5_map if k.endswith(suffix)]
        if matches:
            fname = matches[0]
            try:
                nbytes = download_with_md5(f"{folder_url}/{fname}", dest_dir / fname, md5_map[fname], retries=retries)
                files_info[suffix.lstrip("_")] = {"filename": fname, "bytes": nbytes, "md5": md5_map[fname]}
                total_bytes += nbytes
            except Exception as exc:
                log(f"  WARN optional {acc} {fname}: {exc}")

    elapsed = round(time.monotonic() - t0, 2)
    return {
        "assembly_accession": acc,
        "organism_name": row["organism_name"],
        "assembly_status": row["assembly_status"],
        "clade_group": row["clade_group"],
        "size_mb": float(row["size_mb"] or 0),
        "folder_name": folder_name,
        "folder_url": folder_url,
        "total_bytes": total_bytes,
        "elapsed_sec": elapsed,
        "files": files_info,
        "status": "ok",
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workers", type=int, default=4, help="Concurrent FTP downloads (default: 4)")
    ap.add_argument("--accessions", nargs="*", help="Optional subset of GCF_ accessions to fetch.")
    ap.add_argument("--limit", type=int, default=0, help="Optional limit on number of targets.")
    ap.add_argument("--only-current", action="store_true", help="Exclude suppressed RefSeq entries.")
    args = ap.parse_args()

    RAW_DIR.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(TARGETS_TSV.open(encoding="utf-8"), delimiter="\t"))
    if args.only_current:
        rows = [r for r in rows if r["assembly_status"] == "current"]
    if args.accessions:
        wanted = set(args.accessions)
        rows = [r for r in rows if r["assembly_accession"] in wanted]
        missing = wanted - {r["assembly_accession"] for r in rows}
        if missing:
            raise ValueError(f"Accessions not in {TARGETS_TSV}: {sorted(missing)}")
    if args.limit > 0:
        rows = rows[: args.limit]

    asm_names = load_assembly_names()

    manifest: dict[str, Any] = {"updated_utc": "", "entries": {}}
    if MANIFEST_OUT.exists():
        manifest = json.loads(MANIFEST_OUT.read_text(encoding="utf-8"))
    entries: dict[str, dict[str, Any]] = manifest.setdefault("entries", {})

    # Check which rows still need download (skip verified complete ok entries)
    todo: list[dict[str, str]] = []
    for r in rows:
        acc = r["assembly_accession"]
        prev = entries.get(acc)
        if prev and prev.get("status") == "ok":
            all_present = all(
                (RAW_DIR / acc / info["filename"]).exists() and (RAW_DIR / acc / info["filename"]).stat().st_size == info["bytes"]
                for info in (prev.get("files") or {}).values()
            )
            if all_present:
                continue
        todo.append(r)

    log(f"RefSeq targets selected: {len(rows)} | Already verified: {len(rows) - len(todo)} | To download: {len(todo)}")
    if not todo:
        return 0

    t_start = time.monotonic()
    ok = err = 0
    errors: list[dict[str, str]] = []

    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(fetch_one, r, asm_names.get(r["assembly_accession"])): r for r in todo}
        for i, fut in enumerate(as_completed(futs), 1):
            r = futs[fut]
            acc = r["assembly_accession"]
            try:
                res = fut.result()
                entries[acc] = res
                ok += 1
                mb = res["total_bytes"] / 1e6
                has_gaf = "gaf" if "gene_ontology.gaf.gz" in res["files"] else "-"
                log(f"[{i}/{len(todo)}] OK  {acc}  {mb:6.1f} MB  {res['elapsed_sec']:5.1f}s  {has_gaf}  {r['organism_name']}")
            except Exception as exc:
                err += 1
                msg = str(exc)
                entries[acc] = {
                    "assembly_accession": acc,
                    "organism_name": r["organism_name"],
                    "status": "error",
                    "error": msg,
                }
                errors.append({"assembly_accession": acc, "organism_name": r["organism_name"], "error": msg})
                log(f"[{i}/{len(todo)}] ERR {acc}  {r['organism_name']}: {msg}")

            if i % 10 == 0 or i == len(todo):
                manifest["updated_utc"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
                MANIFEST_OUT.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    wall = round(time.monotonic() - t_start, 1)
    tot_mb = sum(e.get("total_bytes", 0) for e in entries.values() if e.get("status") == "ok") / 1e6
    log(f"Done in {wall}s | OK: {ok} | Errors: {err} | Cumulative verified downloads: {tot_mb:.1f} MB")
    if errors:
        log("Errors JSON:")
        log(json.dumps(errors, indent=2))
    return 1 if err else 0


if __name__ == "__main__":
    raise SystemExit(main())
