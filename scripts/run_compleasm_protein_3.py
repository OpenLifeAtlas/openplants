#!/usr/bin/env python3
"""Run supplementary `compleasm protein` (embryophyta_odb10) on the 3 RefSeq Embryophyta
assemblies that do not carry NCBI-reported annotation_info.busco scores:
  - GCF_000001735.4  (Arabidopsis thaliana — TAIR/Araport annotation)
  - GCF_000309985.3  (Brassica rapa)
  - GCF_001531365.2  (Cynara cardunculus var. scolymus)

Outputs:
  - data/compleasm_protein_supplement.json (explicitly tagged as supplementary; NCBI status stays "Not reported by NCBI")

Uses ~/micromamba/envs/oomycete-qc/bin/compleasm + qc/mb_downloads/embryophyta_odb10
(never calls busco-data.ezlab.org).
"""

from __future__ import annotations

import csv
import gzip
import json
import re
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = ROOT / "data" / "refseq_raw"
MANIFEST_IN = RAW_DIR / "download_manifest.json"
QC_PROTS_DIR = ROOT / "qc" / "refseq_tables" / "proteins"
LIB_DIR = ROOT / "qc" / "mb_downloads"
OUT_ROOT = ROOT / "qc" / "compleasm_protein_3"
TMP_DIR = ROOT / "qc" / "tmp"
OUT_JSON = ROOT / "data" / "compleasm_protein_supplement.json"
COMPLEASM_BIN = Path.home() / "micromamba" / "envs" / "oomycete-qc" / "bin" / "compleasm"
HMMSEARCH_BIN = Path.home() / "micromamba" / "envs" / "oomycete-qc" / "bin" / "hmmsearch"

TARGETS = [
    ("GCF_000001735.4", "Arabidopsis thaliana"),
    ("GCF_000309985.3", "Brassica rapa"),
    ("GCF_001531365.2", "Cynara cardunculus var. scolymus"),
]


def parse_summary(path: Path) -> dict[str, Any]:
    vals: dict[str, Any] = {
        "complete_pct": None,
        "single_copy_pct": None,
        "duplicated_pct": None,
        "fragmented_pct": None,
        "missing_pct": None,
        "total_count": None,
        "raw_summary": "",
    }
    text = path.read_text(encoding="utf-8", errors="replace")
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    vals["raw_summary"] = " | ".join(lines)
    for ln in lines:
        m = re.match(r"^([SDFIM]):([\d.]+)%(?:,\s*(\d+))?", ln)
        if m:
            key = {"S": "single_copy_pct", "D": "duplicated_pct", "F": "fragmented_pct", "M": "missing_pct"}.get(m.group(1))
            if key:
                vals[key] = float(m.group(2))
        nm = re.search(r"N:(\d+)", ln)
        if nm:
            vals["total_count"] = int(nm.group(1))
    if vals["single_copy_pct"] is not None and vals["duplicated_pct"] is not None:
        vals["complete_pct"] = round(vals["single_copy_pct"] + vals["duplicated_pct"], 2)
    return vals


def main() -> int:
    manifest = json.loads(MANIFEST_IN.read_text(encoding="utf-8"))
    dl_entries = manifest.get("entries") or {}
    TMP_DIR.mkdir(parents=True, exist_ok=True)
    OUT_ROOT.mkdir(parents=True, exist_ok=True)

    results: dict[str, Any] = {}
    for acc, org in TARGETS:
        info = dl_entries.get(acc) or {}
        if info.get("status") != "ok":
            raise RuntimeError(f"{acc} ({org}) not downloaded yet in {MANIFEST_IN}")
        faa_gz = RAW_DIR / acc / info["files"]["protein.faa.gz"]["filename"]
        tmp_faa = TMP_DIR / f"{acc}.faa"
        out_dir = OUT_ROOT / acc
        out_dir.mkdir(parents=True, exist_ok=True)

        longest_set: set[str] = set()
        tsv_path = QC_PROTS_DIR / f"{acc}.tsv.gz"
        if tsv_path.exists():
            with gzip.open(tsv_path, "rt", encoding="utf-8") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    if row.get("is_longest_isoform") == "1":
                        longest_set.add(row["protein_acc"])

        kept = 0
        total_seq = 0
        with gzip.open(faa_gz, "rt", encoding="utf-8", errors="replace") as src, tmp_faa.open("w", encoding="utf-8") as dst:
            keep = False
            for line in src:
                if line.startswith(">"):
                    total_seq += 1
                    p_acc = line[1:].strip().split(None, 1)[0]
                    keep = (not longest_set) or (p_acc in longest_set)
                    if keep:
                        kept += 1
                        dst.write(line)
                elif keep:
                    dst.write(line)
        print(f"Prepared {tmp_faa.name}: {kept}/{total_seq} longest-isoform proteins ...", flush=True)

        t0 = time.monotonic()
        # Run compleasm.ProteinRunner directly, bypassing Downloader's unused
        # default_lineage=eukaryota_odb10 fetch from unreachable busco-data.ezlab.org.
        # embryophyta_odb10 is already downloaded & unpacked from busco-data.s3.amazonaws.com.
        runner_code = (
            "import compleasm\n"
            "class _LocalOnlyDL:\n"
            "    lineage_description = {'embryophyta_odb10': ['2024-01-08']}\n"
            "    def __init__(self, *a, **kw): pass\n"
            "    def download_lineage(self, *a, **kw): pass\n"
            "compleasm.Downloader = _LocalOnlyDL\n"
            f"pr = compleasm.ProteinRunner(protein_path={str(tmp_faa)!r}, "
            f"output_folder={str(out_dir)!r}, "
            "lineage='embryophyta_odb10', "
            f"library_path={str(LIB_DIR)!r}, "
            "odb='odb10', nthreads=8, "
            f"hmmsearch_execute_command={str(HMMSEARCH_BIN)!r})\n"
            "pr.run()\n"
        )
        cmd = [str(COMPLEASM_BIN.parent / "python3"), "-c", runner_code]
        print(f"Running compleasm.ProteinRunner on {acc} ({org}) ...", flush=True)
        subprocess.run(cmd, check=True)
        elapsed = round(time.monotonic() - t0, 1)
        tmp_faa.unlink(missing_ok=True)

        sum_files = sorted(out_dir.glob("summary*.txt")) + sorted(out_dir.glob("*/summary*.txt"))
        if not sum_files:
            raise RuntimeError(f"No summary.txt found under {out_dir}")
        parsed = parse_summary(sum_files[0])
        results[acc] = {
            "source": "compleasm 0.2.10 protein (longest-isoform per gene; local supplement — NCBI BUSCO not reported)",
            "ncbi_status": "Not reported by NCBI",
            "mode": "longest-isoform proteome" if longest_set else "all-isoform proteome",
            "proteins_evaluated": kept,
            "proteins_total": total_seq,
            "lineage": "embryophyta_odb10",
            "elapsed_sec": elapsed,
            **parsed,
        }
        print(f"  OK {acc} ({org}): C:{parsed['complete_pct']}% S:{parsed['single_copy_pct']}% D:{parsed['duplicated_pct']}% F:{parsed['fragmented_pct']}% M:{parsed['missing_pct']}% N:{parsed['total_count']} ({elapsed}s)", flush=True)

    doc = {
        "updated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "lineage": "embryophyta_odb10",
        "note": "Supplementary local compleasm protein scores run ONLY for the 3 RefSeq Embryophyta assemblies lacking NCBI annotation_info.busco. All 3 remain explicitly labeled 'Not reported by NCBI' in the NCBI BUSCO field.",
        "entries": results,
    }
    OUT_JSON.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_JSON}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
