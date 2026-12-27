#!/usr/bin/env python3
"""Fetch and parse live NCBI Datasets Embryophyta (taxid 3193) metadata.

Inputs:
  - data/raw/ncbi_embryophyta_all.jsonl     (datasets summary genome taxon 3193 --as-json-lines)
  - data/raw/ncbi_embryophyta_refseq.jsonl  (datasets summary genome taxon 3193 --assembly-source refseq --as-json-lines)
  - data/raw/taxdump/{merged,nodes,names}.dmp (auto-downloaded if --fetch and missing)

Outputs:
  - data/raw/ncbi_parsed.tsv.gz             (canonical deduplicated NCBI Embryophyta assemblies)
  - data/raw/ncbi_non_current.tsv.gz        (suppressed/previous records excluded from core catalog)
  - data/refseq_211_targets.tsv             (exact live --assembly-source refseq list w/ sizes)
  - data/raw/ncbi_summary.json              (audit totals and pairing stats)

Deduplication & source policy:
  - Strictly public NCBI INSDC/RefSeq records (GCA_/GCF_) under taxid 3193 (Embryophyta).
  - Deduplicates paired GCA_/GCF_ assemblies preferring GCF_ (RefSeq) as canonical
    accession when the GCF_ belongs to the live --assembly-source refseq target set
    (recording the paired GCA_ in `paired_accession`).
  - Excludes non-current (suppressed/previous) records from core counts, EXCEPT that
    any record explicitly returned by `--assembly-source refseq` is preserved with
    `in_refseq_211=true` and its true `assembly_status` (flagged honestly, e.g., if
    NCBI marks a RefSeq entry as suppressed).

Standard library only (Python 3.10+).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import subprocess
import sys
import tarfile
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
RAW_DIR = DATA_DIR / "raw"
ALL_JSONL = RAW_DIR / "ncbi_embryophyta_all.jsonl"
RS_JSONL = RAW_DIR / "ncbi_embryophyta_refseq.jsonl"
DEFAULT_TAXDUMP = RAW_DIR / "taxdump"

PARSED_TSV = RAW_DIR / "ncbi_parsed.tsv.gz"
NON_CURRENT_TSV = RAW_DIR / "ncbi_non_current.tsv.gz"
REFSEQ_TSV = DATA_DIR / "refseq_211_targets.tsv"
SUMMARY_JSON = RAW_DIR / "ncbi_summary.json"

TSV_COLS = [
    "assembly_accession",
    "paired_accession",
    "source_database",
    "assembly_source",
    "in_refseq_211",
    "assembly_level",
    "assembly_status",
    "refseq_category",
    "is_reference",
    "has_annotation",
    "protein_coding_genes",
    "annotation_provider",
    "bioproject",
    "biosample",
    "taxid",
    "species_taxid",
    "organism_name",
    "strain_isolate",
    "clade_group",
    "phylum_or_division",
    "class",
    "order",
    "family",
    "genus",
    "species",
    "size_bp",
    "scaffold_count",
    "contig_count",
    "contig_n50",
    "scaffold_n50",
    "gc_pct",
    "release_date",
    "atypical_warnings",
]

# NCBI taxid anchors for Embryophyta clade_group assignment.
# Checked in order from most specific clade to broader clade.
CLADE_TAXID_RULES: list[tuple[int, str]] = [
    # Eudicots (eudicotyledons, taxid 71240)
    (71240, "Eudicots"),
    # Monocots (Liliopsida, taxid 4447)
    (4447, "Monocots"),
    # Basal angiosperms & magnoliids
    (13332, "Basal angiosperms & magnoliids"),   # Amborellales
    (261007, "Basal angiosperms & magnoliids"),  # Nymphaeales
    (260995, "Basal angiosperms & magnoliids"),  # Austrobaileyales
    (232378, "Basal angiosperms & magnoliids"),  # Magnoliidae
    (260998, "Basal angiosperms & magnoliids"),  # Chloranthales
    (4424, "Basal angiosperms & magnoliids"),    # Ceratophyllales
    # Gymnosperms (Acrogymnospermae, taxid 1437180)
    (1437180, "Gymnosperms"),
    (3312, "Gymnosperms"),     # Pinopsida
    (58016, "Gymnosperms"),    # Cycadopsida
    (3308, "Gymnosperms"),     # Ginkgopsida
    (3378, "Gymnosperms"),     # Gnetopsida
    # Ferns (Polypodiopsida, taxid 241806)
    (241806, "Ferns"),
    # Lycophytes (Lycopodiopsida, taxid 1521260)
    (1521260, "Lycophytes"),
    (3245, "Lycophytes"),      # Lycopodiaceae/legacy
    # Bryophytes (mosses, liverworts, hornworts)
    (3208, "Bryophytes"),      # Bryophyta
    (3195, "Bryophytes"),      # Marchantiophyta
    (13809, "Bryophytes"),     # Anthocerotophyta
    (3207, "Bryophytes"),      # Bryophytes clade (if present)
]

BASAL_EUDICOT_ORDERS = {
    "Ranunculales",
    "Proteales",
    "Trochodendrales",
    "Buxales",
    "Gunnerales",
    "Dilleniales",
    "Berberidopsidales",
    "Santalales",
    "Caryophyllales",
}
BASAL_ANGIO_ORDERS = {
    "Amborellales",
    "Nymphaeales",
    "Austrobaileyales",
    "Magnoliales",
    "Laurales",
    "Piperales",
    "Canellales",
    "Chloranthales",
    "Ceratophyllales",
}

GYMNOSPERM_CLASSES = {"Pinopsida", "Cycadopsida", "Ginkgopsida", "Gnetopsida"}
BRYOPHYTE_PHYLA = {"Bryophyta", "Marchantiophyta", "Anthocerotophyta"}


def fetch_ncbi_jsonl(datasets_bin: str) -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    for out_path, extra in [
        (ALL_JSONL, []),
        (RS_JSONL, ["--assembly-source", "refseq"]),
    ]:
        cmd = [datasets_bin, "summary", "genome", "taxon", "3193", *extra, "--as-json-lines"]
        print(f"Running: {' '.join(cmd)} > {out_path}", file=sys.stderr)
        with out_path.open("w", encoding="utf-8") as fh:
            subprocess.run(cmd, stdout=fh, check=True)


def ensure_taxdump(taxdump_dir: Path, allow_download: bool) -> None:
    needed = ("merged.dmp", "nodes.dmp", "names.dmp")
    if all((taxdump_dir / f).exists() for f in needed):
        return
    if not allow_download:
        raise FileNotFoundError(
            f"Missing taxdump files in {taxdump_dir}. Pass --fetch or symlink an existing NCBI taxdump."
        )
    taxdump_dir.mkdir(parents=True, exist_ok=True)
    tar_path = taxdump_dir.parent / "taxdump.tar.gz"
    url = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"
    print(f"Downloading {url} -> {tar_path}", file=sys.stderr)
    urllib.request.urlretrieve(url, tar_path)
    with tarfile.open(tar_path, "r:gz") as tf:
        members = [m for m in tf.getmembers() if m.name in needed]
        tf.extractall(path=taxdump_dir, members=members)
    tar_path.unlink(missing_ok=True)


def parse_dmp_lines(path: Path):
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t|")
            if parts and parts[-1] == "":
                parts.pop()
            yield [p.strip() for p in parts]


def load_taxonomy(taxdump_dir: Path):
    merged: dict[int, int] = {}
    merged_path = taxdump_dir / "merged.dmp"
    if merged_path.exists():
        for parts in parse_dmp_lines(merged_path):
            if len(parts) >= 2:
                merged[int(parts[0])] = int(parts[1])

    parent: dict[int, int] = {}
    rank: dict[int, str] = {}
    for parts in parse_dmp_lines(taxdump_dir / "nodes.dmp"):
        if len(parts) >= 3:
            tid = int(parts[0])
            parent[tid] = int(parts[1])
            rank[tid] = parts[2]

    names: dict[int, str] = {}
    for parts in parse_dmp_lines(taxdump_dir / "names.dmp"):
        if len(parts) >= 4 and parts[3] == "scientific name":
            names[int(parts[0])] = parts[1]

    return merged, parent, rank, names


def classify_embryophyta(
    lineage_taxids: set[int],
    phylum: str,
    cls: str,
    order: str,
    lineage_names: set[str],
) -> str:
    for tid, group in CLADE_TAXID_RULES:
        if tid in lineage_taxids:
            return group
    if "eudicotyledons" in lineage_names or "Eudicotidae" in lineage_names:
        return "Eudicots"
    if cls == "Liliopsida" or "Liliopsida" in lineage_names:
        return "Monocots"
    if order in BASAL_EUDICOT_ORDERS:
        return "Eudicots"
    if order in BASAL_ANGIO_ORDERS:
        return "Basal angiosperms & magnoliids"
    if cls in GYMNOSPERM_CLASSES or "Acrogymnospermae" in lineage_names:
        return "Gymnosperms"
    if cls == "Polypodiopsida" or "Polypodiopsida" in lineage_names:
        return "Ferns"
    if cls == "Lycopodiopsida" or "Lycopodiopsida" in lineage_names:
        return "Lycophytes"
    if phylum in BRYOPHYTE_PHYLA:
        return "Bryophytes"
    if "Magnoliopsida" in lineage_names:
        # Unplaced flowering plant (neither eudicot/monocot/basal rule fired)
        return "Other angiosperms"
    return "Other Embryophyta"


def resolve_lineage(
    taxid: int,
    merged: dict[int, int],
    parent: dict[int, int],
    rank: dict[int, str],
    names: dict[int, str],
    cache: dict[int, dict[str, Any]],
) -> dict[str, Any]:
    if taxid in cache:
        return cache[taxid]
    cur = merged.get(taxid, taxid)
    out: dict[str, Any] = {
        "species_taxid": None,
        "phylum": "",
        "class": "",
        "order": "",
        "family": "",
        "genus": "",
        "species": "",
        "clade_group": "Other Embryophyta",
    }
    lineage_taxids: set[int] = set()
    lineage_names: set[str] = set()
    seen: set[int] = set()
    while cur and cur != 1 and cur not in seen:
        seen.add(cur)
        lineage_taxids.add(cur)
        nm = names.get(cur, "")
        if nm:
            lineage_names.add(nm)
        r = rank.get(cur, "")
        if r == "species" and not out["species"]:
            out["species"] = nm
            out["species_taxid"] = cur
        elif r == "genus" and not out["genus"]:
            out["genus"] = nm
        elif r == "family" and not out["family"]:
            out["family"] = nm
        elif r == "order" and not out["order"]:
            out["order"] = nm
        elif r == "class" and not out["class"]:
            out["class"] = nm
        elif r == "phylum" and not out["phylum"]:
            out["phylum"] = nm
        nxt = parent.get(cur)
        if nxt is None or nxt == cur:
            break
        cur = nxt

    out["clade_group"] = classify_embryophyta(
        lineage_taxids, out["phylum"], out["class"], out["order"], lineage_names
    )
    if not out["phylum"]:
        if out["clade_group"] in {"Eudicots", "Monocots", "Basal angiosperms & magnoliids", "Other angiosperms", "Gymnosperms", "Ferns", "Lycophytes"}:
            out["phylum"] = "Streptophyta"
    cache[taxid] = out
    return out


def extract_strain(org: dict[str, Any]) -> str:
    infra = org.get("infraspecific_names") or {}
    for key in ("cultivar", "ecotype", "strain", "isolate"):
        val = (infra.get(key) or "").strip()
        if val:
            return val
    return ""


def parse_record(
    rec: dict[str, Any],
    rs211_set: set[str],
    merged: dict[int, int],
    parent: dict[int, int],
    rank: dict[int, str],
    names: dict[int, str],
    cache: dict[int, dict[str, Any]],
) -> dict[str, Any]:
    acc = (rec.get("accession") or "").strip()
    ai = rec.get("assembly_info") or {}
    st = rec.get("assembly_stats") or {}
    org = rec.get("organism") or {}
    ann = rec.get("annotation_info") or {}
    gc = (ann.get("stats") or {}).get("gene_counts") or {}
    bs = ai.get("biosample") or {}
    atyp = ai.get("atypical") or {}

    taxid = org.get("tax_id")
    taxid_int = int(taxid) if taxid is not None else None
    lin = (
        resolve_lineage(taxid_int, merged, parent, rank, names, cache)
        if taxid_int
        else {
            "species_taxid": None,
            "phylum": "",
            "class": "",
            "order": "",
            "family": "",
            "genus": "",
            "species": "",
            "clade_group": "Other Embryophyta",
        }
    )

    org_name = (org.get("organism_name") or "").strip()
    species = lin["species"] or org_name
    genus = lin["genus"] or (species.split()[0].strip("[]") if species else "")

    src_db = (rec.get("source_database") or "").strip()
    asm_src = "RefSeq" if src_db == "SOURCE_DATABASE_REFSEQ" or acc.startswith("GCF_") else "GenBank"
    refseq_cat = (ai.get("refseq_category") or "").strip()
    is_ref = refseq_cat.lower() in {"reference genome", "representative genome"}
    has_ann = bool(ann.get("name") or gc.get("protein_coding") or gc.get("total"))

    size_raw = st.get("total_sequence_length")
    try:
        size_bp = int(size_raw) if size_raw not in (None, "") else ""
    except ValueError:
        size_bp = ""

    warnings = "; ".join(str(w).strip() for w in (atyp.get("warnings") or []) if str(w).strip()) if atyp.get("is_atypical") else ""

    return {
        "assembly_accession": acc,
        "paired_accession": (rec.get("paired_accession") or "").strip(),
        "source_database": src_db,
        "assembly_source": asm_src,
        "in_refseq_211": "true" if acc in rs211_set else "false",
        "assembly_level": (ai.get("assembly_level") or "").strip(),
        "assembly_status": (ai.get("assembly_status") or "").strip(),
        "refseq_category": refseq_cat,
        "is_reference": "true" if is_ref else "false",
        "has_annotation": "true" if has_ann else "false",
        "protein_coding_genes": gc.get("protein_coding", "") if gc.get("protein_coding") is not None else "",
        "annotation_provider": (ann.get("provider") or "").strip(),
        "bioproject": (ai.get("bioproject_accession") or "").strip(),
        "biosample": (bs.get("accession") or "").strip(),
        "taxid": taxid_int if taxid_int is not None else "",
        "species_taxid": lin["species_taxid"] if lin["species_taxid"] is not None else "",
        "organism_name": org_name,
        "strain_isolate": extract_strain(org),
        "clade_group": lin["clade_group"],
        "phylum_or_division": lin["phylum"],
        "class": lin["class"],
        "order": lin["order"],
        "family": lin["family"],
        "genus": genus,
        "species": species,
        "size_bp": size_bp,
        "scaffold_count": st.get("number_of_scaffolds", "") if st.get("number_of_scaffolds") is not None else "",
        "contig_count": st.get("number_of_contigs", "") if st.get("number_of_contigs") is not None else "",
        "contig_n50": st.get("contig_n50", "") if st.get("contig_n50") is not None else "",
        "scaffold_n50": st.get("scaffold_n50", "") if st.get("scaffold_n50") is not None else "",
        "gc_pct": round(float(st["gc_percent"]), 2) if st.get("gc_percent") is not None else "",
        "release_date": (ai.get("release_date") or "").strip(),
        "atypical_warnings": warnings,
    }


def write_tsv(path: Path, rows: list[dict[str, Any]], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".gz":
        with gzip.open(path, "wt", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
            w.writeheader()
            w.writerows(rows)
    else:
        with path.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
            w.writeheader()
            w.writerows(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fetch", action="store_true", help="Re-query NCBI Datasets CLI before parsing.")
    ap.add_argument("--datasets-bin", default=str(Path.home() / "micromamba/envs/oomycete-qc/bin/datasets"))
    ap.add_argument("--taxdump", type=Path, default=DEFAULT_TAXDUMP)
    args = ap.parse_args()

    if args.fetch or not ALL_JSONL.exists() or not RS_JSONL.exists():
        fetch_ncbi_jsonl(args.datasets_bin)

    ensure_taxdump(args.taxdump, allow_download=args.fetch)
    print(f"Loading taxdump from {args.taxdump} ...", file=sys.stderr)
    merged, parent, rank, names = load_taxonomy(args.taxdump)
    cache: dict[int, dict[str, Any]] = {}

    rs_raw = [json.loads(line) for line in RS_JSONL.open(encoding="utf-8") if line.strip()]
    rs211_set = {r["accession"].strip() for r in rs_raw}

    all_raw = [json.loads(line) for line in ALL_JSONL.open(encoding="utf-8") if line.strip()]
    # Ensure every rs211 record is included in parsing even if NCBI API drift differed between queries
    all_by_acc = {r["accession"].strip(): r for r in all_raw}
    for r in rs_raw:
        all_by_acc.setdefault(r["accession"].strip(), r)

    parsed_by_acc: dict[str, dict[str, Any]] = {}
    for acc, rec in all_by_acc.items():
        parsed_by_acc[acc] = parse_record(rec, rs211_set, merged, parent, rank, names, cache)

    # Identify all paired GCA_ accessions belonging to the live RefSeq-211 set
    rs_paired_gcas = {
        parsed_by_acc[a]["paired_accession"]
        for a in rs211_set
        if a in parsed_by_acc and parsed_by_acc[a]["paired_accession"]
    }

    canonical: list[dict[str, Any]] = []
    excluded_non_current: list[dict[str, Any]] = []
    deduped_paired_gcas = 0

    for acc in sorted(parsed_by_acc):
        row = parsed_by_acc[acc]
        if acc in rs211_set:
            # Always retain live --assembly-source refseq entries (flag suppressed honestly)
            canonical.append(row)
        elif acc in rs_paired_gcas:
            # Superseded by its paired GCF_ RefSeq record
            deduped_paired_gcas += 1
        elif row["assembly_status"] != "current":
            excluded_non_current.append(row)
        else:
            canonical.append(row)

    # Check if any canonical GCF_ exists outside rs211_set (should be 0 because all 58 extra GCF_ were suppressed)
    extra_gcf_current = [r["assembly_accession"] for r in canonical if r["assembly_accession"].startswith("GCF_") and r["in_refseq_211"] != "true"]

    # Sort canonical: RefSeq first, then release_date desc, accession asc
    canonical.sort(key=lambda r: (0 if r["in_refseq_211"] == "true" else 1, r["assembly_accession"]))
    write_tsv(PARSED_TSV, canonical, TSV_COLS)
    write_tsv(NON_CURRENT_TSV, excluded_non_current, TSV_COLS)

    # Build RefSeq-211 target sheet sorted by genome size ascending (helps Phase 2 pilot selection)
    refseq_rows = [r for r in canonical if r["in_refseq_211"] == "true"]
    refseq_rows.sort(key=lambda r: int(r["size_bp"] or 0))
    rs_cols = [
        "assembly_accession",
        "paired_accession",
        "assembly_status",
        "refseq_category",
        "assembly_level",
        "has_annotation",
        "protein_coding_genes",
        "bioproject",
        "taxid",
        "species_taxid",
        "organism_name",
        "clade_group",
        "phylum_or_division",
        "class",
        "order",
        "family",
        "genus",
        "species",
        "size_bp",
        "size_mb",
        "contig_n50",
        "scaffold_n50",
        "gc_pct",
        "release_date",
        "atypical_warnings",
    ]
    rs_out = []
    total_rs_bp = 0
    for r in refseq_rows:
        bp = int(r["size_bp"] or 0)
        total_rs_bp += bp
        d = {c: r[c] for c in rs_cols if c != "size_mb"}
        d["size_mb"] = round(bp / 1_000_000, 2) if bp else ""
        rs_out.append(d)
    write_tsv(REFSEQ_TSV, rs_out, rs_cols)

    # Summary statistics
    distinct_species = {r["species_taxid"] or r["species"] for r in canonical if r["species"] or r["species_taxid"]}
    distinct_species_names = {r["species"] for r in canonical if r["species"]}
    distinct_genera = {r["genus"] for r in canonical if r["genus"]}
    distinct_families = {r["family"] for r in canonical if r["family"]}
    level_counts = Counter(r["assembly_level"] for r in canonical)
    clade_counts = Counter(r["clade_group"] for r in canonical)
    src_counts = Counter(r["assembly_source"] for r in canonical)
    rs_status_counts = Counter(r["assembly_status"] for r in refseq_rows)
    rs_clade_counts = Counter(r["clade_group"] for r in refseq_rows)
    rs_level_counts = Counter(r["assembly_level"] for r in refseq_rows)
    suppressed_in_rs211 = [
        {"accession": r["assembly_accession"], "organism_name": r["organism_name"], "paired_accession": r["paired_accession"], "assembly_status": r["assembly_status"]}
        for r in refseq_rows
        if r["assembly_status"] != "current"
    ]

    summary = {
        "snapshot_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "ncbi_taxon": 3193,
        "ncbi_taxon_name": "Embryophyta",
        "raw_all_jsonl_records": len(all_raw),
        "raw_refseq_jsonl_records": len(rs_raw),
        "deduped_paired_gcas_replaced_by_gcf": deduped_paired_gcas,
        "excluded_non_current_records": len(excluded_non_current),
        "excluded_non_current_by_status_source": {
            f"{k[0]}|{k[1]}": v
            for k, v in sorted(Counter((r["assembly_source"], r["assembly_status"]) for r in excluded_non_current).items())
        },
        "canonical_total_assemblies": len(canonical),
        "canonical_by_assembly_source": dict(src_counts),
        "extra_gcf_current_outside_rs211": extra_gcf_current,
        "distinct_species_by_taxid": len(distinct_species),
        "distinct_species_by_name": len(distinct_species_names),
        "distinct_genera": len(distinct_genera),
        "distinct_families": len(distinct_families),
        "ncbi_reference_assemblies": sum(1 for r in canonical if r["is_reference"] == "true"),
        "complete_assemblies": level_counts.get("Complete Genome", 0),
        "chromosome_assemblies": level_counts.get("Chromosome", 0),
        "scaffold_assemblies": level_counts.get("Scaffold", 0),
        "contig_assemblies": level_counts.get("Contig", 0),
        "annotated_assemblies": sum(1 for r in canonical if r["has_annotation"] == "true"),
        "atypical_flagged_assemblies": sum(1 for r in canonical if r["atypical_warnings"]),
        "clade_group_counts": dict(clade_counts.most_common()),
        "refseq_211": {
            "count": len(refseq_rows),
            "target_baseline": 211,
            "delta_from_211": len(refseq_rows) - 211,
            "distinct_species_by_taxid": len({r["species_taxid"] or r["species"] for r in refseq_rows}),
            "status_counts": dict(rs_status_counts),
            "suppressed_or_non_current": suppressed_in_rs211,
            "annotated_count": sum(1 for r in refseq_rows if r["has_annotation"] == "true"),
            "reference_count": sum(1 for r in refseq_rows if r["is_reference"] == "true"),
            "by_level": dict(rs_level_counts),
            "by_clade_group": dict(rs_clade_counts.most_common()),
            "total_genome_gb": round(total_rs_bp / 1e9, 2),
            "median_size_mb": round(int(refseq_rows[len(refseq_rows) // 2]["size_bp"] or 0) / 1e6, 2) if refseq_rows else 0,
            "min_genome": {
                "accession": refseq_rows[0]["assembly_accession"],
                "organism_name": refseq_rows[0]["organism_name"],
                "size_mb": round(int(refseq_rows[0]["size_bp"] or 0) / 1e6, 2),
            } if refseq_rows else None,
            "max_genome": {
                "accession": refseq_rows[-1]["assembly_accession"],
                "organism_name": refseq_rows[-1]["organism_name"],
                "size_gb": round(int(refseq_rows[-1]["size_bp"] or 0) / 1e9, 2),
            } if refseq_rows else None,
            "genomes_over_4gb": [
                {
                    "accession": r["assembly_accession"],
                    "organism_name": r["organism_name"],
                    "size_gb": round(int(r["size_bp"] or 0) / 1e9, 2),
                    "clade_group": r["clade_group"],
                }
                for r in refseq_rows
                if int(r["size_bp"] or 0) >= 4_000_000_000
            ],
            "genomes_1gb_to_4gb_count": sum(
                1 for r in refseq_rows if 1_000_000_000 <= int(r["size_bp"] or 0) < 4_000_000_000
            ),
            "genomes_under_1gb_count": sum(
                1 for r in refseq_rows if int(r["size_bp"] or 0) < 1_000_000_000
            ),
        },
    }
    SUMMARY_JSON.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
