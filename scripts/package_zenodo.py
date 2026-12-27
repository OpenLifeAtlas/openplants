#!/usr/bin/env python3
"""Package full RefSeq-211 gene & protein tables + SHA-256 protein digests into
a single Zenodo release .zip archive preserving directory structure.

Outputs:
  - dist/openplants-refseq-211-genes-proteins-2026.12.zip
  - Prints the archive size and SHA-256 checksum to stdout (never emits loose duplicate files).

Standard library only (Python 3.10+).
"""

from __future__ import annotations

import hashlib
import json
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
QC_TABLES_DIR = ROOT / "qc" / "refseq_tables"
DIST_DIR = ROOT / "dist"
ARCHIVE_NAME = "openplants-refseq-211-genes-proteins-2026.12.zip"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    DIST_DIR.mkdir(parents=True, exist_ok=True)
    out_zip = DIST_DIR / ARCHIVE_NAME
    gene_files = sorted((QC_TABLES_DIR / "genes").glob("GCF_*.tsv.gz"))
    prot_files = sorted((QC_TABLES_DIR / "proteins").glob("GCF_*.tsv.gz"))

    if not gene_files or not prot_files:
        raise FileNotFoundError(f"Missing extracted tables under {QC_TABLES_DIR}")

    meta_files = [
        ("metadata/refseq_catalog.json", DATA_DIR / "refseq_catalog.json"),
        ("metadata/refseq_211_targets.tsv", DATA_DIR / "refseq_211_targets.tsv"),
        ("metadata/compleasm_protein_supplement.json", DATA_DIR / "compleasm_protein_supplement.json"),
        ("metadata/genomes_summary.json", DATA_DIR / "genomes_summary.json"),
        ("metadata/clades.json", DATA_DIR / "clades.json"),
        ("LICENSE", ROOT / "LICENSE"),
    ]

    # Store already-gzipped TSVs without wasting CPU re-compressing them
    with zipfile.ZipFile(out_zip, "w", allowZip64=True) as zf:
        for arc_name, src in meta_files:
            if src.exists():
                zf.write(src, arcname=arc_name, compress_type=zipfile.ZIP_DEFLATED)
        for p in gene_files:
            zf.write(p, arcname=f"genes/{p.name}", compress_type=zipfile.ZIP_STORED)
        for p in prot_files:
            zf.write(p, arcname=f"proteins/{p.name}", compress_type=zipfile.ZIP_STORED)

    digest = sha256_file(out_zip)
    size_mb = out_zip.stat().st_size / 1e6
    print(json.dumps({
        "archive": str(out_zip),
        "bytes": out_zip.stat().st_size,
        "size_mb": round(size_mb, 2),
        "sha256": digest,
        "gene_tables": len(gene_files),
        "protein_tables": len(prot_files),
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
