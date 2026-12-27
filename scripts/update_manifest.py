#!/usr/bin/env python3
"""Recompute OpenPlants pillar and summary counts from data/ and sync manifest.json.

Standard-library only (Python 3.10+). Produces an OpenLifeAtlas Manifest Schema v1.0.0
compliant manifest.json (Draft 2020-12) anchored at Archaeplastida / Embryophyta.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
MANIFEST_PATH = ROOT / "manifest.json"


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def load_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def compute_dynamic(data_dir: Path) -> dict[str, Any]:
    summary = load_json(data_dir / "genomes_summary.json")
    clades_doc = load_json(data_dir / "clades.json")
    genomes = load_tsv(data_dir / "genomes_all.tsv.gz")
    ref_doc = load_json(data_dir / "ref_genomes.json")
    ref_items = ref_doc.get("species", []) if isinstance(ref_doc, dict) else ref_doc
    lit_path = data_dir / "literature.json"
    lit_doc = load_json(lit_path) if lit_path.exists() else []
    lit_items = lit_doc.get("entries", []) if isinstance(lit_doc, dict) else lit_doc
    refseq_path = data_dir / "refseq_catalog.json"
    refseq_doc = load_json(refseq_path) if refseq_path.exists() else {}
    rt = refseq_doc.get("totals") or {}

    status_counts = Counter(r.get("pubplant_status", "") for r in genomes)
    src_counts = Counter(r.get("assembly_source", "") for r in genomes)
    level_counts = Counter(r.get("assembly_level", "") for r in genomes)
    ext_records = [r for r in genomes if r.get("assembly_source") == "External"]
    ncbi_records = [r for r in genomes if r.get("assembly_source") != "External"]
    ncbi_sp = {r.get("species_taxid") or r.get("species") for r in ncbi_records if r.get("species_taxid") or r.get("species")}

    lit_updates = sum(len(x.get("updates_and_errata") or []) for x in lit_items)
    lit_verified = sum(1 for x in lit_items if x.get("curation_status") == "human_verified")
    lit_ai = sum(1 for x in lit_items if x.get("curation_status") == "ai_extracted")

    ref_verified = sum(1 for x in ref_items if x.get("curation_status") == "human_verified")
    ref_ai = sum(1 for x in ref_items if x.get("curation_status") == "ai_extracted")
    ref_local = sum(1 for x in ref_items if x.get("local_genes_proteins_tier_a"))

    orders_count = sum(c.get("orders_count", 0) for c in clades_doc.get("clades", []))
    families_count = sum(c.get("families_count", 0) for c in clades_doc.get("clades", []))

    return {
        "pillars": {
            "reference_core": {
                "id": "RefPlantGenomes",
                "name": "Validated Reference Core",
                "count": len(ref_items),
                "refseq_local_shard_count": ref_local,
                "metadata_only_non_refseq_count": len(ref_items) - ref_local,
                "human_verified_count": ref_verified,
                "ai_extracted_count": ref_ai,
            },
            "literature_index": {
                "id": "PlantGenomeIndex",
                "name": "Living Literature Index",
                "count": len(lit_items),
                "updates_or_errata_count": lit_updates,
                "human_verified_count": lit_verified,
                "ai_extracted_count": lit_ai,
            },
        },
        "counts": {
            "total_listed_records": len(genomes),
            "ncbi_assemblies": len(ncbi_records),
            "ncbi_distinct_species": len(ncbi_sp),
            "ncbi_refseq_assemblies": src_counts.get("RefSeq", 0),
            "ncbi_genbank_assemblies": src_counts.get("GenBank", 0),
            "ncbi_reference_genomes": sum(1 for r in ncbi_records if r.get("is_reference") == "true"),
            "complete_genomes": level_counts.get("Complete Genome", 0),
            "chromosome_genomes": level_counts.get("Chromosome", 0),
            "annotated_assemblies": sum(1 for r in ncbi_records if r.get("has_annotation") == "true"),
            "pubplant_embryophyta_species": summary["reconciliation"]["pubplant_embryophyta_matched_species"] + summary["reconciliation"]["pubplant_embryophyta_unmatched_species"],
            "pubplant_angiosperm_species": summary["pubplant"]["angiosperm_species"],
            "pubplant_matched_species": summary["reconciliation"]["pubplant_embryophyta_matched_species"],
            "pubplant_matched_assemblies": status_counts.get("PubPlant + NCBI matched", 0),
            "ncbi_only_assemblies": status_counts.get("NCBI-only", 0),
            "pubplant_only_external_metadata": len(ext_records),
            "pubplant_outgroup_algae_excluded": summary["pubplant"]["outgroup_algae_excluded_total"],
            "clade_groups": clades_doc.get("clade_groups_count", 0),
            "clade_orders": orders_count,
            "clade_families": families_count,
            "reference_genomes": len(ref_items),
            "literature_papers": len(lit_items),
            "refseq_extracted_assemblies": rt.get("assemblies", 0),
            "refseq_local_shard_assemblies": rt.get("with_local_site_shards", 0),
            "refseq_genes_total": rt.get("genes_total", 0),
            "refseq_protein_coding_genes": rt.get("protein_coding_genes", 0),
            "refseq_proteins_total": rt.get("proteins_total", 0),
            "refseq_nlr_candidate_proteins": rt.get("nlr_candidate_proteins", 0),
            "refseq_genes_with_go": rt.get("genes_with_go", 0),
        },
        "qc": {
            "strategy": "NCBI RefSeq EGAP pre-computed BUSCO scores (mixed lineages/versions disclosed per assembly) + local compleasm protein (longest-isoform, embryophyta_odb10) supplement for the 3 NCBI-unreported species; genomic miniprot skipped on 32 GB RAM host (305.4 Gb combined DNA).",
            "ncbi_busco_reported": rt.get("ncbi_busco_reported", 0),
            "ncbi_busco_unreported": rt.get("ncbi_busco_unreported", 0),
            "compleasm_protein_supplement_scored": rt.get("compleasm_supplement_scored", 0),
            "compleasm_supplement_lineage": "embryophyta_odb10",
            "compleasm_supplement_tool": "compleasm 0.2.10 (protein mode, longest isoform per gene)",
        },
        "refseq": {
            "source": refseq_doc.get("source", "NCBI RefSeq FTP (taxon 3193, Embryophyta)"),
            "target_assemblies": rt.get("target_assemblies", 211),
            "extracted_assemblies": rt.get("assemblies", 0),
            "with_local_site_shards": rt.get("with_local_site_shards", 0),
            "genes_total": rt.get("genes_total", 0),
            "protein_coding_genes": rt.get("protein_coding_genes", 0),
            "proteins_total": rt.get("proteins_total", 0),
            "longest_isoform_proteins": rt.get("longest_isoform_proteins", 0),
            "isoforms_extra": rt.get("isoforms_extra", 0),
            "nlr_candidate_proteins": rt.get("nlr_candidate_proteins", 0),
            "genes_with_go": rt.get("genes_with_go", 0),
            "local_tsv_gz_mb": rt.get("local_tsv_gz_mb", 0),
            "site_shards_gz_mb": rt.get("site_shards_gz_mb", 0),
            "checksum_spec": refseq_doc.get("checksum_spec", ""),
        },
    }


def build_manifest(data_dir: Path, updated_at_utc: str) -> dict[str, Any]:
    dyn = compute_dynamic(data_dir)
    updated_date = updated_at_utc[:10]
    return {
        "schema_version": "1.0.0",
        "atlas_id": "openplants",
        "title": "OpenPlants",
        "id": "openplants",
        "name": "OpenPlants",
        "tier": 1,
        "status": "alpha",
        "description": "Tier 1 taxonomic genome portal for Embryophyta (land plants: bryophytes, lycophytes, ferns, gymnosperms, basal angiosperms & magnoliids, monocots, and eudicots), reconciling public NCBI Datasets INSDC/RefSeq assemblies with peer-reviewed PubPlant records inside OpenLifeAtlas.",
        "version": "2026.12",
        "updated_at": updated_date,
        "license": "CC-BY-4.0",
        "homepage": "https://openlifeatlas.github.io/openplants/",
        "repository": "https://github.com/OpenLifeAtlas/openplants",
        "data_url": "https://openlifeatlas.github.io/openplants/data/portal_index.json",
        "child_portals": [
            "openplantnlr"
        ],
        "related_portals": [
            "openoomycetes",
            "openfungi",
            "openeffectors"
        ],
        "tree_topology": {
            "path": "tree.json",
            "version": "1.0.0"
        },
        "taxonomy": {
            "supergroup": "Archaeplastida",
            "clade_name": "Embryophyta",
            "wikidata_qid": "Q192154",
            "ncbi_taxid": 3193,
            "lineage_path": [
                "Eukaryota",
                "Diphoda",
                "Diaphoretickes",
                "Archaeplastida",
                "Viridiplantae",
                "Streptophyta",
                "Embryophyta"
            ]
        },
        "urls": {
            "home": "https://openlifeatlas.github.io/openplants/",
            "repo": "https://github.com/OpenLifeAtlas/openplants",
            "manifest": "https://openlifeatlas.github.io/openplants/manifest.json",
            "portal_index": "https://openlifeatlas.github.io/openplants/data/portal_index.json",
            "search_template": "https://openlifeatlas.github.io/openplants/?q={query}&taxid={taxid}&checksum={checksum}"
        },
        **dyn,
        "identifiers_supported": [
            "wikidata_qid",
            "ncbi_taxid",
            "insdc_accession",
            "sha256_protein",
            "uniprot",
            "doi"
        ],
        "curation": {
            "model": "ai-assisted-human-verified",
            "ai_disclosure": "Metadata ingestion, PubPlant–NCBI reconciliation, Europe PMC repository extraction, taxonomy rollups, and candidate RefPlantGenomes/PlantGenomeIndex compilation were assisted by AI workflows using live NCBI Datasets, NCBI RefSeq FTP, PubPlant (plabipd.de), and Europe PMC APIs. Records carry explicit curation_status flags (ai_extracted vs. human_verified), non-NCBI PubPlant entries are explicitly marked record_scope='metadata-only' with no invented accessions, and NLR candidate counts are automated keyword screens rather than RefPlantNLR-validated assignments."
        },
        "release": {
            "version": "2026.12",
            "updated_at": updated_at_utc,
            "license_data": "CC-BY-4.0",
            "license_code": "MIT"
        }
    }


def strip_timestamps(doc: dict[str, Any]) -> dict[str, Any]:
    out = json.loads(json.dumps(doc))
    out.pop("updated_at", None)
    if "release" in out and isinstance(out["release"], dict):
        out["release"].pop("updated_at", None)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true", help="Exit non-zero if manifest.json is out of sync.")
    args = ap.parse_args()

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    new_doc = build_manifest(DATA_DIR, now_utc)

    if args.check:
        if not MANIFEST_PATH.exists():
            print(f"MISSING: {MANIFEST_PATH}", file=sys.stderr)
            return 1
        cur_doc = load_json(MANIFEST_PATH)
        if strip_timestamps(cur_doc) != strip_timestamps(new_doc):
            print(f"OUT OF SYNC: {MANIFEST_PATH}. Run: python3 scripts/update_manifest.py", file=sys.stderr)
            return 1
        print(f"Manifest in sync: {MANIFEST_PATH}")
        return 0

    MANIFEST_PATH.write_text(json.dumps(new_doc, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {MANIFEST_PATH}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
