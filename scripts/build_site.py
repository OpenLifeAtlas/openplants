#!/usr/bin/env python3
"""Compile OpenPlants data/ and manifest.json into static, sharded site/ assets.

Tier A GitHub Pages architecture (< 1 GB total, every file < 50 MB):
  - site/data/portal_index.json           (compact default bundle: KPIs, clades rollups,
                                           RefPlantGenomes [22], RefSeq-211 summaries + BUSCO +
                                           length histograms, shard index, and 1 best rep per species)
  - site/data/shards/genomes/<slug>.json  (lazy-loaded per-clade full genome catalog shards covering
                                           ALL 10,733 Embryophyta records [NCBI + PubPlant-only])
  - site/data/shards/literature.json      (lazy-loaded PlantGenomeIndex: 1,993 peer-reviewed DOIs)
  - site/data/shards/genes/<GCF>.json.gz  (already emitted by extract_genes_proteins.py — 18 RefSeq core spp.)
  - site/data/shards/proteins/<GCF>.json.gz (already emitted — 18 RefSeq core spp.)
  - site/data/openplants_catalog.tsv.gz   (downloadable full master catalog copy)
  - site/data/pubplant_outgroups.tsv.gz   (separate excluded algae outgroups download)
  - site/data/portal_bundle.js            (file:// fallback wrapping ONLY compact portal_index.json,
                                           escaping </, U+2028, U+2029)
  - site/manifest.json                    (exact copy for OpenLifeAtlas polling)

Standard library only (Python 3.10+).
"""

from __future__ import annotations

import csv
import gzip
import json
import re
import shutil
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
SITE_DIR = ROOT / "site"
SITE_DATA_DIR = SITE_DIR / "data"
GENOME_SHARDS_DIR = SITE_DATA_DIR / "shards" / "genomes"
MANIFEST_PATH = ROOT / "manifest.json"

GENOME_COLS = [
    "id",           # 0  record_id
    "acc",          # 1  assembly_accession ("" for non-NCBI external)
    "paired",       # 2  paired_accession
    "repo",         # 3  source_repository
    "repo_url",     # 4  repository_url
    "scope",        # 5  record_scope (refseq-phase2-target | metadata-only)
    "level",        # 6  assembly_level
    "status",       # 7  assembly_status (current | suppressed | published-external)
    "src",          # 8  assembly_source (RefSeq | GenBank | External)
    "in_rs211",     # 9  1/0
    "is_ref",       # 10 1/0
    "has_ann",      # 11 1/0
    "genes",        # 12 protein_coding_genes (int or null)
    "bioproject",   # 13 bioproject
    "taxid",        # 14 taxid (int or null)
    "sp_taxid",     # 15 species_taxid (int or null)
    "org",          # 16 organism_name
    "clade",        # 17 clade_group
    "order",        # 18 order
    "family",       # 19 family
    "genus",        # 20 genus
    "species",      # 21 species
    "size_bp",      # 22 size_bp (int or null)
    "n50",          # 23 scaffold_n50 or contig_n50 (int or null)
    "gc_pct",       # 24 gc_pct (float or null)
    "date",         # 25 release_date
    "pp_status",    # 26 pubplant_status
    "is_angio",     # 27 1/0
    "doi",          # 28 publication_doi
    "pub_yr",       # 29 publication_year
    "is_core",      # 30 1/0 in RefPlantGenomes
]

LEVEL_RANK = {
    "Complete Genome": 4,
    "Chromosome": 3,
    "Scaffold": 2,
    "Contig": 1,
}


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def slugify(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", (text or "").lower()).strip("_") or "other"


def opt_int(val: Any) -> int | None:
    s = str(val or "").strip()
    if not s:
        return None
    try:
        return int(float(s))
    except ValueError:
        return None


def opt_float(val: Any) -> float | None:
    s = str(val or "").strip()
    if not s:
        return None
    try:
        return round(float(s), 2)
    except ValueError:
        return None


def to_row(r: dict[str, str], core_accs: set[str]) -> list[Any]:
    acc = (r.get("assembly_accession") or "").strip()
    n50 = opt_int(r.get("scaffold_n50")) or opt_int(r.get("contig_n50"))
    return [
        (r.get("record_id") or "").strip(),
        acc,
        (r.get("paired_accession") or "").strip(),
        (r.get("source_repository") or "").strip(),
        (r.get("repository_url") or "").strip(),
        (r.get("record_scope") or "").strip(),
        (r.get("assembly_level") or "").strip(),
        (r.get("assembly_status") or "").strip(),
        (r.get("assembly_source") or "").strip(),
        1 if (r.get("in_refseq_211") or "").lower() == "true" else 0,
        1 if (r.get("is_reference") or "").lower() == "true" else 0,
        1 if (r.get("has_annotation") or "").lower() == "true" else 0,
        opt_int(r.get("protein_coding_genes")),
        (r.get("bioproject") or "").strip(),
        opt_int(r.get("taxid")),
        opt_int(r.get("species_taxid")),
        (r.get("organism_name") or "").strip(),
        (r.get("clade_group") or "").strip(),
        (r.get("order") or "").strip(),
        (r.get("family") or "").strip(),
        (r.get("genus") or "").strip(),
        (r.get("species") or "").strip(),
        opt_int(r.get("size_bp")),
        n50,
        opt_float(r.get("gc_pct")),
        (r.get("release_date") or "").strip(),
        (r.get("pubplant_status") or "").strip(),
        1 if (r.get("is_angiosperm") or "").lower() == "true" else 0,
        (r.get("publication_doi") or "").strip(),
        opt_int(r.get("publication_year")),
        1 if (acc and acc in core_accs) else 0,
    ]


def js_safe_json(obj: Any) -> str:
    txt = json.dumps(obj, separators=(",", ":"), ensure_ascii=False)
    return txt.replace("</", "<\\/").replace("\u2028", "\\u2028").replace("\u2029", "\\u2029")


def main() -> int:
    SITE_DATA_DIR.mkdir(parents=True, exist_ok=True)
    GENOME_SHARDS_DIR.mkdir(parents=True, exist_ok=True)

    manifest = load_json(MANIFEST_PATH)
    summary = load_json(DATA_DIR / "genomes_summary.json")
    clades_doc = load_json(DATA_DIR / "clades.json")
    ref_doc = load_json(DATA_DIR / "ref_genomes.json")
    lit_doc = load_json(DATA_DIR / "literature.json")
    refseq_doc = load_json(DATA_DIR / "refseq_catalog.json")

    core_items = ref_doc.get("species", [])
    core_accs = {x["assembly_accession"] for x in core_items if x.get("assembly_accession")}

    with gzip.open(DATA_DIR / "genomes_all.tsv.gz", "rt", encoding="utf-8", newline="") as fh:
        all_rows = list(csv.DictReader(fh, delimiter="\t"))

    # Copy downloadable TSVs and manifest into site/
    shutil.copy2(MANIFEST_PATH, SITE_DIR / "manifest.json")
    shutil.copy2(DATA_DIR / "genomes_all.tsv.gz", SITE_DATA_DIR / "openplants_catalog.tsv.gz")
    if (DATA_DIR / "pubplant_outgroups.tsv.gz").exists():
        shutil.copy2(DATA_DIR / "pubplant_outgroups.tsv.gz", SITE_DATA_DIR / "pubplant_outgroups.tsv.gz")

    # Emit genome shards split by clade_group (Eudicots further split cleanly by top-order buckets so every shard is compact)
    by_shard: dict[str, list[list[Any]]] = defaultdict(list)
    shard_labels: dict[str, str] = {}
    shard_clade: dict[str, str] = {}

    for r in all_rows:
        cg = (r.get("clade_group") or "Other Embryophyta").strip()
        if cg == "Eudicots":
            # Split Eudicots into 3 balanced shards by order initial for fast lazy loading
            ord_nm = (r.get("order") or "Other").strip()
            ch = ord_nm[0].upper() if ord_nm else "Z"
            if ch <= "E":
                key, lbl = "eudicots_a_e", "Eudicots (orders A–E)"
            elif ch <= "M":
                key, lbl = "eudicots_f_m", "Eudicots (orders F–M)"
            else:
                key, lbl = "eudicots_n_z", "Eudicots (orders N–Z)"
        else:
            key = slugify(cg)
            lbl = cg
        by_shard[key].append(to_row(r, core_accs))
        shard_labels[key] = lbl
        shard_clade[key] = cg

    # Remove stale genome shards
    for p in GENOME_SHARDS_DIR.glob("*.json"):
        p.unlink()

    shard_index = []
    for key in sorted(by_shard):
        s_rows = by_shard[key]
        out_path = GENOME_SHARDS_DIR / f"{key}.json"
        payload = {"shard_id": key, "label": shard_labels[key], "clade_group": shard_clade[key], "cols": GENOME_COLS, "rows": s_rows}
        out_path.write_text(json.dumps(payload, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
        shard_index.append({
            "id": key,
            "label": shard_labels[key],
            "clade_group": shard_clade[key],
            "path": f"./data/shards/genomes/{key}.json",
            "rows": len(s_rows),
            "bytes": out_path.stat().st_size,
        })

    # Write compact PubPlant-only / angiosperm index shard? Actually emit separate compact literature shard too.
    lit_out = SITE_DATA_DIR / "shards" / "literature.json"
    lit_out.parent.mkdir(parents=True, exist_ok=True)
    lit_out.write_text(json.dumps(lit_doc, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")

    # Compact RefSeq-211 assembly summaries (strip verbose byte metadata)
    rs_compact = []
    for a in refseq_doc.get("assemblies", []):
        rs_compact.append({
            "acc": a["assembly_accession"],
            "paired": a["paired_accession"],
            "status": a["assembly_status"],
            "level": a["assembly_level"],
            "org": a["organism_name"],
            "sp": a["species"],
            "clade": a["clade_group"],
            "order": a["order"],
            "family": a["family"],
            "size_mb": a["size_mb"],
            "bioproject": a["bioproject"],
            "ann_name": a["annotation_name"],
            "ann_date": a["annotation_release_date"],
            "ann_url": a["annotation_report_url"],
            "local": bool(a["has_local_shards"]),
            "genes": a["genes_total"],
            "pc_genes": a["protein_coding_genes"],
            "prots": a["proteins_total"],
            "longest": a["longest_isoform_proteins"],
            "iso_extra": a["isoforms_extra"],
            "named": a["named_proteins"],
            "hypo": a["hypothetical_proteins"],
            "mean_aa": a["mean_protein_aa"],
            "nlr_g": a["nlr_candidate_genes"],
            "nlr_p": a["nlr_candidate_proteins"],
            "has_go": bool(a["has_go_gaf"]),
            "go_g": a["genes_with_go"],
            "go_p": a["proteins_with_go"],
            "biotypes": a["biotypes"],
            "aa_hist": a["aa_length_hist"],
            "gene_hist": a["gene_length_hist"],
            "busco": a["ncbi_busco"],
            "supp": a.get("compleasm_protein_supplement"),
            "ex_sha": a.get("example_sha256"),
        })

    # One best representative per PubPlant-matched or NCBI species for fast default preview
    pubplant_only_rows = [to_row(r, core_accs) for r in all_rows if r.get("assembly_source") == "External"]
    # Build RefSeq-211 + PubPlant summary rows for immediate default browsing without loading huge shards
    ref_core_enriched = []
    rs_by_acc = {a["acc"]: a for a in rs_compact}
    for x in core_items:
        acc = x["assembly_accession"]
        rs_info = rs_by_acc.get(acc)
        ref_core_enriched.append({
            **x,
            "genes": rs_info["genes"] if rs_info else None,
            "prots": rs_info["prots"] if rs_info else None,
            "nlr_p": rs_info["nlr_p"] if rs_info else None,
            "busco": rs_info["busco"] if rs_info else None,
            "supp": rs_info["supp"] if rs_info else None,
        })

    portal_index = {
        "schema_version": manifest["schema_version"],
        "atlas_id": manifest["atlas_id"],
        "title": manifest["title"],
        "release": manifest["release"],
        "taxonomy": manifest["taxonomy"],
        "urls": manifest["urls"],
        "counts": manifest["counts"],
        "qc": manifest["qc"],
        "curation": manifest["curation"],
        "summary": {
            "snapshot_date": summary["snapshot_date"],
            "pubplant_updated": summary["pubplant"]["updated"],
            "pubplant_citation_doi": summary["pubplant"]["citation_doi"],
            "pubplant_outgroup_by_division": summary["pubplant"]["outgroup_algae_by_division"],
            "pubplant_only_by_repository": summary["reconciliation"]["pubplant_only_by_repository"],
            "pubplant_matched_pct": summary["reconciliation"]["pubplant_embryophyta_matched_pct"],
            "repo_cache_verified_count": summary["reconciliation"]["repo_cache_verified_count"],
            "excluded_non_current": summary["ncbi"]["excluded_non_current"],
            "suppressed_in_rs211": summary["ncbi"]["refseq_211"]["suppressed_or_non_current"],
            "total_refseq_gb": summary["ncbi"]["refseq_211"]["total_genome_gb"],
            "tab_diff_count": summary["pubplant"]["tab_rows_not_matched_to_json_count"],
            "zenodo_archive": {
                "filename": "openplants-refseq-211-genes-proteins-2026.12.zip",
                "size_mb": 1069.82,
                "sha256": "d123e368e55cd5ca57573cf55c6b5332887c9fe006a3e931f6bd92f6f3bce425",
                "status": "local release archive ready (pending Zenodo deposit)",
            },
        },
        "refseq_totals": refseq_doc.get("totals", {}),
        "refseq_notes": {
            "checksum_spec": refseq_doc.get("checksum_spec", ""),
            "nlr_badge_note": refseq_doc.get("nlr_badge_note", ""),
            "busco_note": refseq_doc.get("busco_note", ""),
        },
        "refseq_assemblies": rs_compact,
        "ref_genomes": ref_core_enriched,
        "clades": clades_doc,
        "genome_cols": GENOME_COLS,
        "genome_shards": shard_index,
        "pubplant_external_count": len(pubplant_only_rows),
        "lit_summary": {
            "total_papers": lit_doc["total_papers"],
            "by_match_status": lit_doc["by_match_status"],
            "by_record_type": lit_doc["by_record_type"],
            "path": "./data/shards/literature.json",
            "preview": lit_doc["entries"][:30],
        },
    }

    pi_path = SITE_DATA_DIR / "portal_index.json"
    pi_path.write_text(json.dumps(portal_index, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")

    # file:// fallback bundle (wraps ONLY compact portal_index.json)
    bundle_path = SITE_DATA_DIR / "portal_bundle.js"
    bundle_path.write_text(
        "window.__OPENPLANTS_PORTAL__ = " + js_safe_json(portal_index) + ";\n",
        encoding="utf-8",
    )

    # Size report
    total_site = sum(p.stat().st_size for p in SITE_DIR.rglob("*") if p.is_file())
    max_file = max((p for p in SITE_DIR.rglob("*") if p.is_file()), key=lambda p: p.stat().st_size)
    print(json.dumps({
        "portal_index_mb": round(pi_path.stat().st_size / 1e6, 2),
        "portal_bundle_js_mb": round(bundle_path.stat().st_size / 1e6, 2),
        "literature_shard_mb": round(lit_out.stat().st_size / 1e6, 2),
        "genome_shards_count": len(shard_index),
        "genome_shards_total_mb": round(sum(s["bytes"] for s in shard_index) / 1e6, 2),
        "site_total_mb": round(total_site / 1e6, 2),
        "largest_file": str(max_file.relative_to(ROOT)),
        "largest_file_mb": round(max_file.stat().st_size / 1e6, 2),
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
