#!/usr/bin/env python3
"""Reconcile PubPlant Embryophyta species with live NCBI Datasets (taxid 3193).

Inputs:
  - data/raw/ncbi_parsed.tsv.gz             (from scripts/fetch_ncbi_plants_metadata.py)
  - data/raw/pubplant_embryophyta.tsv.gz    (from scripts/fetch_pubplant_list.py)
  - data/pubplant_outgroups.tsv.gz          (for summary totals; excluded from core counts)
  - data/raw/ncbi_summary.json
  - data/raw/pubplant_summary.json
  - data/raw/taxdump/{merged,nodes,names}.dmp
  - data/raw/pubplant_only_repos.json       (optional verified repo enrichment cache)

Outputs:
  - data/genomes_all.tsv.gz                 (master Embryophyta catalog: NCBI + PubPlant-only)
  - data/genomes_summary.json               (Phase 1 checkpoint summary & reconciliation audit)
  - data/clades.json                        (clade_group -> division -> order -> family rollups)
  - data/raw/pubplant_unmatched.tsv         (unmatched PubPlant Embryophyta species w/ DOIs)

Tagging policy:
  - PubPlant + NCBI matched
  - NCBI-only
  - PubPlant-only (non-NCBI, metadata-only)   [assembly_accession left blank; never fabricated]

Standard library only (Python 3.10+).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
RAW_DIR = DATA_DIR / "raw"

NCBI_TSV = RAW_DIR / "ncbi_parsed.tsv.gz"
PP_EMB_TSV = RAW_DIR / "pubplant_embryophyta.tsv.gz"
PP_OUT_TSV = DATA_DIR / "pubplant_outgroups.tsv.gz"
NCBI_SUM = RAW_DIR / "ncbi_summary.json"
PP_SUM = RAW_DIR / "pubplant_summary.json"
TAXDUMP_DIR = RAW_DIR / "taxdump"
REPO_CACHE = RAW_DIR / "pubplant_only_repos.json"

OUT_ALL_TSV = DATA_DIR / "genomes_all.tsv.gz"
OUT_SUMMARY = DATA_DIR / "genomes_summary.json"
OUT_CLADES = DATA_DIR / "clades.json"
OUT_UNMATCHED = RAW_DIR / "pubplant_unmatched.tsv"

MASTER_COLS = [
    "record_id",
    "assembly_accession",
    "paired_accession",
    "source_repository",
    "repository_url",
    "record_scope",
    "assembly_level",
    "assembly_status",
    "assembly_source",
    "in_refseq_211",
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
    "contig_n50",
    "scaffold_n50",
    "gc_pct",
    "release_date",
    "pubplant_status",
    "match_method",
    "is_angiosperm",
    "publication_doi",
    "publication_year",
    "publication_title",
    "publication_authors",
    "publication_source",
    "kew_ipni_id",
    "atypical_warnings",
]

MAJOR_CLADE_ORDER = [
    "Bryophytes",
    "Lycophytes",
    "Ferns",
    "Gymnosperms",
    "Basal angiosperms & magnoliids",
    "Monocots",
    "Eudicots",
]

CLADE_META: dict[str, dict[str, Any]] = {
    "Bryophytes": {
        "wikidata_qid": "Q29993",
        "ncbi_taxid": None,
        "common_name": "Mosses, liverworts & hornworts",
        "blurb": "Non-vascular land plants (Bryophyta, Marchantiophyta, Anthocerotophyta) with a dominant gametophyte phase — anchor models include Physcomitrium patens and Marchantia polymorpha.",
    },
    "Lycophytes": {
        "wikidata_qid": "Q46016",
        "ncbi_taxid": 1521260,
        "common_name": "Clubmosses, spikemosses & quillworts",
        "blurb": "Earliest-diverging extant vascular plant lineage (Lycopodiopsida), represented by Selaginella moellendorffii and Isoetes.",
    },
    "Ferns": {
        "wikidata_qid": "Q80005",
        "ncbi_taxid": 241806,
        "common_name": "Ferns & horsetails",
        "blurb": "Seedless vascular plants (Polypodiopsida) featuring diverse genome architectures from compact Azolla filiculoides to giant homosporous ferns such as Ceratopteris richardii and Adiantum.",
    },
    "Gymnosperms": {
        "wikidata_qid": "Q132026",
        "ncbi_taxid": 1437180,
        "common_name": "Conifers, cycads, ginkgo & gnetophytes",
        "blurb": "Naked-seed plants (Acrogymnospermae) notable for massive multi-gigabase repeat-rich genomes, including Ginkgo biloba, Cycas, Wollemia nobilis, and Pinus tabuliformis (24.4 Gb RefSeq).",
    },
    "Basal angiosperms & magnoliids": {
        "wikidata_qid": None,
        "ncbi_taxid": None,
        "common_name": "ANA grade & magnoliids",
        "blurb": "Early-diverging flowering plant lineages (Amborellales, Nymphaeales, Austrobaileyales, Chloranthales, Ceratophyllales) plus Magnoliidae (Laurales, Magnoliales, Piperales, Canellales).",
    },
    "Monocots": {
        "wikidata_qid": "Q78961",
        "ncbi_taxid": 4447,
        "common_name": "Grasses, palms, orchids & lilies",
        "blurb": "Liliopsida — includes cereal staples (Poaceae: Oryza sativa, Zea mays, Triticum aestivum, Hordeum vulgare, Sorghum bicolor, Brachypodium distachyon) plus Orchidaceae, Araceae, and Zingiberales.",
    },
    "Eudicots": {
        "wikidata_qid": "Q165468",
        "ncbi_taxid": 71240,
        "common_name": "True dicot flowering plants",
        "blurb": "Largest land plant clade — spans Fabaceae, Rosaceae, Solanaceae, Brassicaceae, Asteraceae, Malvaceae, Lamiaceae, Vitaceae, Salicaceae, and basal eudicots (Ranunculales, Proteales).",
    },
}

MAJOR_FAMILIES = [
    "Poaceae",
    "Fabaceae",
    "Rosaceae",
    "Solanaceae",
    "Brassicaceae",
    "Asteraceae",
    "Lamiaceae",
    "Malvaceae",
    "Myrtaceae",
    "Orchidaceae",
    "Vitaceae",
    "Salicaceae",
    "Amaranthaceae",
    "Ericaceae",
    "Rutaceae",
    "Cucurbitaceae",
]

LEVEL_RANK = {
    "Complete Genome": 4,
    "Chromosome": 3,
    "Scaffold": 2,
    "Contig": 1,
}


def norm_name(s: str) -> str:
    s = (s or "").strip()
    s = s.replace("\u00d7", "x").replace("\u00a0", " ")
    s = re.sub(r"\s*\(syn\..*?\)\s*$", "", s, flags=re.IGNORECASE)
    s = re.sub(r"\s+", " ", s)
    return s.lower().strip()


def expand_hybrid(s: str) -> str:
    # "Solanum tarnii x tuberosum" -> "solanum tarnii x solanum tuberosum"
    n = norm_name(s)
    m = re.fullmatch(r"([a-z]+)\s+([a-z-]+)\s+x\s+([a-z-]+)", n)
    if m:
        return f"{m.group(1)} {m.group(2)} x {m.group(1)} {m.group(3)}"
    return ""


def norm_no_hybrid(s: str) -> str:
    n = norm_name(s)
    n = re.sub(r"\bx\s+", "", n)
    return re.sub(r"\s+", " ", n).strip()


def binomial_prefix(s: str) -> str:
    parts = norm_name(s).split()
    if len(parts) >= 2:
        if parts[1] == "x" and len(parts) >= 3:
            return " ".join(parts[:3])
        return " ".join(parts[:2])
    return norm_name(s)


def slugify(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", (s or "").lower()).strip("-") or "unknown"


def read_gz_tsv(path: Path) -> list[dict[str, str]]:
    with gzip.open(path, "rt", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def parse_dmp_lines(path: Path):
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t|")
            if parts and parts[-1] == "":
                parts.pop()
            yield [p.strip() for p in parts]


def load_name_to_species_taxid(taxdump_dir: Path, valid_species_taxids: set[int]) -> dict[str, set[int]]:
    """Build normalized name/synonym -> Embryophyta species_taxid lookup limited to taxids in our NCBI set."""
    merged: dict[int, int] = {}
    mp = taxdump_dir / "merged.dmp"
    if mp.exists():
        for parts in parse_dmp_lines(mp):
            if len(parts) >= 2:
                merged[int(parts[0])] = int(parts[1])

    parent: dict[int, int] = {}
    rank: dict[int, str] = {}
    for parts in parse_dmp_lines(taxdump_dir / "nodes.dmp"):
        if len(parts) >= 3:
            tid = int(parts[0])
            parent[tid] = int(parts[1])
            rank[tid] = parts[2]

    # Map any taxid in valid_species_taxids subtree (or itself) to its species_taxid
    # For speed, only map taxids whose species ancestor is in valid_species_taxids
    sp_cache: dict[int, int | None] = {}

    def find_species_taxid(tid: int) -> int | None:
        cur = merged.get(tid, tid)
        if cur in sp_cache:
            return sp_cache[cur]
        chain = []
        seen = set()
        found = None
        while cur and cur != 1 and cur not in seen:
            seen.add(cur)
            if cur in valid_species_taxids:
                found = cur
                break
            if rank.get(cur) == "species":
                found = cur if cur in valid_species_taxids else None
                break
            chain.append(cur)
            nxt = parent.get(cur)
            if nxt is None or nxt == cur:
                break
            cur = nxt
        for c in chain:
            sp_cache[c] = found
        return found

    # Include synonyms, equivalent names, genbank synonyms, scientific names
    allowed_classes = {"scientific name", "synonym", "equivalent name", "genbank synonym", "includes", "authority"}
    idx: dict[str, set[int]] = defaultdict(set)
    for parts in parse_dmp_lines(taxdump_dir / "names.dmp"):
        if len(parts) < 4:
            continue
        name_cls = parts[3]
        if name_cls not in allowed_classes:
            continue
        tid = int(parts[0])
        # Fast pre-filter: check direct membership or species lookup
        sp = tid if tid in valid_species_taxids else find_species_taxid(tid)
        if sp is None:
            continue
        raw_nm = parts[1]
        if name_cls == "authority":
            # Strip trailing author tokens conservatively only via binomial prefix
            key = binomial_prefix(raw_nm)
        else:
            key = norm_name(raw_nm)
        if key:
            idx[key].add(sp)
            if " x " in key:
                idx[norm_no_hybrid(key)].add(sp)
    return idx


def best_ncbi_rep(rows: list[dict[str, str]]) -> dict[str, str]:
    def key(r: dict[str, str]):
        return (
            1 if r["in_refseq_211"] == "true" else 0,
            1 if r["is_reference"] == "true" else 0,
            LEVEL_RANK.get(r["assembly_level"], 0),
            1 if r["has_annotation"] == "true" else 0,
            int(r["scaffold_n50"] or r["contig_n50"] or 0),
            r["release_date"],
        )
    return max(rows, key=key)


def build_clades_json(rows: list[dict[str, Any]], snapshot_date: str) -> dict[str, Any]:
    by_clade: dict[str, dict[str, dict[str, dict[str, Any]]]] = defaultdict(
        lambda: defaultdict(
            lambda: defaultdict(
                lambda: {
                    "records": 0,
                    "ncbi_assemblies": 0,
                    "pubplant_only": 0,
                    "refseq_211": 0,
                    "complete": 0,
                    "chromosome": 0,
                    "annotated": 0,
                    "reference": 0,
                    "species": set(),
                    "genera": set(),
                    "pubplant_species": set(),
                }
            )
        )
    )
    for r in rows:
        cg = r["clade_group"] or "Other Embryophyta"
        ord_name = r["order"] or "Unassigned order"
        fam_name = r["family"] or "Unassigned family"
        b = by_clade[cg][ord_name][fam_name]
        b["records"] += 1
        sp = r["species"] or r["organism_name"]
        if sp:
            b["species"].add(sp)
        if r["genus"]:
            b["genera"].add(r["genus"])
        if r["assembly_source"] == "External":
            b["pubplant_only"] += 1
        else:
            b["ncbi_assemblies"] += 1
        if r["in_refseq_211"] == "true":
            b["refseq_211"] += 1
        if r["assembly_level"] == "Complete Genome":
            b["complete"] += 1
        elif r["assembly_level"] == "Chromosome":
            b["chromosome"] += 1
        if r["has_annotation"] == "true":
            b["annotated"] += 1
        if r["is_reference"] == "true":
            b["reference"] += 1
        if r["pubplant_status"].startswith("PubPlant") and sp:
            b["pubplant_species"].add(sp)

    clades_out = []
    ordered_groups = [g for g in MAJOR_CLADE_ORDER if g in by_clade] + sorted(set(by_clade) - set(MAJOR_CLADE_ORDER))
    for cg in ordered_groups:
        orders_out = []
        cg_tot = {
            "records": 0,
            "ncbi_assemblies": 0,
            "pubplant_only": 0,
            "refseq_211": 0,
            "complete": 0,
            "chromosome": 0,
            "annotated": 0,
            "reference": 0,
            "species": set(),
            "genera": set(),
            "pubplant_species": set(),
            "families": 0,
        }
        for ord_name, fam_map in sorted(by_clade[cg].items(), key=lambda kv: (-sum(v["records"] for v in kv[1].values()), kv[0])):
            fams_out = []
            ord_tot = {
                "records": 0,
                "ncbi_assemblies": 0,
                "pubplant_only": 0,
                "refseq_211": 0,
                "complete": 0,
                "chromosome": 0,
                "annotated": 0,
                "reference": 0,
                "species": set(),
                "genera": set(),
                "pubplant_species": set(),
            }
            for fam_name, b in sorted(fam_map.items(), key=lambda kv: (-kv[1]["records"], kv[0])):
                fams_out.append({
                    "family": fam_name,
                    "slug": slugify(fam_name),
                    "records": b["records"],
                    "ncbi_assemblies": b["ncbi_assemblies"],
                    "pubplant_only": b["pubplant_only"],
                    "refseq_211": b["refseq_211"],
                    "species": len(b["species"]),
                    "pubplant_species": len(b["pubplant_species"]),
                    "genera": len(b["genera"]),
                    "complete": b["complete"],
                    "chromosome": b["chromosome"],
                    "annotated": b["annotated"],
                    "reference": b["reference"],
                })
                for k in ("records", "ncbi_assemblies", "pubplant_only", "refseq_211", "complete", "chromosome", "annotated", "reference"):
                    ord_tot[k] += b[k]
                for k in ("species", "genera", "pubplant_species"):
                    ord_tot[k].update(b[k])
            orders_out.append({
                "order": ord_name,
                "slug": slugify(ord_name),
                "records": ord_tot["records"],
                "ncbi_assemblies": ord_tot["ncbi_assemblies"],
                "pubplant_only": ord_tot["pubplant_only"],
                "refseq_211": ord_tot["refseq_211"],
                "species": len(ord_tot["species"]),
                "pubplant_species": len(ord_tot["pubplant_species"]),
                "genera": len(ord_tot["genera"]),
                "families_count": len(fams_out),
                "complete": ord_tot["complete"],
                "chromosome": ord_tot["chromosome"],
                "annotated": ord_tot["annotated"],
                "reference": ord_tot["reference"],
                "families": fams_out,
            })
            cg_tot["families"] += len(fams_out)
            for k in ("records", "ncbi_assemblies", "pubplant_only", "refseq_211", "complete", "chromosome", "annotated", "reference"):
                cg_tot[k] += ord_tot[k]
            for k in ("species", "genera", "pubplant_species"):
                cg_tot[k].update(ord_tot[k])

        meta = CLADE_META.get(cg, {})
        clades_out.append({
            "clade_group": cg,
            "slug": slugify(cg),
            "common_name": meta.get("common_name", ""),
            "wikidata_qid": meta.get("wikidata_qid"),
            "ncbi_taxid": meta.get("ncbi_taxid"),
            "blurb": meta.get("blurb", ""),
            "records": cg_tot["records"],
            "ncbi_assemblies": cg_tot["ncbi_assemblies"],
            "pubplant_only": cg_tot["pubplant_only"],
            "refseq_211": cg_tot["refseq_211"],
            "species": len(cg_tot["species"]),
            "pubplant_species": len(cg_tot["pubplant_species"]),
            "genera": len(cg_tot["genera"]),
            "orders_count": len(orders_out),
            "families_count": cg_tot["families"],
            "complete": cg_tot["complete"],
            "chromosome": cg_tot["chromosome"],
            "annotated": cg_tot["annotated"],
            "reference": cg_tot["reference"],
            "orders": orders_out,
        })

    # Major family highlights across Embryophyta
    fam_index: dict[str, dict[str, Any]] = {}
    for cg in clades_out:
        for od in cg["orders"]:
            for fm in od["families"]:
                if fm["family"] in MAJOR_FAMILIES:
                    existing = fam_index.get(fm["family"])
                    if not existing:
                        fam_index[fm["family"]] = {
                            "family": fm["family"],
                            "clade_group": cg["clade_group"],
                            "order": od["order"],
                            **{k: fm[k] for k in ("records", "ncbi_assemblies", "pubplant_only", "refseq_211", "species", "pubplant_species", "genera", "complete", "chromosome", "annotated", "reference")},
                        }
                    else:
                        for k in ("records", "ncbi_assemblies", "pubplant_only", "refseq_211", "species", "pubplant_species", "genera", "complete", "chromosome", "annotated", "reference"):
                            existing[k] += fm[k]
    major_fams = sorted(fam_index.values(), key=lambda x: (-x["pubplant_species"], -x["records"]))

    return {
        "snapshot_date": snapshot_date,
        "taxon": "Embryophyta",
        "ncbi_taxid": 3193,
        "wikidata_qid": "Q192154",
        "lineage_path": [
            "Eukaryota",
            "Diphoda",
            "Diaphoretickes",
            "Archaeplastida",
            "Viridiplantae",
            "Streptophyta",
            "Embryophyta",
        ],
        "clade_groups_count": len(clades_out),
        "major_families": major_fams,
        "clades": clades_out,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--taxdump", type=Path, default=TAXDUMP_DIR)
    ap.add_argument("--repo-cache", type=Path, default=REPO_CACHE)
    args = ap.parse_args()

    ncbi_rows = read_gz_tsv(NCBI_TSV)
    pp_emb = read_gz_tsv(PP_EMB_TSV)
    pp_out = read_gz_tsv(PP_OUT_TSV)
    ncbi_sum = json.loads(NCBI_SUM.read_text(encoding="utf-8"))
    pp_sum = json.loads(PP_SUM.read_text(encoding="utf-8"))

    repo_cache: dict[str, dict[str, Any]] = {}
    if args.repo_cache.exists():
        repo_cache = json.loads(args.repo_cache.read_text(encoding="utf-8"))

    # Index NCBI rows by species_taxid, normalized species name, normalized organism binomial, no-hybrid name
    by_sp_taxid: dict[int, list[dict[str, str]]] = defaultdict(list)
    by_sp_norm: dict[str, list[dict[str, str]]] = defaultdict(list)
    by_sp_nohyb: dict[str, list[dict[str, str]]] = defaultdict(list)
    by_org_bin: dict[str, list[dict[str, str]]] = defaultdict(list)
    valid_sp_taxids: set[int] = set()

    for r in ncbi_rows:
        st = r["species_taxid"].strip()
        if st.isdigit():
            stid = int(st)
            by_sp_taxid[stid].append(r)
            valid_sp_taxids.add(stid)
        sn = norm_name(r["species"])
        if sn:
            by_sp_norm[sn].append(r)
            by_sp_nohyb[norm_no_hybrid(r["species"])].append(r)
        ob = binomial_prefix(r["organism_name"])
        if ob:
            by_org_bin[ob].append(r)

    print(f"Building taxdump synonym index for {len(valid_sp_taxids)} NCBI Embryophyta species ...", file=sys.stderr)
    taxdump_name_idx = load_name_to_species_taxid(args.taxdump, valid_sp_taxids)

    # Include pubplant.tab-only Embryophyta species that exist in timeline/tab but were omitted from cladogram JSON
    pp_emb_norms = {norm_name(pp["scientific_name"]) for pp in pp_emb}
    pp_emb_nohyb = {norm_no_hybrid(pp["scientific_name"]) for pp in pp_emb}
    for t in pp_sum.get("tab_rows_not_matched_to_json") or []:
        cn = (t.get("clean_name") or "").strip()
        doi = (t.get("timeline_doi") or "").strip()
        if (
            cn
            and doi
            and norm_name(cn) not in pp_emb_norms
            and norm_no_hybrid(cn) not in pp_emb_nohyb
            and norm_name(cn) in by_sp_norm
        ):
            # Only enrich verified NCBI Embryophyta species (e.g., Lygodium microphyllum #2362)
            pp_emb.append({
                "pubplant_id": t.get("pubplant_id", ""),
                "scientific_name": cn,
                "synonyms": "",
                "common_name": "",
                "kew_ipni_id": "",
                "is_embryophyta": "true",
                "is_angiosperm": "false",
                "outgroup_group": "",
                "clade_group": "",
                "phylum_or_division": "",
                "class": "",
                "order": "",
                "family": t.get("family", ""),
                "genus": cn.split()[0],
                "genome_size_mb": "",
                "pubplant_class_name": "TAB_ONLY",
                "is_updated": "false",
                "refs_count": "1",
                "first_pub_year": (t.get("published") or "")[:4],
                "first_pub_date": t.get("published", ""),
                "publication_doi": doi,
                "all_dois": doi,
                "publication_authors": "",
                "publication_title": t.get("title", ""),
                "publication_source": "",
                "taxonomy_path": "pubplant.tab (omitted from JSON cladogram)",
                "source_file": "pubplant.tab",
            })
            pp_emb_norms.add(norm_name(cn))

    # Build BioProject -> NCBI rows index for verified 1:1 overlap deduplication
    by_bioproject: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in ncbi_rows:
        bp = (r["bioproject"] or "").strip()
        if bp:
            by_bioproject[bp].append(r)

    # Match each PubPlant Embryophyta species to NCBI species_taxid / assembly set
    matched_pp_by_acc: dict[str, list[tuple[dict[str, str], str]]] = defaultdict(list)
    matched_ncbi_accs: set[str] = set()
    pp_match_methods: Counter[str] = Counter()
    unmatched_pp: list[dict[str, str]] = []
    matched_pp_rows = 0

    for pp in pp_emb:
        sci = pp["scientific_name"]
        nsci = norm_name(sci)
        nsci_nh = norm_no_hybrid(sci)
        syns = [s.strip() for s in (pp["synonyms"] or "").split(";") if s.strip()]

        hits: list[dict[str, str]] = []
        method = ""

        if nsci in by_sp_norm:
            hits = by_sp_norm[nsci]
            method = "exact_species_pubplant_tab" if pp.get("source_file") == "pubplant.tab" else "exact_species"
        elif nsci in by_org_bin:
            hits = by_org_bin[nsci]
            method = "exact_organism_binomial"
        elif expand_hybrid(sci) and expand_hybrid(sci) in by_sp_norm:
            hits = by_sp_norm[expand_hybrid(sci)]
            method = "hybrid_expanded_species"
        elif nsci_nh in by_sp_nohyb:
            hits = by_sp_nohyb[nsci_nh]
            method = "hybrid_normalized_species"
        elif nsci in taxdump_name_idx or nsci_nh in taxdump_name_idx:
            tids = sorted(taxdump_name_idx.get(nsci) or taxdump_name_idx.get(nsci_nh) or set())
            for tid in tids:
                hits.extend(by_sp_taxid.get(tid, []))
            if hits:
                method = "taxdump_synonym"
        if not hits and syns:
            for syn in syns:
                ns = norm_name(syn)
                ns_nh = norm_no_hybrid(syn)
                if ns in by_sp_norm:
                    hits = by_sp_norm[ns]
                    method = "pubplant_synonym_exact"
                    break
                if ns_nh in by_sp_nohyb:
                    hits = by_sp_nohyb[ns_nh]
                    method = "pubplant_synonym_hybrid"
                    break
                if ns in taxdump_name_idx or ns_nh in taxdump_name_idx:
                    tids = sorted(taxdump_name_idx.get(ns) or taxdump_name_idx.get(ns_nh) or set())
                    for tid in tids:
                        hits.extend(by_sp_taxid.get(tid, []))
                    if hits:
                        method = "pubplant_synonym_taxdump"
                        break

        # Fallback: binomial prefix strip (e.g. "Populus sp. X" shouldn't falsely match "Populus sp.")
        if not hits and " sp." not in nsci and " hybrid" not in nsci:
            bp = binomial_prefix(sci)
            if bp and bp != nsci and bp in by_sp_norm:
                hits = by_sp_norm[bp]
                method = "binomial_prefix"

        # Verified BioProject 1:1 overlap (same genus & single NCBI species BioProject)
        if not hits:
            cached_info = repo_cache.get(pp.get("publication_doi") or "") or {}
            for bp_acc in cached_info.get("all_bioprojects") or []:
                bp_rows = by_bioproject.get(bp_acc) or []
                bp_species = {r["species_taxid"] for r in bp_rows if r["species_taxid"]}
                bp_genera = {norm_name(r["genus"]) for r in bp_rows if r["genus"]}
                if len(bp_species) == 1 and norm_name(pp.get("genus") or "") in bp_genera:
                    hits = bp_rows
                    method = "verified_bioproject_same_genus"
                    break

        if hits:
            # Attach PubPlant metadata to every assembly of the matched species
            seen_accs: set[str] = set()
            for h in hits:
                a = h["assembly_accession"]
                if a not in seen_accs:
                    seen_accs.add(a)
                    matched_pp_by_acc[a].append((pp, method))
                    matched_ncbi_accs.add(a)
            matched_pp_rows += 1
            pp_match_methods[method] += 1
        else:
            unmatched_pp.append(pp)

    # Assemble master catalog rows
    master: list[dict[str, Any]] = []
    for r in ncbi_rows:
        acc = r["assembly_accession"]
        pp_hits = matched_pp_by_acc.get(acc, [])
        if pp_hits:
            # Prefer exact match method and earliest publication
            pp_hits.sort(key=lambda pair: (0 if pair[1].startswith("exact") else 1, pair[0]["first_pub_year"] or "9999"))
            pp, mth = pp_hits[0]
            pp_status = "PubPlant + NCBI matched"
            is_angio = pp["is_angiosperm"]
            pub_doi = pp["publication_doi"]
            pub_yr = pp["first_pub_year"]
            pub_title = pp["publication_title"]
            pub_auth = pp["publication_authors"]
            pub_src = pp["publication_source"]
            kew_id = pp["kew_ipni_id"]
        else:
            pp_status = "NCBI-only"
            mth = ""
            is_angio = "true" if r["clade_group"] in {"Monocots", "Eudicots", "Basal angiosperms & magnoliids"} else "false"
            pub_doi = pub_yr = pub_title = pub_auth = pub_src = kew_id = ""

        in_rs = r["in_refseq_211"] == "true"
        src_repo = "NCBI RefSeq" if in_rs else "NCBI GenBank"
        repo_url = f"https://www.ncbi.nlm.nih.gov/datasets/genome/{acc}/"
        rec_scope = "refseq-phase2-target" if in_rs else "metadata-only"

        master.append({
            "record_id": acc,
            "assembly_accession": acc,
            "paired_accession": r["paired_accession"],
            "source_repository": src_repo,
            "repository_url": repo_url,
            "record_scope": rec_scope,
            "assembly_level": r["assembly_level"],
            "assembly_status": r["assembly_status"],
            "assembly_source": r["assembly_source"],
            "in_refseq_211": r["in_refseq_211"],
            "refseq_category": r["refseq_category"],
            "is_reference": r["is_reference"],
            "has_annotation": r["has_annotation"],
            "protein_coding_genes": r["protein_coding_genes"],
            "annotation_provider": r["annotation_provider"],
            "bioproject": r["bioproject"],
            "biosample": r["biosample"],
            "taxid": r["taxid"],
            "species_taxid": r["species_taxid"],
            "organism_name": r["organism_name"],
            "strain_isolate": r["strain_isolate"],
            "clade_group": r["clade_group"],
            "phylum_or_division": r["phylum_or_division"],
            "class": r["class"],
            "order": r["order"],
            "family": r["family"],
            "genus": r["genus"],
            "species": r["species"],
            "size_bp": r["size_bp"],
            "contig_n50": r["contig_n50"],
            "scaffold_n50": r["scaffold_n50"],
            "gc_pct": r["gc_pct"],
            "release_date": r["release_date"],
            "pubplant_status": pp_status,
            "match_method": mth,
            "is_angiosperm": is_angio,
            "publication_doi": pub_doi,
            "publication_year": pub_yr,
            "publication_title": pub_title,
            "publication_authors": pub_auth,
            "publication_source": pub_src,
            "kew_ipni_id": kew_id,
            "atypical_warnings": r["atypical_warnings"],
        })

    # Add PubPlant-only (non-NCBI, metadata-only) records — never invent GCA_/GCF_ accessions!
    repo_counter: Counter[str] = Counter()
    for pp in unmatched_pp:
        sci = pp["scientific_name"]
        doi = pp["publication_doi"]
        pid = pp["pubplant_id"]
        rec_id = f"pubplant:{pid}" if pid else f"pubplant:{slugify(sci)}"

        cached = repo_cache.get(doi) or repo_cache.get(sci) or {}
        src_repo = cached.get("source_repository") or "External (via PubPlant; repository unspecified)"
        repo_url = cached.get("repository_url") or (f"https://doi.org/{doi}" if doi else "https://www.plabipd.de/pubplant_main.html")
        bioproject = cached.get("bioproject") or ""
        repo_counter[src_repo] += 1

        size_bp = ""
        gs_mb = (pp["genome_size_mb"] or "").strip()
        try:
            if gs_mb:
                size_bp = int(float(gs_mb) * 1_000_000)
        except ValueError:
            size_bp = ""

        master.append({
            "record_id": rec_id,
            "assembly_accession": "",
            "paired_accession": "",
            "source_repository": src_repo,
            "repository_url": repo_url,
            "record_scope": "metadata-only",
            "assembly_level": "",
            "assembly_status": "published-external",
            "assembly_source": "External",
            "in_refseq_211": "false",
            "refseq_category": "",
            "is_reference": "false",
            "has_annotation": "",
            "protein_coding_genes": "",
            "annotation_provider": "",
            "bioproject": bioproject,
            "biosample": "",
            "taxid": cached.get("taxid") or "",
            "species_taxid": cached.get("species_taxid") or "",
            "organism_name": sci,
            "strain_isolate": "",
            "clade_group": pp["clade_group"],
            "phylum_or_division": pp["phylum_or_division"],
            "class": pp["class"],
            "order": pp["order"],
            "family": pp["family"],
            "genus": pp["genus"],
            "species": sci,
            "size_bp": size_bp,
            "contig_n50": "",
            "scaffold_n50": "",
            "gc_pct": "",
            "release_date": pp["first_pub_date"] or pp["first_pub_year"],
            "pubplant_status": "PubPlant-only (non-NCBI, metadata-only)",
            "match_method": "unmatched",
            "is_angiosperm": pp["is_angiosperm"],
            "publication_doi": doi,
            "publication_year": pp["first_pub_year"],
            "publication_title": pp["publication_title"],
            "publication_authors": pp["publication_authors"],
            "publication_source": pp["publication_source"],
            "kew_ipni_id": pp["kew_ipni_id"],
            "atypical_warnings": "",
        })

    # Write master TSV.gz
    OUT_ALL_TSV.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(OUT_ALL_TSV, "wt", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=MASTER_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(master)

    # Write unmatched PubPlant list for optional repository/BioProject enrichment
    unmatched_cols = [
        "pubplant_id",
        "scientific_name",
        "synonyms",
        "clade_group",
        "family",
        "is_angiosperm",
        "genome_size_mb",
        "first_pub_year",
        "publication_doi",
        "publication_title",
        "publication_source",
    ]
    with OUT_UNMATCHED.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=unmatched_cols, delimiter="\t")
        w.writeheader()
        for pp in unmatched_pp:
            w.writerow({c: pp[c] for c in unmatched_cols})

    snapshot_date = datetime.now(timezone.utc).strftime("%Y-%m-%d")
    clades_doc = build_clades_json(master, snapshot_date)
    OUT_CLADES.write_text(json.dumps(clades_doc, indent=2) + "\n", encoding="utf-8")

    # Summary rollups
    status_counts = Counter(r["pubplant_status"] for r in master)
    all_distinct_species = {norm_name(r["species"] or r["organism_name"]) for r in master if r["species"] or r["organism_name"]}
    matched_ncbi_species = {
        r["species_taxid"] or r["species"]
        for r in master
        if r["pubplant_status"] == "PubPlant + NCBI matched"
    }
    rs_matched = sum(1 for r in master if r["in_refseq_211"] == "true" and r["pubplant_status"] == "PubPlant + NCBI matched")
    rs_unmatched = [
        {"accession": r["assembly_accession"], "organism_name": r["organism_name"], "clade_group": r["clade_group"]}
        for r in master
        if r["in_refseq_211"] == "true" and r["pubplant_status"] != "PubPlant + NCBI matched"
    ]
    unmatched_by_clade = Counter(pp["clade_group"] for pp in unmatched_pp)
    unmatched_angio = sum(1 for pp in unmatched_pp if pp["is_angiosperm"] == "true")

    summary = {
        "snapshot_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "snapshot_date": snapshot_date,
        "taxon": "Embryophyta",
        "ncbi_taxid": 3193,
        "wikidata_qid": "Q192154",
        "master_catalog": {
            "total_records": len(master),
            "distinct_species_union_approx": len(all_distinct_species),
            "by_pubplant_status": dict(status_counts),
            "by_assembly_source": dict(Counter(r["assembly_source"] for r in master)),
            "by_record_scope": dict(Counter(r["record_scope"] for r in master)),
            "by_clade_group": dict(Counter(r["clade_group"] for r in master).most_common()),
        },
        "ncbi": {
            "raw_all_jsonl": ncbi_sum["raw_all_jsonl_records"],
            "raw_refseq_jsonl": ncbi_sum["raw_refseq_jsonl_records"],
            "deduped_paired_gcas_replaced_by_gcf": ncbi_sum["deduped_paired_gcas_replaced_by_gcf"],
            "excluded_non_current": ncbi_sum["excluded_non_current_records"],
            "excluded_breakdown": ncbi_sum["excluded_non_current_by_status_source"],
            "canonical_assemblies": ncbi_sum["canonical_total_assemblies"],
            "refseq_assemblies": ncbi_sum["canonical_by_assembly_source"].get("RefSeq", 0),
            "genbank_only_assemblies": ncbi_sum["canonical_by_assembly_source"].get("GenBank", 0),
            "distinct_species_by_taxid": ncbi_sum["distinct_species_by_taxid"],
            "distinct_genera": ncbi_sum["distinct_genera"],
            "distinct_families": ncbi_sum["distinct_families"],
            "ncbi_reference_assemblies": ncbi_sum["ncbi_reference_assemblies"],
            "complete_assemblies": ncbi_sum["complete_assemblies"],
            "chromosome_assemblies": ncbi_sum["chromosome_assemblies"],
            "scaffold_assemblies": ncbi_sum["scaffold_assemblies"],
            "contig_assemblies": ncbi_sum["contig_assemblies"],
            "annotated_assemblies": ncbi_sum["annotated_assemblies"],
            "atypical_flagged_assemblies": ncbi_sum["atypical_flagged_assemblies"],
            "clade_group_counts": ncbi_sum["clade_group_counts"],
            "refseq_211": ncbi_sum["refseq_211"],
            "refseq_211_matched_to_pubplant": rs_matched,
            "refseq_211_ncbi_only_count": len(rs_unmatched),
            "refseq_211_ncbi_only_sample": rs_unmatched[:20],
        },
        "pubplant": {
            "updated": pp_sum["pubplant_updated"],
            "source_url": pp_sum["pubplant_source_url"],
            "citation_doi": pp_sum["pubplant_citation_doi"],
            "pubplant_tab_rows": pp_sum["pubplant_tab_rows"],
            "json_total_species": pp_sum["json_total_species"],
            "embryophyta_total_species": pp_sum["embryophyta_total_species"],
            "angiosperm_species": pp_sum["json_angiosperm_species"],
            "non_angiosperm_embryophyta_species": pp_sum["json_non_angiosperm_embryophyta_species"],
            "outgroup_algae_excluded_total": len(pp_out),
            "outgroup_algae_by_division": pp_sum["outgroup_by_division"],
            "tab_rows_not_matched_to_json_count": pp_sum["tab_rows_not_matched_to_json_count"],
            "top_25_families": pp_sum["top_25_embryophyta_families"],
            "year_range": pp_sum["year_range"],
        },
        "reconciliation": {
            "pubplant_embryophyta_matched_species": matched_pp_rows,
            "pubplant_embryophyta_matched_pct": round(100.0 * matched_pp_rows / max(1, len(pp_emb)), 2),
            "pubplant_embryophyta_unmatched_species": len(unmatched_pp),
            "pubplant_embryophyta_unmatched_angiosperms": unmatched_angio,
            "pubplant_embryophyta_unmatched_non_angiosperms": len(unmatched_pp) - unmatched_angio,
            "pubplant_unmatched_by_clade_group": dict(unmatched_by_clade.most_common()),
            "pubplant_only_by_repository": dict(repo_counter.most_common()),
            "ncbi_assemblies_matched_to_pubplant": len(matched_ncbi_accs),
            "ncbi_species_matched_to_pubplant": len(matched_ncbi_species),
            "ncbi_only_assemblies": status_counts.get("NCBI-only", 0),
            "match_methods_for_pubplant_species": dict(pp_match_methods.most_common()),
            "repo_cache_queried_count": sum(1 for pp in unmatched_pp if (pp["publication_doi"] in repo_cache or pp["scientific_name"] in repo_cache)),
            "repo_cache_verified_count": sum(1 for pp in unmatched_pp if (repo_cache.get(pp["publication_doi"]) or repo_cache.get(pp["scientific_name"]) or {}).get("status") == "found"),
        },
    }
    OUT_SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
