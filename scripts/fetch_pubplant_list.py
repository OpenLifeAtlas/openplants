#!/usr/bin/env python3
"""Download and parse PubPlant (plabipd.de) published plant genome tables.

Separates Embryophyta (land plants, NCBI taxid 3193) from primary algae outgroups
(Chlorophyta, Charophyta, Rhodophyta, Glaucophyta, Rhodelphidophyta, Prasinodermophyta)
and reconciles PubPlant's cladogram JSONs (genomes_angio.json + genomes_nonan.json)
against pubplant.tab to capture any tab-only rows or synonym/name variants.

Outputs:
  - data/raw/pubplant_embryophyta.tsv.gz   (angiosperms + non-angiosperm land plants)
  - data/pubplant_outgroups.tsv.gz         (excluded algae outgroups, kept separate)
  - data/raw/pubplant_summary.json         (live counts, update date, tab-vs-JSON diff)

Standard library only (Python 3.10+).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import sys
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
RAW_DIR = DATA_DIR / "raw"
PP_DIR = RAW_DIR / "pubplant"

PP_BASE = "https://www.plabipd.de/json/"
PP_FILES = [
    "pubplant.tab",
    "pubplant.xlsx",
    "genomes_angio.json",
    "genomes_nonan.json",
    "genomes_timeline1.json",
    "genomes_timeline.json",
    "overview.json",
    "countchart.json",
]

EMB_TSV = RAW_DIR / "pubplant_embryophyta.tsv.gz"
OUT_TSV = DATA_DIR / "pubplant_outgroups.tsv.gz"
SUMMARY_JSON = RAW_DIR / "pubplant_summary.json"

COLS = [
    "pubplant_id",
    "scientific_name",
    "synonyms",
    "common_name",
    "kew_ipni_id",
    "is_embryophyta",
    "is_angiosperm",
    "outgroup_group",
    "clade_group",
    "phylum_or_division",
    "class",
    "order",
    "family",
    "genus",
    "genome_size_mb",
    "pubplant_class_name",
    "is_updated",
    "refs_count",
    "first_pub_year",
    "first_pub_date",
    "publication_doi",
    "all_dois",
    "publication_authors",
    "publication_title",
    "publication_source",
    "taxonomy_path",
    "source_file",
]

OUTGROUP_DIVISIONS = {
    "Chlorophyta",
    "Charophyta",
    "Rhodophyta",
    "Glaucophyta",
    "Rhodelphidophyta",
    "Prasinodermophyta",
}

BASAL_ANGIO_KEYS = {
    "Amborellales",
    "Nymphaeales",
    "Austrobaileyales",
    "magnoliids",
    "Chloranthales",
    "Ceratophyllales",
    "Magnoliales",
    "Laurales",
    "Piperales",
    "Canellales",
}


def fetch_pubplant_files() -> None:
    PP_DIR.mkdir(parents=True, exist_ok=True)
    for fname in PP_FILES:
        url = PP_BASE + fname
        dest = PP_DIR / fname
        print(f"Downloading {url} -> {dest}", file=sys.stderr)
        urllib.request.urlretrieve(url, dest)


def norm_name(s: str) -> str:
    s = (s or "").strip()
    s = s.replace("\u00d7", "x").replace("\u00a0", " ")
    s = re.sub(r"\s*\(syn\..*?\)\s*$", "", s, flags=re.IGNORECASE)
    s = re.sub(r"\s+", " ", s)
    return s.lower().strip()


def extract_tab_synonym(raw_name: str) -> tuple[str, list[str]]:
    syns: list[str] = []
    m = re.search(r"\(syn\.\s*([^)]+)\)", raw_name, flags=re.IGNORECASE)
    if m:
        for part in re.split(r"[;,]", m.group(1)):
            p = part.strip()
            if p:
                syns.append(p)
        clean = re.sub(r"\s*\(syn\.\s*[^)]+\)\s*", " ", raw_name, flags=re.IGNORECASE).strip()
    else:
        clean = raw_name.strip()
    return clean, syns


def collect_leaves(node: Any, path: tuple[str, ...] = ()) -> list[tuple[tuple[str, ...], dict[str, Any]]]:
    out: list[tuple[tuple[str, ...], dict[str, Any]]] = []
    if isinstance(node, dict):
        name = (node.get("name") or "").strip()
        next_path = path + ((name,) if name else ())
        ch = node.get("children")
        if ch:
            for c in ch:
                out.extend(collect_leaves(c, next_path))
        elif (node.get("ScientificName") or "").strip():
            out.append((path, node))
    elif isinstance(node, list):
        for x in node:
            out.extend(collect_leaves(x, path))
    return out


def parse_refs(refs: Any) -> dict[str, Any]:
    ref_list = [r for r in (refs or []) if isinstance(r, dict)]
    if not ref_list:
        return {
            "refs_count": 0,
            "first_pub_year": "",
            "first_pub_date": "",
            "publication_doi": "",
            "all_dois": "",
            "publication_authors": "",
            "publication_title": "",
            "publication_source": "",
            "ref_synonyms": [],
        }

    # Sort chronologically by PubDate/PubYear to identify first genome publication cleanly
    def sort_key(r: dict[str, Any]) -> tuple[str, str]:
        d = (r.get("PubDate") or "").strip()
        y = str(r.get("PubYear") or "9999").strip()
        return (d if re.match(r"^\d{4}-\d{2}-\d{2}", d) else f"{y}-99-99", y)

    ordered = sorted(ref_list, key=sort_key)
    first = ordered[0]
    dois: list[str] = []
    ref_syns: list[str] = []
    for r in ordered:
        doi = (r.get("PubDoi") or "").strip()
        if doi and doi not in dois:
            dois.append(doi)
        syn = (r.get("SynonymName") or "").strip()
        if syn and syn not in ref_syns:
            ref_syns.append(syn)

    # Prefer the earliest ref's DOI; fall back to first available DOI
    primary_doi = (first.get("PubDoi") or "").strip() or (dois[0] if dois else "")
    return {
        "refs_count": len(ref_list),
        "first_pub_year": str(first.get("PubYear") or "").strip(),
        "first_pub_date": (first.get("PubDate") or "").strip(),
        "publication_doi": primary_doi,
        "all_dois": "; ".join(dois),
        "publication_authors": (first.get("Authorship") or "").strip(),
        "publication_title": (first.get("Title") or "").strip(),
        "publication_source": (first.get("Source") or "").strip(),
        "ref_synonyms": ref_syns,
    }


def classify_angio_path(path: tuple[str, ...]) -> tuple[str, str, str, str, str]:
    """Return (clade_group, phylum_or_division, class, order, family)."""
    family = ""
    order = ""
    for seg in reversed(path):
        if not family and seg.endswith("aceae"):
            family = seg
        elif not order and seg.endswith("ales"):
            order = seg
    if path and path[0] == "eudicotyledons":
        clade_group = "Eudicots"
        cls = "Magnoliopsida (Eudicots)"
    elif path and path[0] == "monocotyledons":
        clade_group = "Monocots"
        cls = "Liliopsida"
    elif any(seg in BASAL_ANGIO_KEYS for seg in path):
        clade_group = "Basal angiosperms & magnoliids"
        cls = "Magnoliopsida (Basal/Magnoliids)"
    else:
        clade_group = "Other angiosperms"
        cls = "Magnoliopsida"
    return clade_group, "Streptophyta", cls, order, family


def classify_nonan_path(path: tuple[str, ...]) -> tuple[bool, str, str, str, str, str, str]:
    """Return (is_embryophyta, outgroup_group, clade_group, phylum, class, order, family)."""
    is_emb = "Embryophyta" in path
    family = ""
    order = ""
    cls = ""
    phylum = ""
    for seg in reversed(path):
        if not family and seg.endswith("aceae"):
            family = seg
        elif not order and seg.endswith("ales"):
            order = seg
        elif not cls and (seg.endswith("opsida") or seg.endswith("phyceae")):
            cls = seg

    if not is_emb:
        outgroup = ""
        for seg in path:
            if seg in OUTGROUP_DIVISIONS:
                outgroup = seg
                break
        if not outgroup:
            outgroup = path[1] if len(path) > 1 else (path[0] if path else "Other algae")
        return False, outgroup, f"Outgroup: {outgroup}", outgroup, cls, order, family

    # Land plant non-angiosperm
    if "Bryophyta" in path:
        return True, "", "Bryophytes", "Bryophyta", cls, order, family
    if "Marchantiophyta" in path:
        return True, "", "Bryophytes", "Marchantiophyta", cls, order, family
    if "Anthocerotophyta" in path:
        return True, "", "Bryophytes", "Anthocerotophyta", cls, order, family
    if "Lycopodiopsida" in path:
        return True, "", "Lycophytes", "Tracheophyta", cls or "Lycopodiopsida", order, family
    if "Polypodiopsida" in path:
        return True, "", "Ferns", "Tracheophyta", cls or "Polypodiopsida", order, family
    if any(c in path for c in ("Pinopsida", "Cycadopsida", "Ginkgopsida", "Gnetopsida")):
        return True, "", "Gymnosperms", "Tracheophyta", cls, order, family
    return True, "", "Other Embryophyta", "Tracheophyta", cls, order, family


def parse_pubplant_tab(tab_path: Path) -> tuple[str, list[dict[str, str]]]:
    updated_note = ""
    rows: list[dict[str, str]] = []
    with tab_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("***") and "updated:" in line.lower():
                m = re.search(r"updated:\s*([^)]+)\)", line, flags=re.IGNORECASE)
                if m:
                    updated_note = m.group(1).strip()
                continue
            if line.startswith("***") or line.startswith("#\t") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            raw_sp = parts[1].strip()
            clean_sp, syns = extract_tab_synonym(raw_sp)
            rows.append(
                {
                    "pubplant_id": parts[0].strip(),
                    "raw_name": raw_sp,
                    "clean_name": clean_sp,
                    "norm_name": norm_name(clean_sp),
                    "synonyms": syns,
                    "family": parts[2].strip() if len(parts) > 2 else "",
                    "published": parts[3].strip() if len(parts) > 3 else "",
                    "authors": parts[4].strip() if len(parts) > 4 else "",
                    "title": parts[5].strip() if len(parts) > 5 else "",
                    "source": parts[6].strip() if len(parts) > 6 else "",
                }
            )
    return updated_note, rows


def write_gz_tsv(path: Path, rows: list[dict[str, Any]], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fetch", action="store_true", help="Re-download PubPlant files from plabipd.de.")
    args = ap.parse_args()

    if args.fetch or not (PP_DIR / "genomes_angio.json").exists():
        fetch_pubplant_files()

    updated_note, tab_rows = parse_pubplant_tab(PP_DIR / "pubplant.tab")
    tab_by_norm: dict[str, dict[str, str]] = {r["norm_name"]: r for r in tab_rows}
    tab_by_syn: dict[str, dict[str, str]] = {}
    for r in tab_rows:
        for s in r["synonyms"]:
            tab_by_syn[norm_name(s)] = r

    # Also build timeline DOI/date index to enrich any tab-only rows if present
    timeline_by_norm: dict[str, dict[str, Any]] = {}
    for tl_name in ("genomes_timeline1.json", "genomes_timeline.json"):
        tl_path = PP_DIR / tl_name
        if tl_path.exists():
            data = json.loads(tl_path.read_text(encoding="utf-8", errors="replace"))
            for item in data.get("genomes") or []:
                nm = norm_name(item.get("ScientificName") or "")
                if nm and nm not in timeline_by_norm:
                    timeline_by_norm[nm] = item

    angio_leaves = collect_leaves(json.loads((PP_DIR / "genomes_angio.json").read_text(encoding="utf-8", errors="replace")))
    nonan_leaves = collect_leaves(json.loads((PP_DIR / "genomes_nonan.json").read_text(encoding="utf-8", errors="replace")))

    emb_rows: list[dict[str, Any]] = []
    out_rows: list[dict[str, Any]] = []
    matched_tab_norms: set[str] = set()

    def build_row(path: tuple[str, ...], leaf: dict[str, Any], is_angio: bool, source_file: str) -> dict[str, Any]:
        sci = (leaf.get("ScientificName") or "").strip()
        nsci = norm_name(sci)
        ref_info = parse_refs(leaf.get("Refs"))
        tab_hit = tab_by_norm.get(nsci) or tab_by_syn.get(nsci)
        if not tab_hit:
            # Try matching by ref synonyms in tab
            for rs in ref_info["ref_synonyms"]:
                if norm_name(rs) in tab_by_norm:
                    tab_hit = tab_by_norm[norm_name(rs)]
                    break

        syns: list[str] = list(ref_info["ref_synonyms"])
        pub_id = ""
        if tab_hit:
            matched_tab_norms.add(tab_hit["norm_name"])
            pub_id = tab_hit["pubplant_id"]
            if tab_hit["norm_name"] != nsci and tab_hit["clean_name"] not in syns:
                syns.append(tab_hit["clean_name"])
            for s in tab_hit["synonyms"]:
                if s not in syns and norm_name(s) != nsci:
                    syns.append(s)

        if is_angio:
            is_emb, outgroup = True, ""
            clade_group, phylum, cls, order, family = classify_angio_path(path)
        else:
            is_emb, outgroup, clade_group, phylum, cls, order, family = classify_nonan_path(path)

        if not family and tab_hit and tab_hit["family"]:
            family = tab_hit["family"]
        genus = sci.split()[0].strip("[]") if sci else ""
        pp_cls = (leaf.get("className") or "").strip()
        # Size in PubPlant is in Mb
        gs = str(leaf.get("GenomeSize") or "").strip()

        return {
            "pubplant_id": pub_id,
            "scientific_name": sci,
            "synonyms": "; ".join(syns),
            "common_name": (leaf.get("CommonName") or "").strip(),
            "kew_ipni_id": (leaf.get("KewName") or "").strip(),
            "is_embryophyta": "true" if is_emb else "false",
            "is_angiosperm": "true" if is_angio else "false",
            "outgroup_group": outgroup,
            "clade_group": clade_group,
            "phylum_or_division": phylum,
            "class": cls,
            "order": order,
            "family": family,
            "genus": genus,
            "genome_size_mb": gs,
            "pubplant_class_name": pp_cls,
            "is_updated": "true" if (pp_cls == "UPDATED" or ref_info["refs_count"] > 1) else "false",
            "refs_count": ref_info["refs_count"],
            "first_pub_year": ref_info["first_pub_year"],
            "first_pub_date": ref_info["first_pub_date"] or (tab_hit["published"] if tab_hit else ""),
            "publication_doi": ref_info["publication_doi"],
            "all_dois": ref_info["all_dois"],
            "publication_authors": ref_info["publication_authors"] or (tab_hit["authors"] if tab_hit else ""),
            "publication_title": ref_info["publication_title"] or (tab_hit["title"] if tab_hit else ""),
            "publication_source": ref_info["publication_source"] or (tab_hit["source"] if tab_hit else ""),
            "taxonomy_path": " > ".join(path),
            "source_file": source_file,
        }

    for path, leaf in angio_leaves:
        emb_rows.append(build_row(path, leaf, True, "genomes_angio.json"))

    for path, leaf in nonan_leaves:
        row = build_row(path, leaf, False, "genomes_nonan.json")
        if row["is_embryophyta"] == "true":
            emb_rows.append(row)
        else:
            out_rows.append(row)

    # Audit tab rows that didn't match any JSON leaf (name variants vs genuinely tab-only species)
    unmatched_tab = [r for r in tab_rows if r["norm_name"] not in matched_tab_norms]
    # Note: only keep audit list; do not guess clade for unmatched tab-only rows without explicit info
    tab_only_audit = [
        {
            "pubplant_id": r["pubplant_id"],
            "clean_name": r["clean_name"],
            "raw_name": r["raw_name"],
            "family": r["family"],
            "published": r["published"],
            "title": r["title"],
            "in_timeline": r["norm_name"] in timeline_by_norm,
            "timeline_doi": (timeline_by_norm.get(r["norm_name"]) or {}).get("PubDoi", ""),
        }
        for r in unmatched_tab
    ]

    write_gz_tsv(EMB_TSV, emb_rows, COLS)
    write_gz_tsv(OUT_TSV, out_rows, COLS)

    # Rollups
    emb_clades = Counter(r["clade_group"] for r in emb_rows)
    out_groups = Counter(r["outgroup_group"] for r in out_rows)
    top_families = Counter(r["family"] for r in emb_rows if r["family"]).most_common(25)

    summary = {
        "snapshot_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "pubplant_updated": updated_note or "unknown",
        "pubplant_source_url": "https://www.plabipd.de/pubplant_main.html",
        "pubplant_citation_doi": "10.3389/fpls.2025.1603547",
        "pubplant_tab_rows": len(tab_rows),
        "json_total_species": len(emb_rows) + len(out_rows),
        "json_angiosperm_species": len(angio_leaves),
        "json_non_angiosperm_embryophyta_species": sum(1 for r in emb_rows if r["is_angiosperm"] == "false"),
        "embryophyta_total_species": len(emb_rows),
        "embryophyta_with_doi": sum(1 for r in emb_rows if r["publication_doi"]),
        "embryophyta_clade_group_counts": dict(emb_clades.most_common()),
        "outgroup_algae_total_species": len(out_rows),
        "outgroup_by_division": dict(out_groups.most_common()),
        "top_25_embryophyta_families": dict(top_families),
        "tab_rows_not_matched_to_json_count": len(tab_only_audit),
        "tab_rows_not_matched_to_json": tab_only_audit,
        "year_range": {
            "min": min((r["first_pub_year"] for r in emb_rows if r["first_pub_year"].isdigit()), default=""),
            "max": max((r["first_pub_year"] for r in emb_rows if r["first_pub_year"].isdigit()), default=""),
        },
    }
    SUMMARY_JSON.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
