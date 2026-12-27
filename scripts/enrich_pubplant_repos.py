#!/usr/bin/env python3
"""Enrich unmatched PubPlant Embryophyta records with verified repository provenance.

Queries Europe PMC (by DOI) to extract verified repository mentions, Data Availability
URLs, and accession/BioProject identifiers (NGDC/GWH/CNCB, CNGBdb, Phytozome, CoGe,
Ensembl Plants, Zenodo, Figshare, Dryad, GigaDB, ScienceDB, NCBI BioProject).

Policy:
  - Strictly factual extraction from live Europe PMC metadata / OA fullTextXML.
  - Never invents GCA_/GCF_ accessions, DOIs, or repository URLs.
  - Multi-species BioProject hits are recorded as cross-reference notes only; never
    auto-attached as another species' assembly accession.
  - Writes idempotent cache: data/raw/pubplant_only_repos.json

Standard library only (Python 3.10+).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import gzip
import html
import json
import re
import sys
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
RAW_DIR = DATA_DIR / "raw"
UNMATCHED_TSV = RAW_DIR / "pubplant_unmatched.tsv"
NCBI_TSV = RAW_DIR / "ncbi_parsed.tsv.gz"
OUT_CACHE = RAW_DIR / "pubplant_only_repos.json"

UA = "OpenPlants/0.1 (OpenLifeAtlas metadata reconciliation)"

# Repository URL / accession classifiers ordered by specificity for non-NCBI plant genomes
REPO_RULES: list[tuple[str, re.Pattern[str]]] = [
    ("NGDC / GWH (CNCB)", re.compile(r"https?://(?:ngdc|bigd)\.cncb\.ac\.cn/[^\s<>\"')]+", re.I)),
    ("CNGBdb", re.compile(r"https?://db\.cngb\.org/[^\s<>\"')]+", re.I)),
    ("Phytozome (JGI)", re.compile(r"https?://phytozome(?:-next)?\.jgi\.doe\.gov/[^\s<>\"')]*", re.I)),
    ("Ensembl Plants", re.compile(r"https?://plants\.ensembl\.org/[^\s<>\"')]*", re.I)),
    ("CoGe", re.compile(r"https?://genomevolution\.org/[^\s<>\"')]+", re.I)),
    ("GigaDB", re.compile(r"https?://gigadb\.org/[^\s<>\"')]+", re.I)),
    ("Zenodo", re.compile(r"https?://(?:www\.)?zenodo\.org/(?:records?|record|doi)/[^\s<>\"')]+", re.I)),
    ("Figshare", re.compile(r"https?://(?:www\.)?figshare\.com/[^\s<>\"')]+", re.I)),
    ("Dryad", re.compile(r"https?://datadryad\.org/[^\s<>\"')]+", re.I)),
    ("ScienceDB", re.compile(r"https?://(?:www\.)?scidb\.cn/[^\s<>\"')]+", re.I)),
    ("PlantGARDEN", re.compile(r"https?://plantgarden\.jp/[^\s<>\"')]*", re.I)),
    ("ORCAE", re.compile(r"https?://bioinformatics\.psb\.ugent\.nl/orcae/[^\s<>\"')]*", re.I)),
    ("TreeGenes", re.compile(r"https?://treegenesdb\.org/[^\s<>\"')]*", re.I)),
    ("GDR (Rosaceae)", re.compile(r"https?://(?:www\.)?rosaceae\.org/[^\s<>\"')]*", re.I)),
    ("Sol Genomics", re.compile(r"https?://solgenomics\.net/[^\s<>\"')]*", re.I)),
    ("Citrus Genome DB", re.compile(r"https?://(?:www\.)?citrusgenomedb\.org/[^\s<>\"')]*", re.I)),
    ("NCBI BioProject", re.compile(r"https?://(?:www\.)?ncbi\.nlm\.nih\.gov/bioproject/[^\s<>\"')]+", re.I)),
]

TEXT_ACC_PATTERNS = [
    ("NGDC / GWH (CNCB)", re.compile(r"\b(GWH[A-Z]{4}\d{8})\b"), lambda a: f"https://ngdc.cncb.ac.cn/gwh/Assembly/{a}/show"),
    ("NGDC / GWH (CNCB)", re.compile(r"\b(PRJCA\d{6,})\b"), lambda a: f"https://ngdc.cncb.ac.cn/bioproject/browse/{a}"),
    ("CNGBdb", re.compile(r"\b(CNP\d{7})\b"), lambda a: f"https://db.cngb.org/search/project/{a}/"),
    ("NCBI BioProject (raw/pending)", re.compile(r"\b(PRJNA\d{5,}|PRJEB\d{4,}|PRJDB\d{4,})\b"), lambda a: f"https://www.ncbi.nlm.nih.gov/bioproject/{a}"),
]

TEXT_MENTION_PATTERNS: list[tuple[str, re.Pattern[str]]] = [
    ("NGDC / GWH (CNCB)", re.compile(r"\b(Genome Warehouse|GWH|NGDC|CNCB)\b", re.I)),
    ("CNGBdb", re.compile(r"\b(CNGBdb|CNGB Sequence Archive|CNSA)\b", re.I)),
    ("Phytozome (JGI)", re.compile(r"\bPhytozome\b", re.I)),
    ("Ensembl Plants", re.compile(r"\bEnsembl\s+Plants\b", re.I)),
    ("CoGe", re.compile(r"\bCoGe\b")),
    ("GigaDB", re.compile(r"\bGigaDB\b", re.I)),
    ("Zenodo", re.compile(r"\bZenodo\b", re.I)),
    ("Figshare", re.compile(r"\bFigshare\b", re.I)),
    ("Dryad", re.compile(r"\bDryad\b", re.I)),
    ("ScienceDB", re.compile(r"\bScience\s*Data\s*Bank|ScienceDB\b", re.I)),
    ("TreeGenes", re.compile(r"\bTreeGenes\b", re.I)),
    ("PlantGARDEN", re.compile(r"\bPlantGARDEN\b", re.I)),
]


def http_get_text(url: str, timeout: int = 10) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def clean_url(u: str) -> str:
    return html.unescape(u).rstrip(".,;:) ]")


def extract_from_text(text: str) -> dict[str, Any]:
    repo_urls: list[tuple[str, str]] = []
    bioprojects: list[str] = []
    ext_accs: list[str] = []

    for repo_name, pat in REPO_RULES:
        for m in pat.finditer(text):
            u = clean_url(m.group(0))
            if (repo_name, u) not in repo_urls:
                repo_urls.append((repo_name, u))

    for repo_name, pat, url_fn in TEXT_ACC_PATTERNS:
        for m in pat.finditer(text):
            acc = m.group(1)
            if acc.startswith(("PRJNA", "PRJEB", "PRJDB")):
                if acc not in bioprojects:
                    bioprojects.append(acc)
            elif acc not in ext_accs:
                ext_accs.append(acc)
            if not any(r == repo_name for r, _ in repo_urls):
                repo_urls.append((repo_name, url_fn(acc)))

    mentions: list[str] = []
    for repo_name, pat in TEXT_MENTION_PATTERNS:
        if pat.search(text) and repo_name not in mentions:
            mentions.append(repo_name)

    return {
        "repo_urls": repo_urls,
        "bioprojects": bioprojects,
        "ext_accessions": ext_accs,
        "mentions": mentions,
    }


def choose_primary(extracted: dict[str, Any], doi: str) -> dict[str, Any]:
    # Prefer non-NCBI explicit plant genome repositories first when URL is verified,
    # otherwise fall back to NCBI BioProject / repository text mention / unspecified.
    repo_urls: list[tuple[str, str]] = extracted["repo_urls"]
    non_ncbi = [(r, u) for r, u in repo_urls if not r.startswith("NCBI BioProject")]
    if non_ncbi:
        src_repo, src_url = non_ncbi[0]
        evidence = "verified_url_or_accession"
    elif repo_urls:
        src_repo, src_url = repo_urls[0]
        evidence = "verified_url_or_accession"
    elif extracted["mentions"]:
        src_repo = f"{extracted['mentions'][0]} (mentioned in paper)"
        src_url = f"https://doi.org/{doi}"
        evidence = "text_mention"
    else:
        return {}
    return {
        "source_repository": src_repo,
        "repository_url": src_url,
        "bioproject": extracted["bioprojects"][0] if extracted["bioprojects"] else "",
        "all_bioprojects": extracted["bioprojects"][:8],
        "ext_accessions": extracted["ext_accessions"][:10],
        "evidence": evidence,
    }


def lookup_doi(doi: str, use_fulltext: bool = True) -> dict[str, Any]:
    q = urllib.parse.quote(f'DOI:"{doi}"')
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={q}&resultType=core&format=json"
    try:
        data = json.loads(http_get_text(url, timeout=10))
    except Exception as exc:
        return {"doi": doi, "status": "search_error", "error": str(exc)[:120]}

    hits = (data.get("resultList") or {}).get("result") or []
    if not hits:
        return {"doi": doi, "status": "not_in_epmc"}

    h = hits[0]
    pmcid = h.get("pmcid") or ""
    is_oa = h.get("isOpenAccess") == "Y"
    abst = h.get("abstractText") or ""
    extracted = extract_from_text(abst)
    source_layer = "abstract"

    # Try OA fullTextXML only if abstract gave no non-NCBI verified repository URL/accession
    has_strong_non_ncbi = any(not r.startswith("NCBI BioProject") for r, _ in extracted["repo_urls"])
    if use_fulltext and pmcid and is_oa and not has_strong_non_ncbi:
        ft_url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
        try:
            xml = http_get_text(ft_url, timeout=10)
            # Focus extraction on Data Availability / notes / sec blocks first for signal quality
            da_chunks = re.findall(
                r"<(?:sec|notes)[^>]*>(?:(?!</(?:sec|notes)>).){0,15000}(?:data\s+availab|accession|deposited|repository|github|zenodo|figshare|gwh|cngb|phytozome|bioproject)(?:(?!</(?:sec|notes)>).){0,15000}</(?:sec|notes)>",
                xml,
                flags=re.I | re.S,
            )
            scan_text = "\n".join(da_chunks) if da_chunks else xml[-60000:]
            ft_ext = extract_from_text(scan_text)
            for k in ("repo_urls", "bioprojects", "ext_accessions", "mentions"):
                for item in ft_ext[k]:
                    if item not in extracted[k]:
                        extracted[k].append(item)
            source_layer = f"oa_fulltext:{pmcid}"
        except Exception:
            pass

    primary = choose_primary(extracted, doi)
    return {
        "doi": doi,
        "status": "found" if primary else "epmc_no_repo_found",
        "pmcid": pmcid,
        "is_oa": is_oa,
        "source_layer": source_layer,
        **primary,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--no-fulltext", action="store_true")
    ap.add_argument("--retry-errors", action="store_true")
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()

    rows = list(csv.DictReader(UNMATCHED_TSV.open(encoding="utf-8"), delimiter="\t"))
    dois = sorted({(r["publication_doi"] or "").strip() for r in rows if (r["publication_doi"] or "").strip()})

    cache: dict[str, dict[str, Any]] = {}
    if OUT_CACHE.exists():
        cache = json.loads(OUT_CACHE.read_text(encoding="utf-8"))

    # Load NCBI BioProjects to flag papers whose BioProject IS already in NCBI Embryophyta
    ncbi_bp_to_species: dict[str, list[str]] = defaultdict(list)
    with gzip.open(NCBI_TSV, "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            bp = (r["bioproject"] or "").strip()
            if bp:
                ncbi_bp_to_species[bp].append(f"{r['assembly_accession']}:{r['species']}")

    todo = []
    for d in dois:
        prev = cache.get(d)
        if prev is None:
            todo.append(d)
        elif args.retry_errors and prev.get("status") == "search_error":
            todo.append(d)
    if args.limit > 0:
        todo = todo[: args.limit]

    print(f"Unmatched PubPlant species: {len(rows)}, unique DOIs: {len(dois)}, to query: {len(todo)}", file=sys.stderr)

    done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(lookup_doi, d, not args.no_fulltext): d for d in todo}
        for fut in concurrent.futures.as_completed(futs):
            res = fut.result()
            doi = res["doi"]
            # Annotate if cited BioProject already appears in NCBI Embryophyta catalog
            bps = res.get("all_bioprojects") or []
            bp_hits = []
            for bp in bps:
                if bp in ncbi_bp_to_species:
                    bp_hits.append({"bioproject": bp, "ncbi_count": len(ncbi_bp_to_species[bp]), "sample": ncbi_bp_to_species[bp][:3]})
            if bp_hits:
                res["ncbi_bioproject_overlap"] = bp_hits
            cache[doi] = res
            done += 1
            if done % 50 == 0 or done == len(todo):
                OUT_CACHE.write_text(json.dumps(cache, indent=2) + "\n", encoding="utf-8")
                print(f"  progress: {done}/{len(todo)}", file=sys.stderr)

    # Ensure cache written even when todo == 0
    OUT_CACHE.write_text(json.dumps(cache, indent=2) + "\n", encoding="utf-8")

    # Summary by species
    repo_counts = Counter()
    status_counts = Counter()
    bp_overlap_species = 0
    for r in rows:
        doi = (r["publication_doi"] or "").strip()
        c = cache.get(doi) or {}
        status_counts[c.get("status", "missing")] += 1
        repo_counts[c.get("source_repository") or "External (via PubPlant; repository unspecified)"] += 1
        if c.get("ncbi_bioproject_overlap"):
            bp_overlap_species += 1

    print(json.dumps({
        "unique_dois_cached": len(cache),
        "species_status": dict(status_counts),
        "species_with_ncbi_bioproject_overlap_hint": bp_overlap_species,
        "species_by_repository": dict(repo_counts.most_common()),
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
