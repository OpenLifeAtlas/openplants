#!/usr/bin/env python3
"""Build data/literature.json (PlantGenomeIndex) from reconciled PubPlant Embryophyta records.

Deduplicates by peer-reviewed DOI so multi-species genome/pangenome papers appear once
listing all covered species, families, clades, match status, source repositories, and
verified NCBI accessions (or external repository URLs for PubPlant-only records).

No preprints, no placeholder entries, no fabricated DOIs or accessions.
Standard library only (Python 3.10+).
"""

from __future__ import annotations

import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
GENOMES_GZ = DATA_DIR / "genomes_all.tsv.gz"
REF_JSON = DATA_DIR / "ref_genomes.json"
OUT_JSON = DATA_DIR / "literature.json"


def norm_doi(s: str) -> str:
    return re.sub(r"^https?://(?:dx\.)?doi\.org/", "", (s or "").strip(), flags=re.I).strip()


def pick_journal(source: str) -> str:
    s = (source or "").strip()
    if not s:
        return ""
    # PubPlant Source looks like "Nature. 2000 Dec 14 408(6814):796-815."
    m = re.match(r"^([^.,]+)", s)
    return m.group(1).strip() if m else s[:40]


def main() -> int:
    ref_doc = json.loads(REF_JSON.read_text(encoding="utf-8"))
    ref_dois = {norm_doi(x.get("publication_doi") or "") for x in ref_doc.get("species", []) if x.get("publication_doi")}
    ref_accs = {x.get("assembly_accession") for x in ref_doc.get("species", []) if x.get("assembly_accession")}

    with gzip.open(GENOMES_GZ, "rt", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    by_doi: dict[str, dict[str, Any]] = {}
    species_seen: dict[str, set[str]] = defaultdict(set)
    accs_seen: dict[str, list[str]] = defaultdict(list)
    fams_seen: dict[str, set[str]] = defaultdict(set)
    clades_seen: dict[str, set[str]] = defaultdict(set)
    repos_seen: dict[str, set[str]] = defaultdict(set)
    statuses_seen: dict[str, set[str]] = defaultdict(set)

    for r in rows:
        doi = norm_doi(r.get("publication_doi") or "")
        if not doi:
            continue
        if doi not in by_doi:
            yr = r.get("publication_year") or ""
            yr_int = int(yr) if yr.isdigit() else 0
            title = (r.get("publication_title") or "").strip()
            src = (r.get("publication_source") or "").strip()
            by_doi[doi] = {
                "doi": doi,
                "doi_url": f"https://doi.org/{doi}",
                "year": yr_int or None,
                "title": title,
                "authors": (r.get("publication_authors") or "").strip(),
                "journal": pick_journal(src),
                "source_citation": src,
                "record_type": "pangenome" if re.search(r"\bpan-?genom", title, re.I) else "genome_paper",
                "is_ref_core_paper": doi in ref_dois,
                "curation_status": "ai_extracted",
                "source_catalog": "PubPlant (plabipd.de)",
                "updates_and_errata": [],
            }
        sp = (r.get("species") or r.get("organism_name") or "").strip()
        if sp:
            species_seen[doi].add(sp)
        acc = (r.get("assembly_accession") or "").strip()
        if acc and acc not in accs_seen[doi]:
            accs_seen[doi].append(acc)
            if acc in ref_accs:
                by_doi[doi]["is_ref_core_paper"] = True
        if r.get("family"):
            fams_seen[doi].add(r["family"])
        if r.get("clade_group"):
            clades_seen[doi].add(r["clade_group"])
        if r.get("source_repository"):
            repos_seen[doi].add(r["source_repository"])
        if r.get("pubplant_status"):
            statuses_seen[doi].add(r["pubplant_status"])

    entries: list[dict[str, Any]] = []
    for doi, item in by_doi.items():
        sps = sorted(species_seen[doi])
        fams = sorted(fams_seen[doi])
        clades = sorted(clades_seen[doi])
        repos = sorted(repos_seen[doi])
        sts = statuses_seen[doi]
        # Prefer RefSeq accession first
        accs = sorted(accs_seen[doi], key=lambda a: (0 if a.startswith("GCF_") else 1, a))
        if "PubPlant + NCBI matched" in sts and "PubPlant-only (non-NCBI, metadata-only)" in sts:
            match_status = "Mixed (NCBI + External)"
        elif "PubPlant + NCBI matched" in sts:
            match_status = "PubPlant + NCBI matched"
        else:
            match_status = "PubPlant-only (non-NCBI, metadata-only)"

        if len(sps) >= 10:
            item["record_type"] = "multi_genome_or_pangenome"

        entries.append({
            **item,
            "species_count": len(sps),
            "species": sps[:12],
            "primary_species": sps[0] if sps else "",
            "primary_family": fams[0] if fams else "",
            "families": fams[:8],
            "primary_clade": clades[0] if clades else "",
            "clades": clades,
            "primary_repository": repos[0] if repos else "",
            "repositories": repos,
            "match_status": match_status,
            "assembly_accessions_count": len(accs),
            "assembly_accessions": accs[:8],
        })

    entries.sort(key=lambda e: (-(e["year"] or 0), -e["species_count"], e["doi"]))
    for i, e in enumerate(entries, 1):
        e["id"] = f"pubplant-lit-{i:04d}"

    doc = {
        "id": "PlantGenomeIndex",
        "name": "Living Literature Index",
        "updated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source": "PubPlant (plabipd.de, updated Dec 18 2026; Schwacke et al., 2025, DOI: 10.3389/fpls.2025.1603547) reconciled with NCBI Datasets (taxid 3193)",
        "total_papers": len(entries),
        "by_match_status": dict(Counter(e["match_status"] for e in entries)),
        "by_record_type": dict(Counter(e["record_type"] for e in entries)),
        "entries": entries,
    }
    OUT_JSON.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_JSON}: {len(entries)} unique peer-reviewed DOIs ({OUT_JSON.stat().st_size / 1e6:.2f} MB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
