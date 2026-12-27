#!/usr/bin/env python3
"""Extract gene & protein metadata tables + SHA-256 digests from downloaded RefSeq
Embryophyta annotation packages (data/refseq_raw/<GCF>/).

Tier A storage design (GitHub Pages < 1 GB, every file < 50 MB):
  1. Writes FULL per-assembly TSV.gz tables (genes + proteins w/ sha256_protein) for ALL
     processed RefSeq assemblies into gitignored qc/refseq_tables/{genes,proteins}/<GCF>.tsv.gz
     (ready for packaging into a single Zenodo .zip release archive).
  2. Writes compact summary metadata, biotype rollups, length histograms, NLR-candidate
     counts, GO-coverage stats, and NCBI pre-computed annotation_info.busco (plus optional
     supplementary compleasm protein scores for the 3 NCBI-unreported species) into
     data/refseq_catalog.json (committed summary for all 211 RefSeq assemblies).
  3. Writes compact frontend shards ONLY for RefSeq assemblies flagged in
     data/ref_genomes.json (RefPlantGenomes core) into:
       - site/data/shards/genes/<GCF>.json.gz
       - site/data/shards/proteins/<GCF>.json.gz
     (never copies raw FASTAs or GFF3s into site/).

Uses exact SHA-256 protein digest convention for OpenLifeAtlas `?checksum=` federation:
  lowercase hex SHA-256 of uppercase amino acid sequence with whitespace and trailing '*' stripped.

Standard library only (Python 3.10+).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
RAW_DIR = DATA_DIR / "refseq_raw"
MANIFEST_IN = RAW_DIR / "download_manifest.json"
RS_JSONL = DATA_DIR / "raw" / "ncbi_embryophyta_refseq.jsonl"
TARGETS_TSV = DATA_DIR / "refseq_211_targets.tsv"
REF_JSON = DATA_DIR / "ref_genomes.json"
COMPLEASM_3_JSON = DATA_DIR / "compleasm_protein_supplement.json"

CATALOG_OUT = DATA_DIR / "refseq_catalog.json"
QC_TABLES_DIR = ROOT / "qc" / "refseq_tables"
SITE_SHARDS_DIR = ROOT / "site" / "data" / "shards"

AA_WEIGHTS: dict[str, float] = {
    "A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388,
    "E": 129.1155, "Q": 128.1307, "G": 57.0519, "H": 137.1411, "I": 113.1594,
    "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766, "P": 97.1167,
    "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326,
    "U": 150.0388, "O": 237.3018, "B": 114.5962, "Z": 128.6231, "J": 113.1594,
    "X": 110.0,
}

HYPOTHETICAL_RE = re.compile(
    r"^(hypothetical protein|uncharacterized protein|predicted protein|unnamed protein product|unknown protein)\b",
    re.I,
)
# Heuristic product-description screen for plant NLR / immune receptor bridge badges (not a substitute for RefPlantNLR curation).
NLR_PRODUCT_RE = re.compile(
    r"\b(disease resistance protein|nbs-lrr|nb-arc|cc-nbs-lrr|tir-nbs-lrr|nlr family|rp[msw]\d+|rpp\d+|tmv resistance protein n|mi-\d+|rx\b|zar1|nrc\d+|adr1|nrg1|eds1|pad4|sag101|rga\d+|lr\d+|pi[bktzgm]\w*|xa21|resistance gene analog)\b",
    re.I,
)

# Histogram bins for protein aa lengths and gene bp lengths
AA_BINS = [(0, 100, "<100"), (100, 200, "100-199"), (200, 300, "200-299"), (300, 500, "300-499"),
           (500, 750, "500-749"), (750, 1000, "750-999"), (1000, 1500, "1000-1499"),
           (1500, 2500, "1500-2499"), (2500, 10**9, ">=2500")]
GENE_BP_BINS = [(0, 500, "<0.5k"), (500, 1500, "0.5-1.5k"), (1500, 3000, "1.5-3k"), (3000, 6000, "3-6k"),
                (6000, 12000, "6-12k"), (12000, 25000, "12-25k"), (25000, 10**12, ">=25k")]

GENE_TSV_COLS = [
    "gene_id", "locus_tag", "symbol", "biotype", "chrom", "genomic_acc",
    "start", "end", "strand", "length_bp", "exons", "product",
    "primary_rna", "primary_protein", "isoforms", "go_count", "go_ids", "partial", "nlr_candidate",
]
PROT_TSV_COLS = [
    "protein_acc", "gene_id", "locus_tag", "rna_acc", "length_aa", "mw_kda",
    "is_longest_isoform", "sha256_protein", "product", "is_hypothetical",
    "go_count", "go_ids", "partial", "nlr_candidate",
]


def bin_label(val: int, bins: list[tuple[int, int, str]]) -> str:
    for lo, hi, lbl in bins:
        if lo <= val < hi:
            return lbl
    return bins[-1][2]


def calc_mw_kda(seq: str) -> float:
    if not seq:
        return 0.0
    return round((18.015 + sum(AA_WEIGHTS.get(ch, 110.0) for ch in seq)) / 1000.0, 2)


def sha256_protein(seq: str) -> str:
    return hashlib.sha256(seq.encode("ascii")).hexdigest()


def parse_gaf(gaf_path: Path | None) -> tuple[dict[str, list[str]], int]:
    if gaf_path is None or not gaf_path.exists():
        return {}, 0
    by_gene: dict[str, set[str]] = defaultdict(set)
    total = 0
    with gzip.open(gaf_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("!"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            gid = parts[1].strip()
            go_id = parts[4].strip()
            if gid and go_id.startswith("GO:"):
                by_gene[gid].add(go_id)
                total += 1
    return {k: sorted(v) for k, v in by_gene.items()}, total


def parse_gff_exons(gff_path: Path) -> dict[str, int]:
    rna_to_gene: dict[str, str] = {}
    gid_attr_map: dict[str, str] = {}
    exon_cnt: Counter[str] = Counter()
    with gzip.open(gff_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            ftype = parts[2]
            if ftype not in {"gene", "pseudogene", "mRNA", "rRNA", "tRNA", "ncRNA", "lnc_RNA", "transcript", "exon"}:
                continue
            attrs = {}
            for seg in parts[8].split(";"):
                if "=" in seg:
                    k, v = seg.split("=", 1)
                    attrs[k] = unquote(v)
            if ftype in {"gene", "pseudogene"}:
                g_attr = attrs.get("ID", "")
                m = re.search(r"GeneID:(\d+)", attrs.get("Dbxref", ""))
                if g_attr and m:
                    gid_attr_map[g_attr] = m.group(1)
            elif ftype == "exon":
                for p in attrs.get("Parent", "").split(","):
                    if p:
                        exon_cnt[p] += 1
            else:
                tid = attrs.get("ID", "")
                parent = attrs.get("Parent", "").split(",")[0]
                if tid and parent:
                    rna_to_gene[tid] = parent
    gene_exons: dict[str, int] = {}
    for pid, cnt in exon_cnt.items():
        g_attr = rna_to_gene.get(pid, pid)
        gid = gid_attr_map.get(g_attr)
        if gid and cnt > gene_exons.get(gid, 0):
            gene_exons[gid] = cnt
    return gene_exons


def parse_protein_fasta(faa_path: Path) -> dict[str, dict[str, Any]]:
    proteins: dict[str, dict[str, Any]] = {}
    cur_acc: str | None = None
    cur_prod = ""
    chunks: list[str] = []
    bracket_suffix = re.compile(r"\s*\[[^\]]+\]\s*$")

    def flush() -> None:
        nonlocal cur_acc, cur_prod, chunks
        if cur_acc is None:
            return
        seq = "".join(chunks).upper().replace(" ", "").replace("\t", "").rstrip("*")
        proteins[cur_acc] = {
            "length_aa": len(seq),
            "mw_kda": calc_mw_kda(seq),
            "sha256": sha256_protein(seq),
            "product": cur_prod,
        }
        cur_acc = None
        cur_prod = ""
        chunks = []

    with gzip.open(faa_path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                head = line[1:].strip().split(None, 1)
                cur_acc = head[0]
                cur_prod = bracket_suffix.sub("", head[1] if len(head) > 1 else "").strip()
            else:
                chunks.append(line)
    flush()
    return proteins


def write_json_gz(path: Path, payload: Any) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = json.dumps(payload, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    tmp = path.with_suffix(path.suffix + ".part")
    with tmp.open("wb") as fh:
        with gzip.GzipFile(filename="", mode="wb", compresslevel=6, fileobj=fh, mtime=0) as gz:
            gz.write(raw)
    tmp.replace(path)
    return path.stat().st_size


def write_tsv_gz(path: Path, cols: list[str], rows: list[list[Any]]) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    with tmp.open("wb") as fh:
        with gzip.GzipFile(filename="", mode="wb", compresslevel=6, fileobj=fh, mtime=0) as gz:
            with io_text_wrap(gz) as tw:
                w = csv.writer(tw, delimiter="\t")
                w.writerow(cols)
                w.writerows(rows)
    tmp.replace(path)
    return path.stat().st_size


def io_text_wrap(gz_fh):
    import io
    return io.TextIOWrapper(gz_fh, encoding="utf-8", newline="")


def load_ncbi_refseq_meta() -> dict[str, dict[str, Any]]:
    meta: dict[str, dict[str, Any]] = {}
    if RS_JSONL.exists():
        for line in RS_JSONL.open(encoding="utf-8"):
            if not line.strip():
                continue
            r = json.loads(line)
            meta[r["accession"]] = r
    return meta


def load_ref_plant_gcf_set() -> set[str]:
    if not REF_JSON.exists():
        return set()
    data = json.loads(REF_JSON.read_text(encoding="utf-8"))
    items = data.get("species") or data.get("genomes") or data if isinstance(data, dict) else data
    out: set[str] = set()
    for it in items:
        acc = (it.get("refseq_accession") or it.get("assembly_accession") or "").strip()
        if acc.startswith("GCF_"):
            out.add(acc)
    return out


def extract_one(
    acc: str,
    dl_entry: dict[str, Any],
    target_row: dict[str, str],
    ncbi_rec: dict[str, Any],
    compleasm_supp: dict[str, Any] | None,
    emit_site_shards: bool,
    force: bool = False,
) -> dict[str, Any]:
    t0 = time.monotonic()
    asm_dir = RAW_DIR / acc
    files = dl_entry["files"]

    ft_path = asm_dir / files["feature_table.txt.gz"]["filename"]
    gff_path = asm_dir / files["genomic.gff.gz"]["filename"]
    faa_path = asm_dir / files["protein.faa.gz"]["filename"]
    gaf_path = (asm_dir / files["gene_ontology.gaf.gz"]["filename"]) if "gene_ontology.gaf.gz" in files else None

    go_by_gene, go_term_assignments = parse_gaf(gaf_path)
    exons_by_gene = parse_gff_exons(gff_path)
    fasta_prots = parse_protein_fasta(faa_path)

    genes_by_id: dict[str, dict[str, Any]] = {}
    gene_order: list[str] = []
    cds_by_prot: dict[str, dict[str, Any]] = {}
    gene_rnas: dict[str, list[tuple[int, str, str]]] = defaultdict(list)
    gene_prots: dict[str, list[tuple[int, str, str, str]]] = defaultdict(list)

    with gzip.open(ft_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = [c.strip() for c in fh.readline().lstrip("#").rstrip("\n").split("\t")]
        for row in csv.DictReader(fh, fieldnames=header, delimiter="\t"):
            ftype = row.get("feature", "")
            gid = (row.get("GeneID") or "").strip()
            if not gid:
                continue
            if ftype == "gene":
                if gid in genes_by_id:
                    continue
                start = int(row["start"]) if (row.get("start") or "").isdigit() else 0
                end = int(row["end"]) if (row.get("end") or "").isdigit() else 0
                flen = int(row["feature_interval_length"]) if (row.get("feature_interval_length") or "").isdigit() else max(0, end - start + 1)
                genes_by_id[gid] = {
                    "gene_id": gid,
                    "locus_tag": (row.get("locus_tag") or "").strip(),
                    "symbol": (row.get("symbol") or "").strip(),
                    "biotype": (row.get("class") or "unspecified").strip(),
                    "chrom": (row.get("chromosome") or "").strip(),
                    "genomic_acc": (row.get("genomic_accession") or "").strip(),
                    "start": start,
                    "end": end,
                    "strand": (row.get("strand") or "").strip(),
                    "length_bp": flen,
                    "exons": exons_by_gene.get(gid, 0),
                    "partial": 1 if "partial" in (row.get("attributes") or "").lower() else 0,
                }
                gene_order.append(gid)
            elif ftype in {"mRNA", "rRNA", "tRNA", "ncRNA", "lnc_RNA", "precursor_RNA"}:
                r_acc = (row.get("product_accession") or "").strip()
                r_name = (row.get("name") or "").strip()
                r_len = int(row["product_length"]) if (row.get("product_length") or "").isdigit() else 0
                if r_acc or r_name:
                    gene_rnas[gid].append((r_len, r_acc, r_name))
            elif ftype == "CDS":
                p_acc = (row.get("product_accession") or "").strip()
                if not p_acc:
                    continue
                r_acc = (row.get("related_accession") or "").strip()
                p_name = (row.get("name") or "").strip()
                p_len = int(row["product_length"]) if (row.get("product_length") or "").isdigit() else 0
                gene_prots[gid].append((p_len, p_acc, r_acc, p_name))
                cds_by_prot[p_acc] = {
                    "gene_id": gid,
                    "locus_tag": (row.get("locus_tag") or "").strip(),
                    "rna_acc": r_acc,
                    "name": p_name,
                    "partial": 1 if "partial" in (row.get("attributes") or "").lower() else 0,
                }

    # Determine longest isoform per gene (tie-break by accession asc)
    longest_prot_set: set[str] = set()
    for gid, plist in gene_prots.items():
        # Prefer actual FASTA length when available
        best = max(
            plist,
            key=lambda t: (fasta_prots[t[1]]["length_aa"] if t[1] in fasta_prots else t[0], t[1]),
        )
        longest_prot_set.add(best[1])

    biotype_counts: Counter[str] = Counter()
    gene_len_hist: Counter[str] = Counter()
    aa_len_hist: Counter[str] = Counter()
    genes_with_go = 0
    nlr_genes = 0
    gene_rows: list[list[Any]] = []
    gene_shard_rows: list[list[Any]] = []

    for gid in gene_order:
        g = genes_by_id[gid]
        biotype_counts[g["biotype"]] += 1
        gene_len_hist[bin_label(g["length_bp"], GENE_BP_BINS)] += 1

        prots = sorted(gene_prots.get(gid, []), key=lambda t: (-t[0], t[1]))
        rnas = sorted(gene_rnas.get(gid, []), key=lambda t: (-t[0], t[1]))
        primary_prot = prots[0][1] if prots else ""
        primary_rna = (prots[0][2] if prots and prots[0][2] else (rnas[0][1] if rnas else ""))
        isoforms = len({p[1] for p in prots}) if prots else len({r[1] for r in rnas if r[1]})

        prod = ""
        if prots and prots[0][3]:
            prod = prots[0][3]
        elif rnas and rnas[0][2]:
            prod = rnas[0][2]
        elif g["biotype"] == "pseudogene":
            prod = "pseudogene"
        if primary_prot and primary_prot in fasta_prots:
            fa_name = fasta_prots[primary_prot]["product"]
            if fa_name and (not prod or HYPOTHETICAL_RE.match(prod)) and not HYPOTHETICAL_RE.match(fa_name):
                prod = fa_name

        go_ids = go_by_gene.get(gid, [])
        if go_ids:
            genes_with_go += 1
        is_nlr = 1 if (NLR_PRODUCT_RE.search(prod) or NLR_PRODUCT_RE.search(g["symbol"])) else 0
        if is_nlr:
            nlr_genes += 1

        gene_rows.append([
            gid, g["locus_tag"], g["symbol"], g["biotype"], g["chrom"], g["genomic_acc"],
            g["start"], g["end"], g["strand"], g["length_bp"], g["exons"], prod,
            primary_rna, primary_prot, isoforms, len(go_ids), "|".join(go_ids), g["partial"], is_nlr,
        ])
        if emit_site_shards:
            # Compact row for site search/table (omit verbose GO list text if huge; keep count + flag)
            gene_shard_rows.append([
                gid, g["locus_tag"], g["symbol"], prod, g["biotype"], g["chrom"] or g["genomic_acc"],
                g["start"], g["end"], g["strand"], g["length_bp"], isoforms, primary_prot, len(go_ids), is_nlr,
            ])

    prot_rows: list[list[Any]] = []
    prot_shard_rows: list[list[Any]] = []
    named_count = 0
    hypo_count = 0
    nlr_prots = 0
    prots_with_go = 0
    longest_count = 0
    total_aa = 0
    example_sha256: dict[str, Any] | None = None

    for p_acc in sorted(fasta_prots.keys()):
        fa = fasta_prots[p_acc]
        cds = cds_by_prot.get(p_acc, {})
        gid = cds.get("gene_id", "")
        locus_tag = cds.get("locus_tag", "")
        rna_acc = cds.get("rna_acc", "")
        prod = fa["product"] or cds.get("name", "")
        if locus_tag and prod.endswith(" " + locus_tag):
            prod = prod[: -(len(locus_tag) + 1)].strip()
        is_hypo = 1 if (not prod or HYPOTHETICAL_RE.match(prod)) else 0
        if is_hypo:
            hypo_count += 1
        else:
            named_count += 1
        is_longest = 1 if p_acc in longest_prot_set else 0
        if is_longest:
            longest_count += 1
        is_nlr = 1 if NLR_PRODUCT_RE.search(prod) else 0
        if is_nlr:
            nlr_prots += 1
            if example_sha256 is None:
                example_sha256 = {"protein_acc": p_acc, "product": prod, "length_aa": fa["length_aa"], "sha256": fa["sha256"]}
        go_ids = go_by_gene.get(gid, []) if gid else []
        if go_ids:
            prots_with_go += 1
        total_aa += fa["length_aa"]
        aa_len_hist[bin_label(fa["length_aa"], AA_BINS)] += 1

        prot_rows.append([
            p_acc, gid, locus_tag, rna_acc, fa["length_aa"], fa["mw_kda"],
            is_longest, fa["sha256"], prod, is_hypo, len(go_ids), "|".join(go_ids), cds.get("partial", 0), is_nlr,
        ])
        if emit_site_shards:
            prot_shard_rows.append([
                p_acc, gid, locus_tag, prod, fa["length_aa"], fa["mw_kda"], is_longest, fa["sha256"], len(go_ids), is_nlr,
            ])

    if example_sha256 is None and prot_rows:
        pick = next((r for r in prot_rows if r[9] == 0), prot_rows[0])
        example_sha256 = {"protein_acc": pick[0], "product": pick[8], "length_aa": pick[4], "sha256": pick[7]}

    # Write full local TSV.gz tables for Zenodo release archive
    g_tsv_bytes = write_tsv_gz(QC_TABLES_DIR / "genes" / f"{acc}.tsv.gz", GENE_TSV_COLS, gene_rows)
    p_tsv_bytes = write_tsv_gz(QC_TABLES_DIR / "proteins" / f"{acc}.tsv.gz", PROT_TSV_COLS, prot_rows)

    g_shard_bytes = p_shard_bytes = 0
    if emit_site_shards:
        g_shard_bytes = write_json_gz(
            SITE_SHARDS_DIR / "genes" / f"{acc}.json.gz",
            {
                "accession": acc,
                "organism": target_row["organism_name"],
                "cols": ["gene_id", "locus_tag", "symbol", "product", "biotype", "chrom", "start", "end", "strand", "length_bp", "isoforms", "primary_prot", "go_count", "nlr_candidate"],
                "rows": gene_shard_rows,
            },
        )
        p_shard_bytes = write_json_gz(
            SITE_SHARDS_DIR / "proteins" / f"{acc}.json.gz",
            {
                "accession": acc,
                "organism": target_row["organism_name"],
                "cols": ["protein_acc", "gene_id", "locus_tag", "product", "length_aa", "mw_kda", "is_longest", "sha256", "go_count", "nlr_candidate"],
                "rows": prot_shard_rows,
            },
        )

    # Pull official NCBI annotation metadata & pre-computed BUSCO
    ann = (ncbi_rec.get("annotation_info") or {})
    ncbi_busco = ann.get("busco")
    busco_block: dict[str, Any] = {"source": "Not reported by NCBI"}
    if ncbi_busco:
        busco_block = {
            "source": "NCBI RefSeq EGAP",
            "lineage": ncbi_busco.get("busco_lineage", ""),
            "busco_version": ncbi_busco.get("busco_ver", ""),
            "total_count": int(ncbi_busco["total_count"]) if str(ncbi_busco.get("total_count", "")).isdigit() else None,
            "complete_pct": round(float(ncbi_busco.get("complete", 0)) * 100.0, 2),
            "single_copy_pct": round(float(ncbi_busco.get("single_copy", 0)) * 100.0, 2),
            "duplicated_pct": round(float(ncbi_busco.get("duplicated", 0)) * 100.0, 2),
            "fragmented_pct": round(float(ncbi_busco.get("fragmented", 0)) * 100.0, 2),
            "missing_pct": round(float(ncbi_busco.get("missing", 0)) * 100.0, 2),
        }

    elapsed = round(time.monotonic() - t0, 2)
    return {
        "assembly_accession": acc,
        "paired_accession": target_row.get("paired_accession", ""),
        "assembly_status": target_row.get("assembly_status", ""),
        "assembly_level": target_row.get("assembly_level", ""),
        "refseq_category": target_row.get("refseq_category", ""),
        "organism_name": target_row["organism_name"],
        "species": target_row.get("species", ""),
        "clade_group": target_row.get("clade_group", ""),
        "order": target_row.get("order", ""),
        "family": target_row.get("family", ""),
        "genus": target_row.get("genus", ""),
        "size_mb": float(target_row.get("size_mb") or 0),
        "annotation_name": ann.get("name", ""),
        "annotation_release_date": ann.get("release_date", ""),
        "annotation_report_url": ann.get("report_url", ""),
        "bioproject": target_row.get("bioproject", ""),
        "has_local_shards": emit_site_shards,
        "genes_total": len(gene_rows),
        "protein_coding_genes": biotype_counts.get("protein_coding", 0),
        "proteins_total": len(prot_rows),
        "longest_isoform_proteins": longest_count,
        "isoforms_extra": max(0, len(prot_rows) - longest_count),
        "named_proteins": named_count,
        "hypothetical_proteins": hypo_count,
        "mean_protein_aa": round(total_aa / len(prot_rows), 1) if prot_rows else 0.0,
        "nlr_candidate_genes": nlr_genes,
        "nlr_candidate_proteins": nlr_prots,
        "has_go_gaf": gaf_path is not None and gaf_path.exists(),
        "genes_with_go": genes_with_go,
        "proteins_with_go": prots_with_go,
        "go_term_assignments": go_term_assignments,
        "biotypes": dict(biotype_counts.most_common()),
        "aa_length_hist": {lbl: aa_len_hist.get(lbl, 0) for _, _, lbl in AA_BINS},
        "gene_length_hist": {lbl: gene_len_hist.get(lbl, 0) for _, _, lbl in GENE_BP_BINS},
        "ncbi_busco": busco_block,
        "compleasm_protein_supplement": compleasm_supp,
        "example_sha256": example_sha256,
        "local_tsv_bytes": {"genes": g_tsv_bytes, "proteins": p_tsv_bytes},
        "site_shard_bytes": {"genes": g_shard_bytes, "proteins": p_shard_bytes},
        "extract_sec": elapsed,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--accessions", nargs="*", help="Subset of GCF_ accessions to extract.")
    ap.add_argument("--shards-for", nargs="*", help="Explicit GCF_ list to emit site shards for (overrides ref_genomes.json).")
    ap.add_argument("--no-shards", action="store_true", help="Skip emitting site/data/shards/ even for RefPlantGenomes.")
    ap.add_argument("--force", action="store_true", help="Re-extract even if already in refseq_catalog.json.")
    args = ap.parse_args()

    manifest = json.loads(MANIFEST_IN.read_text(encoding="utf-8"))
    dl_entries = manifest.get("entries") or {}
    targets = {r["assembly_accession"]: r for r in csv.DictReader(TARGETS_TSV.open(encoding="utf-8"), delimiter="\t")}
    ncbi_meta = load_ncbi_refseq_meta()
    supp_map: dict[str, Any] = {}
    if COMPLEASM_3_JSON.exists():
        supp_map = json.loads(COMPLEASM_3_JSON.read_text(encoding="utf-8")).get("entries") or {}

    if args.no_shards:
        shard_set: set[str] = set()
    elif args.shards_for is not None:
        shard_set = set(args.shards_for)
    else:
        shard_set = load_ref_plant_gcf_set()

    prev_catalog: dict[str, Any] = {}
    if CATALOG_OUT.exists():
        prev_doc = json.loads(CATALOG_OUT.read_text(encoding="utf-8"))
        for asm in prev_doc.get("assemblies") or []:
            prev_catalog[asm["assembly_accession"]] = asm

    selected = sorted(acc for acc, e in dl_entries.items() if e.get("status") == "ok" and acc in targets)
    if args.accessions:
        wanted = set(args.accessions)
        selected = [a for a in selected if a in wanted]

    print(f"Extracting {len(selected)} RefSeq assemblies (site shards enabled for {len(shard_set & set(selected))}) ...", file=sys.stderr)
    t_start = time.monotonic()

    for i, acc in enumerate(selected, 1):
        want_shards = acc in shard_set
        prev = prev_catalog.get(acc)
        if prev and not args.force:
            # Skip only if TSVs exist and shard state matches
            tsv_ok = (QC_TABLES_DIR / "genes" / f"{acc}.tsv.gz").exists() and (QC_TABLES_DIR / "proteins" / f"{acc}.tsv.gz").exists()
            shard_ok = (not want_shards) or (
                (SITE_SHARDS_DIR / "genes" / f"{acc}.json.gz").exists()
                and (SITE_SHARDS_DIR / "proteins" / f"{acc}.json.gz").exists()
            )
            if tsv_ok and shard_ok:
                prev["compleasm_protein_supplement"] = supp_map.get(acc)
                continue

        rec = extract_one(acc, dl_entries[acc], targets[acc], ncbi_meta.get(acc, {}), supp_map.get(acc), want_shards, args.force)
        prev_catalog[acc] = rec
        b_src = rec["ncbi_busco"]["source"]
        b_val = f"C:{rec['ncbi_busco']['complete_pct']:.1f}% ({rec['ncbi_busco']['lineage']})" if b_src != "Not reported by NCBI" else "NCBI-unreported"
        print(
            f"[{i}/{len(selected)}] {acc}  genes={rec['genes_total']:>6}  prots={rec['proteins_total']:>6}  "
            f"nlr={rec['nlr_candidate_proteins']:>4}  {b_val}  {rec['extract_sec']:4.1f}s  {rec['organism_name']}",
            flush=True,
        )

        if i % 20 == 0 or i == len(selected):
            write_catalog(prev_catalog)

    write_catalog(prev_catalog)
    wall = round(time.monotonic() - t_start, 1)
    print(f"Extraction finished in {wall}s | Total assemblies in catalog: {len(prev_catalog)}", flush=True)
    return 0


def write_catalog(asm_map: dict[str, dict[str, Any]]) -> None:
    asms = [asm_map[k] for k in sorted(asm_map)]
    tot_genes = sum(a["genes_total"] for a in asms)
    tot_pc = sum(a["protein_coding_genes"] for a in asms)
    tot_prots = sum(a["proteins_total"] for a in asms)
    tot_longest = sum(a["longest_isoform_proteins"] for a in asms)
    tot_nlr_p = sum(a["nlr_candidate_proteins"] for a in asms)
    tot_go_g = sum(a["genes_with_go"] for a in asms)
    tot_tsv = sum(a["local_tsv_bytes"]["genes"] + a["local_tsv_bytes"]["proteins"] for a in asms)
    tot_shards = sum(a["site_shard_bytes"]["genes"] + a["site_shard_bytes"]["proteins"] for a in asms)
    biotypes: Counter[str] = Counter()
    for a in asms:
        biotypes.update(a["biotypes"])

    doc = {
        "updated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source": "NCBI RefSeq FTP (taxon 3193, Embryophyta — annotation/proteome only; no genomic FASTA downloads)",
        "checksum_spec": "SHA-256 hex (lowercase) of uppercase amino acid sequence with whitespace and trailing '*' removed.",
        "nlr_badge_note": "nlr_candidate_* counts are automated product-description keyword screens for Tier 2 OpenPlantNLR navigation hints, NOT RefPlantNLR-validated NLR assignments.",
        "busco_note": "208/211 assemblies carry NCBI RefSeq EGAP pre-computed BUSCO scores (mixed lineages/versions displayed per assembly). The 3 assemblies lacking NCBI BUSCO are marked 'Not reported by NCBI' and supplemented with local compleasm protein (embryophyta_odb10) scores.",
        "totals": {
            "assemblies": len(asms),
            "target_assemblies": 211,
            "with_local_site_shards": sum(1 for a in asms if a["has_local_shards"]),
            "genes_total": tot_genes,
            "protein_coding_genes": tot_pc,
            "proteins_total": tot_prots,
            "longest_isoform_proteins": tot_longest,
            "isoforms_extra": max(0, tot_prots - tot_longest),
            "nlr_candidate_proteins": tot_nlr_p,
            "genes_with_go": tot_go_g,
            "ncbi_busco_reported": sum(1 for a in asms if a["ncbi_busco"]["source"] != "Not reported by NCBI"),
            "ncbi_busco_unreported": sum(1 for a in asms if a["ncbi_busco"]["source"] == "Not reported by NCBI"),
            "compleasm_supplement_scored": sum(1 for a in asms if a.get("compleasm_protein_supplement")),
            "local_tsv_gz_mb": round(tot_tsv / 1e6, 2),
            "site_shards_gz_mb": round(tot_shards / 1e6, 2),
            "biotypes": dict(biotypes.most_common(25)),
        },
        "assemblies": asms,
    }
    CATALOG_OUT.parent.mkdir(parents=True, exist_ok=True)
    CATALOG_OUT.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    raise SystemExit(main())
