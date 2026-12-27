# OpenPlants

Tier 1 taxonomic genome portal for **Embryophyta** (land plants: bryophytes, lycophytes, ferns, gymnosperms, basal angiosperms & magnoliids, monocots, and eudicots) inside the [OpenLifeAtlas](https://github.com/OpenLifeAtlas) federated portal ecosystem.

- **Placement**: `Archaeplastida → Viridiplantae → Streptophyta → Embryophyta` (`Q192154`, optional cross-reference `taxid:3193`)
- **Design**: Static-first Python stdlib + vanilla HTML/CSS/JS using the `Specimen` light-mode theme shared with [OpenOomycetes](https://github.com/OpenLifeAtlas/openoomycetes) and [OpenFungi](https://github.com/OpenLifeAtlas/openfungi)
- **Live catalog**: **10,733** Embryophyta records (**9,921** canonical NCBI assemblies [211 RefSeq + 9,710 GenBank] + **812** PubPlant-only `metadata-only` records; **176** primary algae outgroups kept separate in `data/pubplant_outgroups.tsv.gz`)
- **Two-pillar living-evidence model** (no Preprint Radar):
  1. `RefPlantGenomes` (`data/ref_genomes.json`): 22 gold-standard Embryophyta species (18 RefSeq local Tier A + 4 GenBank `metadata-only (non-RefSeq)`)
  2. `PlantGenomeIndex` (`data/literature.json`): 1,993 unique peer-reviewed DOIs from [PubPlant](https://www.plabipd.de/pubplant_main.html) (updated Dec 18, 2026; Schwacke et al., 2025, DOI: `10.3389/fpls.2025.1603547`)

## Source Policy & Tier A Storage Architecture

- **Metadata**: All public NCBI `taxid 3193` INSDC/RefSeq assemblies (`GCA_`/`GCF_`) reconciled with PubPlant Embryophyta records (matching via scientific names, `taxdump` synonyms, abbreviated hybrid expansion, and BioProject overlap). Non-NCBI entries are explicitly labeled `record_scope: "metadata-only"` with zero fabricated `GCA_`/`GCF_` accessions.
- **Sequence & annotation data**: Strictly **NCBI RefSeq only** (`211` assemblies; includes `GCF_002127325.2` *Helianthus annuus*, flagged `suppressed`). Only compact annotation/proteome files (`_feature_table.txt.gz`, `_genomic.gff.gz`, `_protein.faa.gz`, optional `_assembly_report.txt`, `_feature_count.txt`, `_gene_ontology.gaf.gz`) were downloaded (**6.06 GB total**, skipping 305.4 Gb genomic FASTAs).
- **BUSCO QC**: **208 / 211** assemblies display NCBI RefSeq EGAP pre-computed BUSCO scores (mixed lineages/versions shown per assembly). The **3** assemblies lacking NCBI BUSCO (*Arabidopsis thaliana*, *Brassica rapa*, *Cynara cardunculus*) are explicitly labeled `Not reported by NCBI` and supplemented with local `compleasm 0.2.10` protein mode (`embryophyta_odb10`, longest isoform per gene) in `data/compleasm_protein_supplement.json`.
- **GitHub Pages Tier A footprint (`site/` ~94 MB, max file 8.0 MB)**:
  - Summary stats, biotype rollups, length histograms, and BUSCO badges for **all 211 RefSeq assemblies**
  - Full searchable local `Genes`/`Proteins` `.json.gz` shards for the **18 RefSeq `RefPlantGenomes`** (`83.07 MB` across 36 files)
  - Full **211-assembly** gene/protein tables + `sha256_protein` digests packaged locally in one single Zenodo archive (`dist/openplants-refseq-211-genes-proteins-2026.12.zip`, `1,069.82 MB`, SHA-256: `d123e368e55cd5ca57573cf55c6b5332887c9fe006a3e931f6bd92f6f3bce425`)

## Reproduce Locally

```bash
python3 scripts/fetch_ncbi_plants_metadata.py --fetch
python3 scripts/fetch_pubplant_list.py --fetch
python3 scripts/enrich_pubplant_repos.py --workers 10
python3 scripts/reconcile_pubplant_ncbi.py
python3 scripts/download_refseq_annotations.py --workers 6
python3 scripts/extract_genes_proteins.py
python3 scripts/run_compleasm_protein_3.py
python3 scripts/build_literature_index.py
python3 scripts/update_manifest.py
python3 scripts/build_site.py
python3 scripts/package_zenodo.py
```

Validate manifests against OpenLifeAtlas Draft 2020-12 schema:

```bash
uv run /Users/kamouns/Desktop/Antigravissimo/OpenLifeAtlas/scripts/validate.py manifest.json site/manifest.json
```

## License

- Code & build scripts (`scripts/`, `site/`, `.github/`): **MIT**
- Data & curated records (`data/`, `manifest.json`): **CC-BY-4.0**
- Botanical plates (`site/assets/images/`): **Public domain** — see `site/assets/images/CREDITS.json`
