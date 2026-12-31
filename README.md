# NHL GWAS meta-analysis: analysis code

Code for a multi-ancestry genome-wide association meta-analysis of non-Hodgkin lymphoma (NHL) and its downstream analyses. Only the analysis steps are included. Input data, results, figures and table-formatting scripts are not part of this repository.

## Layout

- `code/`: main pipeline. Files are numbered roughly in running order.
- `update47/code/`: the subtype steps rerun with the updated CLL and FL data. Files have the same names as the originals in `code/`.

Shared modules in `code/`: `config.py` (paths, input files, column maps, sample sizes), `loci_lib.py` (clumping and locus definition), `lift.py` (hg19 to hg38).

## Paths

All paths are placeholders. Replace them before running:

| Placeholder | Content |
|---|---|
| `/path/to/project` | project root; input files sit below it as listed in `config.py` |
| `/path/to/software` | external tools and reference panels |
| `/path/to/public_gwas` | public GWAS files of other traits |
| `/path/to/roadmap` | Roadmap chromatin-state files |
| `/path/to/msigdb_for_magma` | MSigDB gene sets in MAGMA format |
| `/path/to/R/library` | R library |

Place `code/` and `update47/` in `/path/to/project/results/` and run each script from its own folder, because the scripts use relative paths such as `../interim`. The analyses were run on Windows, so some calls use `.exe` names or WSL.

## Steps

| Step | Scripts |
|---|---|
| Reported loci | `00_known_fetch.py`, `00b_known_paper.py` |
| Extraction, reference, harmonisation and QC | `01`-`03` (`run_pipeline.sh`) |
| LDSC intercept and heritability | `04_ldsc.py` |
| Fixed-effect meta-analysis, leave-one-out and split analyses | `05_meta.py`, `05b_export.py` |
| Ancestry-aware meta-regression and comparison with MR-MEGA | `06_mrmega.py`, `93_mrmega_input.py`, `95_mrmega_check.py` |
| Loci, heterogeneity, random effects, internal replication | `08_loci.py`, `09_validation.py` (`run_post_meta.sh`), `12_gc_adjust.py`, `13_checks.py` |
| Subtype analysis (ASSET, genetic correlation) | `10a`, `10b`, `10_asset.R`, `10c` |
| MAGMA gene and gene-set tests | `14_magma.py`, `73_magma_sets.py` |
| Genetic correlation with auxiliary traits, Genomic SEM | `20`-`23`, `25_sem.R` |
| Regulatory overlap | `27_regulatory.py`, `27b_regbg.py`, `46_gse118189.py`, `55_caqtl_gse.py` |
| Known or new signals by LD; COJO | `30`-`33`, `200_novelty_fetch.py`, `202_novelty_local.py` |
| TWAS (FUSION) and follow-up | `40`-`44`, `48_twasonly.py`, `60_subtypes.py`, `61_sub_known.py` |
| eQTL colocalisation (eQTL Catalogue) | `45_eqtl_fetch.py`, `47a`, `47_coloc.R`, `47_all.sh`, `49`, `49b` |
| Fine-mapping (ABF, SuSiE, SuSiEx) and multi-signal colocalisation | `50`-`54`, `56_bfbf.R` |
| Variant annotation | `71`, `72`, `72b`, `72c`, `85_varannot.py` |
| Stratified LDSC | `80_sldsc_ld.py`, `82b_sldsc_fast.py` |
| Gene selection, over-representation analysis | `86_genes.py`, `223_ora_tenk10k.py` |
| Genetic correlation with autoimmune diseases | `111`-`115`, `118`, `119`, `122`, `123` |
| Comparison with PLCO | `130`-`133` |
| Bidirectional Mendelian randomization | `190`-`193`, `201_t1d_compare.py` |
| Single-cell eQTL colocalisation (TenK10K) | `210`-`217`, `222_cd70_ld.py` |
| Drug targets | `87_drugs.py`, `231`-`244`, `266_twas30_enrichment.py` |
| STRING interaction enrichment | `237_string_ppi.py`, `245_string_perm_draws.py` |
| CLL with PLCO added; FL from FinnGen and Pan-UKB | `250`-`259`, then `update47/code/` |

Numbers follow the order in which scripts were written. Some later scripts provide inputs for earlier ones; the docstring at the top of each script states its inputs, outputs and usage. "Rule N" in comments refers to the internal analysis plan. Some output labels are in Chinese.

A few inputs come from table-preparation steps that are not included, for example files ending in `_submission.tsv`.

## Software

Python 3.13.7: numpy 2.3.2, pandas 2.3.1, scipy 1.16.1, duckdb 1.5.6, pyarrow 24.0.0, openpyxl 3.1.5.

R 4.4.2: GenomicSEM 0.0.5, ASSET 2.24.0, coloc 5.2.3, susieR 0.14.2, TwoSampleMR 0.6.8, MRPRESSO 1.0, data.table 1.18.4, arrow 23.0.1.2, plink2R 1.1.

Other tools: PLINK 1.90b7, MAGMA 1.10, GCTA 1.94.1, MR-MEGA 0.2, LDSC 1.0.1 (Python 3 port). METAL, FUSION and SuSiEx were also used; their local copies carry no clear version number.

## Input data to obtain

- NHL summary statistics: MVP (GCST90477247, GCST90477246), Pan-UK Biobank, FinnGen, MGI, TPMI and BBJ (hum0197.v16).
- Subtype summary statistics: GCST90624738, GCST90624739, GCST90624741, GCST90624744, GCST90624748, FinnGen, Pan-UK Biobank and PLCO.
- Public GWAS of autoimmune diseases and auxiliary traits (`20_traits.py`, `111_ai_qc.py`, `122_ibd_read.py`, `190_aimr_input.py`).
- 1000 Genomes phase 3 panels, LD scores and the hg19-to-hg38 chain file.
- FUSION GTEx v8 weights and LD reference; eQTL Catalogue; TenK10K (Zenodo 18221260).
- ENCODE cCREs and DNase peaks, GSE118189, Roadmap chromatin states, Human Protein Atlas and MSigDB.
- DGIdb, Drug Repurposing Hub, Therapeutic Target Database, Open Targets 26.12, ChEMBL 37 and STRING v12.5.

Access to each dataset is subject to the terms of its provider.
