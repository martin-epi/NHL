# NHL GWAS meta-analysis: analysis code

Code for a multi-ancestry genome-wide association meta-analysis of non-Hodgkin lymphoma (NHL) and its downstream analyses. Only the analysis steps used for the final results are included. The code for quality control and harmonisation is not included; the first step starts from harmonised summary statistics. Input data, results, figures and table-formatting scripts are not part of this repository.

## Layout

All code is in `code/`. Files are numbered in the order of the Methods section. Each file holds the consecutive steps of one module and runs one step per call:

```
python code/01_meta_loci.py meta NHL_ALL
Rscript code/04_subtypes.R rg
bash code/run_parallel.sh ldsc
```

The header of each file lists its steps. The comment above each step gives its input, output and arguments.

| Module | Files | Steps |
|---|---|---|
| 1. Meta-analysis and loci | `01_meta_loci.py` | `meta`, `export`, `loci`, `gc_adjust`, `metal_check` |
| 2. Known and new signals, COJO | `02_known_novel_signals.py` | `known_catalog`, `known_paper`, `known_studies`, `tier`, `geno_r2`, `cojo`, `novelty_fetch`, `novelty_subtypes`, `twas_only`, `subtype_known` |
| 3. Validation and heterogeneity | `03_validation_heterogeneity.py` | `internal_replication`, `plco_read`, `plco_test`, `mrmega`, `mrmega_input`, `mrmega_check` |
| 4. Subtypes | `04_subtypes.py` | `plco_cll_qc`, `cll_meta`, `fl_meta`, `asset_input`, `drivers` |
| | `04_subtypes.R` | `rg`, `asset` |
| 5. Fine-mapping and annotation | `05_finemap_annotation.py` | `finemap_input`, `susiex`, `regulatory`, `atac_peaks`, `annotate_credible`, `finalise`, `variant_set`, `variant_api`, `variant_api_retry`, `variant_api_norsid`, `variant_table` |
| | `05_finemap.R` | `finemap` |
| 6. Gene tests and TWAS | `06_gene_tests_twas.py` | `magma`, `magma_sets`, `twas_input`, `twas_collect`, `twas_followup`, `subtype_twas` |
| 7. Colocalisation | `07_colocalisation.py` | `eqtl_fetch`, `gwas_regions`, `eomes_lbf`, `tenk10k_extract`, `tenk10k_prep`, `tenk10k_join`, `tenk10k_tables` |
| | `07_colocalisation.R` | `eqtl`, `tenk10k`, `eomes_multisignal` |
| 8. Pathways, network and heritability | `08_pathways_network_heritability.py` | `priority_ora`, `string`, `sldsc_ldscore`, `sldsc`, `aux_traits`, `aux_ldsc_input` |
| | `08_genetic_correlation.R` | `ldsc`, `sem` |
| 9. Autoimmune diseases and Mendelian randomization | `09_autoimmune_mr.py` | `ai_qc`, `ai_ldsc_input`, `ibd_read`, `ibd_ldsc_input`, `ai_tables`, `mr_input`, `mr_instruments`, `t1d_compare` |
| | `09_autoimmune_mr.R` | `gsem_ldsc`, `gsem_export`, `mr`, `mr_presso` |
| 10. Drug targets | `10_drug_targets.py` | `drug_lookup`, `target_sources`, `druggable_tier`, `direction`, `target_sets`, `lymphoid_targets`, `target_enrichment` |

Shared files:

- `config.py`: paths, input files, column maps, sample sizes.
- `loci_lib.py`: hg19 to hg38 lift, clumping, locus definition, reported associations.
- `ldsc_lib.py`: LD score regression intercept and heritability. It also runs on its own: `python code/ldsc_lib.py NAME...`.
- `traits.py`: public GWAS of autoimmune diseases and auxiliary traits.
- `run_parallel.sh`: parallel jobs `ldsc`, `post_meta`, `twas`, `coloc`, `ai_ldsc`, `mr_presso`, `tenk10k_download`.

`SCRIPT_MAP.md` lists which earlier script each step comes from.

## Harmonised input

The code for quality control and harmonisation is not in this repository. Prepare harmonised summary statistics (GRCh38) yourself before the first step.

**Summary statistics**: one Parquet file per study, `/path/to/project/results/interim/qc/KEY.parquet`, with these keys:

- NHL: `NHL_MVP_EUR`, `NHL_UKB_EUR`, `NHL_FINNGEN_EUR`, `NHL_MGI_EUR`, `NHL_MVP_AFR`, `NHL_TPMI_EAS`, `NHL_BBJ_EAS`
- Non-follicular and T/NK lymphoma: `NFL_FINNGEN`, `NFL_UKB`, `TNK_FINNGEN`, `TNK_UKB`
- Subtypes: `DLBCL_PUB`, `CLL_PUB`, `MZL_PUB`, `LPLWM_PUB`, `MCL_FINNGEN`, `FL_FINNGEN_R12`, `FL_PANUKB`
- LDSC check only: `CLL_MVP_check`

`config.py` gives the source file, ancestry, cases and controls of each key. `FL_META` and `CLL_META` are written by `04_subtypes.py`.

| Column | Type | Content |
|---|---|---|
| `chr` | integer | chromosome, 1-22 |
| `pos` | integer | position, GRCh38 |
| `a`, `b` | text | the two alleles in alphabetical order (`a` < `b`); `b` is the effect allele |
| `iref` | text | empty string for SNVs; reference allele for indels, `?` if the source file does not give it |
| `af` | number | frequency of `b` |
| `beta`, `se` | number | log odds ratio of `b` and its standard error |
| `nlp` | number | -log10(P) |
| `n` | number | sample size |
| `rsid` | text | 1000 Genomes rsID, null if the variant is not in the panel |
| `raf` | number | frequency of `b` in the matching 1000 Genomes ancestry, or null |
| `pal` | true/false | palindromic SNV (A/T or C/G) |
| `pos_raw` | integer | position in the source file |

The last three columns are read only from `CLL_PUB`. Each combination of `chr`, `pos`, `a`, `b`, `iref` must occur once per file. The files used in the analysis kept variants with minor allele frequency of at least 0.01, imputation INFO of at least 0.6 where given, and a minor allele count of at least 20 in cases. Palindromic SNVs whose strand could not be resolved by allele frequency were removed.

**Reference table**: `/path/to/project/results/ref/ref1kg.parquet`, from the 1000 Genomes phase 3 EUR, EAS and AFR panels. Columns: `chr`, `pos` (GRCh38), `pos37` (GRCh37), `rsid`, `a`, `b` (alphabetical order, one row per variant), `af_EUR`, `af_EAS`, `af_AFR` (frequency of `b`). Most modules read it.

**Genomic inflation of the African-ancestry cohort**: `/path/to/project/results/qc/NHL_MVP_AFR.json` with the field `lambda_GC_p` (median chi-square from P divided by 0.4549). `gc_adjust` uses it because LDSC is not run for this cohort.

## Running order

Step 1 needs the harmonised summary statistics described under "Harmonised input". Run the modules in numerical order, with these exceptions. `sh`, `.py` and `.R` mark the file type of the step.

1. `run_parallel.sh ldsc`: LDSC of every harmonised input file. Then `known_catalog` and `known_paper` (module 2), which locus annotation needs.
2. `meta` (module 1) for `NHL_ALL`, `NFL` and `TNK`; `mrmega` (module 3); `plco_cll_qc`, `cll_meta` and `fl_meta` (module 4).
3. `run_parallel.sh post_meta`: loci, internal replication, export, LDSC of the meta-analyses and `asset_input sumstats`. Then `gc_adjust` and `metal_check`.
4. Rest of module 2: `known_studies`, `tier`, `geno_r2`, `tier` again, `cojo`, `novelty_fetch`, `novelty_subtypes`. Rest of module 3.
5. Module 4: `rg` (.R), `asset_input loci`, `asset 1 1` (.R), `drivers`.
6. Module 5: `finemap_input`, `finemap` (.R), `susiex`, `atac_peaks`, `regulatory`, `annotate_credible`, `finalise`, then the `variant_*` steps in the order listed.
7. Module 6: `magma`, `magma_sets`, `twas_input`, `run_parallel.sh twas`, `twas_collect`, `twas_followup`, `subtype_twas`. Then `twas_only` and `subtype_known` of module 2.
8. Module 7: `eqtl_fetch`, `gwas_regions`, `run_parallel.sh coloc`, `eomes_lbf`, `eomes_multisignal` (.R). For TenK10K: `run_parallel.sh tenk10k_download`, `tenk10k_extract`, `tenk10k_prep`, `tenk10k_join`, `tenk10k` (.R), `tenk10k_tables`.
9. Module 8: `priority_ora`, `string`; `sldsc_ldscore peaks`, `sldsc_ldscore 1 ... 22`, `sldsc`; `aux_traits`, `aux_ldsc_input`, `ldsc` (.R), `sem` (.R).
10. Module 9: `ai_qc`, `ai_ldsc_input`, `ibd_read`, `ibd_ldsc_input`, `run_parallel.sh ai_ldsc`, `gsem_ldsc` (.R), `gsem_export` (.R), `ai_tables`; `mr_input`, `mr_instruments`, `mr` (.R), `run_parallel.sh mr_presso`, `t1d_compare`. RA and SLE come from `aux_traits` in module 8.
11. Module 10 in the order listed. Run `target_enrichment` once without an argument (MAGMA results) and once with `twas_primary` (TWAS results).

"Rule N" in comments refers to the internal analysis plan. Some output labels are in Chinese.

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

Place `code/` in `/path/to/project/results/` and run the files from inside `code/`, because some steps use relative paths such as `../interim`. The analyses were run on Windows, so some calls use `.exe` names or WSL.

## Input data to obtain

- NHL summary statistics: MVP (GCST90477247, GCST90477246), Pan-UK Biobank, FinnGen, MGI, TPMI and BBJ (hum0197.v16).
- Subtype summary statistics: GCST90624738 (CLL), GCST90624739 (DLBCL), GCST90624744 (LPL/WM), GCST90624748 (MZL), PLCO (CLL and B-cell NHL), FinnGen (FL, MCL, T/NK, non-follicular) and Pan-UK Biobank (FL, T/NK, non-follicular); MVP CLL (GCST90475613) for checks.
- Public GWAS of autoimmune diseases and auxiliary traits: see `traits.py` and steps `ibd_read` and `mr_input`.
- 1000 Genomes phase 3 panels, LD scores and the hg19-to-hg38 chain file.
- FUSION GTEx v8 weights and LD reference; eQTL Catalogue; TenK10K (Zenodo 18221260).
- ENCODE cCREs and DNase peaks, GSE118189, Roadmap chromatin states, Human Protein Atlas and MSigDB.
- DGIdb, Drug Repurposing Hub, Therapeutic Target Database, Open Targets 26.12 and STRING v12.5.

Access to each dataset is subject to the terms of its provider.

Some steps read small tables that come from table-preparation steps not included here: `gene_priority_master.tsv`, `eqtl_coloc_all.tsv.gz`, `eqtl_coloc_hits.tsv`, `twas_NHL_EUR_significant.tsv`, `regions_loci.tsv`, files ending in `_submission.tsv`, and the gene lists `ens2sym.tsv` and `ensembl_genes.tsv`.

## Software

Python 3.13.7: numpy 2.3.2, pandas 2.3.1, scipy 1.16.1, duckdb 1.5.6, pyarrow 24.0.0, openpyxl 3.1.5.

R 4.4.2: GenomicSEM 0.0.5, ASSET 2.24.0, coloc 5.2.3, susieR 0.14.2, MRPRESSO 1.0, data.table 1.18.4, arrow 23.0.1.2, plink2R 1.1.

Other tools: PLINK 1.90b7, MAGMA 1.10, GCTA 1.94.1, MR-MEGA 0.2, LDSC 1.0.1 (Python 3 port). METAL, FUSION and SuSiEx were also used; their local copies carry no clear version number.
