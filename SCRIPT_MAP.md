# Script map

Which script of the first release (commit `fae975a`) each step comes from. Scripts with a second version in `update47/code/` are merged into one step that uses the final CLL and FL data.

| Step | Earlier script | Note |
|---|---|---|
| `01_qc_harmonise.py reference` | `code/02_ref.py` |  |
| `01_qc_harmonise.py extract` | `code/01_extract.py` |  |
| `01_qc_harmonise.py harmonise` | `code/03_harmonize.py` |  |
| `02_meta_loci.py meta` | `code/05_meta.py` |  |
| `02_meta_loci.py export` | `code/05b_export.py` |  |
| `02_meta_loci.py loci` | `code/08_loci.py` |  |
| `02_meta_loci.py gc_adjust` | `code/12_gc_adjust.py` |  |
| `02_meta_loci.py metal_check` | `code/13_checks.py` | METAL comparison only |
| `03_known_novel_signals.py known_catalog` | `code/00_known_fetch.py` |  |
| `03_known_novel_signals.py known_paper` | `code/00b_known_paper.py` |  |
| `03_known_novel_signals.py known_studies` | `code/30_known_studies.py` |  |
| `03_known_novel_signals.py tier` | `code/31_tier.py` | without the column that repeated the earlier distance-only rule |
| `03_known_novel_signals.py geno_r2` | `code/33_geno_r2.py` |  |
| `03_known_novel_signals.py cojo` | `code/32_cojo.py` |  |
| `03_known_novel_signals.py novelty_fetch` | `code/200_novelty_fetch.py` |  |
| `03_known_novel_signals.py novelty_subtypes` | `code/202_novelty_local.py`, `update47/code/202_novelty_local.py` | new CLL and FL |
| `03_known_novel_signals.py twas_only` | `code/48_twasonly.py` |  |
| `03_known_novel_signals.py subtype_known` | `code/61_sub_known.py`, `update47/code/61_sub_known.py` | new CLL and FL |
| `04_validation_heterogeneity.py internal_replication` | `code/09_validation.py` |  |
| `04_validation_heterogeneity.py plco_read` | `code/130_plco_read.py` |  |
| `04_validation_heterogeneity.py plco_test` | `code/131_plco_test.py` |  |
| `04_validation_heterogeneity.py mrmega` | `code/06_mrmega.py` |  |
| `04_validation_heterogeneity.py mrmega_input` | `code/93_mrmega_input.py` |  |
| `04_validation_heterogeneity.py mrmega_check` | `code/95_mrmega_check.py` |  |
| `05_subtypes.py plco_cll_qc` | `code/250_plco_cll_qc.py` |  |
| `05_subtypes.py cll_meta` | `code/251_cll_meta.py` | also writes `CLL_META.parquet` |
| `05_subtypes.py fl_meta` | `code/255_fl_harmonize.py`, `code/256_fl_meta.py` | FinnGen + Pan-UKB only; comparison with an earlier FL file removed. The two input files are now in `config.py` and go through `01_qc_harmonise.py` |
| `05_subtypes.py asset_input` | `code/10a_asset_input.py`, `update47/code/10a_asset_input.py` | subtype input: new CLL and FL |
| `05_subtypes.py drivers` | `code/10c_drivers.py`, `update47/code/10c_drivers.py` | same code for old and new subtype input |
| `05_subtypes.R rg` | `code/10b_rg.R`, `update47/code/10b_rg.R` | same code for old and new subtype input |
| `05_subtypes.R asset` | `code/10_asset.R`, `update47/code/10_asset.R` | same code for old and new subtype input |
| `06_finemap_annotation.py finemap_input` | `code/50_fm_input.py` |  |
| `06_finemap_annotation.py susiex` | `code/52_susiex.py` |  |
| `06_finemap_annotation.py regulatory` | `code/27_regulatory.py` |  |
| `06_finemap_annotation.py atac_peaks` | `code/46_gse118189.py` |  |
| `06_finemap_annotation.py annotate_credible` | `code/53_annot.py` |  |
| `06_finemap_annotation.py finalise` | `code/54_finalize.py` |  |
| `06_finemap_annotation.py variant_set` | `code/71_varset.py` |  |
| `06_finemap_annotation.py variant_api` | `code/72_api.py` |  |
| `06_finemap_annotation.py variant_api_retry` | `code/72b_retry.py` |  |
| `06_finemap_annotation.py variant_api_norsid` | `code/72c_norsid.py` |  |
| `06_finemap_annotation.py variant_table` | `code/85_varannot.py` |  |
| `06_finemap.R finemap` | `code/51_finemap.R` |  |
| `07_gene_tests_twas.py magma` | `code/14_magma.py` |  |
| `07_gene_tests_twas.py magma_sets` | `code/73_magma_sets.py` |  |
| `07_gene_tests_twas.py twas_input` | `code/40_twas_input.py`, `update47/code/40_twas_input.py` | subtype input: new CLL and FL |
| `07_gene_tests_twas.py twas_collect` | `code/43_twas_collect.py`, `update47/code/43_twas_collect.py` |  |
| `07_gene_tests_twas.py twas_followup` | `code/44_followup.py` |  |
| `07_gene_tests_twas.py subtype_twas` | `code/60_subtypes.py`, `update47/code/60_subtypes.py` | new CLL and FL |
| `08_colocalisation.py eqtl_fetch` | `code/45_eqtl_fetch.py` |  |
| `08_colocalisation.py gwas_regions` | `code/47a_gwas_regions.py` |  |
| `08_colocalisation.py eomes_lbf` | `code/49b_lbf.py` |  |
| `08_colocalisation.py tenk10k_extract` | `code/211_tenk10k_extract.py` |  |
| `08_colocalisation.py tenk10k_prep` | `code/212_tenk10k_prep.py` |  |
| `08_colocalisation.py tenk10k_join` | `code/213_tenk10k_join.py` |  |
| `08_colocalisation.py tenk10k_tables` | `code/216_tenk10k_tables.py` |  |
| `08_colocalisation.R eqtl` | `code/47_coloc.R` |  |
| `08_colocalisation.R tenk10k` | `code/214_tenk10k_coloc.R` |  |
| `08_colocalisation.R eomes_multisignal` | `code/56_bfbf.R` |  |
| `09_pathways_network_heritability.py priority_ora` | `code/86_genes.py` | with `223_ora_tenk10k.py`: TenK10K as single-cell evidence |
| `09_pathways_network_heritability.py string` | `code/237_string_ppi.py` |  |
| `09_pathways_network_heritability.py sldsc_ldscore` | `code/80_sldsc_ld.py` |  |
| `09_pathways_network_heritability.py sldsc` | `code/82b_sldsc_fast.py`, `update47/code/82b_sldsc_fast.py` | new CLL |
| `09_pathways_network_heritability.py aux_traits` | `code/20_traits.py` |  |
| `09_pathways_network_heritability.py aux_ldsc_input` | `code/22_ldsc_input.py` |  |
| `09_genetic_correlation.R ldsc` | `code/23_ldsc.R` |  |
| `09_genetic_correlation.R sem` | `code/25_sem.R` |  |
| `10_autoimmune_mr.py ai_qc` | `code/111_ai_qc.py` |  |
| `10_autoimmune_mr.py ai_ldsc_input` | `code/112_ai_input.py`, `update47/code/112_ai_input.py` | new CLL |
| `10_autoimmune_mr.py ibd_read` | `code/122_ibd_read.py` |  |
| `10_autoimmune_mr.py ibd_ldsc_input` | `code/123_ibd_input.py` |  |
| `10_autoimmune_mr.py ai_tables` | `code/119_ai_tables.py` |  |
| `10_autoimmune_mr.py mr_input` | `code/190_aimr_input.py` |  |
| `10_autoimmune_mr.py mr_instruments` | `code/191_aimr_iv.py` |  |
| `10_autoimmune_mr.py t1d_compare` | `code/201_t1d_compare.py` |  |
| `10_autoimmune_mr.R gsem_ldsc` | `code/115_ai_gsem_ldsc.R` |  |
| `10_autoimmune_mr.R gsem_export` | `code/118_ai_export.R` |  |
| `10_autoimmune_mr.R mr` | `code/192_aimr_mr.R` |  |
| `10_autoimmune_mr.R mr_presso` | `code/193_aimr_presso.R` |  |
| `11_drug_targets.py drug_lookup` | `code/87_drugs.py` |  |
| `11_drug_targets.py target_sources` | `code/231_drug_sources.py` |  |
| `11_drug_targets.py druggable_tier` | `code/232_druggable_tier.py` |  |
| `11_drug_targets.py direction` | `code/235_direction.py` |  |
| `11_drug_targets.py target_sets` | `code/238_v2_sets.py` | without the comparison of two tier versions |
| `11_drug_targets.py lymphoid_targets` | `code/243_lymphoid_per_indication.py` | without the comparison with an earlier definition |
| `11_drug_targets.py target_enrichment` | `code/244_v2b_enrichment.py` | with `266_twas30_enrichment.py`: argument `twas_primary` |
| `run_parallel.sh ai_ldsc` | `code/114_ai_ldsc.sh` | |
| `run_parallel.sh mr_presso` | `code/193b_run.sh` | |
| `run_parallel.sh tenk10k_download` | `code/210_tenk10k_download.sh` | |
| `run_parallel.sh twas` | `code/42_twas_run.sh`, `update47/code/42_twas_run.sh` | |
| `run_parallel.sh coloc` | `code/47_all.sh` | |
| `run_parallel.sh qc` | `code/run_pipeline.sh` | |
| `run_parallel.sh post_meta` | `code/run_post_meta.sh` | |
| `config.py` | `code/config.py`, `update47/code/config.py` | |
| `loci_lib.py` | `code/loci_lib.py`, `code/lift.py`, `update47/code/loci_lib.py` | |
| `ldsc_lib.py` | `code/04_ldsc.py`, `code/253_cll_ldsc.py`, `code/259_fl_ldsc.py` | |
| `traits.py` | trait tables of `code/20_traits.py`, `code/111_ai_qc.py` and `code/112_ai_input.py` | |

## Not carried over

These scripts do not feed the final results.

| Script | Reason |
|---|---|
| `code/113_ai_sign.py` | one-off sign check |
| `code/132_plco_api.py` | one-off look-up |
| `code/133_plco_overlap.py` | one-off overlap check |
| `code/192b_check.R` | one-off check against another package |
| `code/217_tenk10k_verify.py` | one-off file check |
| `code/21_indep.sh` | input of dropped checks only |
| `code/222_cd70_ld.py` | one-off LD look-up |
| `code/233_enrichment.py` | replaced by `target_enrichment` |
| `code/239_chembl_extract.py` | replaced by per-indication phases |
| `code/240_v2_enrichment.py` | replaced by `target_enrichment` |
| `code/241_chembl_lymphoid_ot.py` | replaced by `lymphoid_targets` |
| `code/245_string_perm_draws.py` | draws for a figure |
| `code/252_cll_loci.py` | comparison of old and new CLL data |
| `code/254_cll_compare.py` | comparison of old and new CLL data |
| `code/257_fl_loci.py` | comparison of old and new FL data |
| `code/258_fl_compare.py` | comparison of old and new FL data |
| `code/27b_regbg.py` | not used in the final results |
| `code/41_match.R` | one-off allele check |
| `code/49_eqtl_cs.py` | not used in the final results |
| `code/55_caqtl_gse.py` | not used in the final results |
| `update47/code/115_ai_gsem_ldsc.R`, `115b_gsem_groups.R`, `118_ai_export.R` | CLL-only run; `gsem_ldsc` and `gsem_export` cover all traits including the new CLL |
