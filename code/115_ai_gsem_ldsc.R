# multivariable LDSC (GenomicSEM::ldsc) for all traits. usage: 115_ai_gsem_ldsc.R SUFFIX
suppressMessages(library(GenomicSEM)); x <- commandArgs(TRUE); x <- if (length(x)) x[1] else ""; D <- "/path/to/project/results/interim/ai/"; setwd(paste0(D, "ldsc")); ld <- "/path/to/software/1000G_ldscore/eur_w_ld_chr/"
tr <- c("RA","SLE","MS","JIA","SSc","PBC","PSC","VIT","PSO","T1D","GRAVES","HASH","HYPO","MG","NHL_EUR","NHL_noUKB","NHL_noFIN","NHL_US","CLL"); k <- length(tr)
L <- ldsc(paste0(D, tr, x, ".sumstats.gz"), sample.prev = rep(NA, k), population.prev = rep(NA, k), ld = ld, wld = ld, trait.names = tr, ldsc.log = paste0("gsem", x), stand = TRUE); L$traits <- tr; saveRDS(L, paste0("gsem", x, ".rds")); print(diag(L$S)); print(diag(L$I))
