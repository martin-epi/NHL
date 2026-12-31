# GenomicSEM::ldsc for CLL_U47 against the 14 diseases, in 3 groups; n.blocks fixed at 211 = the value GenomicSEM chose for the 19-trait run of 115. usage: 115b_gsem_groups.R GROUP
suppressMessages(library(GenomicSEM)); g <- as.integer(commandArgs(TRUE)[1]); U <- "/path/to/project/results/update47/"; D <- paste0(U, "interim/ai/"); setwd(paste0(D, "ldsc")); ld <- "/path/to/software/1000G_ldscore/eur_w_ld_chr/"
tr <- c(list(c("RA","SLE","MS","JIA","SSc"), c("PBC","PSC","VIT","PSO","T1D"), c("GRAVES","HASH","HYPO","MG"))[[g]], "CLL"); k <- length(tr)
L <- ldsc(paste0(D, tr, ".sumstats.gz"), sample.prev = rep(NA, k), population.prev = rep(NA, k), ld = ld, wld = ld, trait.names = tr, ldsc.log = paste0("g211_", g), stand = TRUE, n.blocks = 211)
m <- function(V) { s <- matrix(0, k, k); s[lower.tri(s, TRUE)] <- sqrt(diag(V)); s }; r <- which(lower.tri(L$S, TRUE), arr.ind = TRUE)
write.csv(data.frame(t1 = tr[r[, 2]], t2 = tr[r[, 1]], cov = L$S[r], cov_se = m(L$V)[r], rg = L$S_Stand[r], rg_se = m(L$V_Stand)[r], intercept = L$I[r]), paste0(U, "autoimmune_pilot/gsem_rg_CLL_g", g, ".csv"), row.names = FALSE)
