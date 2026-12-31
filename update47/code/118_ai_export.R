# export of the GenomicSEM matrices as in 118_ai_export.R, main analysis with the new CLL only
D <- "/path/to/project/results/update47/"; L <- readRDS(paste0(D, "interim/ai/ldsc/gsem.rds")); k <- length(L$traits); m <- function(V) { s <- matrix(0, k, k); s[lower.tri(s, TRUE)] <- sqrt(diag(V)); s }; r <- which(lower.tri(L$S, TRUE), arr.ind = TRUE)
write.csv(data.frame(t1 = L$traits[r[, 2]], t2 = L$traits[r[, 1]], cov = L$S[r], cov_se = m(L$V)[r], rg = L$S_Stand[r], rg_se = m(L$V_Stand)[r], intercept = L$I[r]), paste0(D, "autoimmune_pilot/gsem_rg_CLL.csv"), row.names = FALSE)
