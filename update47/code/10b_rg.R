# LDSC h2 / rg / intercept matrix across the 7 subtypes (GenomicSEM::ldsc, 1000G EUR scores, HapMap3, MHC excluded)
suppressMessages(library(GenomicSEM)); R <- "/path/to/project/results/update47"; setwd(file.path(R, "asset"))
tr <- read.delim("traits.tsv")$trait; ld <- "/path/to/software/1000G_ldscore/eur_w_ld_chr/"
o <- ldsc(file.path(R, "interim/asset", paste0(tr, ".sumstats.gz")), sample.prev = rep(NA, 7), population.prev = rep(NA, 7), ld = ld, wld = ld, trait.names = tr, ldsc.log = "ldsc_subtypes")
I <- o$I; dimnames(I) <- list(tr, tr); write.csv(I, "ldsc_intercept_matrix.csv")
k <- length(tr); se <- matrix(0, k, k); se[lower.tri(se, TRUE)] <- sqrt(diag(o$V)); h2 <- diag(o$S)
write.csv(data.frame(trait = tr, h2_obs_Neff = h2, se = diag(se), z = h2 / diag(se), intercept = diag(I)), "ldsc_h2.csv", row.names = FALSE)
r <- which(lower.tri(se), arr.ind = TRUE); suppressWarnings(write.csv(data.frame(t1 = tr[r[, 2]], t2 = tr[r[, 1]], covg = o$S[r], se = se[r], z = o$S[r] / se[r], rg = o$S[r] / sqrt(h2[r[, 1]] * h2[r[, 2]]), intercept = I[r]), "ldsc_rg.csv", row.names = FALSE))
C <- I / sqrt(diag(I) %o% diag(I)); diag(C) <- 1; write.csv(C, "overlap_cor.csv"); print(round(C, 3)); print(read.csv("ldsc_h2.csv")); print(read.csv("ldsc_rg.csv"))
