# Heritability, genetic correlation and Genomic SEM with auxiliary traits.
# usage: Rscript 09_genetic_correlation.R STEP [arguments]      STEP: ldsc, sem
args <- commandArgs(TRUE); step <- if (length(args)) args[1] else ""; args <- args[-1]
if (!step %in% c("ldsc", "sem")) stop("unknown step: ", step)

# ---------- ldsc ----------
# h2, rg, bivariate intercepts (GenomicSEM::ldsc). usage: 09_genetic_correlation.R ldsc OUTNAME TRAIT...
if (step == "ldsc") {
  suppressMessages(library(GenomicSEM)); a <- args; o <- a[1]; tr <- a[-1]; k <- length(tr); R <- "/path/to/project/results"; setwd(file.path(R, "mt"))
  ld <- "/path/to/software/1000G_ldscore/eur_w_ld_chr/"
  L <- ldsc(file.path(R, "interim/mt", paste0(tr, ".sumstats.gz")), sample.prev = rep(NA, k), population.prev = rep(NA, k), ld = ld, wld = ld, trait.names = tr, ldsc.log = o, stand = !grepl("_sj$", o))   # Sjogren files: a negative h2 breaks standardisation
  if (is.null(L$V_Stand)) { L$V_Stand <- L$V * NA; L$S_Stand <- L$S * NA }   # negative h2: rg undefined
  saveRDS(L, paste0(o, ".rds")); m <- function(V) { s <- matrix(0, k, k); s[lower.tri(s, TRUE)] <- sqrt(diag(V)); s }; S <- L$S; sV <- m(L$V); sR <- m(L$V_Stand); h <- diag(S)
  write.csv(data.frame(trait = tr, h2 = h, se = diag(sV), z = h / diag(sV), intercept = diag(L$I)), paste0(o, "_h2.csv"), row.names = FALSE)
  r <- which(lower.tri(S), arr.ind = TRUE); rg <- L$S_Stand[r]
  write.csv(data.frame(t1 = tr[r[, 2]], t2 = tr[r[, 1]], rg = rg, rg_se = sR[r], z = rg / sR[r], P = 2 * pnorm(-abs(rg / sR[r])), cov_z = S[r] / sV[r], bi_intercept = L$I[r]), paste0(o, "_rg.csv"), row.names = FALSE); print(read.csv(paste0(o, "_h2.csv"))); print(read.csv(paste0(o, "_rg.csv")))
}

# ---------- sem ----------
# Genomic SEM: NHL regressed on the traits that passed the entry rule (TL, RA). 2 traits -> no common-factor model (rule 13); model is saturated (df=0), so no fit test.
if (step == "sem") {
  suppressMessages(library(GenomicSEM)); setwd("/path/to/project/results/mt"); L <- readRDS("main.rds"); O <- list()
  for (y in c("NHL_EUR_noUKB", "NHL_EUR")) for (m in list(both = "TL + RA", TL = "TL", RA = "RA")) {
    mod <- paste0(y, " ~ ", m, if (m == "TL + RA") "\nTL ~~ RA" else ""); u <- usermodel(L, estimation = "DWLS", model = mod, CFIcalc = TRUE, std.lv = FALSE, imp_cov = FALSE)
    print(mod); print(u$modelfit); r <- as.data.frame(u$results); r[] <- lapply(r, as.character); O[[length(O) + 1]] <- cbind(outcome = y, model = m, r) }
  o <- do.call(rbind, O); print(o); write.csv(o, "genomic_sem.csv", row.names = FALSE)
}
