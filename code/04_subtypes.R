# Cross-subtype LDSC (GenomicSEM) and ASSET.
# usage: Rscript 04_subtypes.R STEP [arguments]      STEP: rg, asset
args <- commandArgs(TRUE); step <- if (length(args)) args[1] else ""; args <- args[-1]
if (!step %in% c("rg", "asset")) stop("unknown step: ", step)

# ---------- rg ----------
# LDSC h2 / rg / intercept matrix across the 7 subtypes (GenomicSEM::ldsc, 1000G EUR scores, HapMap3, MHC excluded)
if (step == "rg") {
  suppressMessages(library(GenomicSEM)); R <- "/path/to/project/results"; setwd(file.path(R, "asset"))
  tr <- read.delim("traits.tsv")$trait; ld <- "/path/to/software/1000G_ldscore/eur_w_ld_chr/"
  o <- ldsc(file.path(R, "interim/asset", paste0(tr, ".sumstats.gz")), sample.prev = rep(NA, 7), population.prev = rep(NA, 7), ld = ld, wld = ld, trait.names = tr, ldsc.log = "ldsc_subtypes")
  I <- o$I; dimnames(I) <- list(tr, tr); write.csv(I, "ldsc_intercept_matrix.csv")
  k <- length(tr); se <- matrix(0, k, k); se[lower.tri(se, TRUE)] <- sqrt(diag(o$V)); h2 <- diag(o$S)
  write.csv(data.frame(trait = tr, h2_obs_Neff = h2, se = diag(se), z = h2 / diag(se), intercept = diag(I)), "ldsc_h2.csv", row.names = FALSE)
  r <- which(lower.tri(se), arr.ind = TRUE); suppressWarnings(write.csv(data.frame(t1 = tr[r[, 2]], t2 = tr[r[, 1]], covg = o$S[r], se = se[r], z = o$S[r] / se[r], rg = o$S[r] / sqrt(h2[r[, 1]] * h2[r[, 2]]), intercept = I[r]), "ldsc_rg.csv", row.names = FALSE))
  C <- I / sqrt(diag(I) %o% diag(I)); diag(C) <- 1; write.csv(C, "overlap_cor.csv"); print(round(C, 3)); print(read.csv("ldsc_h2.csv")); print(read.csv("ldsc_rg.csv"))
}

# ---------- asset ----------
# ASSET (Bhattacharjee 2012) on 7 lymphoma subtypes, one- and two-sided, correcting for shared controls/cohorts.
# Input: results/interim/asset_input.tsv.gz (built by 04_subtypes.py asset_input; common effect allele, GRCh38). usage: Rscript 04_subtypes.R asset chunk nchunk
if (step == "asset") {
  suppressMessages({library(ASSET); library(data.table)})
  a <- args; i_ <- as.integer(a[1]); nch_ <- as.integer(a[2])
  R <- "/path/to/project/results"
  d <- fread(cmd = NULL, file = file.path(R, "interim/asset_input.tsv.gz")); d <- d[(seq_len(.N) - 1L) %% nch_ == i_ - 1L]
  C <- as.matrix(read.csv(file.path(R, "asset/overlap_cor.csv"), row.names = 1)); tr <- colnames(C)
  info <- fread(file.path(R, "asset/traits.tsv")); info[, `:=`(ncase = as.numeric(ncase), ncntl = as.numeric(ncntl))] ; stopifnot(all(info$trait == tr))
  B <- as.matrix(d[, paste0("beta_", tr), with = FALSE]); S <- as.matrix(d[, paste0("se_", tr), with = FALSE])
  out <- vector("list", nrow(d))
  for (j in seq_len(nrow(d))) {
    k <- which(is.finite(B[j, ])); if (length(k) < 2) next
    r <- tryCatch(h.traits(d$id[j], tr[k], matrix(B[j, k], 1), matrix(S[j, k], 1), ncase = info$ncase[k], ncntl = info$ncntl[k], cor = C[k, k], cor.numr = FALSE, side = 2, meta = TRUE), error = function(e) {message(d$id[j], " ", conditionMessage(e)); NULL})
    if (is.null(r)) next
    o <- r$Subset.1sided; w <- r$Subset.2sided; ph <- function(m) paste(tr[k][as.logical(m)], collapse = ";")
    # side=2: the 1-sided (same-direction) subset search maximises |Z| over both tails, i.e. a two-tailed P
    out[[j]] <- data.table(id = d$id[j], P_meta = r$Meta$pval, P_1sided = o$pval, beta_1sided = o$beta, traits_1sided = ph(o$pheno),
      P_2sided = w$pval, P_2s_pos = w$pval.1, P_2s_neg = w$pval.2, traits_pos = ph(w$pheno.1), traits_neg = ph(w$pheno.2))
  }
  fwrite(rbindlist(out), file.path(R, sprintf("asset/asset_loci_%02d.tsv", i_)), sep = "\t")
  cat("chunk", i_, "rows", nrow(d), "\n")
}
