# ASSET (Bhattacharjee 2012) on 7 lymphoma subtypes, one- and two-sided, correcting for shared controls/cohorts.
# Input: results/interim/asset_input.tsv.gz (built by 10a_asset_input.py; common effect allele, GRCh38). usage: Rscript 10_asset.R chunk nchunk
suppressMessages({library(ASSET); library(data.table)})
a <- commandArgs(TRUE); i_ <- as.integer(a[1]); nch_ <- as.integer(a[2])
R <- "/path/to/project/results/update47"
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
