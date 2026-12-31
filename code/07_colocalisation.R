# Colocalisation with coloc: eQTL Catalogue, TenK10K, multi-signal EOMES.
# usage: Rscript 07_colocalisation.R STEP [arguments]      STEP: eqtl, tenk10k, eomes_multisignal
args <- commandArgs(TRUE); step <- if (length(args)) args[1] else ""; args <- args[-1]
if (!step %in% c("eqtl", "tenk10k", "eomes_multisignal")) stop("unknown step: ", step)

# ---------- eqtl ----------
# coloc.abf NHL_EUR x eQTL Catalogue. usage: 07_colocalisation.R eqtl regions.tsv gwas.tsv.gz OUT DATASET[,..]
if (step == "eqtl") {
  .libPaths(c("/path/to/project/results/Rlib", .libPaths())); suppressMessages({library(data.table); library(coloc)}); setDTthreads(2)
  a0 <- args; E <- "/path/to/project/external/eQTL_Catalogue/regions"; L <- fread(a0[1]); W <- fread(a0[2]); W[, key := paste(pos, pmin(a, b), pmax(a, b))]; o <- list()
  for (q in strsplit(a0[4], ",")[[1]]) for (i in seq_len(nrow(L))) { f <- file.path(E, sprintf("%s.%s.tsv.gz", q, L$region[i])); if (!file.exists(f)) stop("missing ", f)
    e <- fread(f, colClasses = c(rsid = "character")); if (!nrow(e)) next; e <- unique(e, by = c("molecular_trait_id", "variant"))[is.finite(beta) & is.finite(se) & se > 0 & maf > .01]; e[, key := paste(position, pmin(ref, alt), pmax(ref, alt))]; g <- W[region == L$region[i]]; m <- merge(e, g[, .(key, a, b, gb = beta, gs = se, gnlp = nlp, rs = rsid, gaf = af)], by = "key")
    for (t in unique(m$molecular_trait_id)) { x <- m[molecular_trait_id == t]; if (nrow(x) < 50) next; x <- unique(x, by = "key"); n <- round(median(x$an) / 2)
      r <- tryCatch(suppressWarnings({ capture.output(z <- coloc.abf(list(beta = x$gb, varbeta = x$gs^2, snp = x$key, type = "cc", s = 14823 / (14823 + 1279251)), list(beta = x$beta, varbeta = x$se^2, snp = x$key, type = "quant", N = n, MAF = x$maf), p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)); z }), error = function(e) NULL); if (is.null(r)) next
      p5 <- coloc:::combine.abf(r$results$lABF.df1, r$results$lABF.df2, 1e-4, 1e-4, 5e-6, quiet = TRUE); h <- x[match(r$results$snp[which.max(r$results$SNP.PP.H4)], key)]; k <- x[which.min(pvalue)]; gt <- x[which.max(gnlp)]; sg <- function(v) if (v$alt == v$b) sign(v$beta * v$gb) else -sign(v$beta * v$gb)
      o[[length(o) + 1]] <- data.table(dataset = q, region = L$region[i], gene_id = x$gene_id[1], trait = t, n_eqtl = n, nsnp = nrow(x), PP0 = r$summary[2], PP1 = r$summary[3], PP2 = r$summary[4], PP3 = r$summary[5], PP4 = r$summary[6], PP3_p5e6 = p5[4], PP4_p5e6 = p5[5], min_p_eqtl = k$pvalue, top_eqtl = k$rsid, gwas_p_at_top_eqtl = 10^-k$gnlp, min_p_gwas = 10^-gt$gnlp, top_gwas = gt$rs, eqtl_p_at_top_gwas = gt$pvalue, best_shared_snp = h$rs, best_shared_pp = max(r$results$SNP.PP.H4), direction = sg(h)) } }
  fwrite(rbindlist(o), a0[3], sep = "\t"); cat("done", a0[4], length(o), "\n")
}

# ---------- tenk10k ----------
# coloc.abf NHL_EUR x TenK10K (SAIGE-QTL Poisson log-count beta; type quant with beta, varbeta, N and MAF, sdY estimated by coloc). usage: 07_colocalisation.R tenk10k CELLTYPE [regions,comma]
if (step == "tenk10k") {
  .libPaths(c("/path/to/project/results/Rlib", .libPaths())); suppressMessages({library(data.table); library(coloc)}); setDTthreads(1)
  a <- args; D <- "/path/to/project/results/interim/tenk10k"; J <- fread(cmd = NULL, file = file.path(D, sprintf("join_%s.tsv.gz", a[1]))); if (length(a) > 1) J <- J[region %in% strsplit(a[2], ",")[[1]]]; o <- list(); s0 <- 14823 / (14823 + 1279251)
  ab <- function(x, e) { r <- NULL; capture.output(r <- suppressWarnings(tryCatch(coloc.abf(list(beta = x$gb_alt, varbeta = x$gs^2, snp = x$k, type = "cc", s = s0), e, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5), error = function(z) NULL))); r }
  for (g in split(J, by = c("region", "gene"))) { n <- nrow(g); if (n < 50) { o[[length(o) + 1]] <- data.table(celltype = a[1], region = g$region[1], gene_id = g$gene[1], N = g$N[1], nsnp = n, note = "<50"); next }
    N <- round(median(g$N)); q <- list(beta = g$BETA, varbeta = g$SE^2, snp = g$k, type = "quant", N = N, MAF = g$maf); r <- ab(g, q); if (is.null(r)) { o[[length(o) + 1]] <- data.table(celltype = a[1], region = g$region[1], gene_id = g$gene[1], N = N, nsnp = n, note = "coloc error"); next }
    p5 <- coloc:::combine.abf(r$results$lABF.df1, r$results$lABF.df2, 1e-4, 1e-4, 5e-6, quiet = TRUE); r2 <- ab(g, list(pvalues = pmax(g$p.value, 1e-300), snp = g$k, type = "quant", N = N, MAF = g$maf)); r3 <- ab(g, c(q, sdY = 1)); v4 <- function(z) if (is.null(z)) NA_real_ else unname(z$summary[6])
    h <- g[match(r$results$snp[which.max(r$results$SNP.PP.H4)], k)]; e <- g[which.max(abs(BETA / SE))]; t <- g[which.max(gnlp)]
    o[[length(o) + 1]] <- data.table(celltype = a[1], region = g$region[1], gene_id = g$gene[1], N = N, nsnp = n, PP0 = r$summary[2], PP1 = r$summary[3], PP2 = r$summary[4], PP3 = r$summary[5], PP4 = r$summary[6], PP3_p5e6 = p5[4], PP4_p5e6 = p5[5], PP4_pvalue_input = v4(r2), PP4_sdY1 = v4(r3), sdY_est = suppressWarnings(coloc:::sdY.est(g$SE^2, g$maf, N)),
      min_p_eqtl = e$p.value, top_eqtl = e$rsid, gwas_p_at_top_eqtl = 10^-e$gnlp, min_p_gwas = 10^-t$gnlp, top_gwas = t$rsid, eqtl_p_at_top_gwas = t$p.value, best_shared_snp = h$rsid, best_shared_pp = max(r$results$SNP.PP.H4), eqtl_beta_at_best = h$BETA, direction = sign(h$BETA * h$gb_alt), covers_lead = max(g$cov_lead), covers_EUR_lead = max(g$cov_EUR_lead), source = g$source[1], note = "") }
  fwrite(rbindlist(o, fill = TRUE), file.path(D, sprintf("coloc_%s.tsv", a[1])), sep = "\t"); cat("done", a[1], length(o), "\n")
}

# ---------- eomes_multisignal ----------
# EOMES multi-signal coloc: NHL_EUR SuSiE (1000G EUR LD) x official eQTL SuSiE lbf (EOMES). usage: 07_colocalisation.R eomes_multisignal
if (step == "eomes_multisignal") {
  .libPaths(c("/path/to/project/results/Rlib", .libPaths())); suppressMessages({library(data.table); library(susieR); library(plink2R); library(arrow); library(coloc)}); setDTthreads(2)
  O <- "/path/to/project/results/interim/finemap"; L <- fread(file.path(O, "loci.tsv")); r <- L[locus %like% "^EOMES"]; V <- rbindlist(lapply(Sys.glob(file.path(O, "variants_*.tsv.gz")), fread)); V <- V[locus == r$locus & in_panel == TRUE]
  g <- read_plink(file.path(O, "eur38"), impute = "avg"); bm <- as.data.table(g$bim); bm[, k := paste(V1, V4, pmin(V5, V6), pmax(V5, V6))]; V[, k := paste(chr, pos, a, b)]; V <- V[k %in% bm$k]; j <- match(V$k, bm$k); X <- g$bed[, j]; fl <- bm$V5[j] != V$b; X[, fl] <- 2 - X[, fl]; X <- scale(X); ok <- apply(X, 2, function(x) all(is.finite(x))); V <- V[ok]; R <- cor(X[, ok])
  f <- susie_rss(z = V$z, R = R, n = max(V$neff), L = 10, estimate_residual_variance = FALSE, min_abs_corr = .5); cat("CS", lengths(f$sets$cs), "\n"); w <- f$sets$cs_index; A <- f$lbf_variable[w, , drop = FALSE]; colnames(A) <- V$k; res <- list()
  for (q in c("QTD000110", "QTD000539")) { z <- fread(cmd = NULL, file = file.path("/path/to/project/external/eQTL_Catalogue/credible_sets", paste0(q, ".EOMES.lbf.tsv.gz"))); s <- tstrsplit(sub("^chr", "", z$variant), "_"); z[, k := paste(s[[1]], s[[2]], pmin(s[[3]], s[[4]]), pmax(s[[3]], s[[4]]))]; z <- unique(z, by = "k"); m <- intersect(colnames(A), z$k); B <- t(as.matrix(z[match(m, k), paste0("lbf_variable", 1:10), with = FALSE])); colnames(B) <- m; keep <- apply(B, 1, max) > 3; B <- B[keep, , drop = FALSE]; cat(q, "shared", length(m), "eQTL signals", which(keep), "\n")
    for (p in c(1e-5, 5e-6)) { h <- coloc.bf_bf(A[, m, drop = FALSE], B, p1 = 1e-4, p2 = 1e-4, p12 = p)$summary; res[[length(res) + 1]] <- cbind(dataset = q, p12 = p, as.data.table(h)) } }
  o <- rbindlist(res, fill = TRUE); o[, gwas_top := V$rsid[match(hit1, V$k)]]; o[, eqtl_top := V$rsid[match(hit2, V$k)]]; print(o); fwrite(o, "/path/to/project/results/twas/eomes_multisignal_coloc.tsv", sep = "\t")
}
