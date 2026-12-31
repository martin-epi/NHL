# Genetic correlation with autoimmune diseases (GenomicSEM) and Mendelian randomization.
# usage: Rscript 09_autoimmune_mr.R STEP [arguments]      STEP: gsem_ldsc, gsem_export, mr, mr_presso
args <- commandArgs(TRUE); step <- if (length(args)) args[1] else ""; args <- args[-1]
if (!step %in% c("gsem_ldsc", "gsem_export", "mr", "mr_presso")) stop("unknown step: ", step)

# ---------- gsem_ldsc ----------
# multivariable LDSC (GenomicSEM::ldsc) for all traits. usage: 09_autoimmune_mr.R gsem_ldsc SUFFIX
if (step == "gsem_ldsc") {
  suppressMessages(library(GenomicSEM)); x <- args; x <- if (length(x)) x[1] else ""; D <- "/path/to/project/results/interim/ai/"; setwd(paste0(D, "ldsc")); ld <- "/path/to/software/1000G_ldscore/eur_w_ld_chr/"
  tr <- c("RA","SLE","MS","JIA","SSc","PBC","PSC","VIT","PSO","T1D","GRAVES","HASH","HYPO","MG","NHL_EUR","NHL_noUKB","NHL_noFIN","NHL_US","CLL"); k <- length(tr)
  L <- ldsc(paste0(D, tr, x, ".sumstats.gz"), sample.prev = rep(NA, k), population.prev = rep(NA, k), ld = ld, wld = ld, trait.names = tr, ldsc.log = paste0("gsem", x), stand = TRUE); L$traits <- tr; saveRDS(L, paste0("gsem", x, ".rds")); print(diag(L$S)); print(diag(L$I))
}

# ---------- gsem_export ----------
# export the GenomicSEM S matrices (rg, SE, intercepts) to csv
if (step == "gsem_export") {
  D <- "/path/to/project/results/"; for (x in c("", "_x4", "_x13")) { L <- readRDS(paste0(D, "interim/ai/ldsc/gsem", x, ".rds")); k <- length(L$traits); m <- function(V) { s <- matrix(0, k, k); s[lower.tri(s, TRUE)] <- sqrt(diag(V)); s }; r <- which(lower.tri(L$S, TRUE), arr.ind = TRUE)
   write.csv(data.frame(t1 = L$traits[r[, 2]], t2 = L$traits[r[, 1]], cov = L$S[r], cov_se = m(L$V)[r], rg = L$S_Stand[r], rg_se = m(L$V_Stand)[r], intercept = L$I[r]), paste0(D, "autoimmune_pilot/gsem_rg", x, ".csv"), row.names = FALSE) }
}

# ---------- mr ----------
# (rules 126-128, 130): IVW-MRE, weighted median, Egger, Q, Steiger, leave-one-SNP-out, leave-one-cohort-out. Reads autoimmune_mr/instruments.tsv
if (step == "mr") {
  suppressPackageStartupMessages(library(data.table)); O <- Sys.getenv("AIMR_OUT", "../autoimmune_mr"); A <- fread(file.path(O, "instruments.tsv"), na.strings = c("", "NA")); setnames(A, "by", "yb"); A <- A[status == "used"]
  ivw <- function(bx, by, sy) { r <- by/bx; w <- (bx/sy)^2; n <- length(r); b <- sum(w*r)/sum(w); Q <- sum(w*(r-b)^2); phi <- if (n > 1) max(1, Q/(n-1)) else 1; se <- sqrt(phi/sum(w)); list(b = b, se = se, p = 2*pnorm(-abs(b/se)), Q = Q, Qp = if (n > 1) pchisq(Q, n-1, lower.tail = FALSE) else NA_real_, phi = phi) }
  wm <- function(b, w) { o <- order(b); b <- b[o]; w <- w[o]/sum(w); s <- cumsum(w) - .5*w; if (s[1] >= .5) return(b[1]); k <- max(which(s < .5)); if (k == length(b)) return(b[k]); b[k] + (b[k+1]-b[k])*(.5-s[k])/(s[k+1]-s[k]) }
  egger <- function(bx, by, sy) { n <- length(bx); g <- sign(bx); f <- summary(lm(I(by*g) ~ abs(bx), weights = 1/sy^2)); k <- min(1, f$sigma); co <- f$coef; se <- co[,2]/k; list(int = co[1,1], int_se = se[[1]], int_p = 2*pt(-abs(co[1,1]/se[[1]]), n-2), b = co[2,1], se = se[[2]], p = 2*pt(-abs(co[2,1]/se[[2]]), n-2)) }
  R <- list(); LS <- list(); LC <- list()
  for (k in split(A, by = c("direction", "disease", "version"))) { id <- k[1, .(direction, disease, version, role)]; n <- nrow(k); m <- ivw(k$bx, k$yb, k$sy); cs <- 2.8016*m$se; zx2 <- (k$bx/k$sx)^2; zy2 <- (k$yb/k$sy)^2; rx <- zx2/(zx2+k$nx); ry <- zy2/(zy2+k$ny); r2x <- sum(rx); r2y <- sum(ry)
    w <- (k$bx/k$sy)^2; sh <- !is.na(k$shared_region); o <- cbind(id, data.table(n_iv = n, F_min = min(zx2), F_median = median(zx2), beta = m$b, se = m$se, p = m$p, OR = exp(m$b), OR_lo = exp(m$b-1.96*m$se), OR_hi = exp(m$b+1.96*m$se), Q = m$Q, Q_df = n-1, Q_p = m$Qp, phi = m$phi, MDOR_low = exp(-cs), MDOR_high = exp(cs), r2_exp = r2x, r2_out = r2y, steiger_ok = r2x > r2y, steiger_p = 2*pnorm(-abs(atanh(sqrt(min(r2x, .99)))-atanh(sqrt(min(r2y, .99))))/sqrt(1/(k$nx[1]-3)+1/(k$ny[1]-3))), n_steiger_wrong = sum(rx <= ry), n_shared = sum(sh), w_shared = sum(w[sh])/sum(w), shared = paste(sort(unique(k$shared_region[sh])), collapse = ";")))
    if (n >= 3) { set.seed(20261226); b0 <- k$yb/k$bx; s0 <- k$sy/abs(k$bx); v <- wm(b0, 1/s0^2); B <- replicate(10000, { x <- rnorm(n, k$bx, k$sx); y <- rnorm(n, k$yb, k$sy); wm(y/x, 1/s0^2) }); vs <- sd(B); e <- egger(k$bx, k$yb, k$sy); I2 <- { s <- k$sx/k$sy; q <- abs(k$bx)/k$sy; ww <- 1/s^2; mu <- sum(ww*q)/sum(ww); Qg <- sum(ww*(q-mu)^2); max(0, (Qg-(n-1))/Qg) }
      o <- cbind(o, data.table(wm_beta = v, wm_se = vs, wm_p = 2*pnorm(-abs(v/vs)), wm_OR = exp(v), wm_lo = exp(v-1.96*vs), wm_hi = exp(v+1.96*vs), egger_beta = e$b, egger_se = e$se, egger_p = e$p, egger_OR = exp(e$b), egger_lo = exp(e$b-qt(.975, n-2)*e$se), egger_hi = exp(e$b+qt(.975, n-2)*e$se), egger_int = e$int, egger_int_se = e$int_se, egger_int_p = e$int_p, I2_GX = I2))
      l <- rbindlist(lapply(seq_len(n), function(i) { z <- ivw(k$bx[-i], k$yb[-i], k$sy[-i]); cbind(id, data.table(rsid = k$rsid[i], beta = z$b, se = z$se, p = z$p, weight = w[i]/sum(w))) })); LS[[length(LS)+1]] <- l; o <- cbind(o, data.table(loo_max_p = max(l$p), loo_max_p_snp = l$rsid[which.max(l$p)], loo_min_OR = exp(min(l$beta)), loo_max_OR = exp(max(l$beta)), loo_same_dir = all(sign(l$beta) == sign(m$b)))) }
    if (id$version != "NHL_MGI") for (ch in c("MVP", "UKB", "FINNGEN", "MGI")) { a <- paste0(if (id$direction == "forward") "by_no" else "bx_no", ch); if (!a %in% names(k) || all(is.na(k[[a]]))) next; kp <- !is.na(k[[a]]); q <- k[kp]; z <- if (id$direction == "forward") ivw(q$bx, q[[a]], q[[paste0("sy_no", ch)]]) else ivw(q[[a]], q$yb, q$sy); LC[[length(LC)+1]] <- cbind(id, data.table(removed = ch, n_iv = nrow(q), OR = exp(z$b), lo = exp(z$b-1.96*z$se), hi = exp(z$b+1.96*z$se), p = z$p)) }
    R[[length(R)+1]] <- o }
  R <- rbindlist(R, fill = TRUE); R[role == "main", `:=`(n_test = .N, fdr = p.adjust(p, "BH"), bonferroni = pmin(1, p*.N)), by = direction]; setorder(R, direction, role, p); R[, role := factor(role, c("main", "descriptive", "sensitivity"))]; setorder(R, direction, role, p)
  fwrite(R, file.path(O, "mr_main.tsv"), sep = "\t"); fwrite(rbindlist(LS), file.path(O, "leave_one_snp_out.tsv"), sep = "\t"); fwrite(rbindlist(LC), file.path(O, "leave_one_cohort_out.tsv"), sep = "\t")
  options(width = 220); print(R[, .(direction, disease, version, n_iv, OR = round(OR, 3), lo = round(OR_lo, 3), hi = round(OR_hi, 3), p = signif(p, 3), fdr = signif(fdr, 3), Q_p = signif(Q_p, 2), wmOR = round(wm_OR, 3), wm_p = signif(wm_p, 2), egOR = round(egger_OR, 3), eg_p = signif(egger_p, 2), int_p = signif(egger_int_p, 2), loo = signif(loo_max_p, 2), st = steiger_ok, bad = n_steiger_wrong, wsh = round(w_shared, 2))])
}

# ---------- mr_presso ----------
# (rule 127): official MR-PRESSO 1.0. usage: 09_autoimmune_mr.R mr_presso direction disease version
if (step == "mr_presso") {
  suppressPackageStartupMessages({library(data.table); library(MRPRESSO)}); arg <- args; O <- Sys.getenv("AIMR_OUT", "../autoimmune_mr"); A <- fread(file.path(O, "instruments.tsv"), na.strings = c("", "NA")); setnames(A, "by", "yb")
  k <- A[status == "used" & direction == arg[1] & disease == arg[2] & version == arg[3]]; if (nrow(k) < 4) { cat(arg, "n<4\n"); quit() }; d <- as.data.frame(k[, .(rsid, bx, sx, yb, sy)]); nb <- if (nrow(d) > 100) 10000 else 5000
  r <- mr_presso(BetaOutcome = "yb", BetaExposure = "bx", SdOutcome = "sy", SdExposure = "sx", data = d, OUTLIERtest = TRUE, DISTORTIONtest = TRUE, SignifThreshold = .05, NbDistribution = nb, seed = 20261226)
  m <- r[["Main MR results"]]; q <- r[["MR-PRESSO results"]]; ot <- q[["Outlier Test"]]; ix <- q[["Distortion Test"]][["Outliers Indices"]]; if (is.null(ix) || !is.numeric(ix)) ix <- integer(0)
  if (length(ix)) { z <- k[-ix]; w <- (z$bx/z$sy)^2; b <- sum(w*z$yb/z$bx)/sum(w); phi <- max(1, sum(w*(z$yb/z$bx-b)^2)/(nrow(z)-1)); se <- sqrt(phi/sum(w)) } else b <- se <- NA_real_
  g <- function(x) if (is.null(x)) NA_character_ else as.character(x)
  o <- data.table(direction = arg[1], disease = arg[2], version = arg[3], n_iv = nrow(k), nb = nb, global_RSSobs = as.numeric(q[["Global Test"]]$RSSobs), global_p = g(q[["Global Test"]]$Pvalue), n_outlier = length(ix), outliers = paste(k$rsid[ix], collapse = ";"), outliers_in_shared = paste(na.omit(paste0(k$rsid[ix], "=", k$shared_region[ix])[!is.na(k$shared_region[ix])]), collapse = ";"), corrected_beta = m[2, "Causal Estimate"], corrected_se = m[2, "Sd"], corrected_p = m[2, "P-value"], distortion_p = g(q[["Distortion Test"]]$Pvalue), ivwmre_noout_beta = b, ivwmre_noout_se = se, ivwmre_noout_p = 2*pnorm(-abs(b/se)))
  fwrite(o, file.path(O, "presso", paste0(paste(arg, collapse = "_"), ".tsv")), sep = "\t"); print(o)
}
