# weight SNP coverage before any TWAS result is read. usage: 41_match.R TISSUE
suppressMessages(library(data.table)); a <- commandArgs(TRUE); R <- "/path/to/project/results"; D <- "/path/to/software/"
p <- fread(paste0(D, "fusion_weights/GTExv8.EUR.", a[1], ".pos")); p <- p[CHR %in% 1:22]
bim <- rbindlist(lapply(1:22, function(c) fread(paste0(D, "LDREF/1000G.EUR.", c, ".bim")))); g <- fread(file.path(R, "interim/twas/NHL_EUR.sumstats"))
B <- setNames(paste0(bim$V5, bim$V6), bim$V2); G <- g$SNP; o <- vector("list", nrow(p))
same <- function(x, y) { r <- chartr("ACGT", "TGCA", x); rv <- function(s) paste0(substr(s, 2, 2), substr(s, 1, 1)); x == y | rv(x) == y | r == y | rv(r) == y }
S <- vector("list", nrow(p))
for (i in seq_len(nrow(p))) { e <- new.env(); f <- paste0(D, "fusion_weights/", p$WGT[i]); if (!file.exists(f)) { o[[i]] <- data.table(i = i, model = NA, file = FALSE); next }; load(f, envir = e); s <- e$snps; cv <- e$cv.performance; pv <- cv[grep("pval", rownames(cv)), ]; b <- which.min(pv); nz <- if (length(b)) { w <- e$wgt.matrix[, b]; w[is.na(w)] <- 0; if (names(b) == "top1") seq_along(w) == which.max(w^2) else w != 0 } else rep(FALSE, nrow(s))
  o[[i]] <- data.table(i = i, model = if (length(b)) names(b) else NA, file = TRUE); S[[i]] <- data.table(i = i, snp = as.character(s[, 2]), al = paste0(s[, 5], s[, 6]), nz = nz) }
o <- rbindlist(o); S <- rbindlist(S); m <- match(S$snp, bim$V2); S[, inL := !is.na(m)]; S[, bad := inL & !same(al, paste0(bim$V5, bim$V6)[m])]; S[, inG := snp %in% G]
x <- merge(o, S[, .(n = .N, miss_ld = sum(!inL), allele_bad = sum(bad), miss_gwas = sum(!inG), nnz = sum(nz), nz_miss_ld = sum(nz & !inL), nz_miss_gwas = sum(nz & !inG)), by = i], by = "i", all.x = TRUE); x[, ID := p$ID[i]]
fwrite(x, file.path(R, "interim/twas", paste0("match_", a[1], ".tsv")), sep = "\t"); x <- x[file == TRUE]
cat(a[1], "pos", nrow(p), "files", nrow(x), "no model", sum(is.na(x$model)), "| all SNPs missing LDREF", signif(sum(x$miss_ld) / sum(x$n), 3), "GWAS", signif(sum(x$miss_gwas) / sum(x$n), 3), "allele bad", sum(x$allele_bad), "| non-zero missing LDREF", signif(sum(x$nz_miss_ld) / sum(x$nnz), 3), "GWAS", signif(sum(x$nz_miss_gwas) / sum(x$nnz), 3), "| genes with >50% missing", sum(x$miss_gwas / x$n > .5), "genes with any nonzero imputed", sum(x$nz_miss_gwas > 0), "\n"); print(table(x$model))
