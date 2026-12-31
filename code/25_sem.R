# Genomic SEM: NHL regressed on the traits that passed the entry rule (TL, RA). 2 traits -> no common-factor model (rule 13); model is saturated (df=0), so no fit test.
suppressMessages(library(GenomicSEM)); setwd("/path/to/project/results/mt"); L <- readRDS("main.rds"); O <- list()
for (y in c("NHL_EUR_noUKB", "NHL_EUR")) for (m in list(both = "TL + RA", TL = "TL", RA = "RA")) {
  mod <- paste0(y, " ~ ", m, if (m == "TL + RA") "\nTL ~~ RA" else ""); u <- usermodel(L, estimation = "DWLS", model = mod, CFIcalc = TRUE, std.lv = FALSE, imp_cov = FALSE)
  print(mod); print(u$modelfit); r <- as.data.frame(u$results); r[] <- lapply(r, as.character); O[[length(O) + 1]] <- cbind(outcome = y, model = m, r) }
o <- do.call(rbind, O); print(o); write.csv(o, "genomic_sem.csv", row.names = FALSE)
