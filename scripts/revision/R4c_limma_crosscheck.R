# R4c_limma_crosscheck.R - cross-check of the Python port of limma's empirical-Bayes moderated
# paired t used as an implementation check in R4_geomx_reanalysis.py (SP6).
# Run from the repository root after R4_geomx_reanalysis.py, in an R env with limma
# (here conda env 'pe-audit-r'):   Rscript scripts/revision/R4c_limma_crosscheck.R
# Input : results/tables/revision/geomx_macrophage_paired_DE.csv and ..._qcdata.csv
#         (per-gene lesion - eutopic differences per patient, columns diff_<patient>)
# Output: results/tables/revision/geomx_DE_limma_crosscheck.csv
suppressPackageStartupMessages(library(limma))
out <- list()
for (f in c("geomx_macrophage_paired_DE.csv", "geomx_macrophage_paired_DE_qcdata.csv")) {
  de <- read.csv(file.path("results/tables/revision", f), check.names = FALSE)
  dcols <- grep("^diff_", colnames(de), value = TRUE)
  D <- as.matrix(de[, dcols]); rownames(D) <- de$gene
  ok <- apply(D, 1, sd) > 0
  fit <- eBayes(lmFit(D[ok, , drop = FALSE], design = matrix(1, ncol(D), 1)))
  tt <- topTable(fit, number = Inf, sort.by = "none", adjust.method = "BH")
  py <- de[ok, ]
  out[[f]] <- data.frame(
    file = f, n_genes = sum(ok), n_pairs = length(dcols),
    limma_df_prior = fit$df.prior, limma_s2_prior = fit$s2.prior,
    max_abs_diff_t = max(abs(tt$t - py$t_moderated)),
    max_abs_diff_p = max(abs(tt$P.Value - py$p_moderated)),
    max_abs_diff_q = max(abs(tt$adj.P.Val - py$q_moderated_BH)),
    limma_n_q_lt_005 = sum(tt$adj.P.Val < 0.05), limma_min_q = min(tt$adj.P.Val),
    limma_version = as.character(packageVersion("limma")))
}
res <- do.call(rbind, out)
write.csv(res, "results/tables/revision/geomx_DE_limma_crosscheck.csv", row.names = FALSE)
print(res)
