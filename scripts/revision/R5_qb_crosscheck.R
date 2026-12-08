#!/usr/bin/env Rscript
# R5_qb_crosscheck.R - independent check of the closed-form quasi-binomial tests (plan B3)
# computed by scripts/revision/R5_benchmark_revision.py, against R's own
# glm(cbind(y, n - y) ~ case, family = quasibinomial), for EVERY comparison on its observed labels.
#
#   Wald  : summary(fit)$coefficients["case", "Pr(>|t|)"]   (primary B3 test)
#   F     : anova(fit, test = "F")["case", "Pr(>F)"]          (secondary B3 test)
#
# Inputs (written by R5_benchmark_revision.py):
#   results/tables/revision/benchmark_donor_celltype_counts.csv.gz
#   results/tables/revision/benchmark_setting_donors.csv.gz
#   results/tables/revision/benchmark_tests_revision.csv
# Outputs:
#   results/tables/revision/benchmark_B3_R_crosscheck.csv           one row per comparison
#   results/tables/revision/benchmark_B3_R_crosscheck_summary.csv   agreement summary
# Run from the repository root:  Rscript scripts/revision/R5_qb_crosscheck.R

tab <- "results/tables/revision"
cnt <- read.csv(gzfile(file.path(tab, "benchmark_donor_celltype_counts.csv.gz")),
                stringsAsFactors = FALSE)
cnt <- cnt[cnt$tested %in% c("True", "TRUE", TRUE), ]
don <- read.csv(gzfile(file.path(tab, "benchmark_setting_donors.csv.gz")), stringsAsFactors = FALSE)
tst <- read.csv(file.path(tab, "benchmark_tests_revision.csv"), stringsAsFactors = FALSE)

dkey <- function(d) paste(d$setting_id, d$donor_id, d$disease, sep = "\r")
cnt$tot <- don$cells_tested_types[match(dkey(cnt), dkey(don))]
cnt$case <- as.integer(cnt$arm == "case")
stopifnot(!any(is.na(cnt$tot)))

pieces <- split(cnt, paste(cnt$setting_id, cnt$cell_type, sep = "\r"))
res <- do.call(rbind, lapply(names(pieces), function(k) {
  s <- pieces[[k]]
  fit <- suppressWarnings(glm(cbind(n, tot - n) ~ case, family = quasibinomial, data = s))
  co <- summary(fit)$coefficients
  pw <- if ("case" %in% rownames(co)) co["case", 4] else NA_real_
  a <- suppressWarnings(anova(fit, test = "F"))
  pf <- if ("case" %in% rownames(a)) a["case", "Pr(>F)"] else NA_real_
  data.frame(setting_id = s$setting_id[1], cell_type = s$cell_type[1],
             p_wald_R = pw, p_F_R = pf, dispersion_R = summary(fit)$dispersion,
             df_R = fit$df.residual, converged_R = fit$converged, n_donors = nrow(s))
}))
m <- merge(tst[, c("setting_id", "cell_type", "p_qb_wald", "p_qb_F", "qb_dispersion",
                   "qb_boundary", "n_types_tested")], res, by = c("setting_id", "cell_type"))
m$abs_diff_wald <- abs(m$p_qb_wald - m$p_wald_R)
m$abs_diff_F <- abs(m$p_qb_F - m$p_F_R)
write.csv(m, file.path(tab, "benchmark_B3_R_crosscheck.csv"), row.names = FALSE)

b <- m$qb_boundary %in% c("True", "TRUE", TRUE)
single <- m$n_types_tested == 1
zero_arm <- b & !single
smry <- data.frame(
  subset = c("all comparisons", "non-boundary", "boundary: single testable type (y = n everywhere)",
             "boundary: one arm without cells of the type (or with only that type)"),
  n = c(nrow(m), sum(!b), sum(b & single), sum(zero_arm)),
  max_abs_diff_wald = c(max(m$abs_diff_wald, na.rm = TRUE), max(m$abs_diff_wald[!b], na.rm = TRUE),
                        NA, NA),
  max_abs_diff_F = c(max(m$abs_diff_F, na.rm = TRUE), max(m$abs_diff_F[!b], na.rm = TRUE),
                     max(m$abs_diff_F[b & single], na.rm = TRUE),
                     if (any(zero_arm)) max(m$abs_diff_F[zero_arm], na.rm = TRUE) else NA),
  n_sig_call_differs_wald = c(sum((m$p_qb_wald < 0.05) != (m$p_wald_R < 0.05), na.rm = TRUE),
                              sum(((m$p_qb_wald < 0.05) != (m$p_wald_R < 0.05))[!b], na.rm = TRUE),
                              sum(((m$p_qb_wald < 0.05) != (m$p_wald_R < 0.05))[b & single], na.rm = TRUE),
                              sum(((m$p_qb_wald < 0.05) != (m$p_wald_R < 0.05))[zero_arm], na.rm = TRUE)),
  n_sig_call_differs_F = c(sum((m$p_qb_F < 0.05) != (m$p_F_R < 0.05), na.rm = TRUE),
                           sum(((m$p_qb_F < 0.05) != (m$p_F_R < 0.05))[!b], na.rm = TRUE),
                           sum(((m$p_qb_F < 0.05) != (m$p_F_R < 0.05))[b & single], na.rm = TRUE),
                           sum(((m$p_qb_F < 0.05) != (m$p_F_R < 0.05))[zero_arm], na.rm = TRUE)),
  min_p_wald_R = c(min(m$p_wald_R, na.rm = TRUE), min(m$p_wald_R[!b], na.rm = TRUE),
                   suppressWarnings(min(m$p_wald_R[b & single], na.rm = TRUE)),
                   suppressWarnings(min(m$p_wald_R[zero_arm], na.rm = TRUE))),
  n_wald_R_missing = c(sum(is.na(m$p_wald_R)), sum(is.na(m$p_wald_R[!b])),
                       sum(is.na(m$p_wald_R[b & single])), sum(is.na(m$p_wald_R[zero_arm]))))
smry$R_version <- R.version.string
write.csv(smry, file.path(tab, "benchmark_B3_R_crosscheck_summary.csv"), row.names = FALSE)
print(smry)
