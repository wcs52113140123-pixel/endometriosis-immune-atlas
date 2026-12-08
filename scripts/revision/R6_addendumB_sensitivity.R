#!/usr/bin/env Rscript
# R6_addendumB_sensitivity.R -- sensitivity analyses declared in Addendum B of
# docs/ANALYSIS_PLAN_revision.md (not pre-specified in the original plan).
#   Rscript scripts/revision/R6_addendumB_sensitivity.R
# Reads results/tables/revision/donor_tissue_state_counts.csv (written by R3_composition_tests.py) and
# reuses qb_fit() and the van Elteren statistic exactly as defined in R3_models.R.
#  (a) P1 and S1 on the primary set (GSE214411 N5-N7 included, Addendum B.1) with and without
#      GSE266265 sample73 (Addendum B.2);
#  (b) mast cells: van Elteren stratified rank test and per-cohort quasi-binomial estimates.
# Writes results/tables/revision/addendumB_P1_S1_sample73.csv and addendumB_mast_sensitivity.csv.
suppressPackageStartupMessages({library(data.table)})
src <- readLines("scripts/revision/R3_models.R")
i0 <- grep("^qb_fit <- function", src); i1 <- grep("^row_df <- function", src)
eval(parse(text = src[i0:i1]))                      # qb_fit() and row_df(), verbatim
TEN <- c("B", "CD4T", "CD8T", "Macrophage", "Mast", "Mono", "NK", "Plasma", "Treg", "pDC")
d <- fread("results/tables/revision/donor_tissue_state_counts.csv")
p1 <- d[set_P1_conditional == TRUE]
p1[, group := ifelse(startsWith(tissue_class, "control_endometrium"), "control", "eutopic")]
stopifnot(all(p1$tissue_class %in% c("control_endometrium", "control_endometrium_unconfirmed", "eutopic")))
cat(sprintf("primary set: %d control / %d eutopic donors\n", sum(p1$group == "control"), sum(p1$group == "eutopic")))
ve <- function(dd, col) {
  dd <- copy(dd); dd$prop <- dd[[col]] / dd$n_immune; T <- 0; V <- 0; ns <- 0
  for (co in unique(dd$dataset)) {
    g <- dd[dataset == co]; N <- nrow(g); n1 <- sum(g$group == "eutopic"); n0 <- N - n1
    if (n1 == 0 || n0 == 0) next
    r <- rank(g$prop); W <- sum(r[g$group == "eutopic"]); E <- n1 * (N + 1) / 2
    tt <- table(g$prop); tie <- sum(tt^3 - tt)
    Vs <- n1 * n0 / 12 * ((N + 1) - tie / (N * (N - 1)))
    w <- 1 / (N + 1); T <- T + w * (W - E); V <- V + w^2 * Vs; ns <- ns + 1
  }
  z <- T / sqrt(V); list(z = z, p = 2 * pnorm(-abs(z)), strata = ns)
}
out <- list()
for (tag in c("primary (N5-N7 in)", "primary without sample73")) {
  dd <- if (grepl("without", tag)) p1[donor_id != "GSE266265_sample73"] else p1
  s1 <- rbindlist(lapply(TEN, function(s) row_df(qb_fit(dd, s), set = tag, state = s)), fill = TRUE)
  s1[, p_BH := p.adjust(p, "BH")]
  out[[tag]] <- s1
}
A <- rbindlist(out, fill = TRUE)
fwrite(A, "results/tables/revision/addendumB_P1_S1_sample73.csv")
print(A[state %in% c("Treg", "Mast", "CD8T", "NK"), .(set, state, n_control, n_eutopic, OR = round(OR, 3),
        ci_lo = round(ci_lo, 3), ci_hi = round(ci_hi, 3), p = signif(p, 3), p_BH = signif(p_BH, 3))])
M <- list()
v <- ve(p1, "Mast")
M[[1]] <- data.table(analysis = "van Elteren stratified rank test, Mast proportion (z > 0 = higher in eutopic)",
                     cohort = "all", estimate = v$z, ci_lo = NA, ci_hi = NA, p = v$p,
                     n_control = sum(p1$group == "control"), n_eutopic = sum(p1$group == "eutopic"))
for (co in unique(p1$dataset)) {
  r <- qb_fit(p1[dataset == co], "Mast")
  M[[length(M) + 1]] <- data.table(analysis = "per-cohort quasi-binomial GLM, Mast", cohort = co, estimate = r$OR,
                                   ci_lo = r$ci_lo, ci_hi = r$ci_hi, p = r$p, n_control = r$n_control, n_eutopic = r$n_eutopic)
}
v2 <- ve(p1, "Treg")
M[[length(M) + 1]] <- data.table(analysis = "van Elteren stratified rank test, Treg proportion (reference)", cohort = "all",
                                 estimate = v2$z, ci_lo = NA, ci_hi = NA, p = v2$p,
                                 n_control = sum(p1$group == "control"), n_eutopic = sum(p1$group == "eutopic"))
MS <- rbindlist(M, fill = TRUE)
fwrite(MS, "results/tables/revision/addendumB_mast_sensitivity.csv")
print(MS[, .(analysis = substr(analysis, 1, 44), cohort, estimate = round(estimate, 3), ci_lo = round(ci_lo, 3),
             ci_hi = round(ci_hi, 3), p = signif(p, 3), n_control, n_eutopic)])
