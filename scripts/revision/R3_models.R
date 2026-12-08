#!/usr/bin/env Rscript
# R3_models.R -- statistical models for the immune-composition track (plan sections 3-4).
# Called by scripts/revision/R3_composition_tests.py; needs lme4, data.table, jsonlite.
#   Rscript scripts/revision/R3_models.R <input dir> <output dir>
# Input dir holds the analysis sets written by R3_composition_tests.py:
#   p1_primary.csv, p1_conditional.csv   one row per donor unit: dataset, donor_id, group
#                                        (control/eutopic), n_immune, one column per state count,
#                                        Treg_planrule, Treg_foxp3, grade, phase_pred
#   s2_units.csv                         donor units, tissue (eutopic/lesion)
#   s4_primary.csv, s4_conditional.csv   one row per GEO sample of the P1 sets
#   m2_p1.csv, m2_s2.csv                 descriptive M2 programme (unit means)
#   states.json                          {"ten": [...], "extra": [...]}
# Every model specification is the one fixed in docs/revision/immune_track_implementation_decisions.md.
suppressPackageStartupMessages({library(data.table); library(jsonlite); library(lme4)})
a <- commandArgs(trailingOnly = TRUE); IN <- a[1]; OUT <- a[2]
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
st <- fromJSON(file.path(IN, "states.json")); TEN <- st$ten; EXTRA <- st$extra
SEED <- 20261204L
NSIM <- as.integer(Sys.getenv("R3_NSIM", "5000"))   # 5,000 per the plan; override only for code tests

# ------------------------------------------------------------------ helpers
qb_fit <- function(dd, xcol, extra_terms = character(0), family = quasibinomial) {
  dd <- copy(dd); dd$x <- dd[[xcol]]; dd$n <- dd$n_immune
  dd$group <- factor(dd$group, levels = c("control", "eutopic"))
  terms <- c("group")
  if (length(unique(dd$dataset)) > 1) terms <- c(terms, "dataset")
  terms <- c(terms, extra_terms)
  f <- as.formula(paste("cbind(x, n - x) ~", paste(terms, collapse = " + ")))
  res <- list(n_control = sum(dd$group == "control"), n_eutopic = sum(dd$group == "eutopic"),
              cells_x_control = sum(dd$x[dd$group == "control"]), cells_n_control = sum(dd$n[dd$group == "control"]),
              cells_x_eutopic = sum(dd$x[dd$group == "eutopic"]), cells_n_eutopic = sum(dd$n[dd$group == "eutopic"]))
  res$pooled_pct_control <- 100 * res$cells_x_control / res$cells_n_control
  res$pooled_pct_eutopic <- 100 * res$cells_x_eutopic / res$cells_n_eutopic
  if (res$cells_x_control + res$cells_x_eutopic == 0 || res$n_control == 0 || res$n_eutopic == 0) {
    return(c(res, list(OR = NA, ci_lo = NA, ci_hi = NA, p = NA, stat = NA, df = NA, dispersion = NA, note = "not estimable")))
  }
  m <- suppressWarnings(glm(f, family = family, data = dd))
  s <- summary(m); co <- s$coefficients
  if (!"groupeutopic" %in% rownames(co)) return(c(res, list(OR = NA, ci_lo = NA, ci_hi = NA, p = NA, stat = NA, df = NA, dispersion = NA, note = "aliased")))
  b <- co["groupeutopic", 1]; se <- co["groupeutopic", 2]
  quasi <- identical(family, quasibinomial)
  q <- if (quasi) qt(0.975, m$df.residual) else qnorm(0.975)
  note <- if (res$cells_x_control == 0 || res$cells_x_eutopic == 0) "zero events in one arm" else ""
  c(res, list(OR = exp(b), ci_lo = exp(b - q * se), ci_hi = exp(b + q * se), p = co["groupeutopic", 4],
              stat = co["groupeutopic", 3], df = m$df.residual, dispersion = s$dispersion, note = note))
}
row_df <- function(l, ...) as.data.table(c(list(...), lapply(l, function(v) if (is.null(v)) NA else v)))

# ------------------------------------------------------------------ P1 / S1 / S5 / S7 per set
run_p1_family <- function(tag) {
  p1 <- fread(file.path(IN, paste0("p1_", tag, ".csv")))
  out <- list()
  # P1 primary model, pooled-cell, per-cohort
  out[[length(out) + 1]] <- row_df(qb_fit(p1, "Treg"), set = tag, analysis = "P1 donor-level quasi-binomial GLM (cohort fixed effect)", cohort = "all")
  out[[length(out) + 1]] <- row_df(qb_fit(p1, "Treg", family = binomial), set = tag, analysis = "P1 pooled-cell binomial GLM on the same donors (cohort fixed effect)", cohort = "all")
  for (co in sort(unique(p1$dataset))) {
    out[[length(out) + 1]] <- row_df(qb_fit(p1[dataset == co], "Treg"), set = tag, analysis = "P1 per-cohort quasi-binomial GLM", cohort = co)
    out[[length(out) + 1]] <- row_df(qb_fit(p1[dataset == co], "Treg", family = binomial), set = tag, analysis = "P1 per-cohort pooled-cell binomial GLM", cohort = co)
  }
  P1 <- rbindlist(out, fill = TRUE)
  # S1 all states
  s1 <- rbindlist(lapply(c(TEN, EXTRA), function(s) {
    if (!s %in% names(p1)) return(data.table(state = s, note = "state not produced by the annotation"))
    row_df(qb_fit(p1, s), state = s, in_BH_family = s %in% TEN)
  }), fill = TRUE)
  s1[, set := tag]
  fam <- s1$in_BH_family %in% TRUE & !is.na(s1$p)
  s1$p_BH <- NA_real_; s1$p_BH[fam] <- p.adjust(s1$p[fam], method = "BH")
  # S5 robustness
  s5 <- list()
  # (a) van Elteren on donor proportions, strata = cohort
  ve <- function(dd) {
    dd <- copy(dd); dd$prop <- dd$Treg / dd$n_immune; T <- 0; V <- 0; ns <- 0
    for (co in unique(dd$dataset)) {
      g <- dd[dataset == co]; N <- nrow(g); n1 <- sum(g$group == "eutopic"); n0 <- N - n1
      if (n1 == 0 || n0 == 0) next
      r <- rank(g$prop); W <- sum(r[g$group == "eutopic"]); E <- n1 * (N + 1) / 2
      tt <- table(g$prop); tie <- sum(tt^3 - tt)
      Vs <- n1 * n0 / 12 * ((N + 1) - tie / (N * (N - 1)))
      w <- 1 / (N + 1); T <- T + w * (W - E); V <- V + w^2 * Vs; ns <- ns + 1
    }
    z <- T / sqrt(V); list(statistic_z = z, p = 2 * pnorm(-abs(z)), strata = ns)
  }
  v <- ve(p1); s5[[1]] <- data.table(analysis = "S5a van Elteren stratified rank test (Treg proportion; z > 0 = higher in eutopic)",
                                    estimate = v$statistic_z, ci_lo = NA, ci_hi = NA, p = v$p, n_control = sum(p1$group == "control"),
                                    n_eutopic = sum(p1$group == "eutopic"), note = paste("strata:", v$strata))
  # (b) linear model on log(% + c)
  for (cc in c(0.1, 0.5)) {
    dd <- copy(p1); dd$y <- log(100 * dd$Treg / dd$n_immune + cc); dd$group <- factor(dd$group, levels = c("control", "eutopic"))
    fl <- if (length(unique(dd$dataset)) > 1) y ~ group + dataset else y ~ group
    m <- lm(fl, data = dd); co <- summary(m)$coefficients["groupeutopic", ]; ci <- confint(m)["groupeutopic", ]
    s5[[length(s5) + 1]] <- data.table(analysis = sprintf("S5b linear model log(Treg %% + %.1f) ~ group + cohort (estimate = ratio exp(beta))", cc),
                                       estimate = exp(co[1]), ci_lo = exp(ci[1]), ci_hi = exp(ci[2]), p = co[4],
                                       n_control = sum(dd$group == "control"), n_eutopic = sum(dd$group == "eutopic"), note = sprintf("beta = %.4f", co[1]))
  }
  # (c) clustering-independent Treg (FOXP3 > 0 among CD3+ T_NK cells)
  r <- qb_fit(p1, "Treg_foxp3")
  s5[[length(s5) + 1]] <- data.table(analysis = "S5c P1 model, Treg = FOXP3+ CD3+ T/NK cells (clustering-independent)", estimate = r$OR,
                                     ci_lo = r$ci_lo, ci_hi = r$ci_hi, p = r$p, n_control = r$n_control, n_eutopic = r$n_eutopic,
                                     note = sprintf("pooled %% control %.3f, eutopic %.3f", r$pooled_pct_control, r$pooled_pct_eutopic))
  # archived code's Treg rule (marker-set argmax; Treg set FOXP3 + IL2RA): zero Treg in this atlas
  if ("Treg_coderule" %in% names(p1)) {
    r <- qb_fit(p1, "Treg_coderule")
    s5[[length(s5) + 1]] <- data.table(analysis = "P1 model with the archived code's Treg rule (marker-set argmax; requested primary rule)",
                                       estimate = r$OR, ci_lo = r$ci_lo, ci_hi = r$ci_hi, p = r$p, n_control = r$n_control, n_eutopic = r$n_eutopic,
                                       note = sprintf("%s; Treg cells: %d control, %d case", r$note, r$cells_x_control, r$cells_x_eutopic))
  }
  # (d) without GSE266265
  r <- qb_fit(p1[dataset != "GSE266265"], "Treg")
  s5[[length(s5) + 1]] <- data.table(analysis = "S5d P1 without GSE266265", estimate = r$OR, ci_lo = r$ci_lo, ci_hi = r$ci_hi, p = r$p,
                                     n_control = r$n_control, n_eutopic = r$n_eutopic, note = "")
  # (e) severe vs mild in GSE266265 cases (exploratory)
  g <- p1[dataset == "GSE266265" & group == "eutopic" & grade %in% c("severe-ENDO", "mild-ENDO")]
  g$group <- ifelse(g$grade == "severe-ENDO", "eutopic", "control")   # 'eutopic' slot = severe, reference = mild
  r <- qb_fit(g, "Treg")
  s5[[length(s5) + 1]] <- data.table(analysis = "S5e GSE266265 severe vs mild endometriosis (OR severe/mild; exploratory)", estimate = r$OR,
                                     ci_lo = r$ci_lo, ci_hi = r$ci_hi, p = r$p, n_control = r$n_control, n_eutopic = r$n_eutopic,
                                     note = "n_control = mild donors, n_eutopic = severe donors")
  S5 <- rbindlist(s5, fill = TRUE); S5[, set := tag]
  # S7 cycle-phase covariate
  S7 <- NULL
  if ("phase_pred" %in% names(p1)) {
    dd <- p1[phase_pred %in% c("secretory", "non-secretory")]
    dd$phase_pred <- factor(dd$phase_pred, levels = c("non-secretory", "secretory"))
    r <- qb_fit(dd, "Treg", extra_terms = "phase_pred")
    r0 <- qb_fit(dd, "Treg")
    S7 <- rbind(row_df(r, set = tag, analysis = "S7 P1 model + predicted cycle phase covariate", n_without_prediction = sum(!p1$phase_pred %in% c("secretory", "non-secretory"))),
                row_df(r0, set = tag, analysis = "S7 reference: P1 model without the covariate on the same donors", n_without_prediction = sum(!p1$phase_pred %in% c("secretory", "non-secretory"))),
                fill = TRUE)
    tab <- dd[, .N, by = .(dataset, group, phase_pred)]
    fwrite(tab, file.path(OUT, paste0("S7_phase_by_group_", tag, ".csv")))
  }
  list(P1 = P1, S1 = s1, S5 = S5, S7 = S7, p1 = p1)
}

# ------------------------------------------------------------------ S4 sample-level GLMM
run_s4 <- function(tag) {
  s4 <- fread(file.path(IN, paste0("s4_", tag, ".csv")))
  s4$group <- factor(s4$group, levels = c("control", "eutopic"))
  m <- glmer(cbind(Treg, n_immune - Treg) ~ group + dataset + (1 | donor_id), family = binomial, data = s4,
             control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
  co <- summary(m)$coefficients["groupeutopic", ]
  data.table(set = tag, analysis = "S4 sample-level binomial GLMM, donor random intercept + cohort fixed effect (Wald)",
             OR = exp(co[1]), ci_lo = exp(co[1] - 1.959964 * co[2]), ci_hi = exp(co[1] + 1.959964 * co[2]), p = co[4],
             n_samples = nrow(s4), n_donors = uniqueN(s4$donor_id), n_control = sum(s4$group == "control"),
             n_eutopic = sum(s4$group == "eutopic"), donor_sd = as.data.frame(VarCorr(m))$sdcor[1],
             singular = isSingular(m), converged_msgs = paste(m@optinfo$conv$lme4$messages, collapse = "; "))
}

# ------------------------------------------------------------------ S2 within-woman paired
run_s2 <- function() {
  u <- fread(file.path(IN, "s2_units.csv"))
  res <- list(); per <- list()
  if (nrow(u) == 0) return(list(R = data.table(state = c(TEN, EXTRA), note = "no S2 donors"), per = data.table()))
  for (s in c(TEN, EXTRA)) {
    if (!s %in% names(u)) { res[[s]] <- data.table(state = s, note = "state not produced by the annotation"); next }
    w <- dcast(u, donor_id + dataset ~ tissue, value.var = c(s, "n_immune"))
    setnames(w, c(paste0(s, "_lesion"), paste0(s, "_eutopic")), c("x_l", "x_e"))
    w[, d := log((x_l + 0.5) / (n_immune_lesion - x_l + 0.5)) - log((x_e + 0.5) / (n_immune_eutopic - x_e + 0.5))]
    per[[s]] <- w[, .(state = s, donor_id, dataset, x_lesion = x_l, n_lesion = n_immune_lesion, x_eutopic = x_e,
                      n_eutopic = n_immune_eutopic, pct_lesion = 100 * x_l / n_immune_lesion,
                      pct_eutopic = 100 * x_e / n_immune_eutopic, d_logit = d)]
    wt <- tryCatch(withCallingHandlers(wilcox.test(w$d, exact = TRUE, conf.int = TRUE, conf.level = 0.95),
                   warning = function(e) invokeRestart("muffleWarning")), error = function(e) NULL)
    exact_ok <- !any(duplicated(w$d)) && all(w$d != 0)
    # GLMM
    uu <- u[, c("donor_id", "dataset", "tissue", "n_immune", s), with = FALSE]; setnames(uu, s, "x")
    uu$tissue <- factor(uu$tissue, levels = c("eutopic", "lesion"))
    gm <- tryCatch(glmer(cbind(x, n_immune - x) ~ tissue + dataset + (1 | donor_id), family = binomial, data = uu,
                         control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))), error = function(e) NULL)
    if (!is.null(gm)) { co <- summary(gm)$coefficients["tissuelesion", ]; sing <- isSingular(gm)
                        msg <- paste(gm@optinfo$conv$lme4$messages, collapse = "; ") } else { co <- rep(NA, 4); sing <- NA; msg <- "fit failed" }
    res[[s]] <- data.table(state = s, in_BH_family = s %in% TEN, n_donors = nrow(w), n_lesion_higher = sum(w$d > 0),
                           median_d_logit = median(w$d), HL_estimate = if (!is.null(wt)) unname(wt$estimate) else NA,
                           HL_ci_lo = if (!is.null(wt)) wt$conf.int[1] else NA, HL_ci_hi = if (!is.null(wt)) wt$conf.int[2] else NA,
                           wilcoxon_V = if (!is.null(wt)) unname(wt$statistic) else NA, p_wilcoxon = if (!is.null(wt)) wt$p.value else NA,
                           wilcoxon_exact = exact_ok, glmm_OR = exp(co[1]), glmm_ci_lo = exp(co[1] - 1.959964 * co[2]),
                           glmm_ci_hi = exp(co[1] + 1.959964 * co[2]), p_glmm = co[4], glmm_singular = sing, glmm_messages = msg)
  }
  R <- rbindlist(res, fill = TRUE)
  fam <- R$in_BH_family %in% TRUE
  R$p_wilcoxon_BH <- NA_real_; R$p_glmm_BH <- NA_real_
  ok <- fam & !is.na(R$p_wilcoxon); R$p_wilcoxon_BH[ok] <- p.adjust(R$p_wilcoxon[ok], "BH")
  ok <- fam & !is.na(R$p_glmm); R$p_glmm_BH[ok] <- p.adjust(R$p_glmm[ok], "BH")
  list(R = R, per = rbindlist(per))
}

# ------------------------------------------------------------------ S6 power, proportional scale
fast_qb_p <- function(x, n, X) {
  y <- x / n
  f <- suppressWarnings(glm.fit(X, y, weights = n, family = quasibinomial()))
  mu <- f$fitted.values; dfr <- length(y) - f$rank
  disp <- sum(n * (y - mu)^2 / (mu * (1 - mu))) / dfr
  if (!is.finite(disp) || disp <= 0) return(c(NA, NA))
  R <- qr.R(f$qr); covu <- chol2inv(R)
  piv <- f$qr$pivot; j <- which(piv == 2)
  b <- f$coefficients[2]; se <- sqrt(disp * covu[j, j])
  c(b, 2 * pt(-abs(b / se), dfr))
}
run_s6 <- function(p1, tag, ratios) {
  cohorts <- sort(unique(p1$dataset))
  pools <- lapply(cohorts, function(co) {
    g <- p1[dataset == co]; P <- sum(g$Treg) / sum(g$n_immune)
    Pa <- g[, .(Pa = sum(Treg) / sum(n_immune)), by = group]
    g <- merge(g, Pa, by = "group"); g[, pc := (Treg / n_immune) * ifelse(Pa > 0, P / Pa, 1)]
    list(p = g$pc, n = g$n_immune, n_ctrl = sum(g$group == "control"), n_case = sum(g$group == "eutopic"))
  }); names(pools) <- cohorts
  grp <- unlist(lapply(cohorts, function(co) c(rep(0, pools[[co]]$n_ctrl), rep(1, pools[[co]]$n_case))))
  coh <- factor(unlist(lapply(cohorts, function(co) rep(co, pools[[co]]$n_ctrl + pools[[co]]$n_case))), levels = cohorts)
  X <- if (length(cohorts) > 1) model.matrix(~ grp + coh) else model.matrix(~ grp)
  out <- rbindlist(parallel::mclapply(ratios, mc.cores = 16, FUN = function(Rt) {
    set.seed(SEED)    # common random numbers: every ratio uses the same seed
    hits <- 0; fails <- 0; nsig <- 0
    for (b in seq_len(NSIM)) {
      xs <- c(); ns <- c()
      for (co in cohorts) {
        P <- pools[[co]]; m <- P$n_ctrl + P$n_case
        idx <- sample.int(length(P$p), m, replace = TRUE)
        p <- P$p[idx]; n <- P$n[idx]
        p[(P$n_ctrl + 1):m] <- pmin(1, p[(P$n_ctrl + 1):m] * Rt)
        xs <- c(xs, rbinom(m, n, p)); ns <- c(ns, n)
      }
      r <- fast_qb_p(xs, ns, X)
      if (any(is.na(r))) { fails <- fails + 1; next }
      if (r[2] < 0.05) { nsig <- nsig + 1; if (sign(r[1]) == sign(log(Rt)) || Rt == 1) hits <- hits + 1 }
    }
    data.table(set = tag, ratio = Rt, power = hits / NSIM, any_rejection = nsig / NSIM, failed_fits = fails, draws = NSIM, seed = SEED)
  }))
  out
}
mdr <- function(curve, up = TRUE) {
  cu <- if (up) curve[ratio > 1][order(ratio)] else curve[ratio < 1][order(-ratio)]
  k <- which(cu$power >= 0.8)[1]
  if (is.na(k)) return(NA_real_)
  if (k == 1) return(cu$ratio[1])
  r0 <- cu$ratio[k - 1]; r1 <- cu$ratio[k]; p0 <- cu$power[k - 1]; p1 <- cu$power[k]
  r0 + (0.8 - p0) * (r1 - r0) / (p1 - p0)
}

# ------------------------------------------------------------------ run
allP1 <- list(); allS1 <- list(); allS5 <- list(); allS7 <- list(); allS4 <- list(); allS6 <- list(); mdrs <- list()
for (tag in c("primary", "conditional")) {
  if (!file.exists(file.path(IN, paste0("p1_", tag, ".csv")))) next
  r <- run_p1_family(tag)
  allP1[[tag]] <- r$P1; allS1[[tag]] <- r$S1; allS5[[tag]] <- r$S5; allS7[[tag]] <- r$S7
  allS4[[tag]] <- run_s4(tag)
  p1 <- r$p1
  pooled <- p1[, .(x = sum(Treg), n = sum(n_immune)), by = .(dataset, group)]
  imp <- pooled[, .(ratio = (x[group == "eutopic"] / n[group == "eutopic"]) / (x[group == "control"] / n[group == "control"])), by = dataset]
  overall <- (sum(p1[group == "eutopic"]$Treg) / sum(p1[group == "eutopic"]$n_immune)) / (sum(p1[group == "control"]$Treg) / sum(p1[group == "control"]$n_immune))
  grid <- round(seq(1.05, 4.00, by = 0.05), 2)
  ratios <- sort(unique(c(1, grid, 1 / grid, 1.25, 1.5, 2.0, 1 / 1.25, 1 / 1.5, 1 / 2.0, overall, imp$ratio[is.finite(imp$ratio)])))
  t0 <- Sys.time(); curve <- run_s6(p1, tag, ratios); cat(tag, "S6 minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n")
  curve[, label := ""]
  curve[abs(ratio - overall) < 1e-12, label := "pooled-cell ratio, all P1 donors"]
  for (i in seq_len(nrow(imp))) curve[abs(ratio - imp$ratio[i]) < 1e-12, label := paste0("pooled-cell ratio, ", imp$dataset[i])]
  curve[ratio %in% c(1.25, 1.5, 2.0), label := ifelse(label == "", "pre-specified", label)]
  curve[abs(ratio - 1) < 1e-12, label := "null (type I error)"]
  allS6[[tag]] <- curve
  mdrs[[tag]] <- data.table(set = tag, MDR_enrichment_80pct = mdr(curve, TRUE), MDR_reduction_80pct = mdr(curve, FALSE),
                            pooled_ratio_overall = overall,
                            pooled_ratios_by_cohort = paste(sprintf("%s=%.4f", imp$dataset, imp$ratio), collapse = "; "))
}
fwrite(rbindlist(allP1, fill = TRUE), file.path(OUT, "P1_treg_eutopic_vs_control.csv"))
fwrite(rbindlist(allS1, fill = TRUE), file.path(OUT, "S1_all_states_P1_design.csv"))
fwrite(rbindlist(allS5, fill = TRUE), file.path(OUT, "S5_robustness.csv"))
if (length(allS7)) fwrite(rbindlist(allS7, fill = TRUE), file.path(OUT, "S7_cycle_phase_sensitivity.csv"))
fwrite(rbindlist(allS4, fill = TRUE), file.path(OUT, "S4_sample_level_glmm.csv"))
fwrite(rbindlist(allS6, fill = TRUE), file.path(OUT, "S6_power_curve.csv"))
fwrite(rbindlist(mdrs, fill = TRUE), file.path(OUT, "S6_minimum_detectable_ratio.csv"))
s2 <- run_s2()
fwrite(s2$R, file.path(OUT, "S2_paired_lesion_vs_eutopic.csv"))
fwrite(s2$per, file.path(OUT, "S2_per_donor_differences.csv"))

# ------------------------------------------------------------------ descriptive M2 programme (not pre-specified)
m2 <- list()
if (file.exists(file.path(IN, "m2_p1.csv"))) {
  d <- fread(file.path(IN, "m2_p1.csv")); d$group <- factor(d$group, levels = c("control", "eutopic"))
  for (tag in unique(d$set)) {
    dd <- d[set == tag]
    if (length(unique(dd$group)) < 2) next
    fl <- if (length(unique(dd$dataset)) > 1) M2_mean ~ group + dataset else M2_mean ~ group
    m <- lm(fl, data = dd); co <- summary(m)$coefficients["groupeutopic", ]; ci <- confint(m)["groupeutopic", ]
    m2[[length(m2) + 1]] <- data.table(set = tag, design = "P1 design (eutopic vs control endometrium), OLS on donor mean score + cohort",
                                       estimate = co[1], ci_lo = ci[1], ci_hi = ci[2], p = co[4],
                                       n_control = sum(dd$group == "control"), n_eutopic = sum(dd$group == "eutopic"))
  }
}
if (file.exists(file.path(IN, "m2_s2.csv"))) {
  d <- fread(file.path(IN, "m2_s2.csv"))
  w <- dcast(d, donor_id + dataset ~ tissue, value.var = "M2_mean"); w <- w[!is.na(lesion) & !is.na(eutopic)]
  w[, diff := lesion - eutopic]
  if (nrow(w) >= 2) {
  wt <- wilcox.test(w$diff, exact = TRUE, conf.int = TRUE)
  m2[[length(m2) + 1]] <- data.table(set = "S2 donors", design = "S2 design (lesion - eutopic, same woman), exact Wilcoxon + Hodges-Lehmann",
                                     estimate = unname(wt$estimate), ci_lo = wt$conf.int[1], ci_hi = wt$conf.int[2], p = wt$p.value,
                                     n_control = NA, n_eutopic = nrow(w), n_lesion_higher = sum(w$diff > 0))
  }
  fwrite(w, file.path(OUT, "M2_programme_S2_per_donor.csv"))
}
if (length(m2)) fwrite(rbindlist(m2, fill = TRUE), file.path(OUT, "M2_programme_descriptive.csv"))
cat("R3_models.R done\n")
