#!/usr/bin/env python
"""R5_benchmark_revision.py - cross-disease calibration benchmark, revision analyses B1-B5.

Locked plan: docs/ANALYSIS_PLAN_revision.md, section 6. Census cell metadata (release 2025-11-08,
pinned) are pulled and aggregated by scripts/revision/R5_census_pull.py, which must run first.

Steps
  0. Rebuild the candidate settings with the archived logic (cell settings_2103 in
     docs/revision/archived_pipeline_code.json) and check them value by value and row by row
     against data/interim/cxg_case_control_settings.csv (524 rows).
  1. Rebuild every setting's donor x cell-type matrix (archived cell build_setting_2208) and
     recompute, with the submitted implementation benchmark/scripts/unit_of_replication.py
     (imported unmodified), the pooled chi-square p, the donor-level Mann-Whitney p and both
     permutation false-positive rates (FPR; 1,000 label permutations across donors, seed = setting
     row index, as in archived cell run_2210); check them against results/tables/benchmark_tests.csv.
     The permutation draws are regenerated (same generator, same calls, same order) so that the
     extra tests below see exactly the same 1,000 permutations; the regenerated draws are verified
     by reproducing the submitted implementation's donor-level and pooled FPR bit for bit.
  2. B3, quasi-binomial GLM on donor-level counts: logit(p) ~ case, binomial variance times a
     dispersion phi = Pearson X^2 / (D - 2), D = donors with >= 1 cell of the tested types.
     With one binary covariate the binomial MLE equals the pooled proportion of each arm, so
     everything has a closed form and is vectorised over permutations x cell types.
       primary   : Wald t = log-OR / SE on D - 2 df (R summary.glm, family = quasibinomial).
                   If either arm's pooled proportion is 0 or 1 the MLE is at infinity and the
                   Wald statistic is undefined; p is set to 1, its limit (R returns p > 0.99
                   when one arm has no cells of the type).
       secondary : quasi-likelihood F test, F = G / phi on (1, D - 2) df (R anova.glm,
                   test = "F"), where G is the binomial deviance reduction (the G statistic of
                   the pooled 2 x 2 table). Declared before the benchmark-wide run as a
                   robustness check, because the Wald test cannot reject when an arm has no cells
                   of the type (Hauck-Donner effect).
     The closed forms are checked against R's glm()/anova() for every comparison by
     scripts/revision/R5_qb_crosscheck.R (results/tables/revision/benchmark_B3_R_crosscheck*.csv).
  3. B1: strata by the smaller arm (3, 4, 5-9, >=10 donors). FPR of every test (median, IQR) per
     comparison and per setting; share of pooled-significant results (p_pooled < 0.05) not upheld
     at donor level (p_donor >= 0.05), restricted to settings where the two-sided exact
     Mann-Whitney test can reach P <= 0.05, i.e. minimum attainable P = 2 / C(n_ctrl + n_case,
     n_case) <= 0.05; the unrestricted share is reported alongside.
  4. B2: sidedness from the code, and numerically against SciPy (mannwhitneyu two-sided,
     chi2_contingency without continuity correction).
  5. B4: 524 vs 523 settings; donor reuse within and across settings; per-comparison versus
     per-setting (and per-dataset) weighting; ties: exact null (both arms <= 12 donors) versus
     normal approximation, how ties enter each, and what tie-aware versions change (exact
     conditional null of the mid-rank sum for the exact path; tie-corrected variance for the
     normal path), for observed p values and FPR.
  6. B5: the dementia exception in the by-disease results.

Run from the repository root (about 30 s on one core), then the R check, figure and report:
    python scripts/revision/R5_benchmark_revision.py
    Rscript scripts/revision/R5_qb_crosscheck.R
    python scripts/revision/R5_benchmark_figure.py
    python scripts/revision/R5_benchmark_report.py

Inputs
  $EAOC_SCRATCH_ROOT/benchmark/cxg_counts_2025-11-08.parquet      (R5_census_pull.py)
  $EAOC_SCRATCH_ROOT/benchmark/cxg_category_order_2025-11-08.json (R5_census_pull.py)
  results/tables/revision/benchmark_census_datasets.csv                    (R5_census_pull.py)
  data/interim/cxg_case_control_settings.csv, results/tables/benchmark_tests.csv,
  results/tables/benchmark_by_disease.csv, benchmark/scripts/unit_of_replication.py
Outputs (results/tables/revision/)
  benchmark_settings_revision.csv       one row per candidate setting (524)
  benchmark_tests_revision.csv          one row per comparison (6,111), all tests and checks
  benchmark_B1_strata.csv               B1 (+ B3 columns) by stratum of the smaller arm
  benchmark_B2_sidedness.csv            numerical agreement with SciPy
  benchmark_B3_agreement.csv            significance calls of the four tests on observed labels
  benchmark_B4_reconciliation.csv       524 -> 523 -> 6,111
  benchmark_B4_donor_reuse.csv          donor and cell reuse metrics
  benchmark_B4_donor_appearances.csv    settings in which each donor appears
  benchmark_B4_weighting.csv            per comparison / per setting / per dataset summaries
  benchmark_B4_ties.csv                 tie handling and its consequences
  benchmark_B4_implementation_notes.csv defects/degeneracies of the submitted pipeline, quantified
  benchmark_B4_reuse_sensitivity.csv    POST HOC (not in the locked plan): headline numbers with
                                        single-type settings, duplicated cells and donors in both
                                        arms removed; descriptive only
  benchmark_B5_by_disease.csv           by-disease summary (all diseases)
  benchmark_B5_dementia_settings.csv    the settings behind the dementia row
  benchmark_B5_dementia_split.csv       dementia single-type vs multi-type vs other diseases
  benchmark_donor_celltype_counts.csv.gz  donor x cell-type counts of every analysed setting
  benchmark_setting_donors.csv.gz       donors (arm, totals) of every analysed setting
  benchmark_figdata_fpr_long.csv, benchmark_figdata_not_upheld.csv,
  benchmark_figdata_by_disease.csv      data for the revised supplementary figure
  benchmark_summary.json                every headline number used in the report
"""
import json
import os
import sys
import time
import warnings
from math import comb

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import xlogy

CENSUS_VERSION = "2025-11-08"
_SCRATCH_ROOT = os.environ.get("EAOC_SCRATCH_ROOT", os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "scratch"))  # large intermediates; see scripts/revision/README.md
SCRATCH = os.path.join(_SCRATCH_ROOT, "benchmark")
TAB = "results/tables/revision"
ALPHA = 0.05
N_PERM = 1000
NORMAL = "normal"
KEY7 = ["dataset_id", "tissue_general", "assay", "suspension_type", "disease", "donor_id",
        "cell_type"]
GRP = ["dataset_id", "tissue_general", "assay", "suspension_type"]
STRATA = ["3", "4", "5-9", ">=10"]

sys.path.insert(0, "benchmark/scripts")
import unit_of_replication as uor  # noqa: E402  submitted implementation, not modified


# =============================================================================== inputs
def load_counts():
    cnt8 = pd.read_parquet(f"{SCRATCH}/cxg_counts_{CENSUS_VERSION}.parquet")
    order = json.load(open(f"{SCRATCH}/cxg_category_order_{CENSUS_VERSION}.json"))
    for c in KEY7:                     # Census category order (lexicographic in this release)
        cnt8[c] = cnt8[c].cat.set_categories(order[c])
    cnt = cnt8.groupby(KEY7, observed=True, sort=True)["n"].sum().reset_index()
    return cnt8, cnt


def rebuild_settings(cnt):
    """Archived cell settings_2103 (same grouping, thresholds and sort)."""
    g = (cnt.groupby(GRP + ["disease", "donor_id"], observed=True)["n"].sum()
            .rename("n_cells").reset_index())
    ds = []
    for (d, t, a, s), sub in g.groupby(GRP, observed=True):
        ctrl = sub[sub.disease == NORMAL]
        for dis, dsub in sub[sub.disease != NORMAL].groupby("disease", observed=True):
            if len(ctrl) >= 3 and len(dsub) >= 3:
                ds.append({"dataset_id": d, "tissue": t, "assay": a, "susp": s, "disease": dis,
                           "n_ctrl": len(ctrl), "n_case": len(dsub),
                           "cells": int(ctrl.n_cells.sum() + dsub.n_cells.sum())})
    cc = pd.DataFrame(ds).sort_values(["disease", "cells"], ascending=[True, False])
    cc = cc.reset_index(drop=True)
    cc.insert(0, "setting_id", [f"S{i:04d}" for i in range(len(cc))])
    return cc


def build_setting(row, groups):
    """Archived cell build_setting_2208; also returns the full pivot and the keep mask."""
    m = groups[(row.dataset_id, row.tissue, row.assay, row.susp)]
    m = m[m.disease.isin([NORMAL, row.disease])]
    piv = m.pivot_table(index=["donor_id", "disease"], columns="cell_type", values="n",
                        aggfunc="sum", observed=True).fillna(0)
    grp = np.array([d != NORMAL for _, d in piv.index])
    N = piv.values.astype(float)
    keep = (N.sum(0) >= 50) & ((N > 0).sum(0) >= 3)
    return N[:, keep], grp, list(np.array(piv.columns)[keep]), piv, keep


# =============================================================================== tests
def perm_matrix(d, n1, n_perm, seed):
    """The permutation indicator exactly as unit_of_replication.permutation_fpr draws it."""
    rng = np.random.default_rng(seed)
    Pi = np.zeros((n_perm, d))
    for b in range(n_perm):
        Pi[b, rng.choice(d, n1, replace=False)] = 1.0
    return Pi


def uor_ranks(prop):
    """Mid-ranks per column, exactly as unit_of_replication.donor_u / permutation_fpr."""
    order = np.argsort(prop, axis=0, kind="mergesort")
    ranks = np.empty_like(prop)
    d = prop.shape[0]
    idx = np.arange(1, d + 1)[:, None]
    np.put_along_axis(ranks, order, np.broadcast_to(idx, prop.shape).astype(float), axis=0)
    for k in range(prop.shape[1]):
        col = prop[:, k]
        uniq, inv, cnts = np.unique(col, return_inverse=True, return_counts=True)
        if (cnts > 1).any():
            sums = np.zeros(len(uniq))
            np.add.at(sums, inv, ranks[:, k])
            ranks[:, k] = (sums / cnts)[inv]
    return ranks


def pooled_p_many(N, L):
    """unit_of_replication's chi-square, for every row of a label matrix L (labels x donors)."""
    tot = N.sum(1)
    grand = N.sum(0)
    n_cells = float(tot.sum())
    A = L @ N
    CA = (L @ tot)[:, None]
    B = grand[None, :] - A
    C = CA - A
    Dm = (n_cells - CA) - B
    with np.errstate(divide="ignore", invalid="ignore"):
        num = n_cells * (A * Dm - B * C) ** 2
        den = (A + B) * (C + Dm) * (A + C) * (B + Dm)
        stat = np.where(den > 0, num / np.where(den > 0, den, 1), 0.0)
    return stats.chi2.sf(stat, 1)


def quasibinomial(N, L):
    """Quasi-binomial GLM logit(p) ~ case for every column of N (donors x types) and every row
    of L (labels x donors, 1 = case). Returns dict of (labels x types) arrays."""
    N = np.asarray(N, float)
    L = np.atleast_2d(np.asarray(L, float))
    n = N.sum(1)
    w = n > 0
    df = int(w.sum()) - 2
    Q = np.zeros_like(N)
    Q[w] = N[w] ** 2 / n[w, None]
    A = L @ N
    NA = (L @ n)[:, None]
    QA = L @ Q
    C = N.sum(0)[None, :] - A
    NC = n.sum() - NA
    QC = Q.sum(0)[None, :] - QA
    pbar = N.sum(0)[None, :] / n.sum()
    with np.errstate(divide="ignore", invalid="ignore"):
        p1 = A / NA
        p0 = C / NC
        v1 = p1 * (1 - p1)
        v0 = p0 * (1 - p0)
        boundary = ~(v1 > 0) | ~(v0 > 0)
        x2 = (np.where(v1 > 0, (QA - A ** 2 / NA) / v1, 0.0)
              + np.where(v0 > 0, (QC - C ** 2 / NC) / v0, 0.0))
        phi = np.maximum(x2, 0.0) / df
        beta = (np.log(p1) - np.log1p(-p1)) - (np.log(p0) - np.log1p(-p0))
        se = np.sqrt(phi * (1.0 / (NA * v1) + 1.0 / (NC * v0)))
        t = beta / se
        p_wald = np.where(boundary, 1.0, 2.0 * stats.t.sf(np.abs(t), df))
        G = 2.0 * (xlogy(A, p1 / pbar) + xlogy(NA - A, (1 - p1) / (1 - pbar))
                   + xlogy(C, p0 / pbar) + xlogy(NC - C, (1 - p0) / (1 - pbar)))
        G = np.where((pbar > 0) & (pbar < 1), np.maximum(np.nan_to_num(G, nan=0.0), 0.0), 0.0)
        F = G / phi
        p_F = np.where(G > 0, stats.f.sf(F, 1, df), 1.0)
    return {"p_wald": p_wald, "p_F": p_F, "log_or": np.where(boundary, np.nan, beta),
            "t": np.where(boundary, np.nan, t), "phi": phi, "boundary": boundary, "df": df}


def exact_cond_null(r2, n1):
    """Exact permutation null of the doubled mid-rank sum of n1 donors (ties kept)."""
    r2 = np.asarray(r2, int)
    smax = int(r2.sum())
    dp = np.zeros((n1 + 1, smax + 1))
    dp[0, 0] = 1.0
    for x in r2:
        prev = dp[:-1, : smax + 1 - x].copy()
        dp[1:, x:] += prev
    f = dp[n1] / dp[n1].sum()
    return np.cumsum(f), np.cumsum(f[::-1])[::-1]          # P(S <= s), P(S >= s)


def tie_aware_p(ranks_k, n1, n2, s2, u, path):
    """Two-sided donor-level p that accounts for ties.
    exact path : exact conditional null of the mid-rank sum (s2 = doubled case rank sums).
    normal path: continuity-corrected normal approximation with the tie-corrected variance."""
    d = n1 + n2
    if path == "exact":
        cdf, sf = exact_cond_null(np.rint(2 * ranks_k).astype(int), n1)
        s2 = np.asarray(s2, int)
        return np.minimum(1.0, 2.0 * np.minimum(cdf[s2], sf[s2]))
    _, cnts = np.unique(ranks_k, return_counts=True)
    tie_term = float((cnts ** 3 - cnts).sum()) / (d * (d - 1))
    return np.minimum(1.0, uor._mwu_p_normal(np.asarray(u, float), n1, n2, tie_term))


def min_attainable_p(n1, n2):
    return min(1.0, 2.0 / comb(n1 + n2, n1))


def stratum(m):
    return "3" if m == 3 else "4" if m == 4 else "5-9" if m <= 9 else ">=10"


# =============================================================================== per setting
def analyse_setting(i, row, groups):
    N, grp, cts, piv, keep = build_setting(row, groups)
    donors = pd.DataFrame(list(piv.index), columns=["donor_id", "disease"])
    donors["arm"] = np.where(grp, "case", "control")
    donors["cells_all_types"] = piv.values.sum(1).astype(int)
    donors["cells_tested_types"] = N.sum(1).astype(int)
    donors.insert(0, "setting_id", row.setting_id)
    srec = {"setting_id": row.setting_id, "n_types_present": int(piv.shape[1]),
            "n_types_tested": int(N.shape[1]), "n_donor_rows": int(len(donors)),
            "n_distinct_donor_ids": int(donors.donor_id.nunique()),
            "n_donors_in_both_arms": int(len(donors) - donors.donor_id.nunique()),
            "n_donors_zero_tested_cells": int((N.sum(1) == 0).sum()) if N.shape[1] else None}
    P = piv.values
    mask = (P > 0) | keep[None, :]
    di, ki = np.nonzero(mask)
    counts = pd.DataFrame({"setting_id": row.setting_id,
                           "donor_id": donors.donor_id.values[di],
                           "disease": donors.disease.values[di],
                           "arm": donors.arm.values[di],
                           "cell_type": np.asarray(piv.columns)[ki],
                           "n": P[di, ki].astype(int), "tested": keep[ki]})
    if N.shape[1] == 0 or grp.sum() < 3 or (~grp).sum() < 3:
        srec["analysed"] = False
        srec["reason_not_analysed"] = ("no cell type with >= 50 cells in >= 3 donors"
                                       if N.shape[1] == 0 else "fewer than 3 donors in an arm")
        return srec, None, donors, counts
    srec["analysed"] = True
    D, K = N.shape
    n1 = int(grp.sum())
    n2 = D - n1
    tot = N.sum(1)
    with np.errstate(divide="ignore", invalid="ignore"):
        prop = N / N.sum(1, keepdims=True)
    # ---- submitted implementation (observed p and FPR)
    p_pool = uor.pooled_p(N, grp)
    p_don, _, _ = uor.donor_p(prop, grp)
    fpr_pool, fpr_don = uor.permutation_fpr(N, grp, n_perm=N_PERM, alpha=ALPHA, seed=i)
    # ---- the same permutations, regenerated and verified
    Pi = perm_matrix(D, n1, N_PERM, seed=i)
    ranks = uor_ranks(prop)
    u_perm = Pi @ ranks - n1 * (n1 + 1) / 2.0
    pd_perm = uor.mwu_p(u_perm, n1, n2)
    pp_perm = pooled_p_many(N, Pi)
    perm_ok = (np.array_equal((pd_perm < ALPHA).mean(0), fpr_don)
               and np.array_equal((pp_perm < ALPHA).mean(0), fpr_pool))
    srec["permutations_verified"] = bool(perm_ok)
    # ---- B3 quasi-binomial: observed and the same permutations
    qo = quasibinomial(N, grp[None, :])
    qp = quasibinomial(N, Pi)
    # ---- ties
    path = "exact" if max(n1, n2) <= uor.EXACT_MAX else "normal"
    u_obs = grp.astype(float) @ ranks - n1 * (n1 + 1) / 2.0
    s2_obs = np.rint(2 * (grp.astype(float) @ ranks)).astype(int)
    s2_perm = np.rint(2 * (Pi @ ranks)).astype(int)
    recs = []
    xc, xn = prop[grp], prop[~grp]
    for k, ct in enumerate(cts):
        vals, cnts = np.unique(prop[:, k], return_counts=True)
        p_tie = tie_aware_p(ranks[:, k], n1, n2, [s2_obs[k]], [u_obs[k]], path)[0]
        p_tie_perm = tie_aware_p(ranks[:, k], n1, n2, s2_perm[:, k], u_perm[:, k], path)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                p_sc = stats.mannwhitneyu(xc[:, k], xn[:, k], alternative="two-sided",
                                          method="exact" if path == "exact" else "asymptotic",
                                          use_continuity=True).pvalue
            except Exception:
                p_sc = np.nan
            a = N[grp, k].sum()
            b = N[~grp, k].sum()
            c = tot[grp].sum() - a
            dd = tot[~grp].sum() - b
            try:
                p_chi = stats.chi2_contingency([[a, c], [b, dd]], correction=False)[1]
            except Exception:
                p_chi = np.nan
        recs.append({
            "setting_id": row.setting_id, "setting_index": i, "dataset_id": row.dataset_id,
            "disease": row.disease, "tissue": row.tissue, "assay": row.assay,
            "suspension_type": row.susp, "cell_type": ct, "n_ctrl": n2, "n_case": n1,
            "n_types_tested": K, "n_cells": int(N[:, k].sum()),
            "cells_per_donor_median": float(np.median(tot)),
            "prevalence": float(N[:, k].sum() / N.sum()),
            "prop_cv": float(np.std(prop[:, k]) / max(np.mean(prop[:, k]), 1e-9)),
            "p_pooled": float(p_pool[k]), "p_donor": float(p_don[k]),
            "fpr_pooled": float(fpr_pool[k]), "fpr_donor": float(fpr_don[k]),
            "qb_log_or": float(qo["log_or"][0, k]), "qb_dispersion": float(qo["phi"][0, k]),
            "qb_t": float(qo["t"][0, k]), "qb_df": int(qo["df"]),
            "qb_boundary": bool(qo["boundary"][0, k]),
            "p_qb_wald": float(qo["p_wald"][0, k]), "p_qb_F": float(qo["p_F"][0, k]),
            "fpr_qb_wald": float((qp["p_wald"][:, k] < ALPHA).mean()),
            "fpr_qb_F": float((qp["p_F"][:, k] < ALPHA).mean()),
            "qb_perm_boundary_frac": float(qp["boundary"][:, k].mean()),
            "qb_perm_dispersion_median": float(np.median(qp["phi"][:, k])),
            "mwu_path": path, "n_distinct_donor_props": int(len(vals)),
            "has_ties": bool((cnts > 1).any()), "n_donors_zero": int((N[:, k] == 0).sum()),
            "u_obs": float(u_obs[k]), "u_half_integer": bool(abs(u_obs[k] % 1 - 0.5) < 1e-9),
            "p_donor_tieaware": float(p_tie),
            "fpr_donor_tieaware": float((p_tie_perm < ALPHA).mean()),
            "p_donor_scipy": float(p_sc), "p_pooled_scipy": float(p_chi),
        })
    return srec, recs, donors, counts


# =============================================================================== summaries
def q(x, p):
    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    return float(np.quantile(x, p)) if len(x) else np.nan


def share(num, den):
    return float(num / den) if den else np.nan


def stratum_summary(T, Sset, label):
    """B1 + B3 numbers for one subset of comparisons T (and its settings Sset)."""
    sig = T.p_pooled < ALPHA
    feas = T.donor_test_can_reach_alpha
    out = {"stratum": label, "n_settings": int(T.setting_id.nunique()),
           "n_comparisons": int(len(T)),
           "n_settings_donor_test_can_reach_alpha": int(T[feas].setting_id.nunique()),
           "n_comparisons_donor_test_can_reach_alpha": int(feas.sum())}
    for test in ["pooled", "donor", "qb_wald", "qb_F", "donor_tieaware"]:
        col = f"fpr_{test}"
        out[f"{col}_median"] = q(T[col], 0.5)
        out[f"{col}_q1"] = q(T[col], 0.25)
        out[f"{col}_q3"] = q(T[col], 0.75)
        ps = Sset[f"{col}_setting_median"]
        out[f"{col}_per_setting_median"] = q(ps, 0.5)
        out[f"{col}_per_setting_q1"] = q(ps, 0.25)
        out[f"{col}_per_setting_q3"] = q(ps, 0.75)
    out["n_pooled_sig"] = int(sig.sum())
    out["n_pooled_sig_not_upheld_donor"] = int((sig & (T.p_donor >= ALPHA)).sum())
    out["share_not_upheld_donor_unrestricted"] = share(out["n_pooled_sig_not_upheld_donor"],
                                                       out["n_pooled_sig"])
    out["n_pooled_sig_restricted"] = int((sig & feas).sum())
    out["n_pooled_sig_not_upheld_donor_restricted"] = int((sig & feas & (T.p_donor >= ALPHA)).sum())
    out["share_not_upheld_donor_restricted"] = share(
        out["n_pooled_sig_not_upheld_donor_restricted"], out["n_pooled_sig_restricted"])
    for test in ["qb_wald", "qb_F"]:
        nu = int((sig & (T[f"p_{test}"] >= ALPHA)).sum())
        out[f"n_pooled_sig_not_upheld_{test}"] = nu
        out[f"share_not_upheld_{test}"] = share(nu, out["n_pooled_sig"])
    for test in ["pooled", "donor", "qb_wald", "qb_F"]:
        out[f"observed_reject_rate_{test}"] = float((T[f"p_{test}"] < ALPHA).mean())
    return out


def main():
    t_start = time.time()
    os.makedirs(TAB, exist_ok=True)
    summary = {"census_version": CENSUS_VERSION, "alpha": ALPHA, "n_perm": N_PERM}

    # ---------------------------------------------------------------- step 0: settings
    cnt8, cnt = load_counts()
    summary["census_cells"] = int(cnt.n.sum())
    cc = rebuild_settings(cnt)
    orig_s = pd.read_csv("data/interim/cxg_case_control_settings.csv")
    cols = ["dataset_id", "tissue", "assay", "susp", "disease", "n_ctrl", "n_case", "cells"]
    same_len = len(cc) == len(orig_s)
    rowwise = (same_len and bool((cc[cols].astype(str).values
                                  == orig_s[cols].astype(str).values).all()))
    summary["settings_rebuilt"] = int(len(cc))
    summary["settings_submitted_csv"] = int(len(orig_s))
    summary["settings_identical_row_by_row"] = rowwise
    assert rowwise, "rebuilt settings differ from data/interim/cxg_case_control_settings.csv"

    groups = {k: v for k, v in cnt.groupby(GRP, observed=True)}
    dsets = pd.read_csv(f"{TAB}/benchmark_census_datasets.csv")
    dmeta = dsets.set_index("dataset_id")[["collection_id", "collection_name", "dataset_title"]]

    # primary-cell fraction per setting (B4: cells duplicated across Census datasets)
    c8 = cnt8.groupby(GRP + ["disease", "is_primary_data"], observed=True)["n"].sum().reset_index()

    srecs, trecs, dlist, clist = [], [], [], []
    for i, row in cc.iterrows():
        srec, recs, donors, counts = analyse_setting(i, row, groups)
        sub = c8[(c8.dataset_id == row.dataset_id) & (c8.tissue_general == row.tissue)
                 & (c8.assay == row.assay) & (c8.suspension_type == row.susp)
                 & (c8.disease.isin([NORMAL, row.disease]))]
        srec["frac_cells_primary"] = float(sub.loc[sub.is_primary_data, "n"].sum() / sub.n.sum())
        srecs.append(srec)
        dlist.append(donors)
        clist.append(counts)
        if recs:
            trecs.extend(recs)
        if i % 100 == 0:
            print(f"{i}/{len(cc)} settings, {len(trecs)} comparisons, "
                  f"{time.time() - t_start:.0f}s", flush=True)
    S = cc.merge(pd.DataFrame(srecs), on="setting_id")
    S = S.join(dmeta, on="dataset_id")
    T = pd.DataFrame(trecs)
    donors_all = pd.concat(dlist, ignore_index=True)
    counts_all = pd.concat(clist, ignore_index=True)

    # ---------------------------------------------------------------- step 1: reproduction
    orig = pd.read_csv("results/tables/benchmark_tests.csv")
    key = ["setting_id", "cell_type"]
    m = T.merge(orig[key + ["n_ctrl", "n_case", "n_cells", "p_pooled", "p_donor",
                            "fpr_pooled", "fpr_donor"]],
                on=key, how="outer", suffixes=("", "_submitted"), indicator=True)
    summary["comparisons_rebuilt"] = int((m._merge != "right_only").sum())
    summary["comparisons_submitted"] = int(len(orig))
    summary["comparisons_matched"] = int((m._merge == "both").sum())
    both = m[m._merge == "both"]
    rep = {
        "max_abs_diff_p_pooled": float((both.p_pooled - both.p_pooled_submitted).abs().max()),
        "max_abs_diff_p_donor": float((both.p_donor - both.p_donor_submitted).abs().max()),
        "max_abs_diff_fpr_pooled": float((both.fpr_pooled - both.fpr_pooled_submitted).abs().max()),
        "max_abs_diff_fpr_donor": float((both.fpr_donor - both.fpr_donor_submitted).abs().max()),
        "n_mismatch_n_cells": int((both.n_cells != both.n_cells_submitted).sum()),
        "n_mismatch_arms": int(((both.n_ctrl != both.n_ctrl_submitted)
                                | (both.n_case != both.n_case_submitted)).sum()),
        "all_permutations_verified": bool(S.loc[S.analysed, "permutations_verified"].all()),
    }
    summary["reproduction"] = rep
    T = m.drop(columns=["_merge", "n_ctrl_submitted", "n_case_submitted", "n_cells_submitted"])
    T["reproduces_submitted"] = (
        ((T.p_pooled - T.p_pooled_submitted).abs() < 1e-12)
        & ((T.p_donor - T.p_donor_submitted).abs() < 1e-12)
        & (T.fpr_pooled == T.fpr_pooled_submitted) & (T.fpr_donor == T.fpr_donor_submitted))
    summary["comparisons_reproduced_exactly"] = int(T.reproduces_submitted.sum())

    # ---------------------------------------------------------------- annotations
    T["min_arm"] = T[["n_ctrl", "n_case"]].min(axis=1)
    T["stratum"] = T.min_arm.map(stratum)
    T["min_attainable_p_exact_mwu"] = [min_attainable_p(a, b) for a, b in zip(T.n_ctrl, T.n_case)]
    T["donor_test_can_reach_alpha"] = T.min_attainable_p_exact_mwu <= ALPHA
    T["degenerate_single_type"] = T.n_types_tested == 1
    T = T.join(dmeta, on="dataset_id")
    for c in ["p_pooled", "p_donor", "p_qb_wald", "p_qb_F"]:
        T[c.replace("p_", "sig_")] = T[c] < ALPHA
    T["sig_pooled_restricted"] = T.sig_pooled & T.donor_test_can_reach_alpha
    S["min_arm"] = S[["n_ctrl", "n_case"]].min(axis=1)
    S["stratum"] = S.min_arm.map(stratum)
    S["min_attainable_p_exact_mwu"] = [min_attainable_p(a, b) for a, b in zip(S.n_ctrl, S.n_case)]
    S["donor_test_can_reach_alpha"] = S.min_attainable_p_exact_mwu <= ALPHA
    for test in ["pooled", "donor", "qb_wald", "qb_F", "donor_tieaware"]:
        med = T.groupby("setting_id")[f"fpr_{test}"].median()
        S[f"fpr_{test}_setting_median"] = S.setting_id.map(med)
    S["n_comparisons"] = S.setting_id.map(T.groupby("setting_id").size()).fillna(0).astype(int)
    S.to_csv(f"{TAB}/benchmark_settings_revision.csv", index=False)
    T.to_csv(f"{TAB}/benchmark_tests_revision.csv", index=False)
    SA = S[S.analysed]
    summary["settings_analysed"] = int(len(SA))
    summary["settings_not_analysed"] = S.loc[~S.analysed, ["setting_id", "dataset_id", "disease",
                                                          "tissue", "n_ctrl", "n_case", "cells",
                                                          "reason_not_analysed"]].to_dict("records")
    summary["n_comparisons"] = int(len(T))
    summary["n_diseases"] = int(T.disease.nunique())
    summary["n_datasets"] = int(T.dataset_id.nunique())

    # ---------------------------------------------------------------- B1 (+B3) strata
    rows = []
    for lab in STRATA + ["all"]:
        Tt = T if lab == "all" else T[T.stratum == lab]
        St = SA if lab == "all" else SA[SA.stratum == lab]
        rows.append(stratum_summary(Tt, St, lab))
    # stratum 3 split by whether the donor-level test can reach alpha (3v3, 3v4 versus 3v>=5)
    for lab, sel in [("3: 3v3 or 3v4 (cannot reach 0.05)", ~T.donor_test_can_reach_alpha),
                     ("3: 3 v >=5 (can reach 0.05)", T.donor_test_can_reach_alpha)]:
        Tt = T[(T.stratum == "3") & sel]
        St = SA[SA.setting_id.isin(Tt.setting_id.unique())]
        rows.append(stratum_summary(Tt, St, lab))
    # same with the single-cell-type (degenerate) comparisons removed, for B5
    for lab in STRATA + ["all"]:
        Tt = T[~T.degenerate_single_type]
        Tt = Tt if lab == "all" else Tt[Tt.stratum == lab]
        St = SA[SA.setting_id.isin(Tt.setting_id.unique())]
        rows.append(stratum_summary(Tt, St, f"{lab} | excluding single-type settings"))
    B1 = pd.DataFrame(rows)
    B1.to_csv(f"{TAB}/benchmark_B1_strata.csv", index=False)
    summary["B1"] = B1.set_index("stratum").to_dict("index")
    arms = (T.groupby(["n_ctrl", "n_case"]).agg(n_comparisons=("cell_type", "size"),
                                              n_settings=("setting_id", "nunique"))
            .reset_index())
    arms["min_attainable_p_exact_mwu"] = [min_attainable_p(a, b) for a, b in
                                          zip(arms.n_ctrl, arms.n_case)]
    summary["infeasible_arm_sizes"] = arms[arms.min_attainable_p_exact_mwu > ALPHA].to_dict("records")

    # ---------------------------------------------------------------- B2 sidedness vs SciPy
    b2 = []
    for path in ["exact", "normal"]:
        for ties in [False, True]:
            Tt = T[(T.mwu_path == path) & (T.has_ties == ties) & T.p_donor_scipy.notna()]
            d = (Tt.p_donor.clip(upper=1) - Tt.p_donor_scipy).abs()
            b2.append({"check": "donor Mann-Whitney vs scipy.stats.mannwhitneyu(two-sided, "
                                + ("exact" if path == "exact" else "asymptotic, continuity") + ")",
                       "mwu_path": path, "ties_present": ties, "n_comparisons": int(len(Tt)),
                       "max_abs_diff": float(d.max()) if len(Tt) else np.nan,
                       "n_abs_diff_gt_1e-9": int((d > 1e-9).sum()),
                       "n_significance_call_differs": int(((Tt.p_donor < ALPHA)
                                                           != (Tt.p_donor_scipy < ALPHA)).sum())})
    Tt = T[T.p_pooled_scipy.notna()]
    d = (Tt.p_pooled - Tt.p_pooled_scipy).abs()
    b2.append({"check": "pooled chi-square vs scipy.stats.chi2_contingency(correction=False)",
               "mwu_path": "", "ties_present": "", "n_comparisons": int(len(Tt)),
               "max_abs_diff": float(d.max()), "n_abs_diff_gt_1e-9": int((d > 1e-9).sum()),
               "n_significance_call_differs": int(((Tt.p_pooled < ALPHA)
                                                   != (Tt.p_pooled_scipy < ALPHA)).sum())})
    b2.append({"check": "pooled chi-square not computable by scipy (a zero margin)",
               "mwu_path": "", "ties_present": "", "n_comparisons": int(T.p_pooled_scipy.isna().sum()),
               "max_abs_diff": np.nan, "n_abs_diff_gt_1e-9": 0, "n_significance_call_differs": 0})
    b2.append({"check": "submitted donor p values above 1 (normal path, |U - mu| < 0.5)",
               "mwu_path": "normal", "ties_present": "", "n_comparisons": int((T.p_donor > 1).sum()),
               "max_abs_diff": float(T.p_donor.max() - 1) if (T.p_donor > 1).any() else 0.0,
               "n_abs_diff_gt_1e-9": int((T.p_donor > 1).sum()), "n_significance_call_differs": 0})
    B2 = pd.DataFrame(b2)
    B2.to_csv(f"{TAB}/benchmark_B2_sidedness.csv", index=False)
    summary["B2"] = B2.to_dict("records")

    # ---------------------------------------------------------------- B3 agreement
    b3 = (T.groupby(["sig_pooled", "sig_donor", "sig_qb_wald", "sig_qb_F"]).size()
            .rename("n_comparisons").reset_index())
    b3.to_csv(f"{TAB}/benchmark_B3_agreement.csv", index=False)
    nd = T[~T.degenerate_single_type]
    summary["B3"] = {
        "observed_boundary_comparisons": int(T.qb_boundary.sum()),
        "observed_boundary_nondegenerate": int(nd.qb_boundary.sum()),
        "perm_boundary_frac_median_nondegenerate": q(nd.qb_perm_boundary_frac, 0.5),
        "n_comparisons_any_perm_boundary_nondegenerate": int((nd.qb_perm_boundary_frac > 0).sum()),
        "dispersion_observed_median": q(nd.qb_dispersion, 0.5),
        "dispersion_observed_q1": q(nd.qb_dispersion, 0.25),
        "dispersion_observed_q3": q(nd.qb_dispersion, 0.75),
        "dispersion_perm_median_median": q(nd.qb_perm_dispersion_median, 0.5),
        "frac_dispersion_gt_1": float((nd.qb_dispersion > 1).mean()),
        "spearman_fpr_pooled_vs_dispersion": float(stats.spearmanr(nd.fpr_pooled,
                                                                   nd.qb_perm_dispersion_median)[0]),
        "n_sig_donor_not_qb_wald": int((T.sig_donor & ~T.sig_qb_wald).sum()),
        "n_sig_qb_wald_not_donor": int((~T.sig_donor & T.sig_qb_wald).sum()),
        "n_sig_both_donor_qb_wald": int((T.sig_donor & T.sig_qb_wald).sum()),
        "fpr_qb_wald_gt_0.10_n": int((T.fpr_qb_wald > 0.10).sum()),
        "fpr_qb_F_gt_0.10_n": int((T.fpr_qb_F > 0.10).sum()),
        "fpr_donor_gt_0.10_n": int((T.fpr_donor > 0.10).sum()),
        "fpr_pooled_gt_0.10_n": int((T.fpr_pooled > 0.10).sum()),
    }

    # ---------------------------------------------------------------- B4 reconciliation
    rec = [
        {"step": "candidate settings (>= 3 normal and >= 3 disease donors), rebuilt", "n": len(S)},
        {"step": "settings with >= 1 testable cell type (>= 50 cells, >= 3 donors)",
         "n": int(S.analysed.sum())},
        {"step": "settings not analysed", "n": int((~S.analysed).sum())},
        {"step": "comparisons (setting x cell type)", "n": int(len(T))},
        {"step": "comparisons in settings with a single testable cell type (proportion = 1 in "
                 "every donor)", "n": int(T.degenerate_single_type.sum())},
        {"step": "settings with a single testable cell type",
         "n": int((SA.n_types_tested == 1).sum())},
        {"step": "settings with exactly two testable cell types (the two tests mirror each other)",
         "n": int((SA.n_types_tested == 2).sum())},
        {"step": "diseases", "n": summary["n_diseases"]},
        {"step": "datasets", "n": summary["n_datasets"]},
    ]
    pd.DataFrame(rec).to_csv(f"{TAB}/benchmark_B4_reconciliation.csv", index=False)
    summary["B4_reconciliation"] = rec

    # ---------------------------------------------------------------- B4 donor reuse
    DA = donors_all[donors_all.setting_id.isin(SA.setting_id)].merge(
        S[["setting_id", "dataset_id", "tissue", "assay", "susp"]], on="setting_id")
    DA = DA.join(dmeta[["collection_id"]], on="dataset_id")
    DA["donor_key"] = DA.dataset_id.astype(str) + "|" + DA.donor_id.astype(str)
    DA["person_key"] = DA.collection_id.astype(str) + "|" + DA.donor_id.astype(str)
    grp_n = SA.groupby(["dataset_id", "tissue", "assay", "susp"]).size()
    SA_g = SA.join(grp_n.rename("settings_in_group"), on=["dataset_id", "tissue", "assay", "susp"])
    ctrl = DA[DA.arm == "control"]
    app = (DA.groupby("donor_key").agg(dataset_id=("dataset_id", "first"),
                                       donor_id=("donor_id", "first"),
                                       collection_id=("collection_id", "first"),
                                       n_settings=("setting_id", "nunique"),
                                       n_settings_as_control=("arm", lambda a: int((a == "control").sum())),
                                       n_settings_as_case=("arm", lambda a: int((a == "case").sum())))
              .reset_index())
    app.to_csv(f"{TAB}/benchmark_B4_donor_appearances.csv", index=False)
    pers = DA.groupby("person_key").agg(n_datasets=("dataset_id", "nunique"),
                                        n_settings=("setting_id", "nunique"))
    # settings whose donors (same collection, same donor_id) also appear in another dataset
    multi_ds_persons = set(pers.index[pers.n_datasets > 1])
    s_cross = DA[DA.person_key.isin(multi_ds_persons)].setting_id.unique()
    T_set_n = T.groupby("setting_id").size()
    reuse = {
        "analysed_settings": int(len(SA)),
        "dataset_tissue_assay_suspension_groups": int(len(grp_n)),
        "groups_with_more_than_one_setting": int((grp_n > 1).sum()),
        "settings_sharing_their_control_arm_with_another_setting":
            int((SA_g.settings_in_group > 1).sum()),
        "comparisons_in_settings_sharing_control_arm":
            int(T_set_n[SA_g.loc[SA_g.settings_in_group > 1, "setting_id"]].sum()),
        "max_settings_sharing_one_control_arm": int(grp_n.max()),
        "control_donor_slots": int(len(ctrl)),
        "distinct_control_donors": int(ctrl.donor_key.nunique()),
        "donor_slots_all_arms": int(len(DA)),
        "distinct_donors_dataset_level": int(DA.donor_key.nunique()),
        "donors_in_more_than_one_setting": int((app.n_settings > 1).sum()),
        "share_donors_in_more_than_one_setting": float((app.n_settings > 1).mean()),
        "settings_per_donor_median": float(app.n_settings.median()),
        "settings_per_donor_max": int(app.n_settings.max()),
        "donors_as_control_in_more_than_one_setting": int((app.n_settings_as_control > 1).sum()),
        "distinct_persons_collection_level": int(len(pers)),
        "persons_in_more_than_one_dataset": int((pers.n_datasets > 1).sum()),
        "settings_with_donors_also_in_another_dataset_of_same_collection": int(len(s_cross)),
        "settings_with_a_donor_in_both_arms": int((SA.n_donors_in_both_arms > 0).sum()),
        "donors_in_both_arms_total": int(SA.n_donors_in_both_arms.sum()),
        "comparisons_in_settings_with_a_donor_in_both_arms":
            int(T_set_n[SA.loc[SA.n_donors_in_both_arms > 0, "setting_id"]].sum()),
        "settings_with_no_primary_cells": int((SA.frac_cells_primary == 0).sum()),
        "comparisons_in_settings_with_no_primary_cells":
            int(T_set_n[SA.loc[SA.frac_cells_primary == 0, "setting_id"]].sum()),
        "settings_all_cells_primary": int((SA.frac_cells_primary == 1).sum()),
        "frac_cells_primary_median_over_settings": float(SA.frac_cells_primary.median()),
        "settings_with_donors_zero_tested_cells": int((SA.n_donors_zero_tested_cells > 0).sum()),
    }
    pd.DataFrame([{"metric": k, "value": v} for k, v in reuse.items()]).to_csv(
        f"{TAB}/benchmark_B4_donor_reuse.csv", index=False)
    summary["B4_reuse"] = reuse

    # ---------------------------------------------------------------- B4 weighting
    wrows = []
    for scheme, unit in [("per comparison", None), ("per setting", "setting_id"),
                         ("per dataset", "dataset_id")]:
        r = {"weighting": scheme}
        for test in ["pooled", "donor", "qb_wald", "qb_F"]:
            col = f"fpr_{test}"
            v = T[col] if unit is None else T.groupby(unit)[col].median()
            r[f"{col}_median"], r[f"{col}_q1"], r[f"{col}_q3"] = q(v, .5), q(v, .25), q(v, .75)
        for lab, sel in [("unrestricted", T.sig_pooled), ("restricted", T.sig_pooled_restricted)]:
            Ts = T[sel]
            nu = Ts.p_donor >= ALPHA
            if unit is None:
                r[f"share_not_upheld_{lab}"] = float(nu.mean())
                r[f"n_units_{lab}"] = int(len(Ts))
            else:
                per = nu.groupby(Ts[unit]).mean()
                r[f"share_not_upheld_{lab}"] = float(per.mean())
                r[f"n_units_{lab}"] = int(len(per))
        r["n_units"] = int(len(T)) if unit is None else int(T[unit].nunique())
        wrows.append(r)
    W = pd.DataFrame(wrows)
    W.to_csv(f"{TAB}/benchmark_B4_weighting.csv", index=False)
    summary["B4_weighting"] = W.set_index("weighting").to_dict("index")

    # ---------------------------------------------------------------- B4 ties
    trows = []
    for path in ["exact", "normal", "all"]:
        Tt = T if path == "all" else T[T.mwu_path == path]
        trows.append({
            "mwu_path": path,
            "arm_rule": {"exact": "both arms <= 12 donors: exact null of U by recurrence",
                         "normal": "an arm > 12 donors: normal approximation, continuity 0.5",
                         "all": ""}[path],
            "n_settings": int(Tt.setting_id.nunique()), "n_comparisons": int(len(Tt)),
            "n_with_tied_donor_proportions": int(Tt.has_ties.sum()),
            "n_with_zero_count_donors": int((Tt.n_donors_zero > 0).sum()),
            "n_observed_U_half_integer": int(Tt.u_half_integer.sum()),
            "n_sig_donor_submitted": int(Tt.sig_donor.sum()),
            "n_sig_donor_tieaware": int((Tt.p_donor_tieaware < ALPHA).sum()),
            "n_significance_calls_changed": int(((Tt.p_donor < ALPHA)
                                                 != (Tt.p_donor_tieaware < ALPHA)).sum()),
            "max_abs_diff_p": float((Tt.p_donor.clip(upper=1) - Tt.p_donor_tieaware).abs().max()),
            "fpr_donor_median_submitted": q(Tt.fpr_donor, .5),
            "fpr_donor_median_tieaware": q(Tt.fpr_donor_tieaware, .5),
            "fpr_donor_q3_submitted": q(Tt.fpr_donor, .75),
            "fpr_donor_q3_tieaware": q(Tt.fpr_donor_tieaware, .75),
            "share_not_upheld_restricted_submitted": share(
                int((Tt.sig_pooled_restricted & (Tt.p_donor >= ALPHA)).sum()),
                int(Tt.sig_pooled_restricted.sum())),
            "share_not_upheld_restricted_tieaware": share(
                int((Tt.sig_pooled_restricted & (Tt.p_donor_tieaware >= ALPHA)).sum()),
                int(Tt.sig_pooled_restricted.sum())),
        })
    TI = pd.DataFrame(trows)
    TI.to_csv(f"{TAB}/benchmark_B4_ties.csv", index=False)
    summary["B4_ties"] = TI.set_index("mwu_path").to_dict("index")

    # ---------------------------------------------------------------- B4 implementation notes
    # (a) donors with no cells of any tested type get a NaN proportion in the submitted code;
    #     numpy sorts NaN last and np.unique groups NaNs, so they are ranked as the highest
    #     proportion of every type. Effect on observed p: recompute without those donors.
    zrows = []
    for sid in SA.loc[SA.n_donors_zero_tested_cells > 0, "setting_id"]:
        i = int(sid[1:])
        N, grp, cts, piv, keep = build_setting(cc.iloc[i], groups)
        ok = N.sum(1) > 0
        pz, n1z, n2z = uor.donor_p(N[ok] / N[ok].sum(1, keepdims=True), grp[ok])
        for k, ct in enumerate(cts):
            r = T[(T.setting_id == sid) & (T.cell_type == ct)].iloc[0]
            zrows.append({"setting_id": sid, "cell_type": ct, "n_zero_total_donors": int((~ok).sum()),
                          "zero_total_donors_case": int((~ok & grp).sum()),
                          "p_donor_submitted": r.p_donor, "p_donor_without_zero_total_donors": float(pz[k]),
                          "sig_changes": bool((r.p_donor < ALPHA) != (pz[k] < ALPHA))})
    Z = pd.DataFrame(zrows)
    notes = [
        {"issue": "donors with zero cells of the tested types (NaN proportion ranked highest)",
         "n_settings": int(Z.setting_id.nunique()) if len(Z) else 0, "n_comparisons": int(len(Z)),
         "n_significance_calls_affected": int(Z.sig_changes.sum()) if len(Z) else 0,
         "detail": "; ".join(f"{a}|{b}: {c:.4g} -> {d:.4g}" for a, b, c, d in
                             Z[["setting_id", "cell_type", "p_donor_submitted",
                                "p_donor_without_zero_total_donors"]].itertuples(index=False))},
        {"issue": "normal-path donor p values above 1 (no clipping when |U - mu| < 0.5)",
         "n_settings": int(T.loc[T.p_donor > 1, "setting_id"].nunique()),
         "n_comparisons": int((T.p_donor > 1).sum()), "n_significance_calls_affected": 0,
         "detail": f"max {T.p_donor.max():.4f}"},
        {"issue": "normal approximation used without the tie correction (tie_term never passed)",
         "n_settings": int(T.loc[(T.mwu_path == 'normal') & T.has_ties, "setting_id"].nunique()),
         "n_comparisons": int(((T.mwu_path == "normal") & T.has_ties).sum()),
         "n_significance_calls_affected": int(((T.mwu_path == "normal")
                                               & ((T.p_donor < ALPHA) != (T.p_donor_tieaware < ALPHA))).sum()),
         "detail": "tie-aware = scipy asymptotic (continuity, tie-corrected variance)"},
        {"issue": "exact path with ties: mid-rank U rounded half-to-even and referred to the "
                  "no-ties null",
         "n_settings": int(T.loc[(T.mwu_path == 'exact') & T.has_ties, "setting_id"].nunique()),
         "n_comparisons": int(((T.mwu_path == "exact") & T.has_ties).sum()),
         "n_significance_calls_affected": int(((T.mwu_path == "exact")
                                               & ((T.p_donor < ALPHA) != (T.p_donor_tieaware < ALPHA))).sum()),
         "detail": f"{int(((T.mwu_path == 'exact') & T.u_half_integer).sum())} comparisons with "
                   "half-integer U; tie-aware = exact conditional null of the mid-rank sum"},
        {"issue": "settings with a single testable cell type (proportion = 1 in every donor; "
                  "no composition test is defined, both tests return p = 1)",
         "n_settings": int((SA.n_types_tested == 1).sum()),
         "n_comparisons": int(T.degenerate_single_type.sum()), "n_significance_calls_affected": 0,
         "detail": "FPR = 0 for every test by construction"},
        {"issue": "the same donor_id in both arms of a setting (unpaired test on paired data)",
         "n_settings": int((SA.n_donors_in_both_arms > 0).sum()),
         "n_comparisons": int(T.setting_id.isin(SA.loc[SA.n_donors_in_both_arms > 0, "setting_id"]).sum()),
         "n_significance_calls_affected": np.nan,
         "detail": f"{int(SA.n_donors_in_both_arms.sum())} donors in total"},
    ]
    pd.DataFrame(notes).to_csv(f"{TAB}/benchmark_B4_implementation_notes.csv", index=False)
    summary["B4_implementation_notes"] = notes

    # (b) POST HOC (not in the locked plan): how far the headline numbers move when the reuse
    #     and degeneracy found above are removed. Reported as description only.
    deg = SA.n_types_tested == 1
    prim = SA.frac_cells_primary == 1
    nob = SA.n_donors_in_both_arms == 0
    srows = []
    for lab, keep_s in [("reference: all 523 analysed settings", SA.setting_id),
                        ("excluding single-type settings", SA.loc[~deg, "setting_id"]),
                        ("only settings whose cells are all primary (no cell duplicated in "
                         "another Census dataset)", SA.loc[prim, "setting_id"]),
                        ("only settings with no donor in both arms", SA.loc[nob, "setting_id"]),
                        ("all three restrictions", SA.loc[~deg & prim & nob, "setting_id"])]:
        Tt = T[T.setting_id.isin(keep_s)]
        St = SA[SA.setting_id.isin(keep_s)]
        srows.append(stratum_summary(Tt, St, lab))
    RS = pd.DataFrame(srows).rename(columns={"stratum": "subset"})
    RS.insert(1, "post_hoc", True)
    RS.to_csv(f"{TAB}/benchmark_B4_reuse_sensitivity.csv", index=False)
    summary["B4_reuse_sensitivity_post_hoc"] = RS.set_index("subset").to_dict("index")

    # ---------------------------------------------------------------- B5 by disease, dementia
    def disease_rows(Tt):
        g = Tt.groupby("disease")
        out = g.agg(n_settings=("setting_id", "nunique"), n_comparisons=("cell_type", "size"),
                    n_single_type_comparisons=("degenerate_single_type", "sum"),
                    fpr_pooled_median=("fpr_pooled", "median"),
                    fpr_donor_median=("fpr_donor", "median"),
                    fpr_qb_wald_median=("fpr_qb_wald", "median"),
                    fpr_qb_F_median=("fpr_qb_F", "median"),
                    cells_per_donor_median=("cells_per_donor_median", "median"),
                    n_ctrl_median=("n_ctrl", "median"), n_case_median=("n_case", "median"),
                    prevalence_median=("prevalence", "median"),
                    n_pooled_sig=("sig_pooled", "sum"),
                    n_pooled_sig_restricted=("sig_pooled_restricted", "sum"),
                    tissues=("tissue", lambda s: "; ".join(sorted(set(s)))),
                    assays=("assay", lambda s: "; ".join(sorted(set(s)))))
        nu = (Tt.sig_pooled & (Tt.p_donor >= ALPHA)).groupby(Tt.disease).sum()
        nur = (Tt.sig_pooled_restricted & (Tt.p_donor >= ALPHA)).groupby(Tt.disease).sum()
        out["share_not_upheld_unrestricted"] = nu / out.n_pooled_sig
        out["share_not_upheld_restricted"] = nur / out.n_pooled_sig_restricted
        return out
    BD = disease_rows(T)
    BDx = disease_rows(T[~T.degenerate_single_type])
    BD = BD.join(BDx[["n_comparisons", "fpr_pooled_median", "fpr_donor_median",
                      "fpr_qb_wald_median", "cells_per_donor_median"]],
                 rsuffix="_excl_single_type")
    BD = BD.sort_values("n_comparisons", ascending=False)
    BD.to_csv(f"{TAB}/benchmark_B5_by_disease.csv")
    sub_bd = pd.read_csv("results/tables/benchmark_by_disease.csv").set_index("disease")
    big = BD[BD.n_comparisons >= 100]
    dem = T[T.disease == "dementia"]
    demS = SA[SA.disease == "dementia"].copy()
    demS = demS[["setting_id", "dataset_id", "collection_name", "dataset_title", "tissue",
                 "assay", "susp", "n_ctrl", "n_case", "cells", "n_types_present",
                 "n_types_tested", "frac_cells_primary", "fpr_pooled_setting_median",
                 "fpr_donor_setting_median", "fpr_qb_wald_setting_median",
                 "fpr_qb_F_setting_median"]]
    demS["cells_per_donor_median"] = demS.setting_id.map(
        dem.groupby("setting_id").cells_per_donor_median.first())
    demS.to_csv(f"{TAB}/benchmark_B5_dementia_settings.csv", index=False)
    ndem = dem[~dem.degenerate_single_type]
    others = big[big.index != "dementia"]
    # dementia split by setting type, against the other diseases with >= 100 comparisons
    grp_lab = np.select(
        [(T.disease == "dementia") & T.degenerate_single_type,
         (T.disease == "dementia") & ~T.degenerate_single_type,
         T.disease.isin(others.index)],
        ["dementia: single-type settings", "dementia: multi-type settings",
         "the other 11 diseases with >= 100 comparisons"], default="")
    Ts = T.assign(group=grp_lab)
    Ts = Ts[Ts.group != ""]
    split = Ts.groupby("group").agg(
        n_settings=("setting_id", "nunique"), n_comparisons=("cell_type", "size"),
        n_ctrl_median=("n_ctrl", "median"), n_case_median=("n_case", "median"),
        cells_per_donor_median=("cells_per_donor_median", "median"),
        prevalence_median=("prevalence", "median"),
        types_tested_per_setting_median=("n_types_tested", "median"),
        fpr_pooled_median=("fpr_pooled", "median"), fpr_pooled_q1=("fpr_pooled", lambda v: q(v, .25)),
        fpr_pooled_q3=("fpr_pooled", lambda v: q(v, .75)),
        fpr_donor_median=("fpr_donor", "median"), fpr_qb_wald_median=("fpr_qb_wald", "median"),
        fpr_qb_F_median=("fpr_qb_F", "median"),
        tissues=("tissue", lambda s: "; ".join(sorted(set(s)))),
        assays=("assay", lambda s: "; ".join(sorted(set(s)))))
    split["frac_cells_primary_median_over_settings"] = Ts.groupby("group").setting_id.apply(
        lambda s: float(SA.set_index("setting_id").loc[s.unique(), "frac_cells_primary"].median()))
    split.to_csv(f"{TAB}/benchmark_B5_dementia_split.csv")
    summary["B5"] = {
        "submitted_by_disease_dementia": sub_bd.loc["dementia"].to_dict(),
        "diseases_with_ge100_comparisons": int(len(big)),
        "ge100_fpr_pooled_median_range_excluding_dementia":
            [float(others.fpr_pooled_median.min()), float(others.fpr_pooled_median.max())],
        "dementia_n_settings": int(dem.setting_id.nunique()),
        "dementia_n_comparisons": int(len(dem)),
        "dementia_fpr_pooled_median": float(dem.fpr_pooled.median()),
        "dementia_fpr_donor_median": float(dem.fpr_donor.median()),
        "dementia_single_type_settings": int((demS.n_types_tested == 1).sum()),
        "dementia_single_type_comparisons": int(dem.degenerate_single_type.sum()),
        "dementia_single_type_frac_cells_primary_max":
            float(demS.loc[demS.n_types_tested == 1, "frac_cells_primary"].max()),
        "dementia_single_type_collections":
            sorted(demS.loc[demS.n_types_tested == 1, "collection_name"].dropna().unique().tolist()),
        "dementia_single_type_fpr_pooled_values":
            sorted(dem.loc[dem.degenerate_single_type, "fpr_pooled"].unique().tolist()),
        "dementia_multi_type_settings": int((demS.n_types_tested > 1).sum()),
        "dementia_multi_type_comparisons": int(len(ndem)),
        "dementia_multi_type_fpr_pooled_median": float(ndem.fpr_pooled.median()),
        "dementia_multi_type_fpr_pooled_q1": q(ndem.fpr_pooled, .25),
        "dementia_multi_type_fpr_pooled_q3": q(ndem.fpr_pooled, .75),
        "dementia_multi_type_fpr_donor_median": float(ndem.fpr_donor.median()),
        "dementia_multi_type_cells_per_donor_median": float(ndem.cells_per_donor_median.median()),
        "dementia_multi_type_settings_detail": demS.loc[demS.n_types_tested > 1, [
            "setting_id", "dataset_id", "collection_name", "assay", "n_ctrl", "n_case",
            "n_types_tested", "fpr_pooled_setting_median"]].to_dict("records"),
        "dementia_split": split.to_dict("index"),
        "single_type_settings_all_diseases": int((SA.n_types_tested == 1).sum()),
        "single_type_comparisons_all_diseases": int(T.degenerate_single_type.sum()),
        "single_type_comparisons_by_disease":
            T[T.degenerate_single_type].disease.value_counts().to_dict(),
        "single_type_settings_frac_primary_zero":
            int((SA.loc[SA.n_types_tested == 1, "frac_cells_primary"] == 0).sum()),
        "single_type_settings_collections":
            SA.loc[SA.n_types_tested == 1, "collection_name"].value_counts().to_dict(),
    }

    # ---------------------------------------------------------------- outputs: counts, figures
    counts_all.to_csv(f"{TAB}/benchmark_donor_celltype_counts.csv.gz", index=False,
                      compression="gzip")
    donors_all.to_csv(f"{TAB}/benchmark_setting_donors.csv.gz", index=False, compression="gzip")
    fl = T.melt(id_vars=["setting_id", "cell_type", "disease", "stratum", "min_arm",
                         "degenerate_single_type", "donor_test_can_reach_alpha"],
                value_vars=["fpr_pooled", "fpr_donor", "fpr_qb_wald", "fpr_qb_F"],
                var_name="test", value_name="fpr")
    fl["test"] = fl.test.str.replace("fpr_", "", regex=False)
    fl.to_csv(f"{TAB}/benchmark_figdata_fpr_long.csv", index=False)
    B1[["stratum", "n_settings", "n_comparisons", "n_pooled_sig", "n_pooled_sig_not_upheld_donor",
        "share_not_upheld_donor_unrestricted", "n_pooled_sig_restricted",
        "n_pooled_sig_not_upheld_donor_restricted", "share_not_upheld_donor_restricted",
        "share_not_upheld_qb_wald", "share_not_upheld_qb_F"]].to_csv(
        f"{TAB}/benchmark_figdata_not_upheld.csv", index=False)
    BD.reset_index()[["disease", "n_comparisons", "n_single_type_comparisons", "fpr_pooled_median",
                      "fpr_pooled_median_excl_single_type", "fpr_donor_median",
                      "fpr_qb_wald_median", "fpr_qb_F_median"]].to_csv(
        f"{TAB}/benchmark_figdata_by_disease.csv", index=False)

    summary["runtime_seconds"] = round(time.time() - t_start, 1)
    with open(f"{TAB}/benchmark_summary.json", "w") as fh:
        json.dump(summary, fh, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    print(json.dumps({k: summary[k] for k in ["settings_rebuilt", "settings_analysed",
                                              "n_comparisons", "comparisons_reproduced_exactly",
                                              "runtime_seconds"]}))


if __name__ == "__main__":
    main()
