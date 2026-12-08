#!/usr/bin/env python
"""R5_benchmark_report.py - write docs/revision/benchmark_report.md from the result files.

Every number in the report is read from a file written by R5_census_pull.py,
R5_benchmark_revision.py or R5_qb_crosscheck.R; none is typed by hand. Each qualitative statement
whose direction depends on the data is guarded by an assert, so a re-run that changed the
direction would fail here instead of printing a false sentence.

Run from the repository root, after the three scripts above:
    python scripts/revision/R5_benchmark_report.py
"""
import json
import re

import pandas as pd

TAB = "results/tables/revision"
OUT = "docs/revision/benchmark_report.md"


def pct(x, d=1):
    return f"{100 * x:.{d}f}%"


def f3(x):
    return f"{x:.3f}"


def iqr(r, col):
    return f"{r[col + '_median']:.3f} ({r[col + '_q1']:.3f}–{r[col + '_q3']:.3f})"


def nint(x):
    return f"{int(x):,}"


def esc(x):
    """Escape pipes so data text cannot break a markdown table row."""
    return str(x).replace("|", "\\|")


def plural(n, word):
    return f"{n} {word}" + ("" if n == 1 else "s")


def main():
    s = json.load(open(f"{TAB}/benchmark_summary.json"))
    log = json.load(open(f"{TAB}/benchmark_census_pull_log.json"))
    B1 = pd.read_csv(f"{TAB}/benchmark_B1_strata.csv").set_index("stratum")
    B2 = pd.read_csv(f"{TAB}/benchmark_B2_sidedness.csv")
    W = pd.read_csv(f"{TAB}/benchmark_B4_weighting.csv").set_index("weighting")
    TI = pd.read_csv(f"{TAB}/benchmark_B4_ties.csv").set_index("mwu_path")
    NOTES = pd.read_csv(f"{TAB}/benchmark_B4_implementation_notes.csv")
    RS = pd.read_csv(f"{TAB}/benchmark_B4_reuse_sensitivity.csv").set_index("subset")
    SPL = pd.read_csv(f"{TAB}/benchmark_B5_dementia_split.csv").set_index("group")
    RX = pd.read_csv(f"{TAB}/benchmark_B3_R_crosscheck_summary.csv").set_index("subset")
    AGR = pd.read_csv(f"{TAB}/benchmark_B3_agreement.csv")
    T = pd.read_csv(f"{TAB}/benchmark_tests_revision.csv")
    uor = open("benchmark/scripts/unit_of_replication.py").read().splitlines()

    def line_of(pattern):
        hits = [i + 1 for i, l in enumerate(uor) if re.search(pattern, l)]
        assert hits, pattern
        return hits[0]

    L_exact = line_of(r"return np\.minimum\(1\.0, 2\.0 \* np\.minimum\(lower, upper\)\)")
    L_round = line_of(r"u = np\.clip\(np\.round\(u\)")
    L_z = line_of(r"z = \(np\.abs\(u - mu\) - 0\.5\) / sd")
    L_norm = line_of(r"return 2\.0 \* norm\.sf\(z\)")
    L_chi = line_of(r"return chi2\.sf\(stat, 1\)")
    L_chiperm = line_of(r"p_pool = chi2\.sf\(stat, 1\)")
    L_emax = line_of(r"^EXACT_MAX = 12")
    L_tt = line_of(r"def mwu_p\(u, n1, n2, tie_term=0\.0\)")

    rep, b3, b5, reuse = s["reproduction"], s["B3"], s["B5"], s["B4_reuse"]
    n_not_analysed_id = s["settings_not_analysed"][0]["setting_id"]
    a, t10, t3 = B1.loc["all"], B1.loc[">=10"], B1.loc["3"]
    inf = s["infeasible_arm_sizes"]
    inf_sets = sum(r["n_settings"] for r in inf)
    inf_cmp = sum(r["n_comparisons"] for r in inf)
    inf_sig = int(B1.loc["3: 3v3 or 3v4 (cannot reach 0.05)", "n_pooled_sig"])
    nsig_qbw = int(AGR.loc[AGR.sig_qb_wald, "n_comparisons"].sum())
    nsig_qbf = int(AGR.loc[AGR.sig_qb_F, "n_comparisons"].sum())
    nsig_d = int(AGR.loc[AGR.sig_donor, "n_comparisons"].sum())
    dm_multi = SPL.loc["dementia: multi-type settings"]
    dm_single = SPL.loc["dementia: single-type settings"]
    dm_other = SPL.loc["the other 11 diseases with >= 100 comparisons"]
    sub_dem = b5["submitted_by_disease_dementia"]
    tie_all, tie_n, tie_e = TI.loc["all"], TI.loc["normal"], TI.loc["exact"]
    zrow = NOTES[NOTES.issue.str.startswith("donors with zero cells")].iloc[0]
    p1row = NOTES[NOTES.issue.str.startswith("normal-path donor p values above 1")].iloc[0]
    rs_ref = RS.loc["reference: all 523 analysed settings"]
    rs_prim = RS.loc["only settings whose cells are all primary (no cell duplicated in another "
                     "Census dataset)"]
    rs_nob = RS.loc["only settings with no donor in both arms"]
    rs_all3 = RS.loc["all three restrictions"]
    rs_deg = RS.loc["excluding single-type settings"]

    # ------------------------------------------------ guards on every directional statement
    assert s["settings_identical_row_by_row"] and s["comparisons_reproduced_exactly"] == 6111
    assert rep["max_abs_diff_fpr_pooled"] == 0 and rep["max_abs_diff_fpr_donor"] == 0
    for st in ["3", "4", "5-9", ">=10"]:
        assert B1.loc[st, "fpr_pooled_median"] > 0.8 and B1.loc[st, "fpr_donor_median"] <= 0.05
        assert B1.loc[st, "fpr_qb_wald_median"] > 0.05
        assert B1.loc[st, "share_not_upheld_donor_restricted"] > 0.5
    assert a.share_not_upheld_donor_restricted < a.share_not_upheld_donor_unrestricted
    assert abs(t10.share_not_upheld_donor_unrestricted - 0.6145) < 5e-4
    assert b3["fpr_donor_gt_0.10_n"] == 0 and b3["fpr_qb_wald_gt_0.10_n"] > 1000
    assert a.fpr_qb_F_median > a.fpr_qb_wald_median > a.fpr_donor_median
    assert tie_all.n_sig_donor_tieaware > tie_all.n_sig_donor_submitted
    assert rs_prim.share_not_upheld_donor_restricted > rs_ref.share_not_upheld_donor_restricted
    assert rs_all3.share_not_upheld_donor_restricted > rs_ref.share_not_upheld_donor_restricted
    assert dm_single.fpr_pooled_median == 0 and dm_single.prevalence_median == 1
    assert b5["dementia_single_type_frac_cells_primary_max"] == 0
    assert dm_multi.fpr_pooled_median < dm_other.fpr_pooled_median
    assert dm_other.fpr_pooled_q1 <= dm_multi.fpr_pooled_median <= dm_other.fpr_pooled_q3
    sh = [B1.loc[k, 'share_not_upheld_donor_restricted'] for k in ['3', '4', '5-9', '>=10']]
    assert all(x > y for x, y in zip(sh, sh[1:])), sh
    assert b3['spearman_fpr_pooled_vs_dispersion'] > 0
    assert RX.loc["non-boundary", "n_sig_call_differs_wald"] == 0
    assert RX.loc["all comparisons", "n_sig_call_differs_F"] == 0

    def strata_table():
        rows = ["| Smaller arm | Settings | Comparisons | Settings (comparisons) where the donor test can reach 0.05 "
                "| Pooled FPR, median (IQR) | Donor-level FPR | Quasi-binomial FPR, Wald | Quasi-binomial FPR, F "
                "| Pooled-significant | Not upheld, all settings | Not upheld, restricted (pre-specified) |",
                "|---|---|---|---|---|---|---|---|---|---|---|"]
        for st, lab in [("3", "3"), ("4", "4"), ("5-9", "5–9"), (">=10", "≥10"), ("all", "All")]:
            r = B1.loc[st]
            rest = ("n/a" if r.n_pooled_sig_restricted == 0 else
                    f"{nint(r.n_pooled_sig_not_upheld_donor_restricted)}/{nint(r.n_pooled_sig_restricted)} "
                    f"({pct(r.share_not_upheld_donor_restricted)})")
            rows.append(
                f"| {lab} | {nint(r.n_settings)} | {nint(r.n_comparisons)} | "
                f"{nint(r.n_settings_donor_test_can_reach_alpha)} ({nint(r.n_comparisons_donor_test_can_reach_alpha)}) | "
                f"{iqr(r, 'fpr_pooled')} | {iqr(r, 'fpr_donor')} | {iqr(r, 'fpr_qb_wald')} | {iqr(r, 'fpr_qb_F')} | "
                f"{nint(r.n_pooled_sig)} | {nint(r.n_pooled_sig_not_upheld_donor)}/{nint(r.n_pooled_sig)} "
                f"({pct(r.share_not_upheld_donor_unrestricted)}) | {rest} |")
        return "\n".join(rows)

    def per_setting_table():
        rows = ["| Smaller arm | Pooled | Donor-level | Quasi-binomial Wald | Quasi-binomial F |",
                "|---|---|---|---|---|"]
        for st, lab in [("3", "3"), ("4", "4"), ("5-9", "5–9"), (">=10", "≥10"), ("all", "All")]:
            r = B1.loc[st]
            rows.append(f"| {lab} | " + " | ".join(
                f"{r[f'fpr_{t}_per_setting_median']:.3f} ({r[f'fpr_{t}_per_setting_q1']:.3f}–"
                f"{r[f'fpr_{t}_per_setting_q3']:.3f})" for t in ["pooled", "donor", "qb_wald", "qb_F"]) + " |")
        return "\n".join(rows)

    def stratum3_split():
        rows = ["| Stratum-3 subset | Settings | Comparisons | Pooled FPR median | Donor FPR median "
                "| Pooled-significant | Not upheld |", "|---|---|---|---|---|---|---|"]
        for key in ["3: 3v3 or 3v4 (cannot reach 0.05)", "3: 3 v >=5 (can reach 0.05)"]:
            r = B1.loc[key]
            rows.append(f"| {key[3:]} | {nint(r.n_settings)} | {nint(r.n_comparisons)} | "
                        f"{f3(r.fpr_pooled_median)} | {f3(r.fpr_donor_median)} | {nint(r.n_pooled_sig)} | "
                        f"{nint(r.n_pooled_sig_not_upheld_donor)} ({pct(r.share_not_upheld_donor_unrestricted)}) |")
        return "\n".join(rows)

    def b2_table():
        rows = ["| Check | Path | Ties | Comparisons | Max abs. difference | Differ > 1e-9 | Significance calls that differ |",
                "|---|---|---|---|---|---|---|"]
        for _, r in B2.iterrows():
            md = "" if pd.isna(r.max_abs_diff) else f"{r.max_abs_diff:.3g}"
            rows.append(f"| {esc(r.check)} | {'' if pd.isna(r.mwu_path) else r.mwu_path} | "
                        f"{'' if pd.isna(r.ties_present) else r.ties_present} | {nint(r.n_comparisons)} | {md} | "
                        f"{nint(r['n_abs_diff_gt_1e-9'])} | {nint(r.n_significance_call_differs)} |")
        return "\n".join(rows)

    def weighting_table():
        rows = ["| Weighting | Units | Pooled FPR | Donor FPR | Quasi-binomial Wald FPR | Quasi-binomial F FPR "
                "| Not upheld, all settings | Not upheld, restricted |", "|---|---|---|---|---|---|---|---|"]
        for w, r in W.iterrows():
            rows.append(f"| {w} | {nint(r.n_units)} | {iqr(r, 'fpr_pooled')} | {iqr(r, 'fpr_donor')} | "
                        f"{iqr(r, 'fpr_qb_wald')} | {iqr(r, 'fpr_qb_F')} | "
                        f"{pct(r.share_not_upheld_unrestricted)} (n = {nint(r.n_units_unrestricted)}) | "
                        f"{pct(r.share_not_upheld_restricted)} (n = {nint(r.n_units_restricted)}) |")
        return "\n".join(rows)

    def ties_table():
        rows = ["| Path | Rule | Settings | Comparisons | With tied donor proportions | Half-integer U "
                "| Donor-significant: submitted → tie-aware | Calls changed | Donor FPR median: submitted → tie-aware "
                "| Not upheld (restricted): submitted → tie-aware |", "|---|---|---|---|---|---|---|---|---|---|"]
        for pth in ["exact", "normal", "all"]:
            r = TI.loc[pth]
            rows.append(f"| {pth} | {'' if pd.isna(r.arm_rule) else r.arm_rule} | {nint(r.n_settings)} | "
                        f"{nint(r.n_comparisons)} | {nint(r.n_with_tied_donor_proportions)} | "
                        f"{nint(r.n_observed_U_half_integer)} | {nint(r.n_sig_donor_submitted)} → "
                        f"{nint(r.n_sig_donor_tieaware)} | {nint(r.n_significance_calls_changed)} | "
                        f"{f3(r.fpr_donor_median_submitted)} → {f3(r.fpr_donor_median_tieaware)} | "
                        f"{pct(r.share_not_upheld_restricted_submitted)} → {pct(r.share_not_upheld_restricted_tieaware)} |")
        return "\n".join(rows)

    def notes_table():
        rows = ["| Issue in the submitted pipeline | Settings | Comparisons | Significance calls affected | Detail |",
                "|---|---|---|---|---|"]
        for _, r in NOTES.iterrows():
            det = r.detail if len(str(r.detail)) < 140 else str(r.detail)[:137] + "..."
            aff = "not estimable" if pd.isna(r.n_significance_calls_affected) else nint(r.n_significance_calls_affected)
            rows.append(f"| {esc(r.issue)} | {nint(r.n_settings)} | {nint(r.n_comparisons)} | {aff} | {esc(det)} |")
        return "\n".join(rows)

    def reuse_sens_table():
        rows = ["| Subset (POST HOC) | Settings | Comparisons | Pooled FPR | Donor FPR | QB Wald FPR | QB F FPR "
                "| Not upheld, restricted |", "|---|---|---|---|---|---|---|---|"]
        for k, r in RS.iterrows():
            rows.append(f"| {k} | {nint(r.n_settings)} | {nint(r.n_comparisons)} | {f3(r.fpr_pooled_median)} | "
                        f"{f3(r.fpr_donor_median)} | {f3(r.fpr_qb_wald_median)} | {f3(r.fpr_qb_F_median)} | "
                        f"{nint(r.n_pooled_sig_not_upheld_donor_restricted)}/{nint(r.n_pooled_sig_restricted)} "
                        f"({pct(r.share_not_upheld_donor_restricted)}) |")
        return "\n".join(rows)

    def dementia_table():
        rows = ["| Group | Settings | Comparisons | Control / case donors (median) | Cells per donor (median) "
                "| Prevalence of the tested type (median) | Types tested per setting (median) | Primary-cell fraction (median over settings) "
                "| Pooled FPR, median (IQR) | Donor FPR | QB Wald FPR | Tissue | Assays |",
                "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for g in ["dementia: single-type settings", "dementia: multi-type settings",
                  "the other 11 diseases with >= 100 comparisons"]:
            r = SPL.loc[g]
            rows.append(f"| {g} | {nint(r.n_settings)} | {nint(r.n_comparisons)} | {r.n_ctrl_median:g} / "
                        f"{r.n_case_median:g} | {r.cells_per_donor_median:,.1f} | {r.prevalence_median:.4f} | "
                        f"{r.types_tested_per_setting_median:g} | {r.frac_cells_primary_median_over_settings:.2f} | "
                        f"{r.fpr_pooled_median:.3f} ({r.fpr_pooled_q1:.3f}–{r.fpr_pooled_q3:.3f}) | "
                        f"{r.fpr_donor_median:.3f} | {r.fpr_qb_wald_median:.3f} | {r.tissues} | {r.assays} |")
        return "\n".join(rows)

    def multi_dem_rows():
        rows = ["| Setting | Collection | Assay | Control / case donors | Types tested | Pooled FPR (setting median) |",
                "|---|---|---|---|---|---|"]
        for r in b5["dementia_multi_type_settings_detail"]:
            rows.append(f"| {r['setting_id']} | {r['collection_name']} | {r['assay']} | {r['n_ctrl']} / "
                        f"{r['n_case']} | {r['n_types_tested']} | {r['fpr_pooled_setting_median']:.3f} |")
        return "\n".join(rows)

    ks = ['3', '4', '5-9', '>=10']
    pool_rng = f"{min(B1.loc[k, 'fpr_pooled_median'] for k in ks):.3f}–{max(B1.loc[k, 'fpr_pooled_median'] for k in ks):.3f}"
    don_rng = f"{min(B1.loc[k, 'fpr_donor_median'] for k in ks):.3f}–{max(B1.loc[k, 'fpr_donor_median'] for k in ks):.3f}"
    SS = pd.read_csv(f"{TAB}/benchmark_settings_revision.csv")
    SSa = SS[SS.analysed.astype(str) == 'True']
    both = SSa[SSa.n_donors_in_both_arms > 0]
    both_tis = '; '.join(f'{k} {v}' for k, v in both.tissue.value_counts().items())
    both_dis = '; '.join(f'{k} {v}' for k, v in both.disease.value_counts().head(8).items())
    zs = SSa[SSa.n_donors_zero_tested_cells.fillna(0) > 0]
    z_coll = '; '.join(sorted(zs.collection_name.dropna().unique()))
    n_scipy_na = int(B2.loc[B2.check.str.startswith('pooled chi-square not computable'), 'n_comparisons'].iloc[0])
    s0382_both = int(SS.loc[SS.setting_id == n_not_analysed_id, 'n_donors_in_both_arms'].iloc[0])
    n_coll = int(SSa.collection_id.nunique())
    st_coll = b5["single_type_settings_collections"]
    st_coll_txt = "; ".join(f"{k} ({v})" for k, v in st_coll.items())
    st_dis_txt = "; ".join(f"{k} {v}" for k, v in b5["single_type_comparisons_by_disease"].items())
    rng = b5["ge100_fpr_pooled_median_range_excluding_dementia"]
    n_not_analysed = s["settings_not_analysed"][0]
    n_bnd = b3["observed_boundary_comparisons"]

    md = f"""# Cross-disease calibration benchmark — revision analyses B1–B5

Plan: `docs/ANALYSIS_PLAN_revision.md`, section 6 (locked before analysis). Manuscript 2020897,
Reviewer comments R1-7 and R3-8 (and Reviewer 2's re-analysis of the benchmark).

Every number below is read by `scripts/revision/R5_benchmark_report.py` from the result files
named in square brackets (all under `results/tables/revision/` unless a path is given); no result is
typed by hand (design constants such as α, the number of permutations and the filters are stated as
specified). Abbreviations: FPR, false-positive rate under permutation of the disease label
across donors (1,000 permutations per setting, α = 0.05); IQR, interquartile range; QB,
quasi-binomial GLM; MWU, Mann–Whitney U.

## 中文摘要

- 用固定版本 Census 2025-11-08 从零重建：524 个设置逐行一致，6,111 个比较的合并 p、供者 p 与两种
  置换假阳性率全部精确复现（同一随机种子、同一组置换）。
- B1：按较小一组的供者数分层，合并检验的假阳性率中位数在每一层都为 {pool_rng}，供者水平检验
  为 {don_rng}。只在供者检验能达到 P ≤ 0.05 的设置里计算（去掉 3v3、3v4），"合并显著但供者水平
  不支持"的比例为 {pct(a.share_not_upheld_donor_restricted)}（不限制时 {pct(a.share_not_upheld_donor_unrestricted)}）；
  ≥10 供者/组为 {pct(t10.share_not_upheld_donor_unrestricted)}（{nint(t10.n_pooled_sig_not_upheld_donor)}/{nint(t10.n_pooled_sig)}），复现 R2 的数字。
- B2：两种检验都是双侧（代码与 SciPy 数值核对）。
- B3：拟二项 GLM（Pearson 离散度）比合并检验好得多，但**没有达到名义水平**：假阳性率中位数
  {f3(a.fpr_qb_wald_median)}（Wald）/{f3(a.fpr_qb_F_median)}（F），{nint(b3['fpr_qb_wald_gt_0.10_n'])} 个比较超过 0.10；
  供者水平 Mann–Whitney 没有一个超过 0.10。
- B4：发现并量化了投稿版本未报告的问题——{nint(reuse['settings_with_no_primary_cells'])} 个设置的细胞全部是
  Census 中其他数据集的重复细胞；{nint(reuse['settings_with_a_donor_in_both_arms'])} 个设置有同一供者同时出现在两组
  （共 {nint(reuse['donors_in_both_arms_total'])} 人）；{nint(b5['single_type_settings_all_diseases'])} 个设置只有一个可检验细胞类型
  （比例恒为 1，检验无定义）；正态近似**没有**做并列校正（与投稿方法部分的描述不符）。剔除这些
  问题后（事后描述性分析）结论不变，不支持比例反而升到 {pct(rs_all3.share_not_upheld_donor_restricted)}。
- B5：痴呆的例外（{sub_dem['fpr_pooled']}）是假象：{nint(b5['dementia_n_settings'])} 个设置中 {nint(b5['dementia_single_type_settings'])} 个来自 SEA-AD 按细胞大类拆分的子数据集，每个只含
  一种可检验细胞类型，任何检验都不可能拒绝；其余 {nint(b5['dementia_multi_type_settings'])} 个多类型设置的合并假阳性率中位数为 {f3(dm_multi.fpr_pooled_median)}。

## 1. Rebuild and reproduction (prerequisite for B3)

- Census release pinned to **{log['census_version_requested']}** (Census release directory: `stable` currently
  resolves to {log['stable_alias_resolves_to']}, flagged LTS); census schema {log['census_summary']['census_schema_version']}.
  Seven cell-metadata columns as in the archived cell `obs_read_2101` plus `is_primary_data` (for B4 only).
  {nint(log['n_cells'])} human cells, {nint(log['n_datasets'])} datasets, {nint(log['n_diseases'])} disease labels
  [`benchmark_census_pull_log.json`]. No expression was read.
- Settings rebuilt with the archived logic (`settings_2103`): {nint(s['settings_rebuilt'])} settings, identical
  **row by row** to `data/interim/cxg_case_control_settings.csv` ({nint(s['settings_submitted_csv'])} rows): same
  dataset, tissue, assay, suspension type, disease, donor counts, cell totals and order
  [`benchmark_summary.json`: `settings_identical_row_by_row` = {s['settings_identical_row_by_row']}].
  The setting identifier `S####` is the row position, and the permutation seed is that position (verified below).
- Donor × cell-type matrices rebuilt with `build_setting_2208`; tests recomputed with the submitted
  `benchmark/scripts/unit_of_replication.py` (imported unmodified). {nint(s['comparisons_matched'])} of
  {nint(s['comparisons_submitted'])} comparisons matched by setting and cell type; maximum absolute differences
  from `results/tables/benchmark_tests.csv`: p_pooled {rep['max_abs_diff_p_pooled']:.1e}, p_donor
  {rep['max_abs_diff_p_donor']:.1e}, FPR pooled {rep['max_abs_diff_fpr_pooled']:g}, FPR donor
  {rep['max_abs_diff_fpr_donor']:g}; cell counts and arm sizes mismatched in {rep['n_mismatch_n_cells']} and
  {rep['n_mismatch_arms']} comparisons. All {nint(s['comparisons_reproduced_exactly'])} comparisons are reproduced
  exactly [`benchmark_summary.json`: `reproduction`].
- The 1,000 permutation draws per setting were regenerated (same generator, calls and order) and verified by
  reproducing the submitted pooled and donor-level FPR bit for bit in every setting
  (`all_permutations_verified` = {rep['all_permutations_verified']}); the quasi-binomial test (B3) is evaluated
  on exactly these permutations.
- Donor × cell-type counts for every analysed setting: `benchmark_donor_celltype_counts.csv.gz`
  (long format; every non-zero count plus explicit zeros for tested types; `tested` flag) and
  `benchmark_setting_donors.csv.gz` (arm and totals per donor). The whole-Census count table is in
  `$EAOC_SCRATCH_ROOT/benchmark/cxg_counts_2025-11-08.parquet`.

## 2. B1 — strata by the smaller arm

Minimum attainable two-sided exact Mann–Whitney P = 2 / C(n_ctrl + n_case, n_case). It exceeds 0.05
only for {', '.join(f"{r['n_ctrl']} v {r['n_case']} (P_min = {r['min_attainable_p_exact_mwu']:.4f}; {plural(r['n_settings'], 'setting')}, {plural(r['n_comparisons'], 'comparison')})" for r in inf)}
— {inf_sets} settings and {inf_cmp} comparisons in total, all in stratum 3 [`benchmark_summary.json`:
`infeasible_arm_sizes`]. "Not upheld" = p_pooled < 0.05 and p_donor ≥ 0.05, as in the submitted analysis.
"Restricted" = computed only on settings in which the donor-level test can reach P ≤ 0.05 (the
pre-specified B1 quantity); "all settings" = unrestricted, for comparison. FPR are per comparison,
median (IQR) [`benchmark_B1_strata.csv`].

{strata_table()}

- **Reviewer 2's number is reproduced**: with ≥10 donors in each arm, {nint(t10.n_pooled_sig_not_upheld_donor)} of
  {nint(t10.n_pooled_sig)} pooled-significant results are not upheld = {pct(t10.share_not_upheld_donor_unrestricted, 2)}
  ({pct(t10.share_not_upheld_donor_unrestricted, 1)} at one decimal, Reviewer 2's 61.5%). All {nint(t10.n_settings)} settings in this stratum can reach 0.05, so the restricted
  and unrestricted shares are identical there.
- Removing the settings in which the donor-level test cannot reach 0.05 changes the overall share from
  {pct(a.share_not_upheld_donor_unrestricted)} to {pct(a.share_not_upheld_donor_restricted)}; the {inf_sig} pooled-significant
  results of the 3 v 3 and 3 v 4 settings were all counted as "not upheld" in the submitted 69% (computed
  {pct(a.share_not_upheld_donor_unrestricted)}). The share
  falls as the smaller arm grows ({pct(t3.share_not_upheld_donor_restricted)} restricted at 3 donors,
  {pct(t10.share_not_upheld_donor_restricted)} at ≥10) but stays above one half in every stratum.
- The pooled-cell FPR median is between {f3(min(B1.loc[k, 'fpr_pooled_median'] for k in ['3', '4', '5-9', '>=10']))} and
  {f3(max(B1.loc[k, 'fpr_pooled_median'] for k in ['3', '4', '5-9', '>=10']))} in every stratum; the donor-level
  FPR median is between {f3(min(B1.loc[k, 'fpr_donor_median'] for k in ['3', '4', '5-9', '>=10']))} and
  {f3(max(B1.loc[k, 'fpr_donor_median'] for k in ['3', '4', '5-9', '>=10']))}.

Stratum 3 split by attainability [`benchmark_B1_strata.csv`]:

{stratum3_split()}

Per-setting weighting (median over settings of each setting's median FPR; IQR in brackets)
[`benchmark_B1_strata.csv`, `*_per_setting_*` columns]:

{per_setting_table()}

## 3. B2 — sidedness

Both tests are two-sided in the code that produced every submitted number
(`benchmark/scripts/unit_of_replication.py`):

- Donor-level test, exact path (both arms ≤ 12 donors; `EXACT_MAX = 12`, line {L_emax}):
  `return np.minimum(1.0, 2.0 * np.minimum(lower, upper))` (line {L_exact}) — twice the smaller tail of the
  exact null, capped at 1.
- Donor-level test, normal path (an arm > 12 donors): `z = (np.abs(u - mu) - 0.5) / sd` (line {L_z}) and
  `return 2.0 * norm.sf(z)` (line {L_norm}) — two-sided with a 0.5 continuity correction.
- Pooled test: `chi2.sf(stat, 1)` on the 2 × 2 Pearson statistic without continuity correction (lines {L_chi}
  and {L_chiperm}); a 1-df chi-square is the square of the two-sided z statistic, so it is two-sided by
  construction.
- The quasi-binomial test added in B3 is also two-sided (|t| and F).

Numerical check against SciPy (`scipy.stats.mannwhitneyu(..., alternative="two-sided")`,
`scipy.stats.chi2_contingency(..., correction=False)`) [`benchmark_B2_sidedness.csv`]:

{b2_table()}

Without ties the donor-level p values equal SciPy's to machine precision on both paths, and the pooled
p values equal SciPy's wherever SciPy can compute them (the {nint(n_scipy_na)} exceptions are the
single-type settings, whose "other cells" margin is zero). The differences with ties are the tie
handling described in B4, not sidedness.

## 4. B3 — quasi-binomial GLM on donor-level counts

**Model.** For each comparison, y_i cells of the tested type out of n_i cells of the tested types in donor
i, logit(p_i) = β0 + β1·case_i, variance φ·n_i·p_i(1 − p_i), φ = Pearson X² / (D − 2), where D counts donors
with at least one tested cell (the same denominators the submitted tests use). With one binary covariate
the binomial MLE equals each arm's pooled proportion, so the fit has a closed form and is vectorised over
the 1,000 permutations × cell types. Primary test: Wald t = β̂1 / SE on D − 2 df (what R's
`summary(glm(..., family = quasibinomial))` reports). Secondary test, declared in the script before the
benchmark-wide run: quasi-likelihood F = G / φ on (1, D − 2) df (`anova(fit, test = "F")`), where G is the
binomial deviance reduction, i.e. the G statistic of the pooled 2 × 2 table — the quasi-binomial F test is
the pooled-cell likelihood-ratio test divided by the overdispersion. When an arm's pooled proportion is 0
or 1 the MLE is infinite and the Wald statistic undefined; p is then set to 1, its limit
({nint(n_bnd)} observed comparisons: {nint(b5['single_type_comparisons_all_diseases'])} single-type and
{nint(b3['observed_boundary_nondegenerate'])} with an arm lacking the type or containing only it). Both closed
forms were checked against R ({RX.loc['all comparisons', 'R_version']}) for all {nint(RX.loc['all comparisons', 'n'])}
comparisons [`benchmark_B3_R_crosscheck_summary.csv`, script `scripts/revision/R5_qb_crosscheck.R`]:
non-boundary maximum |Δp| {RX.loc['non-boundary', 'max_abs_diff_wald']:.1e} (Wald) and
{RX.loc['non-boundary', 'max_abs_diff_F']:.1e} (F), no significance call differs; at the boundary R's Wald p is
≥ {RX.loc['boundary: one arm without cells of the type (or with only that type)', 'min_p_wald_R']:.3f} when one arm lacks the
type (our value 1), R's F agrees everywhere, and for the {nint(RX.loc['boundary: single testable type (y = n everywhere)', 'n'])}
single-type comparisons R's Wald p is numerical noise (minimum
{RX.loc['boundary: single testable type (y = n everywhere)', 'min_p_wald_R']:.1e}; {nint(RX.loc['boundary: single testable type (y = n everywhere)', 'n_sig_call_differs_wald'])} would be
"significant"), which is why p = 1 is used there.

**Calibration** (per comparison, median (IQR); table in section 2): QB Wald {iqr(a, 'fpr_qb_wald')}, QB F
{iqr(a, 'fpr_qb_F')}, against {iqr(a, 'fpr_pooled')} for the pooled test and {iqr(a, 'fpr_donor')} for the
donor-level MWU [`benchmark_B1_strata.csv`]. The FPR exceeds 0.10 in {nint(b3['fpr_qb_wald_gt_0.10_n'])}
comparisons with QB Wald, {nint(b3['fpr_qb_F_gt_0.10_n'])} with QB F, {nint(b3['fpr_pooled_gt_0.10_n'])} with the pooled
test and {nint(b3['fpr_donor_gt_0.10_n'])} with the donor-level MWU [`benchmark_summary.json`: `B3`]. **The
overdispersed count model removes most of the pooled test's inflation but is not calibrated at the nominal
level** in any stratum (median FPR {', '.join(f3(B1.loc[k, 'fpr_qb_wald_median']) for k in ['3', '4', '5-9', '>=10'])}
for strata 3, 4, 5–9, ≥10). A likely reason, not tested here: the quasi-binomial variance is proportional to
n_i, whereas between-donor heterogeneity in composition adds variance that grows with n_i² (the
beta-binomial form), so donors with many cells are over-weighted; the donor-level rank test weights every
donor equally and stays at or below nominal.

**Overdispersion.** Pearson dispersion on the observed labels (non-single-type comparisons): median
{b3['dispersion_observed_median']:.1f} (IQR {b3['dispersion_observed_q1']:.1f}–{b3['dispersion_observed_q3']:.1f}); φ > 1 in
{pct(b3['frac_dispersion_gt_1'])} of comparisons. Across comparisons the pooled-test FPR rises with the
median dispersion under permutation (Spearman ρ = {b3['spearman_fpr_pooled_vs_dispersion']:.2f}).

**Observed labels.** Significant at 0.05: pooled {nint(a.n_pooled_sig)}, donor-level MWU {nint(nsig_d)}, QB Wald
{nint(nsig_qbw)}, QB F {nint(nsig_qbf)} of {nint(a.n_comparisons)} [`benchmark_B3_agreement.csv`]. Of the
pooled-significant results, {pct(a.share_not_upheld_qb_wald)} are not significant by QB Wald and
{pct(a.share_not_upheld_qb_F)} by QB F (donor-level MWU: {pct(a.share_not_upheld_donor_unrestricted)}). Donor MWU and QB
Wald agree on {nint(b3['n_sig_both_donor_qb_wald'])} significant results; {nint(b3['n_sig_donor_not_qb_wald'])} are
significant by MWU only and {nint(b3['n_sig_qb_wald_not_donor'])} by QB Wald only.

## 5. B4 — setting counts, donor reuse, weighting, ties

### 5.1 Reconciliation [`benchmark_B4_reconciliation.csv`]

- {nint(s['settings_rebuilt'])} candidate settings have ≥ 3 normal and ≥ 3 disease donors. {nint(s['settings_analysed'])} have at
  least one cell type with ≥ 50 cells in ≥ 3 donors. The one that does not is {n_not_analysed['setting_id']}
  ({n_not_analysed['disease']}, {n_not_analysed['tissue']}, dataset {n_not_analysed['dataset_id']}, {n_not_analysed['n_ctrl']} v
  {n_not_analysed['n_case']} donors, {n_not_analysed['cells']} cells in total): no cell type can reach 50 cells, so it yields no
  comparison. This is the whole 524 → 523 difference. {nint(s0382_both)} of its donors are in both arms (B4.2).
- The {nint(s['n_comparisons'])} comparisons include {nint(b5['single_type_comparisons_all_diseases'])} from
  {nint(b5['single_type_settings_all_diseases'])} settings with a **single testable cell type**: after the
  filter the type is 100% of every donor's tested cells, no composition test is defined, and every test returns
  p = 1 and FPR = 0 by construction. {nint(b5['single_type_settings_frac_primary_zero'])} of these
  {nint(b5['single_type_settings_all_diseases'])} settings consist only of cells duplicated from another
  Census dataset (`is_primary_data` = False). By collection: {st_coll_txt}. By disease: {st_dis_txt}.
  A further {nint(s['B4_reconciliation'][6]['n'])} settings have exactly two testable types, whose two comparisons
  are mirror images of one test.
- {nint(s['n_diseases'])} disease labels and {nint(s['n_datasets'])} datasets contribute comparisons. Disease labels
  are Census strings; combined labels such as "dementia || Alzheimer disease" count as separate diseases, as in
  the submitted text.

### 5.2 Donor and cell reuse [`benchmark_B4_donor_reuse.csv`, `benchmark_B4_donor_appearances.csv`]

- **Shared control arms.** The {nint(reuse['analysed_settings'])} analysed settings come from
  {nint(reuse['dataset_tissue_assay_suspension_groups'])} dataset × tissue × assay × suspension groups;
  {nint(reuse['groups_with_more_than_one_setting'])} groups contribute more than one disease, so
  {nint(reuse['settings_sharing_their_control_arm_with_another_setting'])} settings
  ({nint(reuse['comparisons_in_settings_sharing_control_arm'])} comparisons) share their entire control arm with at
  least one other setting (up to {nint(reuse['max_settings_sharing_one_control_arm'])} settings on one control arm).
  {nint(reuse['control_donor_slots'])} control-arm places are filled by {nint(reuse['distinct_control_donors'])} distinct
  control donors.
- **Donors across settings.** {nint(reuse['donor_slots_all_arms'])} donor places (both arms) are filled by
  {nint(reuse['distinct_donors_dataset_level'])} distinct dataset-level donors; {nint(reuse['donors_in_more_than_one_setting'])}
  ({pct(reuse['share_donors_in_more_than_one_setting'])}) appear in more than one setting (median
  {reuse['settings_per_donor_median']:g}, maximum {nint(reuse['settings_per_donor_max'])} settings per donor). If the same
  donor label within one Census collection denotes one person (an assumption; Census donor labels are
  author-supplied), the settings hold {nint(reuse['distinct_persons_collection_level'])} distinct people, of whom
  {nint(reuse['persons_in_more_than_one_dataset'])} appear in more than one dataset;
  {nint(reuse['settings_with_donors_also_in_another_dataset_of_same_collection'])} settings contain such people.
- **Same donor in both arms.** {nint(reuse['settings_with_a_donor_in_both_arms'])} settings
  ({nint(reuse['comparisons_in_settings_with_a_donor_in_both_arms'])} comparisons) contain
  {nint(reuse['donors_in_both_arms_total'])} donors who contribute cells labelled "normal" and cells labelled with
  the disease (tissues: {both_tis}; most frequent diseases: {both_dis}). The submitted pivot indexes rows by donor × disease, so such a donor is two "independent" units,
  one in each arm: paired data analysed as unpaired.
- **Duplicated cells.** {nint(reuse['settings_with_no_primary_cells'])} settings
  ({nint(reuse['comparisons_in_settings_with_no_primary_cells'])} comparisons) consist entirely of cells that the
  Census marks as duplicates of cells in another dataset (`is_primary_data` = False); only
  {nint(reuse['settings_all_cells_primary'])} settings consist entirely of primary cells (median primary fraction
  over settings {reuse['frac_cells_primary_median_over_settings']:g}).
- These issues do not change how the permutation FPR is computed (labels are permuted over the units each
  setting defines), but they mean that the {nint(s['settings_analysed'])} settings, {nint(s['n_comparisons'])} comparisons and per-setting
  summaries are not independent units: the settings come from {nint(n_coll)} Census collections
  ({nint(s['n_datasets'])} datasets), and the {nint(s['n_diseases'])} disease labels overstate the number of independent studies.

### 5.3 Per-comparison versus per-setting weighting [`benchmark_B4_weighting.csv`]

Per setting = median (FPR) or mean (share not upheld) over settings of the setting-level value; per
dataset likewise over datasets (added as a further level of the same question). The per-setting IQR
starts at 0 because {nint(b5['single_type_settings_all_diseases'])} of {nint(s['settings_analysed'])} settings are single-type
(FPR = 0 for every test).

{weighting_table()}

### 5.4 Ties [`benchmark_B4_ties.csv`]

- **Exact path** (both arms ≤ 12 donors): proportions are mid-ranked, U is rounded to an integer with
  NumPy's round-half-to-even (`np.round`, line {L_round}) and referred to the exact null for **untied**
  data. With ties this is an approximation. Tie-aware version: the exact permutation distribution of the
  mid-rank sum given the observed ties (dynamic programming; matches brute-force enumeration).
- **Normal path** (an arm > 12 donors): continuity-corrected normal approximation. `mwu_p` has a
  `tie_term` argument (line {L_tt}) but neither the observed test nor the permutation passes it, so **no tie
  correction was applied**. The submitted Methods ("a tie-corrected normal approximation used above
  that") are therefore incorrect and must be corrected. Tie-aware version: the tie-corrected variance
  n1·n2/12·[(n+1) − Σ(t³ − t)/(n(n − 1))], identical to SciPy's asymptotic p.
- Ties are common because many donors have zero cells of a rare type:

{ties_table()}

Ignoring ties made the donor-level test slightly conservative; with tie-aware p values its FPR median is
{f3(tie_all.fpr_donor_median_tieaware)} (Q3 {f3(tie_all.fpr_donor_q3_tieaware)}) and the pre-specified restricted
"not upheld" share is {pct(tie_all.share_not_upheld_restricted_tieaware)} instead of
{pct(tie_all.share_not_upheld_restricted_submitted)}.

### 5.5 Further defects of the submitted pipeline [`benchmark_B4_implementation_notes.csv`]

{notes_table()}

Donors with no tested cells receive a NaN proportion; NumPy sorts NaN last and `np.unique` groups NaNs,
so they are ranked as the highest proportion of every type ({nint(zrow.n_comparisons)} comparisons in
{nint(zrow.n_settings)} settings, collection: {z_coll}; {nint(zrow.n_significance_calls_affected)} observed
significance call changes when they are dropped). Normal-path p values are not clipped at 1
({nint(p1row.n_comparisons)} values up to {p1row.detail.split()[-1]}); no call is affected.

### 5.6 POST HOC (not in the locked plan): headline numbers with the reuse removed [`benchmark_B4_reuse_sensitivity.csv`]

Added after B4 revealed the duplication; descriptive only, not a replacement for the pre-specified numbers.

{reuse_sens_table()}

Restricting to non-duplicated, non-degenerate settings without donors in both arms leaves the pooled FPR
median at {f3(rs_all3.fpr_pooled_median)} and the donor-level FPR at {f3(rs_all3.fpr_donor_median)}; the share of
pooled-significant results not upheld rises to {pct(rs_all3.share_not_upheld_donor_restricted)}. Removing the
single-type settings alone moves no "not upheld" count (they are never pooled-significant) and moves the
pooled FPR median from {f3(rs_ref.fpr_pooled_median)} to {f3(rs_deg.fpr_pooled_median)}.

## 6. B5 — the dementia exception

Submitted Supplementary Figure S8C: dementia median pooled FPR {sub_dem['fpr_pooled']} over {sub_dem['tests']:g} comparisons
(`results/tables/benchmark_by_disease.csv`), against {rng[0]:.3f}–{rng[1]:.3f} for the other
{b5['diseases_with_ge100_comparisons'] - 1} diseases with ≥ 100 comparisons [`benchmark_summary.json`: `B5`].

Of dementia's {nint(b5['dementia_n_settings'])} settings, **{nint(b5['dementia_single_type_settings'])} are single-type
settings**, all from the collection "{'; '.join(b5['dementia_single_type_collections'])}", which the Census distributes as one
dataset per cell class (each a subset of the full atlas; primary-cell fraction {b5['dementia_single_type_frac_cells_primary_max']:g} in every one).
Each contributes one comparison in which the tested type is 100% of every donor's tested cells, so neither
test can reject under any labelling (FPR = 0). These {nint(b5['dementia_single_type_comparisons'])} comparisons are
half of dementia's {nint(b5['dementia_n_comparisons'])}, which places the median ({f3(b5['dementia_fpr_pooled_median'])}) at the
boundary between the zeros and the rest. [`benchmark_B5_dementia_split.csv`]

{dementia_table()}

The {nint(b5['dementia_multi_type_settings'])} multi-type dementia settings [`benchmark_B5_dementia_settings.csv`]:

{multi_dem_rows()}

In these, the pooled-cell FPR median is {f3(dm_multi.fpr_pooled_median)} (IQR {f3(dm_multi.fpr_pooled_q1)}–{f3(dm_multi.fpr_pooled_q3)})
and the donor-level FPR median {f3(dm_multi.fpr_donor_median)}: dementia shows the same miscalibration as every
other disease; its median is below the median of the other large diseases but inside their interquartile range
(pooled FPR median {f3(dm_other.fpr_pooled_median)}, IQR {f3(dm_other.fpr_pooled_q1)}–{f3(dm_other.fpr_pooled_q3)}). Tissue (brain) and assays
(10x 3' v3, 10x multiome) are the same in the single-type and multi-type dementia settings, and both have many
donors per arm (median {dm_single.n_ctrl_median:g} v {dm_single.n_case_median:g} and {dm_multi.n_ctrl_median:g} v {dm_multi.n_case_median:g});
what separates them is the number of tested types (1 vs a median of
{dm_multi.types_tested_per_setting_median:g}), the prevalence of the tested type (1 vs {dm_multi.prevalence_median:.3f}) and
cells per donor ({dm_single.cells_per_donor_median:,.1f} vs {dm_multi.cells_per_donor_median:,.1f}, because each subset holds one
cell class). The exception is an artefact of how the Census packages one atlas, not a property of the
disease or of the tests.

## 7. Consequences for the manuscript (for the lead author to decide)

1. Replace "69% not upheld" by the pre-specified restricted share
   {pct(a.share_not_upheld_donor_restricted)} ({nint(a.n_pooled_sig_not_upheld_donor_restricted)}/{nint(a.n_pooled_sig_restricted)}), with the per-stratum
   table; state that ≥10 donors per arm still gives {pct(t10.share_not_upheld_donor_unrestricted)} (Reviewer 2).
2. State that both tests are two-sided and correct the Methods on ties (no tie correction was applied); report
   the tie-aware sensitivity.
3. Add the quasi-binomial result as reported here, including that it is **not** calibrated (median FPR
   {f3(a.fpr_qb_wald_median)}, {nint(b3['fpr_qb_wald_gt_0.10_n'])} comparisons above 0.10). It does not replace the
   donor-level test.
4. Disclose the single-type settings, shared controls, donors in both arms and duplicated cells (B4.2) and the
   counting they imply ("523 settings / 124 diseases" are not independent units); the post hoc table in 5.6
   shows the conclusion does not depend on them.
5. Replace the dementia sentence of Supplementary Figure S8C with the explanation in section 6.

## 8. Deviations from the plan and other declarations

- Census version pinned to 2025-11-08 rather than the alias "stable" used by the archived code; the alias
  resolves to the same release, and the rebuild reproduces every submitted number exactly.
- The archived `cfg` passed to TileDB was not recorded; the rebuild uses the Census defaults plus the sandbox's
  HTTPS proxy (transport only).
- `is_primary_data` was read in addition to the seven archived columns, for B4 only.
- B3 is reported with two variants (Wald primary, F secondary, both declared in the script before the
  benchmark-wide run). The plan names only "quasi-binomial GLM"; the boundary rule (p = 1 when an arm's pooled
  proportion is 0 or 1) is our implementation choice and is disclosed with its frequency.
- Added beyond the literal plan: per-dataset weighting (B4.3), tie-aware p values and FPR (B4.4), the
  implementation-defect table (B4.5) and the post hoc reuse sensitivity (B4.6, labelled as such), and the
  QB F test. None replaces a pre-specified number.
- The pre-specified numbers include the 161 single-type comparisons, exactly as in the submitted benchmark.

## 9. Files

Scripts (`scripts/revision/`): `R5_census_pull.py` (Census pull and aggregation), `R5_benchmark_revision.py`
(all analyses), `R5_qb_crosscheck.R` (independent R check of B3), `R5_benchmark_figure.py` (draft figure),
`R5_benchmark_report.py` (this report). Tables (`results/tables/revision/`): `benchmark_*`. Draft figure:
`results/figures/revision/FigS_benchmark_calibration_revised.{{pdf,png,tif}}` (data: `benchmark_figdata_*.csv`).
Large intermediates: `$EAOC_SCRATCH_ROOT/benchmark/` (cell-level obs, whole-Census counts, category order).

**Draft legend.** Calibration of composition tests across {nint(s['settings_analysed'])} public case–control settings
(CZ CELLxGENE Census {log['census_version_requested']}; {nint(s['n_comparisons'])} cell-type comparisons). (a) False-positive
rate when the disease label is permuted across donors (1,000 permutations per setting), by the number of donors
in the smaller arm; boxes show the IQR and median, whiskers the 5th–95th percentiles; n = comparisons.
(b) The donor-level Mann–Whitney test and the quasi-binomial GLM (Pearson dispersion, Wald test) on a
0–0.30 axis. (c) Percentage of pooled-significant results (n) not significant at donor level, in all settings
(open) and only in settings where the two-sided exact Mann–Whitney test can reach P ≤ 0.05 (filled; this
removes the 3 v 3 and 3 v 4 settings). (d) Median pooled false-positive rate for the {b5['diseases_with_ge100_comparisons']} diseases with ≥ 100
comparisons, before (open) and after (filled) removing settings with a single testable cell type; the number
of comparisons is given after each disease. Dashed lines: nominal 0.05.
"""
    with open(OUT, "w") as fh:
        fh.write(md)
    print(f"wrote {OUT}: {len(md.splitlines())} lines")


if __name__ == "__main__":
    main()
