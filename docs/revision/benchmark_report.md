# Cross-disease calibration benchmark — revision analyses B1–B5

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
- B1：按较小一组的供者数分层，合并检验的假阳性率中位数在每一层都为 0.831–0.843，供者水平检验
  为 0.035–0.045。只在供者检验能达到 P ≤ 0.05 的设置里计算（去掉 3v3、3v4），"合并显著但供者水平
  不支持"的比例为 68.0%（不限制时 68.8%）；
  ≥10 供者/组为 61.5%（1,363/2,218），复现 R2 的数字。
- B2：两种检验都是双侧（代码与 SciPy 数值核对）。
- B3：拟二项 GLM（Pearson 离散度）比合并检验好得多，但**没有达到名义水平**：假阳性率中位数
  0.065（Wald）/0.076（F），1,641 个比较超过 0.10；
  供者水平 Mann–Whitney 没有一个超过 0.10。
- B4：发现并量化了投稿版本未报告的问题——292 个设置的细胞全部是
  Census 中其他数据集的重复细胞；108 个设置有同一供者同时出现在两组
  （共 821 人）；161 个设置只有一个可检验细胞类型
  （比例恒为 1，检验无定义）；正态近似**没有**做并列校正（与投稿方法部分的描述不符）。剔除这些
  问题后（事后描述性分析）结论不变，不支持比例反而升到 77.1%。
- B5：痴呆的例外（0.102）是假象：101 个设置中 96 个来自 SEA-AD 按细胞大类拆分的子数据集，每个只含
  一种可检验细胞类型，任何检验都不可能拒绝；其余 5 个多类型设置的合并假阳性率中位数为 0.745。

## 1. Rebuild and reproduction (prerequisite for B3)

- Census release pinned to **2025-11-08** (Census release directory: `stable` currently
  resolves to 2025-11-08, flagged LTS); census schema 2.4.0.
  Seven cell-metadata columns as in the archived cell `obs_read_2101` plus `is_primary_data` (for B4 only).
  158,982,719 human cells, 1,086 datasets, 259 disease labels
  [`benchmark_census_pull_log.json`]. No expression was read.
- Settings rebuilt with the archived logic (`settings_2103`): 524 settings, identical
  **row by row** to `data/interim/cxg_case_control_settings.csv` (524 rows): same
  dataset, tissue, assay, suspension type, disease, donor counts, cell totals and order
  [`benchmark_summary.json`: `settings_identical_row_by_row` = True].
  The setting identifier `S####` is the row position, and the permutation seed is that position (verified below).
- Donor × cell-type matrices rebuilt with `build_setting_2208`; tests recomputed with the submitted
  `benchmark/scripts/unit_of_replication.py` (imported unmodified). 6,111 of
  6,111 comparisons matched by setting and cell type; maximum absolute differences
  from `results/tables/benchmark_tests.csv`: p_pooled 1.1e-16, p_donor
  2.2e-16, FPR pooled 0, FPR donor
  0; cell counts and arm sizes mismatched in 0 and
  0 comparisons. All 6,111 comparisons are reproduced
  exactly [`benchmark_summary.json`: `reproduction`].
- The 1,000 permutation draws per setting were regenerated (same generator, calls and order) and verified by
  reproducing the submitted pooled and donor-level FPR bit for bit in every setting
  (`all_permutations_verified` = True); the quasi-binomial test (B3) is evaluated
  on exactly these permutations.
- Donor × cell-type counts for every analysed setting: `benchmark_donor_celltype_counts.csv.gz`
  (long format; every non-zero count plus explicit zeros for tested types; `tested` flag) and
  `benchmark_setting_donors.csv.gz` (arm and totals per donor). The whole-Census count table is in
  `$EAOC_SCRATCH_ROOT/benchmark/cxg_counts_2025-11-08.parquet`.

## 2. B1 — strata by the smaller arm

Minimum attainable two-sided exact Mann–Whitney P = 2 / C(n_ctrl + n_case, n_case). It exceeds 0.05
only for 3 v 3 (P_min = 0.1000; 13 settings, 130 comparisons), 3 v 4 (P_min = 0.0571; 1 setting, 2 comparisons)
— 14 settings and 132 comparisons in total, all in stratum 3 [`benchmark_summary.json`:
`infeasible_arm_sizes`]. "Not upheld" = p_pooled < 0.05 and p_donor ≥ 0.05, as in the submitted analysis.
"Restricted" = computed only on settings in which the donor-level test can reach P ≤ 0.05 (the
pre-specified B1 quantity); "all settings" = unrestricted, for comparison. FPR are per comparison,
median (IQR) [`benchmark_B1_strata.csv`].

| Smaller arm | Settings | Comparisons | Settings (comparisons) where the donor test can reach 0.05 | Pooled FPR, median (IQR) | Donor-level FPR | Quasi-binomial FPR, Wald | Quasi-binomial FPR, F | Pooled-significant | Not upheld, all settings | Not upheld, restricted (pre-specified) |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 57 | 666 | 43 (534) | 0.837 (0.703–0.917) | 0.035 (0.014–0.045) | 0.053 (0.035–0.087) | 0.067 (0.039–0.100) | 544 | 465/544 (85.5%) | 342/421 (81.2%) |
| 4 | 62 | 599 | 62 (599) | 0.831 (0.706–0.907) | 0.040 (0.033–0.046) | 0.065 (0.043–0.102) | 0.078 (0.049–0.137) | 497 | 370/497 (74.4%) | 370/497 (74.4%) |
| 5–9 | 185 | 2,247 | 185 (2,247) | 0.843 (0.717–0.920) | 0.040 (0.032–0.046) | 0.064 (0.043–0.108) | 0.076 (0.050–0.136) | 1,898 | 1,350/1,898 (71.1%) | 1,350/1,898 (71.1%) |
| ≥10 | 219 | 2,599 | 219 (2,599) | 0.831 (0.693–0.909) | 0.045 (0.037–0.051) | 0.071 (0.047–0.111) | 0.078 (0.052–0.130) | 2,218 | 1,363/2,218 (61.5%) | 1,363/2,218 (61.5%) |
| All | 523 | 6,111 | 509 (5,979) | 0.836 (0.706–0.914) | 0.042 (0.033–0.048) | 0.065 (0.044–0.106) | 0.076 (0.049–0.129) | 5,157 | 3,548/5,157 (68.8%) | 3,425/5,034 (68.0%) |

- **Reviewer 2's number is reproduced**: with ≥10 donors in each arm, 1,363 of
  2,218 pooled-significant results are not upheld = 61.45%
  (61.5% at one decimal, Reviewer 2's 61.5%). All 219 settings in this stratum can reach 0.05, so the restricted
  and unrestricted shares are identical there.
- Removing the settings in which the donor-level test cannot reach 0.05 changes the overall share from
  68.8% to 68.0%; the 123 pooled-significant
  results of the 3 v 3 and 3 v 4 settings were all counted as "not upheld" in the submitted 69% (computed
  68.8%). The share
  falls as the smaller arm grows (81.2% restricted at 3 donors,
  61.5% at ≥10) but stays above one half in every stratum.
- The pooled-cell FPR median is between 0.831 and
  0.843 in every stratum; the donor-level
  FPR median is between 0.035 and
  0.045.

Stratum 3 split by attainability [`benchmark_B1_strata.csv`]:

| Stratum-3 subset | Settings | Comparisons | Pooled FPR median | Donor FPR median | Pooled-significant | Not upheld |
|---|---|---|---|---|---|---|
| 3v3 or 3v4 (cannot reach 0.05) | 14 | 132 | 1.000 | 0.000 | 123 | 123 (100.0%) |
| 3 v >=5 (can reach 0.05) | 43 | 534 | 0.821 | 0.039 | 421 | 342 (81.2%) |

Per-setting weighting (median over settings of each setting's median FPR; IQR in brackets)
[`benchmark_B1_strata.csv`, `*_per_setting_*` columns]:

| Smaller arm | Pooled | Donor-level | Quasi-binomial Wald | Quasi-binomial F |
|---|---|---|---|---|
| 3 | 0.809 (0.000–0.881) | 0.022 (0.000–0.041) | 0.048 (0.000–0.085) | 0.063 (0.000–0.100) |
| 4 | 0.819 (0.480–0.867) | 0.037 (0.024–0.043) | 0.055 (0.030–0.106) | 0.071 (0.030–0.143) |
| 5–9 | 0.819 (0.534–0.869) | 0.038 (0.028–0.043) | 0.061 (0.026–0.110) | 0.074 (0.026–0.140) |
| ≥10 | 0.713 (0.000–0.841) | 0.041 (0.000–0.047) | 0.052 (0.000–0.088) | 0.055 (0.000–0.100) |
| All | 0.790 (0.000–0.859) | 0.038 (0.000–0.044) | 0.056 (0.000–0.094) | 0.065 (0.000–0.107) |

## 3. B2 — sidedness

Both tests are two-sided in the code that produced every submitted number
(`benchmark/scripts/unit_of_replication.py`):

- Donor-level test, exact path (both arms ≤ 12 donors; `EXACT_MAX = 12`, line 78):
  `return np.minimum(1.0, 2.0 * np.minimum(lower, upper))` (line 64) — twice the smaller tail of the
  exact null, capped at 1.
- Donor-level test, normal path (an arm > 12 donors): `z = (np.abs(u - mu) - 0.5) / sd` (line 74) and
  `return 2.0 * norm.sf(z)` (line 75) — two-sided with a 0.5 continuity correction.
- Pooled test: `chi2.sf(stat, 1)` on the 2 × 2 Pearson statistic without continuity correction (lines 130
  and 176); a 1-df chi-square is the square of the two-sided z statistic, so it is two-sided by
  construction.
- The quasi-binomial test added in B3 is also two-sided (|t| and F).

Numerical check against SciPy (`scipy.stats.mannwhitneyu(..., alternative="two-sided")`,
`scipy.stats.chi2_contingency(..., correction=False)`) [`benchmark_B2_sidedness.csv`]:

| Check | Path | Ties | Comparisons | Max abs. difference | Differ > 1e-9 | Significance calls that differ |
|---|---|---|---|---|---|---|
| donor Mann-Whitney vs scipy.stats.mannwhitneyu(two-sided, exact) | exact | False | 911 | 6.53e-16 | 0 | 0 |
| donor Mann-Whitney vs scipy.stats.mannwhitneyu(two-sided, exact) | exact | True | 369 | 0.159 | 28 | 1 |
| donor Mann-Whitney vs scipy.stats.mannwhitneyu(two-sided, asymptotic, continuity) | normal | False | 1,194 | 2.22e-16 | 0 | 0 |
| donor Mann-Whitney vs scipy.stats.mannwhitneyu(two-sided, asymptotic, continuity) | normal | True | 3,619 | 0.471 | 3,425 | 89 |
| pooled chi-square vs scipy.stats.chi2_contingency(correction=False) |  |  | 5,950 | 1.42e-14 | 0 | 0 |
| pooled chi-square not computable by scipy (a zero margin) |  |  | 161 |  | 0 | 0 |
| submitted donor p values above 1 (normal path, \|U - mu\| < 0.5) | normal |  | 148 | 0.0536 | 148 | 0 |

Without ties the donor-level p values equal SciPy's to machine precision on both paths, and the pooled
p values equal SciPy's wherever SciPy can compute them (the 161 exceptions are the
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
(494 observed comparisons: 161 single-type and
333 with an arm lacking the type or containing only it). Both closed
forms were checked against R (R version 4.5.3 (2026-03-11)) for all 6,111
comparisons [`benchmark_B3_R_crosscheck_summary.csv`, script `scripts/revision/R5_qb_crosscheck.R`]:
non-boundary maximum |Δp| 3.9e-04 (Wald) and
5.3e-05 (F), no significance call differs; at the boundary R's Wald p is
≥ 0.988 when one arm lacks the
type (our value 1), R's F agrees everywhere, and for the 161
single-type comparisons R's Wald p is numerical noise (minimum
7.8e-07; 14 would be
"significant"), which is why p = 1 is used there.

**Calibration** (per comparison, median (IQR); table in section 2): QB Wald 0.065 (0.044–0.106), QB F
0.076 (0.049–0.129), against 0.836 (0.706–0.914) for the pooled test and 0.042 (0.033–0.048) for the
donor-level MWU [`benchmark_B1_strata.csv`]. The FPR exceeds 0.10 in 1,641
comparisons with QB Wald, 2,136 with QB F, 5,930 with the pooled
test and 0 with the donor-level MWU [`benchmark_summary.json`: `B3`]. **The
overdispersed count model removes most of the pooled test's inflation but is not calibrated at the nominal
level** in any stratum (median FPR 0.053, 0.065, 0.064, 0.071
for strata 3, 4, 5–9, ≥10). A likely reason, not tested here: the quasi-binomial variance is proportional to
n_i, whereas between-donor heterogeneity in composition adds variance that grows with n_i² (the
beta-binomial form), so donors with many cells are over-weighted; the donor-level rank test weights every
donor equally and stays at or below nominal.

**Overdispersion.** Pearson dispersion on the observed labels (non-single-type comparisons): median
49.6 (IQR 18.0–134.7); φ > 1 in
99.9% of comparisons. Across comparisons the pooled-test FPR rises with the
median dispersion under permutation (Spearman ρ = 0.85).

**Observed labels.** Significant at 0.05: pooled 5,157, donor-level MWU 1,635, QB Wald
1,540, QB F 1,933 of 6,111 [`benchmark_B3_agreement.csv`]. Of the
pooled-significant results, 70.1% are not significant by QB Wald and
62.5% by QB F (donor-level MWU: 68.8%). Donor MWU and QB
Wald agree on 987 significant results; 648 are
significant by MWU only and 553 by QB Wald only.

## 5. B4 — setting counts, donor reuse, weighting, ties

### 5.1 Reconciliation [`benchmark_B4_reconciliation.csv`]

- 524 candidate settings have ≥ 3 normal and ≥ 3 disease donors. 523 have at
  least one cell type with ≥ 50 cells in ≥ 3 donors. The one that does not is S0382
  (gastric intestinal metaplasia, stomach, dataset faed4f71-6b50-4fc7-bd1c-8f385dccfdce, 4 v
  3 donors, 45 cells in total): no cell type can reach 50 cells, so it yields no
  comparison. This is the whole 524 → 523 difference. 3 of its donors are in both arms (B4.2).
- The 6,111 comparisons include 161 from
  161 settings with a **single testable cell type**: after the
  filter the type is 100% of every donor's tested cells, no composition test is defined, and every test returns
  p = 1 and FPR = 0 by construction. 147 of these
  161 settings consist only of cells duplicated from another
  Census dataset (`is_primary_data` = False). By collection: SEA-AD: Seattle Alzheimer’s Disease Brain Cell Atlas (96); Pathogenic variants damage cell composition and single cell transcription in cardiomyopathies (12); Molecular characterization of selectively vulnerable neurons in Alzheimer's Disease (10); A pancreatic islet scRNA-seq atlas from 48 non-diabetic, prediabetic and type 2 diabetic individuals of matched demographic and ethnic backgrounds (9); Single-cell genomic profiling of human dopamine neurons identifies a population that selectively degenerates in Parkinson’s disease (8); Molecular Signatures of Resilience to Alzheimer’s Disease in Neocortical Layer 4 Neurons (6); Single-cell RNA sequencing unifies developmental programs of Esophageal and Gastric Intestinal Metaplasia (5); A Web Portal and Workbench for Biological Dissection of Single Cell COVID-19 Host Responses (4); Human and mouse dermal fibroblast atlas (3); Single-soma transcriptomics of tangle-bearing neurons in Alzheimer’s disease (2); The cellular and molecular cardiac tissue responses in human inflammatory cardiomyopathies after SARS-CoV-2 infection and COVID-19 vaccination (2); Spatially organized multicellular immune hubs in human colorectal cancer (2); Single-cell integration reveals metaplasia in inflammatory gut diseases (1); Emphysema Cell Atlas (1). By disease: dementia 96; Alzheimer disease 18; arrhythmogenic right ventricular cardiomyopathy 6; dilated cardiomyopathy 6; type 2 diabetes mellitus 6; Parkinson disease 4; COVID-19 4; Lewy body dementia 4; prediabetes syndrome 3; gastric intestinal metaplasia 2; colon adenocarcinoma 2; myocarditis 2; gastric cancer 2; Barrett esophagus 1; gastritis 1; localized scleroderma 1; keloid 1; injury 1; pulmonary emphysema 1.
  A further 18 settings have exactly two testable types, whose two comparisons
  are mirror images of one test.
- 124 disease labels and 244 datasets contribute comparisons. Disease labels
  are Census strings; combined labels such as "dementia || Alzheimer disease" count as separate diseases, as in
  the submitted text.

### 5.2 Donor and cell reuse [`benchmark_B4_donor_reuse.csv`, `benchmark_B4_donor_appearances.csv`]

- **Shared control arms.** The 523 analysed settings come from
  383 dataset × tissue × assay × suspension groups;
  84 groups contribute more than one disease, so
  224 settings
  (3,546 comparisons) share their entire control arm with at
  least one other setting (up to 21 settings on one control arm).
  17,983 control-arm places are filled by 7,343 distinct
  control donors.
- **Donors across settings.** 27,319 donor places (both arms) are filled by
  15,286 distinct dataset-level donors; 3,590
  (23.5%) appear in more than one setting (median
  1, maximum 21 settings per donor). If the same
  donor label within one Census collection denotes one person (an assumption; Census donor labels are
  author-supplied), the settings hold 5,721 distinct people, of whom
  1,684 appear in more than one dataset;
  428 settings contain such people.
- **Same donor in both arms.** 108 settings
  (1,409 comparisons) contain
  821 donors who contribute cells labelled "normal" and cells labelled with
  the disease (tissues: colon 26; large intestine 21; small intestine 19; stomach 17; lung 10; esophagus 7; placenta 3; lymph node 1; liver 1; breast 1; kidney 1; digestive system 1; most frequent diseases: Crohn disease 23; colon adenocarcinoma 18; colorectal cancer 17; gastric cancer 10; lung adenocarcinoma 8; gastric intestinal metaplasia 7; Barrett esophagus 7; tubular adenoma 3). The submitted pivot indexes rows by donor × disease, so such a donor is two "independent" units,
  one in each arm: paired data analysed as unpaired.
- **Duplicated cells.** 292 settings
  (1,823 comparisons) consist entirely of cells that the
  Census marks as duplicates of cells in another dataset (`is_primary_data` = False); only
  179 settings consist entirely of primary cells (median primary fraction
  over settings 0).
- These issues do not change how the permutation FPR is computed (labels are permuted over the units each
  setting defines), but they mean that the 523 settings, 6,111 comparisons and per-setting
  summaries are not independent units: the settings come from 77 Census collections
  (244 datasets), and the 124 disease labels overstate the number of independent studies.

### 5.3 Per-comparison versus per-setting weighting [`benchmark_B4_weighting.csv`]

Per setting = median (FPR) or mean (share not upheld) over settings of the setting-level value; per
dataset likewise over datasets (added as a further level of the same question). The per-setting IQR
starts at 0 because 161 of 523 settings are single-type
(FPR = 0 for every test).

| Weighting | Units | Pooled FPR | Donor FPR | Quasi-binomial Wald FPR | Quasi-binomial F FPR | Not upheld, all settings | Not upheld, restricted |
|---|---|---|---|---|---|---|---|
| per comparison | 6,111 | 0.836 (0.706–0.914) | 0.042 (0.033–0.048) | 0.065 (0.044–0.106) | 0.076 (0.049–0.129) | 68.8% (n = 5,157) | 68.0% (n = 5,034) |
| per setting | 523 | 0.790 (0.000–0.859) | 0.038 (0.000–0.044) | 0.056 (0.000–0.094) | 0.065 (0.000–0.107) | 71.5% (n = 361) | 70.4% (n = 348) |
| per dataset | 244 | 0.796 (0.000–0.868) | 0.036 (0.000–0.043) | 0.053 (0.000–0.085) | 0.062 (0.000–0.097) | 70.7% (n = 161) | 68.6% (n = 151) |

### 5.4 Ties [`benchmark_B4_ties.csv`]

- **Exact path** (both arms ≤ 12 donors): proportions are mid-ranked, U is rounded to an integer with
  NumPy's round-half-to-even (`np.round`, line 61) and referred to the exact null for **untied**
  data. With ties this is an approximation. Tie-aware version: the exact permutation distribution of the
  mid-rank sum given the observed ties (dynamic programming; matches brute-force enumeration).
- **Normal path** (an arm > 12 donors): continuity-corrected normal approximation. `mwu_p` has a
  `tie_term` argument (line 81) but neither the observed test nor the permutation passes it, so **no tie
  correction was applied**. The submitted Methods ("a tie-corrected normal approximation used above
  that") are therefore incorrect and must be corrected. Tie-aware version: the tie-corrected variance
  n1·n2/12·[(n+1) − Σ(t³ − t)/(n(n − 1))], identical to SciPy's asymptotic p.
- Ties are common because many donors have zero cells of a rare type:

| Path | Rule | Settings | Comparisons | With tied donor proportions | Half-integer U | Donor-significant: submitted → tie-aware | Calls changed | Donor FPR median: submitted → tie-aware | Not upheld (restricted): submitted → tie-aware |
|---|---|---|---|---|---|---|---|---|---|
| exact | both arms <= 12 donors: exact null of U by recurrence | 150 | 1,282 | 371 | 86 | 223 → 229 | 6 | 0.036 → 0.037 | 77.0% → 76.4% |
| normal | an arm > 12 donors: normal approximation, continuity 0.5 | 373 | 4,829 | 3,635 | 818 | 1,412 → 1,501 | 89 | 0.043 → 0.046 | 65.9% → 63.9% |
| all |  | 523 | 6,111 | 4,006 | 904 | 1,635 → 1,730 | 95 | 0.042 → 0.045 | 68.0% → 66.3% |

Ignoring ties made the donor-level test slightly conservative; with tie-aware p values its FPR median is
0.045 (Q3 0.050) and the pre-specified restricted
"not upheld" share is 66.3% instead of
68.0%.

### 5.5 Further defects of the submitted pipeline [`benchmark_B4_implementation_notes.csv`]

| Issue in the submitted pipeline | Settings | Comparisons | Significance calls affected | Detail |
|---|---|---|---|---|
| donors with zero cells of the tested types (NaN proportion ranked highest) | 4 | 18 | 1 | S0196\|IgA plasma cell: 0.9265 -> 0.8047; S0196\|IgG plasma cell: 0.000209 -> 6.999e-05; S0196\|IgM plasma cell: 0.6849 -> 0.79; S0196\|germi... |
| normal-path donor p values above 1 (no clipping when \|U - mu\| < 0.5) | 143 | 148 | 0 | max 1.0536 |
| normal approximation used without the tie correction (tie_term never passed) | 366 | 3,635 | 89 | tie-aware = scipy asymptotic (continuity, tie-corrected variance) |
| exact path with ties: mid-rank U rounded half-to-even and referred to the no-ties null | 103 | 371 | 6 | 86 comparisons with half-integer U; tie-aware = exact conditional null of the mid-rank sum |
| settings with a single testable cell type (proportion = 1 in every donor; no composition test is defined, both tests return p = 1) | 161 | 161 | 0 | FPR = 0 for every test by construction |
| the same donor_id in both arms of a setting (unpaired test on paired data) | 108 | 1,409 | not estimable | 821 donors in total |

Donors with no tested cells receive a NaN proportion; NumPy sorts NaN last and `np.unique` groups NaNs,
so they are ranked as the highest proportion of every type (18 comparisons in
4 settings, collection: Single-cell integration reveals metaplasia in inflammatory gut diseases; 1 observed
significance call changes when they are dropped). Normal-path p values are not clipped at 1
(148 values up to 1.0536); no call is affected.

### 5.6 POST HOC (not in the locked plan): headline numbers with the reuse removed [`benchmark_B4_reuse_sensitivity.csv`]

Added after B4 revealed the duplication; descriptive only, not a replacement for the pre-specified numbers.

| Subset (POST HOC) | Settings | Comparisons | Pooled FPR | Donor FPR | QB Wald FPR | QB F FPR | Not upheld, restricted |
|---|---|---|---|---|---|---|---|
| reference: all 523 analysed settings | 523 | 6,111 | 0.836 | 0.042 | 0.065 | 0.076 | 3,425/5,034 (68.0%) |
| excluding single-type settings | 362 | 5,950 | 0.840 | 0.042 | 0.067 | 0.078 | 3,425/5,034 (68.0%) |
| only settings whose cells are all primary (no cell duplicated in another Census dataset) | 179 | 3,150 | 0.827 | 0.043 | 0.060 | 0.068 | 1,924/2,573 (74.8%) |
| only settings with no donor in both arms | 415 | 4,702 | 0.835 | 0.042 | 0.062 | 0.071 | 2,697/3,776 (71.4%) |
| all three restrictions | 142 | 2,691 | 0.823 | 0.044 | 0.058 | 0.065 | 1,681/2,180 (77.1%) |

Restricting to non-duplicated, non-degenerate settings without donors in both arms leaves the pooled FPR
median at 0.823 and the donor-level FPR at 0.044; the share of
pooled-significant results not upheld rises to 77.1%. Removing the
single-type settings alone moves no "not upheld" count (they are never pooled-significant) and moves the
pooled FPR median from 0.836 to 0.840.

## 6. B5 — the dementia exception

Submitted Supplementary Figure S8C: dementia median pooled FPR 0.102 over 192 comparisons
(`results/tables/benchmark_by_disease.csv`), against 0.813–0.879 for the other
11 diseases with ≥ 100 comparisons [`benchmark_summary.json`: `B5`].

Of dementia's 101 settings, **96 are single-type
settings**, all from the collection "SEA-AD: Seattle Alzheimer’s Disease Brain Cell Atlas", which the Census distributes as one
dataset per cell class (each a subset of the full atlas; primary-cell fraction 0 in every one).
Each contributes one comparison in which the tested type is 100% of every donor's tested cells, so neither
test can reject under any labelling (FPR = 0). These 96 comparisons are
half of dementia's 192, which places the median (0.102) at the
boundary between the zeros and the rest. [`benchmark_B5_dementia_split.csv`]

| Group | Settings | Comparisons | Control / case donors (median) | Cells per donor (median) | Prevalence of the tested type (median) | Types tested per setting (median) | Primary-cell fraction (median over settings) | Pooled FPR, median (IQR) | Donor FPR | QB Wald FPR | Tissue | Assays |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| dementia: single-type settings | 96 | 96 | 30 / 23.5 | 182.8 | 1.0000 | 1 | 0.00 | 0.000 (0.000–0.000) | 0.000 | 0.000 | brain | 10x 3' v3; 10x multiome |
| dementia: multi-type settings | 5 | 96 | 44 / 39 | 6,049.5 | 0.0170 | 18 | 1.00 | 0.745 (0.628–0.845) | 0.050 | 0.050 | brain | 10x 3' v3; 10x multiome |
| the other 11 diseases with >= 100 comparisons | 160 | 2,698 | 25 / 13 | 3,102.0 | 0.0166 | 26 | 0.00 | 0.851 (0.739–0.922) | 0.041 | 0.079 | blood; colon; digestive system; kidney; large intestine; lung; nose; respiratory system; small intestine; stomach | 10x 3' transcription profiling; 10x 3' v2; 10x 3' v3; 10x 5' transcription profiling; 10x 5' v1; 10x 5' v2; Seq-Well; Seq-Well S3; Smart-seq2; TruDrop |

The 5 multi-type dementia settings [`benchmark_B5_dementia_settings.csv`]:

| Setting | Collection | Assay | Control / case donors | Types tested | Pooled FPR (setting median) |
|---|---|---|---|---|---|
| S0222 | SEA-AD: Seattle Alzheimer’s Disease Brain Cell Atlas | 10x 3' v3 | 44 / 39 | 18 | 0.799 |
| S0223 | Population-scale cross-disorder atlas of the human prefrontal cortex at single-cell resolution | 10x 3' v3 | 261 / 58 | 24 | 0.714 |
| S0224 | SEA-AD: Seattle Alzheimer’s Disease Brain Cell Atlas | 10x 3' v3 | 47 / 42 | 18 | 0.827 |
| S0227 | SEA-AD: Seattle Alzheimer’s Disease Brain Cell Atlas | 10x multiome | 16 / 12 | 18 | 0.728 |
| S0236 | SEA-AD: Seattle Alzheimer’s Disease Brain Cell Atlas | 10x multiome | 13 / 8 | 18 | 0.684 |

In these, the pooled-cell FPR median is 0.745 (IQR 0.628–0.845)
and the donor-level FPR median 0.050: dementia shows the same miscalibration as every
other disease; its median is below the median of the other large diseases but inside their interquartile range
(pooled FPR median 0.851, IQR 0.739–0.922). Tissue (brain) and assays
(10x 3' v3, 10x multiome) are the same in the single-type and multi-type dementia settings, and both have many
donors per arm (median 30 v 23.5 and 44 v 39);
what separates them is the number of tested types (1 vs a median of
18), the prevalence of the tested type (1 vs 0.017) and
cells per donor (182.8 vs 6,049.5, because each subset holds one
cell class). The exception is an artefact of how the Census packages one atlas, not a property of the
disease or of the tests.

## 7. Consequences for the manuscript (for the lead author to decide)

1. Replace "69% not upheld" by the pre-specified restricted share
   68.0% (3,425/5,034), with the per-stratum
   table; state that ≥10 donors per arm still gives 61.5% (Reviewer 2).
2. State that both tests are two-sided and correct the Methods on ties (no tie correction was applied); report
   the tie-aware sensitivity.
3. Add the quasi-binomial result as reported here, including that it is **not** calibrated (median FPR
   0.065, 1,641 comparisons above 0.10). It does not replace the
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
`results/figures/revision/FigS_benchmark_calibration_revised.{pdf,png,tif}` (data: `benchmark_figdata_*.csv`).
Large intermediates: `$EAOC_SCRATCH_ROOT/benchmark/` (cell-level obs, whole-Census counts, category order).

**Draft legend.** Calibration of composition tests across 523 public case–control settings
(CZ CELLxGENE Census 2025-11-08; 6,111 cell-type comparisons). (a) False-positive
rate when the disease label is permuted across donors (1,000 permutations per setting), by the number of donors
in the smaller arm; boxes show the IQR and median, whiskers the 5th–95th percentiles; n = comparisons.
(b) The donor-level Mann–Whitney test and the quasi-binomial GLM (Pearson dispersion, Wald test) on a
0–0.30 axis. (c) Percentage of pooled-significant results (n) not significant at donor level, in all settings
(open) and only in settings where the two-sided exact Mann–Whitney test can reach P ≤ 0.05 (filled; this
removes the 3 v 3 and 3 v 4 settings). (d) Median pooled false-positive rate for the 12 diseases with ≥ 100
comparisons, before (open) and after (filled) removing settings with a single testable cell type; the number
of comparisons is given after each disease. Dashed lines: nominal 0.05.
