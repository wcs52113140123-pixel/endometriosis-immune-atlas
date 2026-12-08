# Immune-composition track: implementation decisions fixed before any result was seen

Written 2026-12-04 (UTC 15:57), after the raw inputs were fetched and four cohorts were QC-loaded,
and **before** the atlas was integrated, before any immune state was annotated and before any test
in plan sections 3-4 was run. It records how the locked plan (`docs/ANALYSIS_PLAN_revision.md`,
incl. Addendum A) is turned into code where the plan leaves a choice open. Nothing here changes
an analysis in the plan; where the plan cannot be followed literally the closest feasible version
is stated and will be declared as a deviation.

## A. Inputs

1. GSE213216: 49 GEO samples are in the atlas list; 43 have a matrix in `data/raw/GSE213216`.
   GSM6574513 (tarball carries only an mtx folder, no .h5), GSM6574539 and GSM6690474 are fetched
   from GEO. **GSM6634272, GSM6634273, GSM6634274 (patient 2's two endometriomas and patient 3's
   endometrium) have no processed file in GEO (`Sample_supplementary_file_1 = NONE`; raw reads
   only, SRX17867084-6).** They are not reconstructed from reads; they are missing from the atlas
   and from every table. None of them is eligible for P1, S2 or S3 (patients 2 and 3 have no
   paired tissue).
2. GSE266265: GEO has no per-sample matrices; the whole-atlas Seurat object is used (the only other
   GEO file is an epithelial Monocle3 subset). Counts are taken from its RNA `counts`
   layer only if they are not normalised (checks in `R1a_extract_GSE266265.R`); the authors
   quantified with Salmon-alevin, so non-integer counts are possible and are kept as they are.
   The 60 GEO samples are mapped from the object's sample column by the sample number in the GEO
   title (CTL_sampleNN / ENDO_sampleNN); the mapping must be one-to-one for all 60 or the cohort
   is not used. Cells already removed by the authors' QC are absent; the submitted QC is
   re-applied on top.
3. Gene symbols are harmonised through Ensembl IDs (three Cell Ranger references are mixed); the
   shared gene count across the six cohorts is reported.

## B. Annotation (plan section 2)

1. Lineages: `scripts/utils.annotate_lineage` with `MARKERS` plus Mast = TPSAB1, CPA3, KIT, MS4A2.
2. Immune states: archived code `immune_sub_453` / `immune_annot_455` exactly. **Primary Treg
   rule = the code's rule** (each immune subcluster takes the label of the `imm_mk` marker set
   with the highest mean score; Treg set = FOXP3, IL2RA). The rule written in the submitted Methods
   and in plan section 2 ("the subcluster with the highest FOXP3/IL2RA/CTLA4/IKZF2/TNFRSF18
   score") is computed as well. If the two rules label exactly the same cells Treg, nothing more
   is done; if they differ, P1 for Treg is repeated with the plan-text rule and both are reported.
3. `imm_mk` contains eleven sets (incl. cDC). The plan's ten states are B, CD4T, CD8T, Macrophage,
   Mast, Mono, NK, Plasma, Treg, pDC. If a subcluster is labelled cDC, its cells stay in the
   immune denominator and in every count table; cDC is tested with the S1 design but kept outside
   the ten-state BH family and labelled not pre-specified. A pre-specified state that no
   subcluster receives is reported as "not produced by the annotation" and BH runs over the
   states that exist.
4. Immune cells = lineages T_NK, Myeloid, B_Plasma, Mast (archived code). Denominator of every
   proportion = all immune cells of the donor-tissue unit.
5. S5 clustering-independent Treg: T cells = immune cells of the T_NK lineage with >= 1 count of
   CD3D, CD3E or CD3G; Treg = those T cells with >= 1 FOXP3 count; outcome = these Treg / all
   immune cells (the P1 denominator).

## C. Units and eligibility

1. Unit = donor x tissue class (donor table), counts summed over that donor's samples in that
   class; a unit needs >= 100 immune cells. Units failing this are listed, not silently dropped.
2. P1 sets: donor-table `eligible_P1 == True` (primary). Conditional set: the same plus GSE214411
   N5-N7 as controls (Addendum A item 2 is being resolved by another track). Both are computed for
   P1 and, so that nothing must be re-run once the question is settled, also for S1, S4, S5, S6
   and S7; the primary label stays with the set without N5-N7.
3. S2 set: donor-table `eligible_S2 == True` (peritoneal/deep lesion and eutopic in the same woman).
4. S3 set: women with an endometrioma unit and a eutopic unit (both >= 100 immune cells).
5. GSE203191: per-sample composition only, no test.

## D. Models

- **P1** `glm(cbind(x, n - x) ~ group + cohort, family = quasibinomial)` in R; group reference =
  control endometrium, so OR > 1 = higher Treg odds in eutopic endometrium of women with
  endometriosis. Wald 95% CI and two-sided P from the t distribution on the residual df (the
  quasi-binomial convention of `summary.glm`). Per-cohort: the same model within cohort (no cohort
  term). Pooled-cell estimate on the same donors: `family = binomial` (dispersion fixed at 1; same
  likelihood as a cell-level logistic regression with cohort), plus per-cohort pooled percentages.
- **S1** P1 model per state; BH across the ten states (plus cDC outside the family, see B3).
- **S2** per donor d = logit_e(lesion) - logit_e(eutopic), logit_e = log((x + 0.5)/(n - x + 0.5));
  `wilcox.test(d, exact = TRUE, conf.int = TRUE)` (two-sided exact P, Hodges-Lehmann estimate and
  exact 95% CI); GLMM `glmer(cbind(x, n - x) ~ tissue + cohort + (1 | donor), binomial)` (Wald);
  BH across the ten states separately for the Wilcoxon and the GLMM P values.
- **S3** per-donor values and differences only (descriptive, no P).
- **S4** `glmer(cbind(x, n - x) ~ group + cohort + (1 | donor), binomial)` on the P1-eligible
  samples, Treg. Every P1 donor contributes exactly one sample, so the donor intercept acts as an
  observation-level random effect (a logit-normal-binomial overdispersion model); this is stated.
- **S5** (a) Van Elteren test: Wilcoxon rank-sum stratified by cohort, weights 1/(n_s + 1),
  normal approximation with tie-corrected variance, two-sided, on donor proportions x/n;
  (b) `lm(log(100 x / n + c) ~ group + cohort)` for c = 0.1 and 0.5; (c) B5 Treg definition in the
  P1 model; (d) P1 without GSE266265; (e) GSE266265 cases only, severe vs mild, quasi-binomial GLM.
- **S6** For each cohort, all P1 donors (both arms) form the resampling pool after proportional
  centring (each arm's proportions multiplied by cohort pooled proportion / arm pooled proportion,
  so the null is exact). Each draw: resample donors with replacement within cohort to the observed
  arm sizes, keep each donor's immune count n_i, multiply the case donors' proportion by the ratio
  R (capped at 1), draw x_i ~ Binomial(n_i, p_i) in both arms, refit the P1 model. Power = share of
  draws with two-sided P < 0.05 and OR on the side of R. 5,000 draws per ratio, seed 20261204.
  Ratios: 1.25, 1.5, 2.0, their reciprocals, and the case/control ratios of pooled proportions
  (overall and per cohort). Minimum detectable ratio: grid 1.05-4.00 (step 0.05) and its reciprocal,
  smallest ratio with power >= 0.80, linearly interpolated between grid points.
- **S7** Reference chosen now: **Wang et al. 2020, Nat Med 26:1644 (GSE111976)**, the
  single-cell atlas of the natural menstrual cycle, both its C1 (19 women) and 10x (10 women)
  data with the authors' donor-level `phase_canonical`. Target: secretory (any secretory_*)
  versus non-secretory (menstrual + proliferative), matching the reported labels available for
  validation (GSE214411 proliferative/secretory; GSE213216 follicular/luteal, Fonseca et al. 2023
  Supplementary Table 2). Compartments: stromal fibroblasts, unciliated epithelium. Per donor
  and compartment, pseudobulk log2(CPM + 1). Genes: present in both reference platforms and in
  the atlas; Welch t (secretory vs non-secretory, donors as units) computed separately in C1 and
  10x; keep genes with the same sign and |t| > 2 in both, rank by the smaller |t|, take 50 up and
  50 down per compartment. Classifier: nearest centroid on the 10x reference (same 3' chemistry
  as all query cohorts): score = Pearson correlation between (query - m) and (c_sec - c_non),
  m = (c_sec + c_non)/2, averaged over compartments with >= 20 cells; secretory if score > 0.
  Applied only to eutopic and control endometrium samples. Validation: predicted versus reported
  phase in GSE214411 (10 samples) and GSE213216 (eutopic samples of women with a reported phase
  and no hormone use), accuracy with exact binomial CI. Covariate in the S7 version of P1:
  predicted phase (binary); units without a prediction are excluded from S7 and counted.

## E. Not pre-specified, labelled descriptive

Donor-level M2 programme in macrophages (CD163, MRC1, MSR1, C1QA, C1QB, C1QC, SELENOP, FOLR2).
The archived code used the symbol SEPP1; after Ensembl-ID harmonisation the data carry SELENOP
(SEPP1 is its retired symbol), so SELENOP is used. Per cell `sc.tl.score_genes` on all immune
cells (defaults, as in the archived code); per donor-tissue unit the mean over macrophages
(>= 20 macrophages). P1 design: OLS of the unit mean on group + cohort. S2 design: paired
lesion - eutopic difference, exact Wilcoxon and Hodges-Lehmann.

## F. A metadata conflict found while choosing the S7 validation labels

Fonseca et al. 2023 (GSE213216) Supplementary Tables 1-2 list patients 3, 6, 12 and 15 as
**not** having endometriosis (3 and 6 post-menopausal; 3, 6 and 12 on exogenous hormones). The
donor table labels all four `endometriosis`, and the submitted analysis counted samples 8 (patient
6) and 31 (patient 12) as endometriosis cases. The plan admits no GSE213216 control, so P1 is not
changed here; the conflict is reported to the lead and flagged in every GSE213216 table
(`results/tables/revision/GSE213216_publication_patient_table.csv`).

## G. Addendum, 2026-12-04 16:19 UTC -- after reading the GSE266265 object, before the atlas was integrated

1. The first extraction run stopped on the rule "RNA counts identical to the data layer". That rule
   was wrong: Seurat initialises `@data` as a copy of `@counts` until `NormalizeData()` is run, and
   the check that `@data` equals log-normalised `@counts` failed (max |diff| 843). The counts are
   count-like (median non-zero 1, max 3,919, column sums 469-50,686 and equal to nCount_RNA, 8.6% of
   non-zero values fractional as expected from Salmon-alevin EM). The rule was replaced by: normalised
   if max < 20, or column sums near-constant (CV < 0.01), or > 50% of non-zero values fractional
   (`R1a_extract_GSE266265.R`). No cell data had been used when the rule was changed.
2. The object carries per-sample `EndometriosisStatus`, `EndometriosisGrade`, `CycleDay`,
   `ProgesteroneSerum` and `MenstrualCyclePhase`. They are used (i) to verify the GEO sample mapping
   (status and grade must agree with the GEO titles/characteristics for all 60 samples), and (ii) as an
   additional S7 validation set (authors' phase: secretory_* = secretory, proliferative =
   non-secretory, periovulatory = not scored). (ii) is not in the plan; it is added before the
   classifier has been run, reported separately, and the plan's validation (GSE214411, GSE213216)
   stays the primary one.

## H. Addendum, 2026-12-04 17:35 UTC -- after the immune annotation, before any test was run

The archived code's argmax rule (the lead's requested primary rule) labels **no** immune subcluster
Treg in the rebuilt benign atlas: the subcluster with the highest FOXP3/IL2RA/CTLA4/IKZF2/TNFRSF18
score (Leiden 13, 8,856 cells; programme mean 0.368, next highest 0.165) has a higher mean CD4T
marker-set score (0.574) than Treg marker-set score (0.402), so it is labelled CD4T
(`results/tables/revision/immune_subclusters.csv`). Under that rule every unit has zero Treg and P1
cannot be estimated. The plan itself (section 2) defines Treg by the other rule ("the immune
subcluster with the highest FOXP3/IL2RA/CTLA4/IKZF2/TNFRSF18 score"), which labels Leiden 13 Treg.
Therefore, as the closest feasible implementation and in line with the plan's own text:

1. The **operative annotation for every test (P1, S1-S7) is the plan-text rule**: Leiden 13 = Treg,
   every other subcluster keeps its argmax label (identical under both rules).
2. The code-rule result is still reported: P1 with code-rule Treg is reported as "not estimable
   (0 Treg cells)"; CD4T under the code rule (= CD4T + Leiden 13) is tested with the S1 and S2 designs
   as an extra row outside the BH family.
3. Because Leiden 13 may mix Treg with other activated CD4 T cells, its purity is reported per
   subcluster (FOXP3/IL2RA/CTLA4/IKZF2/TNFRSF18 detection), and S5c (FOXP3+ CD3+ T cells,
   clustering-independent) is the check on it. No re-clustering or change of resolution is made.
This is a deviation from the lead's instruction (code rule as primary) forced by the annotation, and
it is declared as such.
