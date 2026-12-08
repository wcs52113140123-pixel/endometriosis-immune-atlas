# Pre-specified analysis plan for the revision
## Frontiers in Immunology manuscript 2020897

Written and committed to the repository **before** any of the analyses below were run on the
revised cohort set. The commit hash and timestamp of this file are the record.

**What had already been seen when this plan was written** (disclosed so the plan is not
mistaken for a blind one):
- Reviewer 2's tissue-matched contrast on Table S1: eutopic vs control endometrium in GSE179640
  and GSE214411, 22 samples from 22 donors, beta = 0.45 (95% CI -0.02 to 0.93), P = 0.061,
  which we reproduced exactly.
- Our own preview of a within-woman paired contrast on Table S1 (lesion vs eutopic, Treg):
  11 donors, 5 higher in the lesion, two-sided Wilcoxon P = 0.77 (0.765; median log difference -0.03).
  An earlier run of the same preview, before GSE213216 lesions recorded by anatomical site were
  classified as peritoneal, gave 11 donors, 5 higher, median -0.10, P = 0.700. Both were seen.
- All spatial values in Supplementary Tables S2 and S4 of the submitted version.

Because the direction of some results was partly visible, every decision rule below is stated
symmetrically and is binding whichever way the estimate falls. Every analysis listed here will be
reported in the revision whatever its result; any deviation will be listed in the response letter.

---

## 1. Unit of analysis and eligibility

- **The unit is the donor.** Each GEO sample is mapped to a donor from the GEO metadata
  (`data/interim/donor_metadata_revision.csv`). Within a donor and a tissue class, cell counts are
  summed across that donor's samples, giving one value per donor per tissue class.
- **Tissue classes:** eutopic endometrium (women with endometriosis); control endometrium (women
  without endometriosis); peritoneal or deep lesion; endometrioma; lesion-adjacent peritoneum;
  ovary.
- **A control is a woman without endometriosis.** Eligible controls: GSE179640 (3), GSE214411 (4),
  GSE266265 (25). GSE213216 has no eligible control: its "No endometriosis detected" biopsies come
  from two patients who also contribute lesions, so GSE213216 enters only the within-woman analyses.
- A donor-tissue unit needs at least 100 immune cells (unchanged from the submitted version).
- Malignant and non-tissue cohorts (GSE224333, GSE224334, GSE291389) are removed from every
  analysis, including the integrated atlas. GSE203191 (menstrual effluent) has no case/control
  label in GEO; it stays in the atlas and enters a case–control analysis only if donor-level labels
  can be recovered from the primary publication.

## 2. Annotation

- Integration is rebuilt on the benign cohorts GSE179640, GSE203191, GSE213216, GSE214411,
  GSE247695 and GSE266265 with the submitted QC thresholds (300–8,000 genes, <20% mitochondrial
  reads, genes in >=10 cells), normalisation, 3,000 HVGs and Harmony on sample.
- The ten immune states are those of the submitted version (B, CD4T, CD8T, Macrophage, Mast, Mono,
  NK, Plasma, Treg, pDC). **Treg** = the immune subcluster with the highest FOXP3/IL2RA/CTLA4/IKZF2/
  TNFRSF18 score. Every cohort, including GSE213216, is annotated in this one pipeline, and the code
  is committed.
- Sensitivity annotation independent of clustering: Treg = cells with FOXP3 > 0 among T cells.

## 3. Primary analysis (P1)

**Treg fraction of immune cells, eutopic endometrium of women with endometriosis versus endometrium
of women without endometriosis, one value per donor**, cohorts GSE179640, GSE214411 and GSE266265.

- Model: quasi-binomial GLM (logit link) of Treg count out of immune-cell count, with cohort as a
  fixed effect. Two-sided. Reported as an odds ratio with 95% CI. No pseudocount is needed.
- **Decision rule.** P < 0.05 with OR > 1: Treg enrichment in eutopic endometrium is supported.
  P < 0.05 with OR < 1: a reduction is supported. Otherwise: not demonstrable with the available
  donors, reported with the CI and the minimum detectable ratio (S6).
- Reported alongside: per-cohort estimates, and the pooled-cell estimate on the same donors, which
  quantifies how far cell pooling moves the answer.

## 4. Secondary analyses

- **S1 All ten immune states**, P1 design, Benjamini–Hochberg across states.
- **S2 Within-woman paired contrast**, peritoneal/deep lesion versus eutopic endometrium, in donors
  who gave both (GSE179640, GSE213216, GSE247695). Per donor: difference in logit proportion.
  Two-sided Wilcoxon signed-rank test; Hodges–Lehmann estimate with CI; binomial GLMM with a donor
  random intercept and cohort fixed effect as sensitivity. Treg and all ten states, BH-corrected.
- **S3 Endometrioma versus eutopic** within women: descriptive sensitivity analysis.
- **S4 Sample-level binomial GLMM** on all eligible samples with a donor random intercept (the
  alternative Reviewers 2 and 3 offered to aggregation).
- **S5 Robustness of P1:** Van Elteren stratified rank test; linear model of log(% + c) with
  c = 0.1 and 0.5; the clustering-independent Treg definition; P1 without GSE266265 (to show what
  the added cohort changes); severe versus mild disease in GSE266265 (exploratory).
- **S6 Power on the proportional scale:** donors resampled within cohort, a multiplicative effect
  applied to proportions (ratios 1.25, 1.5, 2.0 and the ratios implied by pooled cells), 5,000
  draws with a fixed seed; minimum detectable ratio at 80% power. This replaces the additive-shift
  simulation of the submitted version, which was on the wrong scale.
- **S7 Cycle phase:** a reference-based phase classifier applied to eutopic and control
  endometrium only (never to lesions), entered as a covariate in a sensitivity version of P1. The
  reference is chosen from published endometrial atlases before the classifier is run.

## 5. Spatial (GeoMx, GSE263897) analyses

The spatial result is reported as **exploratory and hypothesis-generating** whatever the outcome.

- **SP1** Nine-gene composite in macrophage segments, lesion versus eutopic, five paired patients
  with ROIs averaged: two-sided exact Wilcoxon P (minimum attainable 0.0625), Hodges–Lehmann
  estimate with the exact 93.75% CI (the highest coverage available with five pairs), and a
  two-sided paired t-test.
- **SP2 QC:** per-segment limit of quantification = geometric mean x geometric SD^2 of the negative
  probes (floor 2); genes above LOQ in at least 10% of segments are retained. Segment QC on reads,
  alignment and saturation, plus any segment exclusions stated by the original authors. SP1 is
  repeated on what passes.
- **SP3 Purity:** composite minus a pan-myeloid score (PTPRC, TYROBP, FCER1G, CD74, LYZ, CD68,
  CSF1R, AIF1); SP1 repeated. Nuclei counts and AOI areas are reported if they are published;
  otherwise read depth and the negative-probe background serve as size proxies, and this is stated.
- **SP4 Competitive null:** 10,000 random nine-gene sets drawn from LOQ-passing genes, matched to
  the composite gene by gene on mean-expression decile; empirical P = fraction of random sets whose
  paired mean difference is at least the observed one.
- **SP5** The single-cell M2 programme (CD163, MRC1, MSR1, C1QA, C1QB, C1QC, SELENOP, FOLR2) scored
  identically; SELENOP is the current name of SEPP1 and is on the panel.
- **SP6** Transcriptome-wide paired differential expression (patients as blocks) with BH-FDR.
- **SP7 Contamination:** stromal (DCN, COL1A1, PDGFRA), mesothelial (MSLN, UPK3B, CALB2) and
  epithelial (EPCAM, KRT8) scores in macrophage segments, lesion versus eutopic.
- **Decision rule.** A purity-independent macrophage shift is claimed only if SP3 and SP4 both
  give P < 0.05. Otherwise the shift is described as consistent with higher macrophage content or
  purity in lesion segments.

## 6. Cross-disease calibration (CZ CELLxGENE Census)

- **B1** Settings stratified by the smaller arm (3, 4, 5–9, >=10 donors). Pooled-cell and
  donor-level false-positive rates under permutation are reported per stratum. The share of
  pooled-significant results not upheld at donor level is computed **only on settings where the
  donor-level test can reach alpha** (two-sided Mann–Whitney minimum attainable P <= 0.05), so lack
  of power is not counted as disagreement.
- **B2** Both tests two-sided throughout, stated explicitly.
- **B3** A third, overdispersed test: quasi-binomial GLM on donor-level counts.
- **B4** Reconciliation of setting counts; donor reuse within and across settings; per-setting
  versus per-comparison weighting; handling of ties (exact versus asymptotic Mann–Whitney).
- **B5** The dementia exception examined and explained.

## 7. Scope

The ovarian cancer section, Figure 5, the survival analyses and the malignant cohorts are removed.

## 8. How each outcome will be written

- **P1 supports enrichment:** pooled-cell analysis inflates significance and produces false
  positives in other immune states; with donors as the unit and tissue matched, a modest Treg
  enrichment in eutopic endometrium is supported, consistent with per-patient flow cytometry and
  immunohistochemistry studies.
- **P1 not significant:** not demonstrable with the available donors; the CI and the number of
  donors needed for 80% power are given.
- **P1 supports a reduction:** reported as such.

In every case the title, abstract and conclusions lead with the calibration finding.

---

## Addendum A — clarifications made while building the sample list (before any analysis)

Committed after the plan above and before any analysis on the revised cohort set.

1. **Non-tissue libraries are excluded from the atlas and from every analysis**: GSE179640's 24 bulk
   RNA-seq libraries and its four organoid/cell-hashing libraries (the organoids were in the
   submitted atlas), and GSE213216's two sorted epithelial/mesenchymal/endothelial libraries, whose
   composition is set by the sort.
2. **GSE214411 N5–N7** (GSM7277296–8) carry no disease field in GEO. They enter P1 as controls only
   if the primary publication confirms that the women had no endometriosis; otherwise they are
   excluded. The decision is made from the publication, not from their data.
3. **S2 lesion definition:** peritoneal or deep lesions only. GSE213216's single ovarian-surface
   lesion, endometriomas, lesion-adjacent peritoneum and ovary are excluded from S2; endometriomas
   enter S3.
4. **Sample list and eligibility** are fixed in `data/interim/donor_metadata_revision.csv`
   (GEO-derived; 202 GEO samples) and `data/interim/donor_metadata_geomx.csv` (60 GeoMx segments).
   Before cell-level QC: P1 = 32 control donors (GSE179640 3, GSE214411 4, GSE266265 25) versus
   50 case donors (9, 6, 35); S2 = 15 paired donors (GSE179640 8, GSE213216 3, GSE247695 4).

---

## Addendum B — decisions on the conditional cases, recorded after the four analysis tracks reported

Committed before the sensitivity analyses below were run. The two eligibility decisions are taken from
what the source publications say, by the rules already written in Addendum A; neither is chosen by
which result it gives. Both versions of every affected analysis are reported.

1. **GSE214411 N5–N7 enter P1 as controls.** Addendum A.2 admits them if the primary publication
   confirms that the women had no endometriosis. Huang et al. 2023 report seven controls described as
   disease-free, and GEO lists seven N samples, so N5–N7 are the publication's controls 5–7. How
   disease was excluded is not stated in the accessible text; this limit is reported. The P1 version
   computed with N5–N7 (labelled "conditional" in the track outputs) becomes the primary analysis; the
   version without them is reported as a sensitivity analysis.
2. **GSE266265 sample73 (GSM8244074)** is labelled non-endometriosis in GEO, but the authors'
   Supplementary Data 1 flags an endometrioma for this participant. Under this plan's definition
   (a control is a woman without endometriosis), the record is internally contradictory. P1 is reported
   with and without this donor.
3. **GSE213216 patients 3, 6, 12 and 15** are women without endometriosis according to Fonseca et al.
   2023 (Supplementary Tables 1–2); the GEO-derived sample list labelled them as cases. None of them
   enters P1, S2 or S3 (the plan admits no GSE213216 control: their samples are ovary or post-menopausal
   or hormone-exposed tissue). The sample list is corrected; the submitted analysis counted two of
   their samples (GSM6574512, GSM6574535) as cases, which the response letter states.
4. **Sensitivity analyses added because of what the tracks found** (not pre-specified; reported as
   such): (a) P1 and S1 without sample73; (b) for the mast-cell result, the only state significant
   after BH in S1, a van Elteren stratified rank test and per-cohort estimates, because the S6
   resampling showed the quasi-binomial model rejects at 0.084 under the null.
