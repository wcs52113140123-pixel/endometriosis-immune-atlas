# Immune-composition track: donor-level re-analysis (revision of Frontiers in Immunology 2020897)

Generated 2026-12-04 17:54 UTC by `scripts/revision/R3_write_immune_report.py`. Every number below is read from the file named after it. Plan: `docs/ANALYSIS_PLAN_revision.md` (sections 1-4, Addendum A); implementation choices fixed before the analyses ran: `docs/revision/immune_track_implementation_decisions.md`.

## 0. Deviations, substitutions and data gaps (read first)

- **Missing samples:** 3 of 172 atlas-list samples have no processed matrix in GEO (GSM6634272, GSM6634273, GSM6634274; GEO `supplementary_file = NONE`, raw reads in SRA only) and are absent from the atlas and every table. None is eligible for P1, S2 or S3. *(source: `results/tables/revision/atlas_qc_per_sample.csv`, `results/tables/revision/GSE213216_fetch_report.tsv`)*
- **Treg rule:** the requested primary rule (archived code's marker-set argmax) labels 0 cells Treg in the rebuilt atlas, so P1 cannot be estimated with it. All tests use the rule written in plan section 2 (subcluster with the highest FOXP3/IL2RA/CTLA4/IKZF2/TNFRSF18 score); the code-rule P1 is reported as not estimable (section 9). *(source: `results/tables/revision/immune_state_counts.csv`)*
- **GSE266265 inputs:** only the authors' post-QC cells are deposited (466,371 cells); the deposited matrix has no MT- genes, so the mitochondrial rule used the authors' per-cell `percent.mt`; counts are Salmon-alevin estimates (a minority fractional) and were used as deposited; 8,036 features without a Cell Ranger counterpart were kept unmatched. *(source: `results/tables/revision/GSE266265_count_checks.json`, `results/tables/revision/GSE266265_gene_mapping.json`)*
- **Extraction rule changed once:** the first extraction stopped on 'counts identical to the data layer'; that rule was replaced before any cell was used (decisions doc, addendum G).
- **S4:** every P1 donor has exactly one sample, so the 'sample-level' GLMM equals a donor-level GLMM with an observation-level random effect.
- **S7:** an extra validation set (GSE266265 authors' cycle phase from the deposited object) was added before the classifier was run; the plan's validation (GSE214411, GSE213216) is reported first.
- **Conditional set:** besides P1, the P1-design analyses S1 and S4-S7 were also run with GSE214411 N5-N7 as controls, labelled conditional; the primary label stays with the set without them.
- **Not pre-specified (descriptive only):** macrophage M2 programme (section 12), per-cohort pooled composition of P1 donors, the SEPP1/SELENOP check of the submitted object, and the GSE266265 lineage-vs-author-annotation cross-check.
- **Implementation details that do not change numbers:** `adata.raw` not stored (scores use the identical log-normalised matrix); BLAS threads capped; gene symbols harmonised through Ensembl IDs.

## 1. Inputs

| cohort | GEO samples in atlas list | loaded | missing | cells before QC | cells after QC |
|---|---|---|---|---|---|
| GSE179640 | 31 | 31 | 0 | 140,433 | 109,118 |
| GSE203191 | 11 | 11 | 0 | 77,917 | 72,855 |
| GSE213216 | 49 | 46 | 3 | 414,948 | 347,399 |
| GSE214411 | 13 | 13 | 0 | 155,361 | 133,814 |
| GSE247695 | 8 | 8 | 0 | 16,924 | 15,153 |
| GSE266265 | 60 | 60 | 0 | 466,371 | 441,032 |
| all | 172 | 169 | 3 | 1,271,954 | 1,119,371 |
 *(source: `results/tables/revision/atlas_qc_per_sample.csv`)*

Missing samples: GSM6634272 (GSE213216): raw data unavailable; GSM6634273 (GSE213216): raw data unavailable; GSM6634274 (GSE213216): raw data unavailable. *(source: `results/tables/revision/GSE213216_fetch_report.tsv`)*

**GSE266265** (whole-atlas Seurat object; GEO has no per-sample matrices, and its only other file is an epithelial Monocle3 subset): RNA `counts` layer 34,727 genes x 466,371 cells; max 3919, median non-zero value 1, 8.6% of non-zero values fractional (Salmon-alevin EM), column sums 469-50686 (CV 0.65) and equal to nCount_RNA (max |diff| 0); the `data` layer is an un-normalised copy of `counts` (log-normalisation check max |diff| 843.3). Accepted as raw counts. *(source: `results/tables/revision/GSE266265_count_checks.json`)*
Cell-to-sample mapping: column `orig.ident`; 60 GEO samples, 466,371 cells; status agrees with GEO title for 60/60, grade for 60/60, sample number for 60/60. *(source: `results/tables/revision/GSE266265_sample_mapping_check.csv`)*
Gene names: 34,727 features; 19,809 matched a harmonised symbol directly, 6,845 by versioned Ensembl ID, 37 through a retired symbol, 8,036 kept unmatched (pseudogenes/RNA genes absent from the Cell Ranger references); 9 collisions summed. The deposited matrix has 0 MT- genes, so the < 20% mitochondrial rule used the authors' per-cell `percent.mt`. *(source: `results/tables/revision/GSE266265_gene_mapping.json`)*

## 2. Benign atlas rebuild

1,119,371 cells from 169 GEO samples; 46,085 harmonised genes before and 40,647 after the >= 10-cell filter; **23,392 genes are present in the input feature lists of all six cohorts** (23,359 of them pass the filter); 3000 HVGs; 31 Leiden clusters. *(source: `results/tables/revision/atlas_rebuild_summary.json`)*
Lineages (rebuilt): Stromal_Fib 678,587, T_NK 170,317, Epithelial 101,024, Endothelial 60,293, Myeloid 53,416, SmoothMuscle 39,078, B_Plasma 13,713, Mast 2,943; 8 lineages (Mast added to `utils.MARKERS`). Submitted full atlas: Stromal_Fib 123,717, Epithelial 78,806, T_NK 73,235, Myeloid 29,252, Endothelial 20,696, SmoothMuscle 11,256, B_Plasma 5,892, Mast 1,656.
Concordance with the submitted atlas on the 315,787 cells present in both: 94.7% same lineage. Submitted cells not in the rebuild: GSE179640 15,099, GSE224333 8,699, GSE291389 4,925 (organoid/hashing libraries and the removed malignant cohorts). *(source: `results/tables/revision/atlas_rebuild_summary.json`, `results/tables/revision/atlas_lineage_concordance_vs_submitted.csv`)*
GSE266265 against the authors' own labels: of 3,879 cells the authors call lymphocytes, 3,433 are T_NK or B_Plasma here; of 7,561 authors' myeloid cells, 7,498 are Myeloid or Mast here. Immune lineages in GSE266265 total 12,346 cells of 441,032. *(source: `results/tables/revision/atlas_GSE266265_lineage_vs_author_annotation.csv`)*

## 3. Immune states

240,389 immune cells, 28 Leiden subclusters (resolution 1.2). *(source: `results/tables/revision/immune_subclusters.csv`)*
Cells per state (operative annotation = plan-text Treg rule): NK 71,410, CD4T 61,240, CD8T 34,529, Macrophage 24,794, Mono 20,864, B 10,800, Treg 8,856, Mast 2,712, cDC 2,376, Plasma 1,740, pDC 1,068; under the archived code's rule CD4T has 70,096 cells and Treg 0. *(source: `results/tables/revision/immune_state_counts.csv`)*
**Treg rule.** The archived code's rule (each subcluster takes the marker set with the highest mean score; Treg set FOXP3 + IL2RA) labels **no subcluster** Treg (0 cells). The rule written in the submitted Methods and in plan section 2 (the subcluster with the highest FOXP3/IL2RA/CTLA4/IKZF2/TNFRSF18 score) labels subcluster 13 Treg (8,856 cells).
Subcluster 13 has the highest 5-gene Treg score (0.368; next highest 0.165) but a higher CD4T marker-set mean (0.574) than Treg marker-set mean (0.402), so the code rule calls it CD4T and P1 would have zero Treg everywhere. **Every test below therefore uses the plan-text rule** (closest feasible implementation; declared deviation from the requested code-rule primary); the code-rule P1 is reported as not estimable and code-rule CD4T is tested as an extra row. *(source: `results/tables/revision/immune_subclusters.csv`, `results/tables/revision/immune_treg_rule_comparison.csv`)*
Purity of the Treg subcluster: fraction of cells with >= 1 count of FOXP3 0.235, IL2RA 0.288, CTLA4 0.472, IKZF2 0.250, TNFRSF18 0.388; FOXP3 in every other subcluster <= 0.026. The submitted Treg state had FOXP3 0.534, IL2RA 0.520, CTLA4 0.607 (results/tables/annotation_marker_dotplot.csv): the rebuilt Treg subcluster is Treg-enriched but about half as pure, so it also contains other CD4 T cells; S5c (FOXP3+ CD3+ T cells) is the clustering-independent check. *(source: `results/tables/revision/immune_subcluster_markers.csv`, `results/tables/revision/immune_marker_dotplot_planrule.csv`)*
**Methods correction needed:** the submitted Methods describe the plan-text rule while the submitted code used the marker-set argmax; the revision should state the rule actually used (plan-text rule), and that GSE213216 is now annotated in the same pipeline.
A cDC subcluster appeared (2,376 cells); it is not one of the plan's ten states and is kept outside the BH family (decision B3).
`SELENOP` in harmonised atlas: True; fraction of immune cells with >= 1 count: GSE179640 0.136, GSE203191 0.024, GSE213216 0.065, GSE214411 0.074, GSE247695 0.023, GSE266265 0.440.
*(source: `results/tables/revision/immune_marker_gene_presence.csv`)*

**SEPP1/SELENOP in the submitted analysis:** the submitted immune object joined cohorts on raw symbols, so the gene is split: fraction of macrophages with >= 1 count, GSE179640 SEPP1 0.000 / SELENOP 0.394; GSE203191 SEPP1 0.000 / SELENOP 0.154; GSE214411 SEPP1 0.401 / SELENOP 0.000. The archived M2 list used SEPP1, so the submitted single-cell M2 score contained this gene only for GSE214411 cells. In the rebuilt atlas the Ensembl-ID harmonisation gives one gene, SELENOP, present in all six cohorts. *(source: `results/tables/revision/submitted_SEPP1_SELENOP_detection.csv`)*

Per-sample Treg % versus the submitted values (results/tables/per_sample_treg_all3.csv): 81 overlapping samples, Pearson r 0.666, Spearman rho 0.460; immune-cell counts Pearson r 0.999. By cohort: GSE179640 n = 31, rho 0.899, median 1.87% submitted vs 2.37% new; GSE213216 n = 40, rho 0.604, median 0.48% submitted vs 3.26% new; GSE214411 n = 10, rho 0.964, median 2.35% submitted vs 4.07% new. *(source: `results/tables/revision/immune_treg_vs_submitted_summary.json`, `results/tables/revision/immune_treg_vs_submitted.csv`)*
Marker evidence per state: *(source: `results/tables/revision/immune_marker_dotplot.csv`)*

## 4. Donor units and analysis sets

155 donor x tissue-class units from 121 donors; 139 have >= 100 immune cells. *(source: `results/tables/revision/donor_tissue_state_counts.csv`)*
- P1 primary: 27 control vs 41 case donors (GSE179640 3 control / 9 case; GSE214411 4 control / 6 case; GSE266265 20 control / 26 case).
- P1 conditional (GSE214411 N5-N7 as controls): 30 control vs 41 case donors (GSE179640 3 control / 9 case; GSE214411 7 control / 6 case; GSE266265 20 control / 26 case).
- S2: 15 women (GSE179640 8; GSE213216 3; GSE247695 4).
- S3: 3 women (GSE179640_Endometriosis_P7, GSE179640_Endometriosis_P9, GSE213216_pt11).
- Units that are candidates for P1/S2 but fail eligibility: 14: GSE266265_sample105 eutopic (< 100 immune cells); GSE266265_sample113 control_endometrium (< 100 immune cells); GSE266265_sample117 control_endometrium (< 100 immune cells); GSE266265_sample127 eutopic (< 100 immune cells); GSE266265_sample128 eutopic (< 100 immune cells); GSE266265_sample133 control_endometrium (< 100 immune cells); GSE266265_sample134 eutopic (< 100 immune cells); GSE266265_sample64 control_endometrium (< 100 immune cells); GSE266265_sample65 control_endometrium (< 100 immune cells); GSE266265_sample72 eutopic (< 100 immune cells); GSE266265_sample75 eutopic (< 100 immune cells); GSE266265_sample86 eutopic (< 100 immune cells); GSE266265_sample94 eutopic (< 100 immune cells); GSE266265_sample99 eutopic (< 100 immune cells). *(source: `results/tables/revision/analysis_sets_units.csv`)*
- GSE213216 publication conflict: GSE213216_pt12, GSE213216_pt15, GSE213216_pt6 are labelled endometriosis in the donor table but 'Confirmed endometriosis: No' in Fonseca et al. 2023 Supplementary Table 2; none of them enters a test here. *(source: `results/tables/revision/GSE213216_publication_patient_table.csv`)*

## 5. P1 (primary): Treg fraction of immune cells, eutopic vs control endometrium, one value per donor

| set | analysis | cohort | control donors | case donors | pooled Treg % control | pooled Treg % case | OR | 95% CI | P | dispersion |
|---|---|---|---|---|---|---|---|---|---|---|
| primary | P1 donor-level quasi-binomial GLM (cohort fixed effect) | all | 27 | 41 | 2.671 | 3.442 | 1.236 | 0.931-1.640 | 0.140 | 5.90 |
| primary | P1 pooled-cell binomial GLM on the same donors (cohort fixed effect) | all | 27 | 41 | 2.671 | 3.442 | 1.236 | 1.102-1.385 | 2.86e-04 | 1.00 |
| primary | P1 per-cohort quasi-binomial GLM | GSE179640 | 3 | 9 | 1.833 | 3.315 | 1.836 | 0.722-4.668 | 0.177 | 8.52 |
| primary | P1 per-cohort pooled-cell binomial GLM | GSE179640 | 3 | 9 | 1.833 | 3.315 | 1.836 | 1.386-2.432 | 2.26e-05 | 1.00 |
| primary | P1 per-cohort quasi-binomial GLM | GSE214411 | 4 | 6 | 3.649 | 4.533 | 1.254 | 0.754-2.084 | 0.335 | 9.51 |
| primary | P1 per-cohort pooled-cell binomial GLM | GSE214411 | 4 | 6 | 3.649 | 4.533 | 1.254 | 1.090-1.442 | 0.002 | 1.00 |
| primary | P1 per-cohort quasi-binomial GLM | GSE266265 | 20 | 26 | 1.658 | 1.051 | 0.630 | 0.315-1.260 | 0.186 | 4.32 |
| primary | P1 per-cohort pooled-cell binomial GLM | GSE266265 | 20 | 26 | 1.658 | 1.051 | 0.630 | 0.455-0.871 | 0.005 | 1.00 |
| conditional | P1 donor-level quasi-binomial GLM (cohort fixed effect) | all | 30 | 41 | 2.801 | 3.442 | 1.247 | 0.962-1.618 | 0.094 | 5.73 |
| conditional | P1 pooled-cell binomial GLM on the same donors (cohort fixed effect) | all | 30 | 41 | 2.801 | 3.442 | 1.247 | 1.121-1.388 | 4.87e-05 | 1.00 |
| conditional | P1 per-cohort quasi-binomial GLM | GSE179640 | 3 | 9 | 1.833 | 3.315 | 1.836 | 0.722-4.668 | 0.177 | 8.52 |
| conditional | P1 per-cohort pooled-cell binomial GLM | GSE179640 | 3 | 9 | 1.833 | 3.315 | 1.836 | 1.386-2.432 | 2.26e-05 | 1.00 |
| conditional | P1 per-cohort quasi-binomial GLM | GSE214411 | 7 | 6 | 3.612 | 4.533 | 1.267 | 0.860-1.867 | 0.206 | 7.43 |
| conditional | P1 per-cohort pooled-cell binomial GLM | GSE214411 | 7 | 6 | 3.612 | 4.533 | 1.267 | 1.117-1.438 | 2.44e-04 | 1.00 |
| conditional | P1 per-cohort quasi-binomial GLM | GSE266265 | 20 | 26 | 1.658 | 1.051 | 0.630 | 0.315-1.260 | 0.186 | 4.32 |
| conditional | P1 per-cohort pooled-cell binomial GLM | GSE266265 | 20 | 26 | 1.658 | 1.051 | 0.630 | 0.455-0.871 | 0.005 | 1.00 |
 *(source: `results/tables/revision/P1_treg_eutopic_vs_control.csv`)*

**Decision rule, primary set (GSE214411 N5-N7 excluded):** OR 1.236 (95% CI 0.931-1.640), P = 0.140 -> not demonstrable with the available donors. Minimum detectable ratio at 80% power (S6): enrichment 1.50, reduction 0.66. *(source: `results/tables/revision/P1_treg_eutopic_vs_control.csv`, `results/tables/revision/S6_minimum_detectable_ratio.csv`)*

**Decision rule, conditional set (N5-N7 as controls; valid only if the publication confirms them):** OR 1.247 (95% CI 0.962-1.618), P = 0.094 -> not demonstrable with the available donors. Minimum detectable ratio at 80% power (S6): enrichment 1.47, reduction 0.68. *(source: `results/tables/revision/P1_treg_eutopic_vs_control.csv`, `results/tables/revision/S6_minimum_detectable_ratio.csv`)*

## 6. S1: all immune states, P1 design (BH across the ten states)

| set | state | in BH family | pooled % control | pooled % case | OR | 95% CI | P | P (BH) |
|---|---|---|---|---|---|---|---|---|
| primary | B | True | 1.160 | 2.000 | 1.252 | 0.809-1.940 | 0.308 | 0.385 |
| primary | CD4T | True | 13.525 | 13.245 | 0.836 | 0.685-1.021 | 0.079 | 0.262 |
| primary | CD8T | True | 14.686 | 12.107 | 0.713 | 0.547-0.930 | 0.013 | 0.067 |
| primary | Macrophage | True | 20.383 | 15.141 | 0.827 | 0.608-1.126 | 0.224 | 0.319 |
| primary | Mast | True | 0.516 | 1.997 | 3.701 | 1.922-7.127 | 1.72e-04 | 0.002 |
| primary | Mono | True | 7.183 | 8.760 | 1.166 | 0.749-1.815 | 0.491 | 0.546 |
| primary | NK | True | 36.462 | 41.085 | 1.266 | 0.938-1.710 | 0.121 | 0.281 |
| primary | Plasma | True | 0.669 | 0.536 | 0.701 | 0.403-1.219 | 0.204 | 0.319 |
| primary | Treg | True | 2.671 | 3.442 | 1.236 | 0.931-1.640 | 0.140 | 0.281 |
| primary | pDC | True | 0.608 | 0.608 | 1.025 | 0.575-1.828 | 0.931 | 0.931 |
| primary | cDC | False | 2.137 | 1.079 | 0.625 | 0.447-0.873 | 0.007 | NA |
| primary | CD4T_coderule | False | 16.196 | 16.687 | 0.902 | 0.734-1.107 | 0.316 | NA |
| conditional | B | True | 1.022 | 2.000 | 1.262 | 0.826-1.927 | 0.277 | 0.396 |
| conditional | CD4T | True | 14.141 | 13.245 | 0.850 | 0.706-1.023 | 0.084 | 0.236 |
| conditional | CD8T | True | 15.459 | 12.107 | 0.746 | 0.582-0.956 | 0.021 | 0.106 |
| conditional | Macrophage | True | 18.379 | 15.141 | 0.821 | 0.609-1.107 | 0.192 | 0.320 |
| conditional | Mast | True | 0.482 | 1.997 | 4.283 | 2.275-8.063 | 2.00e-05 | 2.00e-04 |
| conditional | Mono | True | 6.645 | 8.760 | 1.136 | 0.744-1.736 | 0.549 | 0.610 |
| conditional | NK | True | 38.061 | 41.085 | 1.230 | 0.930-1.628 | 0.144 | 0.288 |
| conditional | Plasma | True | 0.576 | 0.536 | 0.770 | 0.440-1.345 | 0.353 | 0.441 |
| conditional | Treg | True | 2.801 | 3.442 | 1.247 | 0.962-1.618 | 0.094 | 0.236 |
| conditional | pDC | True | 0.560 | 0.608 | 1.050 | 0.603-1.828 | 0.861 | 0.861 |
| conditional | cDC | False | 1.873 | 1.079 | 0.628 | 0.453-0.869 | 0.006 | NA |
| conditional | CD4T_coderule | False | 16.942 | 16.687 | 0.916 | 0.757-1.107 | 0.359 | NA |
 *(source: `results/tables/revision/S1_all_states_P1_design.csv`)*

Post hoc, descriptive only (no test): pooled % per cohort and arm for the states with BH-adjusted P < 0.10 and for Treg.

| cohort | arm | donors | CD8T % | Mast % | Treg % |
|---|---|---|---|---|---|
| GSE179640 | control | 3 | 9.54 | 0.84 | 1.83 |
| GSE179640 | eutopic | 9 | 11.88 | 1.53 | 3.31 |
| GSE214411 | control | 4 | 25.32 | 0.52 | 3.65 |
| GSE214411 | eutopic | 6 | 16.92 | 3.02 | 4.53 |
| GSE266265 | control | 20 | 1.16 | 0.30 | 1.66 |
| GSE266265 | eutopic | 26 | 1.05 | 0.29 | 1.05 |
 *(source: `results/tables/revision/P1_per_cohort_composition_descriptive.csv`)*

## 7. S2: within-woman paired, peritoneal/deep lesion vs eutopic endometrium

Per donor d = logit_e(lesion) - logit_e(eutopic), logit_e = log((x + 0.5)/(n - x + 0.5)); exact two-sided Wilcoxon signed-rank; Hodges-Lehmann (HL) estimate with exact 95% CI; binomial GLMM (donor random intercept + cohort) as sensitivity.

| state | donors | lesion higher | HL (logit) | 95% CI | P Wilcoxon | P BH | exact | GLMM OR | GLMM 95% CI | P GLMM | P GLMM BH | GLMM singular |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| B | 15 | 7 | -0.150 | -1.220 to 0.508 | 0.679 | 0.754 | True | 0.932 | 0.836-1.040 | 0.209 | 0.209 | False |
| CD4T | 15 | 11 | 0.309 | -0.280 to 0.623 | 0.277 | 0.606 | True | 1.153 | 1.085-1.224 | 3.45e-06 | 6.91e-06 | False |
| CD8T | 15 | 9 | 0.088 | -0.364 to 0.439 | 0.599 | 0.749 | True | 1.167 | 1.086-1.255 | 2.52e-05 | 4.20e-05 | False |
| Macrophage | 15 | 9 | 0.379 | -0.333 to 1.062 | 0.303 | 0.606 | True | 1.485 | 1.379-1.600 | 2.13e-25 | 7.09e-25 | False |
| Mast | 15 | 5 | -0.324 | -0.993 to 0.277 | 0.208 | 0.606 | True | 0.471 | 0.356-0.625 | 1.65e-07 | 4.12e-07 | False |
| Mono | 15 | 11 | 0.790 | 0.006 to 1.531 | 0.048 | 0.240 | True | 2.015 | 1.873-2.168 | 1.06e-78 | 5.30e-78 | False |
| NK | 15 | 3 | -0.931 | -1.655 to -0.380 | 0.003 | 0.034 | True | 0.418 | 0.395-0.443 | 5.29e-189 | 5.29e-188 | False |
| Plasma | 15 | 8 | -0.222 | -1.243 to 0.982 | 0.804 | 0.804 | True | 0.688 | 0.488-0.969 | 0.032 | 0.036 | False |
| Treg | 15 | 8 | 0.054 | -0.312 to 0.402 | 0.599 | 0.749 | True | 1.172 | 1.029-1.336 | 0.017 | 0.024 | False |
| pDC | 15 | 9 | 0.242 | -0.499 to 1.230 | 0.524 | 0.749 | True | 0.699 | 0.505-0.967 | 0.031 | 0.036 | False |
| cDC | 15 | 5 | -0.319 | -0.857 to 0.206 | 0.252 | NA | True | 0.904 | 0.685-1.192 | 0.473 | NA | False |
| CD4T_coderule | 15 | 11 | 0.288 | -0.244 to 0.614 | 0.208 | NA | True | 1.173 | 1.108-1.241 | 4.31e-08 | NA | False |
 *(source: `results/tables/revision/S2_paired_lesion_vs_eutopic.csv`, `results/tables/revision/S2_per_donor_differences.csv`)*

Note on the GLMM column: with two units per woman, the donor intercept absorbs between-woman variation but nothing absorbs unit-level overdispersion, so the binomial GLMM treats the cells within a unit as independent; its P values behave like pooled-cell P values and are much smaller than the Wilcoxon P values. The plan names the Wilcoxon test as the S2 test and the GLMM as sensitivity.

## 8. S3: endometrioma vs eutopic within women (descriptive)

| state | donors | endometrioma higher | median d (logit) |
|---|---|---|---|
| B | 3 | 2 | 0.187 |
| CD4T | 3 | 3 | 0.752 |
| CD8T | 3 | 3 | 1.024 |
| Macrophage | 3 | 1 | -0.341 |
| Mast | 3 | 2 | 1.071 |
| Mono | 3 | 1 | -1.008 |
| NK | 3 | 1 | -0.868 |
| Plasma | 3 | 3 | 2.105 |
| Treg | 3 | 2 | 0.179 |
| cDC | 3 | 0 | -0.471 |
| pDC | 3 | 2 | 0.498 |
 *(source: `results/tables/revision/S3_endometrioma_vs_eutopic_summary.csv`, `results/tables/revision/S3_endometrioma_vs_eutopic_per_donor.csv`)*

## 9. S4 and S5: alternative models and robustness of P1

- S4 (primary): sample-level binomial GLMM, OR 0.938 (95% CI 0.580-1.518), P = 0.795; 68 samples from 68 donors (one sample per donor, so the donor intercept is an observation-level random effect); donor SD 0.805; singular False.
- S4 (conditional): sample-level binomial GLMM, OR 0.954 (95% CI 0.612-1.488), P = 0.836; 71 samples from 71 donors (one sample per donor, so the donor intercept is an observation-level random effect); donor SD 0.762; singular False.
 *(source: `results/tables/revision/S4_sample_level_glmm.csv`)*

| set | analysis | estimate | 95% CI | P | control | case | note |
|---|---|---|---|---|---|---|---|
| primary | S5a van Elteren stratified rank test (Treg proportion; z > 0 = higher in eutopic) | -0.612 | NA-NA | 0.541 | 27 | 41 | strata: 3 |
| primary | S5b linear model log(Treg % + 0.1) ~ group + cohort (estimate = ratio exp(beta)) | 0.858 | 0.445-1.654 | 0.642 | 27 | 41 | beta = -0.1533 |
| primary | S5b linear model log(Treg % + 0.5) ~ group + cohort (estimate = ratio exp(beta)) | 0.898 | 0.608-1.324 | 0.581 | 27 | 41 | beta = -0.1081 |
| primary | S5c P1 model, Treg = FOXP3+ CD3+ T/NK cells (clustering-independent) | 1.322 | 0.865-2.022 | 0.194 | 27 | 41 | pooled % control 1.424, eutopic 1.896 |
| primary | P1 model with the archived code's Treg rule (marker-set argmax; requested primary rule) | NA | NA-NA | NA | 27 | 41 | not estimable; Treg cells: 0 control, 0 case |
| primary | S5d P1 without GSE266265 | 1.362 | 0.915-2.027 | 0.120 | 7 | 15 |  |
| primary | S5e GSE266265 severe vs mild endometriosis (OR severe/mild; exploratory) | 1.324 | 0.414-4.232 | 0.623 | 12 | 14 | n_control = mild donors, n_eutopic = severe donors |
| conditional | S5a van Elteren stratified rank test (Treg proportion; z > 0 = higher in eutopic) | -0.346 | NA-NA | 0.730 | 30 | 41 | strata: 3 |
| conditional | S5b linear model log(Treg % + 0.1) ~ group + cohort (estimate = ratio exp(beta)) | 0.865 | 0.463-1.618 | 0.646 | 30 | 41 | beta = -0.1449 |
| conditional | S5b linear model log(Treg % + 0.5) ~ group + cohort (estimate = ratio exp(beta)) | 0.904 | 0.624-1.311 | 0.590 | 30 | 41 | beta = -0.1006 |
| conditional | S5c P1 model, Treg = FOXP3+ CD3+ T/NK cells (clustering-independent) | 1.345 | 0.905-2.000 | 0.141 | 30 | 41 | pooled % control 1.395, eutopic 1.896 |
| conditional | P1 model with the archived code's Treg rule (marker-set argmax; requested primary rule) | NA | NA-NA | NA | 30 | 41 | not estimable; Treg cells: 0 control, 0 case |
| conditional | S5d P1 without GSE266265 | 1.357 | 0.964-1.908 | 0.077 | 10 | 15 |  |
| conditional | S5e GSE266265 severe vs mild endometriosis (OR severe/mild; exploratory) | 1.324 | 0.414-4.232 | 0.623 | 12 | 14 | n_control = mild donors, n_eutopic = severe donors |
 *(source: `results/tables/revision/S5_robustness.csv`)*

## 10. S6: power on the proportional scale (5,000 draws per ratio, seed 20261204)

- primary: minimum detectable ratio at 80% power: enrichment 1.50, reduction 0.66; rejection rate under the null (ratio 1) 0.084 (nominal 0.05).
  Power at: ratio 0.634 (pooled-cell ratio, GSE266265) 0.851; ratio 1.242 (pooled-cell ratio, GSE214411) 0.341; ratio 1.250 (pre-specified) 0.372; ratio 1.289 (pooled-cell ratio, all P1 donors) 0.437; ratio 1.500 (pre-specified) 0.807; ratio 1.809 (pooled-cell ratio, GSE179640) 0.975; ratio 2.000 (pre-specified) 0.992.
  Ratio 0.800 (pre-specified reciprocal): power 0.398.
  Ratio 0.667 (pre-specified reciprocal): power 0.784.
  Ratio 0.500 (pre-specified reciprocal): power 0.985.
- conditional: minimum detectable ratio at 80% power: enrichment 1.47, reduction 0.68; rejection rate under the null (ratio 1) 0.084 (nominal 0.05).
  Power at: ratio 0.634 (pooled-cell ratio, GSE266265) 0.897; ratio 1.229 (pooled-cell ratio, all P1 donors) 0.358; ratio 1.250 (pre-specified) 0.397; ratio 1.255 (pooled-cell ratio, GSE214411) 0.414; ratio 1.500 (pre-specified) 0.832; ratio 1.809 (pooled-cell ratio, GSE179640) 0.986; ratio 2.000 (pre-specified) 0.996.
  Ratio 0.800 (pre-specified reciprocal): power 0.406.
  Ratio 0.667 (pre-specified reciprocal): power 0.835.
  Ratio 0.500 (pre-specified reciprocal): power 0.995.
 *(source: `results/tables/revision/S6_minimum_detectable_ratio.csv`, `results/tables/revision/S6_power_curve.csv`)*

## 11. S7: cycle phase

Reference: Wang et al. 2020 (GSE111976), 29,421 shared genes; genes per compartment: stromal 50 up / 50 down (10x 8 secretory vs 2 non-secretory donors; C1 8 vs 11); epithelial 50 up / 50 down (10x 8 secretory vs 2 non-secretory donors; C1 8 vs 10). *(source: `results/tables/revision/S7_classifier_summary.json`, `results/tables/revision/S7_classifier_genes.csv`)*
- Reference fit, 10x (in-sample for gene selection and centroids): 10/10 donors correct.
- Reference fit, C1 (in-sample for gene selection): 18/19 donors correct.

| validation set | n | correct | accuracy | 95% CI (exact) | secretory correct | non-secretory correct |
|---|---|---|---|---|---|---|
| GSE214411 | 10 | 9 | 0.900 | 0.555-0.997 | 4/5 | 5/5 |
| GSE213216 | 5 | 4 | 0.800 | 0.284-0.995 | 2/3 | 2/2 |
| GSE214411+GSE213216 (plan validation) | 15 | 13 | 0.867 | 0.595-0.983 | 6/8 | 7/7 |
| GSE266265 authors' phase (added, not pre-specified; periovulatory not scored) | 42 | 42 | 1.000 | 0.916-1.000 | 14/14 | 28/28 |
 *(source: `results/tables/revision/S7_validation.csv`, `results/tables/revision/S7_cycle_phase_predictions.csv`, `results/tables/revision/S7_reference_fit.csv`)*
- primary: S7 P1 model + predicted cycle phase covariate: OR 1.339 (95% CI 1.005-1.784), P = 0.046; 27 control / 41 case donors; 0 P1 donors without a prediction.
- primary: S7 reference: P1 model without the covariate on the same donors: OR 1.236 (95% CI 0.931-1.640), P = 0.140; 27 control / 41 case donors; 0 P1 donors without a prediction.
- conditional: S7 P1 model + predicted cycle phase covariate: OR 1.318 (95% CI 1.015-1.711), P = 0.039; 30 control / 41 case donors; 0 P1 donors without a prediction.
- conditional: S7 reference: P1 model without the covariate on the same donors: OR 1.247 (95% CI 0.962-1.618), P = 0.094; 30 control / 41 case donors; 0 P1 donors without a prediction.
 *(source: `results/tables/revision/S7_cycle_phase_sensitivity.csv`)*

## 12. Not pre-specified, descriptive: macrophage M2 programme (CD163, MRC1, MSR1, C1QA, C1QB, C1QC, SELENOP, FOLR2)

- primary: P1 design (eutopic vs control endometrium), OLS on donor mean score + cohort: estimate 0.080 (95% CI -0.083 to 0.243), P = 0.328; 27 control / 41 case donors.
- conditional: P1 design (eutopic vs control endometrium), OLS on donor mean score + cohort: estimate 0.071 (95% CI -0.085 to 0.228), P = 0.365; 30 control / 41 case donors.
- S2 donors: S2 design (lesion - eutopic, same woman), exact Wilcoxon + Hodges-Lehmann: estimate -0.026 (95% CI -0.281 to 0.296), P = 0.970; 12 women (paired); lesion higher in 5/12.
 *(source: `results/tables/revision/M2_programme_descriptive.csv`)*

GSE203191 (menstrual effluent): per-sample composition only, no test *(source: `results/tables/revision/GSE203191_per_sample_composition.csv`)*

Figure data: UMAP of a 100,000-cell random subsample *(source: `results/tables/revision/atlas_umap_subsample_100k.csv.gz`)*; per-donor composition*(source: `results/tables/revision/per_donor_composition.csv`)*.

## 13. Open issues for the lead

1. **GSE213216 donor status.** Fonseca et al. 2023 Supplementary Table 2 lists patients 3, 6, 12, 15 as not having endometriosis, but the donor table labels them endometriosis (and the submitted analysis counted samples 8 and 31 as cases). patient 3: age 62, phase not given, hormones Yes; patient 6: age 58, phase not given, hormones Yes; patient 12: age 48, phase not given, hormones Yes; patient 15: age 52, phase Luteal, hormones No. P1 is unaffected (the plan admits no GSE213216 control), but the donor table and any GSE213216 'eutopic' summary should be corrected. *(source: `results/tables/revision/GSE213216_publication_patient_table.csv`)* The donor-metadata track found the same four disagreements independently (`results/tables/revision/donor_clinical_status_discrepancies.csv`).
2. **GSE214411 N5-N7.** Both P1 versions are reported; the choice belongs to the track reading the publication.
3. **Treg subcluster purity.** The plan-rule Treg subcluster is Treg-enriched but mixed (section 3); the clustering-independent S5c is the cleaner Treg measure and should be shown next to P1.
4. **Calibration of the P1 test itself.** Under donor resampling with no effect, the quasi-binomial P1 test rejected at 0.084 instead of 0.05 (S6). P values near 0.05 from this model (e.g. S7) should be read with that in mind. *(source: `results/tables/revision/S6_power_curve.csv`)*
5. **GSE266265 immune compartment is small.** Median 149.5 immune cells per donor (range 26-791); 14 of 60 donors fall below the 100-cell rule, and its immune composition differs from the other cohorts (see the per-cohort table in section 6). *(source: `results/tables/revision/donor_tissue_state_counts.csv`)*
6. **GSM6634272-GSM6634274** could only be added by re-processing SRA reads (SRX17867084-6); none is needed for P1, S2 or S3.

## 14. Files

Scripts (`scripts/revision/`): R0_fetch_raw_data.py, R1a_extract_GSE266265.R, R1_build_benign_atlas.py, R2_immune_annotation.py, R2a_cycle_reference_pseudobulk.R, R2b_cycle_phase_classifier.py, R3_composition_tests.py (calls R3_models.R), R3_write_immune_report.py. Run order: R0; R1a; R1 load; R1 integrate; R1 report; R2; R2a; R2b; R3_composition_tests; R3_write_immune_report.
Tables written by this track (`results/tables/revision/`): GSE203191_per_sample_composition.csv, GSE213216_fetch_report.tsv, GSE213216_publication_patient_table.csv, GSE266265_count_checks.json, GSE266265_gene_mapping.json, GSE266265_sample_clinical_from_object.csv, GSE266265_sample_mapping_check.csv, M2_programme_S2_per_donor.csv, M2_programme_descriptive.csv, P1_per_cohort_composition_descriptive.csv, P1_treg_eutopic_vs_control.csv, S1_all_states_P1_design.csv, S2_paired_lesion_vs_eutopic.csv, S2_per_donor_differences.csv, S3_endometrioma_vs_eutopic_per_donor.csv, S3_endometrioma_vs_eutopic_summary.csv, S4_sample_level_glmm.csv, S5_robustness.csv, S6_minimum_detectable_ratio.csv, S6_power_curve.csv, S7_classifier_genes.csv, S7_classifier_summary.json, S7_cycle_phase_predictions.csv, S7_cycle_phase_sensitivity.csv, S7_phase_by_group_conditional.csv, S7_phase_by_group_primary.csv, S7_reference_fit.csv, S7_validation.csv, analysis_sets_units.csv, atlas_GSE266265_lineage_vs_author_annotation.csv, atlas_lineage_by_cohort.csv, atlas_lineage_concordance_vs_submitted.csv, atlas_qc_per_sample.csv, atlas_rebuild_summary.json, atlas_umap_subsample_100k.csv.gz, donor_tissue_state_counts.csv, immune_marker_dotplot.csv, immune_marker_dotplot_planrule.csv, immune_marker_gene_presence.csv, immune_per_sample_counts.csv, immune_state_counts.csv, immune_subcluster_markers.csv, immune_subclusters.csv, immune_treg_rule_comparison.csv, immune_treg_vs_submitted.csv, immune_treg_vs_submitted_summary.json, per_donor_composition.csv, submitted_SEPP1_SELENOP_detection.csv.
Large intermediates (not in the repository): `$EAOC_SCRATCH_ROOT/immune` (atlas checkpoint `atlas/benign_atlas.h5ad`, per-cell immune labels `immune_states/immune_cells.parquet`, GSE266265 counts `GSE266265/GSE266265_counts_10x.h5`).
