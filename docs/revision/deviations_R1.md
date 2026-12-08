## Deviations from the analysis plan and other declarations

This list gives every place where the revised analyses departed from the plan or added to it. It is compiled from the reports of the four analysis tracks (immune composition, spatial, calibration benchmark, literature), which are in the repository.

### Record of the plan

1. The plan (commit b580e4f, 4 December 2026, 10:51 UTC) and Addendum A (commit 1968a06, 10:53 UTC) were committed before any revised analysis was run. The revised analyses were committed at 18:09 UTC (commit 2ba5248). Addendum B (commit 9a90348, 18:09 UTC) was recorded after the analysis tracks had reported; the sensitivity analyses it added were committed after it (commit 1ddb55f, 18:11 UTC). After Addendum B, the plan's list of results seen before it was written was completed with an earlier run of the paired Treg preview that had also been seen (11 donors, 5 higher in the lesion, P = 0.700; commit c682450, 18:17 UTC). No rule was changed. These commit identifiers refer to the authors' working repository; the public repository holds a snapshot of the revised code and documents, not this history.

### Single-cell data and annotation

2. Three GSE213216 samples (GSM6634272, GSM6634273, GSM6634274) have no count matrix in GEO, only raw reads in SRA, and were not processed. None of them would have entered P1, S2 or S3.
3. GSE266265 is deposited as the authors' quality-controlled cells (466,371 cells) with Salmon-alevin counts, a minority of them fractional, which were used as deposited. The deposited matrix contains no mitochondrial genes, so the mitochondrial filter used the authors' per-cell percentage; 8,036 features without a Cell Ranger counterpart were kept unmatched.
4. One check in the extraction of the deposited matrices, which halted when the count and data layers were identical, was replaced before any cell was used.
5. Treg annotation followed plan section 2. The marker rule of the submitted code, run for comparison, labelled no cell as Treg in the rebuilt atlas, so P1 could not be estimated with it. The clustering-independent definition of plan section 2 (FOXP3 > 0 among T cells) was implemented as cells of the T/NK lineage with at least one count of a CD3 gene and of FOXP3.
6. Gene symbols were harmonised through Ensembl identifiers.

### Donor-level analyses

7. In S4 every P1 donor has exactly one sample, so the sample-level mixed model equals a donor-level model with an observation-level random effect.
8. S7: a further validation set, the cycle phases given by the GSE266265 authors, was added before the classifier was run. The pre-specified validation (GSE214411, GSE213216) is reported first.
9. Addendum B made the analysis with GSE214411 N5–N7 as controls the primary analysis and the analysis without them a sensitivity analysis; S1 and S4–S7 were run both ways. Added by Addendum B after the tracks had reported: P1 and S1 without GSE266265 sample73, and, for mast cells, a van Elteren test and per-cohort estimates.
10. Not pre-specified and reported as descriptive: the single-cell M2 programme in macrophages (Supplementary Figure S7B, C), the per-cohort pooled composition of the P1 donors, the check of SEPP1 and SELENOP in the submitted object, the comparison of the lineages with the annotation of the GSE266265 authors, and the donor-level test of a conventional dendritic cell subcluster that emerged in the annotation; it is not one of the plan's ten states and is reported outside the correction family (Figure 3C).

### Spatial analyses (GSE263897)

11. Three segment quality-control criteria could not be applied: maxNTCCount, because no no-template-control file is deposited in GEO, and minNuclei and minArea, because per-area values are unpublished. Sequencing saturation was computed from summed UMI counts because the DCC files carry no deduplicated-read field.
12. Nuclei counts and areas are unpublished. Read depth, deduplicated reads and negative-probe background were used as size proxies, as the plan specifies. The macrophage counts and areas plotted by the original authors were digitised from their figures; their per-area values cannot be matched to GEO samples.
13. The plan does not say whether SP3–SP7 use the submitted or the quality-controlled data. They were run on the submitted data, as SP1 (primary), and repeated on the quality-controlled data (secondary). Genes above the limit of quantification are those above it in at least 10% of the segments of each data version.
14. Not pre-specified, added as implementation checks: Q3 normalisation of the quality-controlled data in the manner of GeomxTools, and a moderated paired t-test in SP6, cross-checked against limma.
15. Not pre-specified, post hoc: the per-woman comparison with the macrophage counts published by the original authors (Figure 4F).
16. SP4: expression deciles are of the mean log2 expression across all segments of a data version; composite genes are excluded from the pool and no gene repeats within a set. The empirical P is b/m, as planned (b, random sets at least as large as the observed value; m, sets), with (b + 1)/(m + 1) given alongside.
17. For the SP3 decision rule the exact Wilcoxon P was used, as fixed before the analysis; the paired t-test is shown and leads to the same conclusion.
18. The headers of the DCC files state GeoMx NGS pipeline version 2.0.0, whereas the publication and the GEO record state 2.3.3.10.

### Calibration benchmark

19. The Census release was pinned to 2025-11-08 instead of the alias "stable" used by the submitted code. The alias resolves to the same release, and the rebuild reproduces every submitted number. The connection settings of the submitted download were not recorded; the rebuild used the Census defaults.
20. The column is_primary_data was read in addition to the seven columns of the submitted code, for the reuse analyses only.
21. The plan names a quasi-binomial model; it is reported with a Wald test (primary) and an F test (secondary), both declared before the benchmark-wide run. When the pooled proportion of an arm was 0 or 1, the P value was set to 1; this choice and its frequency are reported.
22. Added beyond the plan: per-dataset weighting, tie-aware P values, the table of construction defects and the post hoc reuse analysis (Figure 1C; Supplementary Figure S2). None replaces a pre-specified number. The pre-specified numbers include the 161 single-type comparisons, as in the submitted benchmark.

### Literature survey and clinical information

23. The full texts of 42 of the 109 records sought could not be obtained. The survey counts are provisional and cover only the assessable studies; screening, extraction and the review of every included study were AI-assisted (the language model and the AI assistant named in the manuscript's Acknowledgments), without independent human review.
24. Screening and extraction used a language model with programmatic checks of the supporting quotations; the review that the plan assigns to an analyst was carried out by the AI assistant, under the authors' direction. The abstract screen of the records without an accessible full text used regular expressions.
25. For Huang et al. 2023 (GSE214411) only the abstract and front matter were accessible; per-donor age and stage come from the curated table of the Human Endometrial Cell Atlas.
26. For Shih et al. 2022 (GSE203191) per-subject age, hormone use and cycle day are not available.
27. GSE263897 was added to the table of clinical information.
