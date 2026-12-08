# Spatial re-analysis (GeoMx WTA, GSE263897): plan section 5, SP1-SP7

Manuscript 2020897 (Frontiers in Immunology), major revision. Locked plan: `docs/ANALYSIS_PLAN_revision.md` section 5 (and Addendum A). Scripts: `scripts/revision/R4a_burns2025_published_values.py` (published QC values), `scripts/revision/R4_geomx_reanalysis.py` (all analyses), `scripts/revision/R4c_limma_crosscheck.R` (limma cross-check), `scripts/revision/R4b_spatial_report.py` (this report). Tables: `results/tables/revision/geomx_*.csv`. Every number below is read from the table named beside it by R4b; nothing was typed by hand. As the plan requires, the spatial result is reported as **exploratory and hypothesis-generating** whatever the outcome.

## Summary

- **Reproduction.** The submitted result was reproduced exactly from the raw DCC files: per-patient macrophage differences 2756:+2.4136, 5322:+0.6939, 12529:+0.6860, 4909:+0.0345, 9997:+0.0984; one-sided exact Wilcoxon P = 0.03125 (`geomx_reproduction_check.csv`).
- **SP1 (two-sided, submitted data).** 5/5 patients higher in lesion macrophage segments, mean difference +0.785, Hodges-Lehmann +0.686 (exact 93.75% CI +0.034 to +2.414), exact two-sided Wilcoxon P = 0.0625 (the minimum attainable with 5 pairs), paired t P = 0.1421 (95% CI -0.410 to +1.980).
- **SP2 (QC).** Re-running the original authors' QC reproduces it exactly (10 segments below 10% gene detection, 7,945 genes, all 7,945 shared with their published gene universe). Both eutopic macrophage segments of patients 2756 and 9997 fail it, so only 3 macrophage pairs remain: 3/3 up, mean +0.258, Wilcoxon P = 0.25 (minimum attainable 0.25), paired t P = 0.3346. The patient with the largest submitted difference (2756, +2.414) is not evaluable after QC.
- **Compartment specificity (two-sided).** Stroma 3/5 up, mean -0.054, Wilcoxon P = 0.8125, paired t P = 0.6287; epithelium 1/5 up, mean -0.152, Wilcoxon P = 0.125, paired t P = 0.09569 (QC-passing data: epithelium 1/5 up, mean -0.121, Wilcoxon P = 0.125, paired t P = 0.04558).
- **SP3 (purity).** Composite minus pan-myeloid score: 3/5 up, mean +0.256, HL +0.259 (CI -0.316 to +0.833), Wilcoxon P = 0.4375, paired t P = 0.2848. The pan-myeloid score itself rose by +0.529 (3/5 up).
- **SP4 (competitive null).** 0 of 10,000 expression-decile-matched random gene sets reached the observed paired mean difference (+0.785); empirical P = 0 ((b+1)/(m+1) = 9.999e-05). On the QC-passing data (3 pairs): P = 0.2241.
- **SP5.** Single-cell M2 programme (with SELENOP): 4/5 up, mean +0.617, Wilcoxon P = 0.1875, paired t P = 0.1464.
- **SP6.** Transcriptome-wide paired DE in macrophage segments: 0 of 7,405 genes at BH q < 0.05 (lowest q = 0.893); the 8 tested composite genes have q >= 0.986 (IL10 is below LOQ and not tested).
- **SP7.** No contamination score differs (all two-sided Wilcoxon P >= 0.4375); the mesothelial genes are below LOQ in almost every segment.
- **Decision rule (applied literally).** SP3 P = 0.4375 (exact Wilcoxon; cannot be below 0.0625 with 5 pairs; paired-t reading P = 0.2848) and SP4 P = 0. SP3 fails under either reading, so a purity-independent shift is **not** claimed. **Verdict: the shift is described as consistent with higher macrophage content or purity in lesion segments** (`geomx_decision_rule.csv`).

## 0. Data and reproduction of the submitted analysis

- Inputs: 60 DCC files (`data/raw/GSE263897/dcc`), probe file Human NGS Whole Transcriptome Atlas RNA v1.0 (18,676 endogenous single-probe genes and 139 negative probes, target `NegProbe-WTX`). Design: 5 patients x {eutopic, lesion} x {macrophage, stroma, epithelium} x 2 ROIs (`geomx_segment_titles.csv`). For patient 4909 the lesion macrophage segments come from ROIs (S3_ROI009, S3_ROI010) that are different from the lesion stroma/epithelium ROIs (S3_ROI007, S3_ROI008).
- The submitted matrix had 18,677 features: the 18,676 genes plus `NegProbe-WTX` = the **sum** of the 139 negative probes (so the '18,677 genes' of the submitted Methods included the negative-probe total). The submitted normalisation was reverse-engineered as: Q3 = 75th percentile of the **non-zero** counts of each segment, scale factor median(Q3)/Q3, log2(count x sf + 1). Re-built from the DCC files, this matches `data/interim/dsp_norm.pkl` with maximum absolute difference 1.8e-15.
- Composite = mean over the nine genes of per-gene z-scores across all 60 segments (sample SD), ROIs averaged per patient x tissue x segment, lesion minus eutopic.

| segment | eutopic mean (ours / submitted) | lesion mean | mean diff | up | one-sided exact P |
|---|---|---|---|---|---|
| Macrophages | +0.201 / +0.201 | +0.986 / +0.986 | +0.785 / +0.785 | 5 / 5 | 0.03125 / 0.0312 |
| Stroma | +0.002 / +0.002 | -0.052 / -0.052 | -0.054 / -0.054 | 3 / 3 | 0.4062 / 0.4062 |
| Epithelium | -0.492 / -0.492 | -0.645 / -0.645 | -0.152 / -0.152 | 1 / 1 | 0.9688 / 0.9688 |

Per-patient macrophage differences (ours): 2756:+2.4136, 5322:+0.6939, 12529:+0.6860, 4909:+0.0345, 9997:+0.0984; largest deviation from the submitted two-decimal values = 0.0045 (rounding only). Source: `geomx_reproduction_check.csv`.

## 1. What the original study (Burns et al., iScience 2025;28:111790) reports

Source: main text (PMC11810701) and supplementary Document S1 / Table S3 retrieved from Europe PMC; extracted by R4a into `geomx_burns2025_qc_parameters.csv`.

| item | value | location |
|---|---|---|
| minSegmentReads | 1000 | STAR Methods, Quantification and statistical analysis, 'Spatial data analysis' |
| percentTrimmed | 80 | STAR Methods, Quantification and statistical analysis, 'Spatial data analysis' |
| percentStitched | 80 | STAR Methods, Quantification and statistical analysis, 'Spatial data analysis' |
| percentAligned | 75 | STAR Methods, Quantification and statistical analysis, 'Spatial data analysis' |
| percentSaturation | 40 | STAR Methods, Quantification and statistical analysis, 'Spatial data analysis' |
| minNegativeCount | 1 | STAR Methods, Quantification and statistical analysis, 'Spatial data analysis' |
| maxNTCCount | 9000 | STAR Methods, Quantification and statistical analysis, 'Spatial data analysis' |
| minNuclei | 20 | STAR Methods, Quantification and statistical analysis, 'Spatial data analysis' |
| minArea | 1000 | STAR Methods, Quantification and statistical analysis, 'Spatial data analysis' |
| zero counts | shifted to one before QC and transformations | STAR Methods, Quantification and statistical analysis, 'Spatial data analysis' |
| probe QC | outlier probes excluded, then probes collapsed to genes by geometric mean (18,677 genes) | STAR Methods, Quantification and statistical analysis, 'Spatial data analysis' |
| LOQ | geometric mean x geometric SD^2 of negative probes per segment, minimum 2 | STAR Methods, Quantification and statistical analysis, 'Spatial data analysis' |
| segment filter | gene detection rate < 10% removed | STAR Methods, Quantification and statistical analysis, 'Spatial data analysis' |
| gene filter | genes detected in < 10% of segments removed | STAR Methods, Quantification and statistical analysis, 'Spatial data analysis' |
| normalisation | Q3 (GeomxTools), log2 for DE | STAR Methods, Quantification and statistical analysis, 'Spatial data analysis' |
| DE model | limma lmFit + eBayes with patient as covariate; BH (decideTests); FDR<0.05 | STAR Methods, Quantification and statistical analysis, 'Spatial data analysis' |
| software | GeoMx NGS Pipeline v2.3.3.10; GeomxTools v3.2.0; limma v3.54.2 | STAR Methods, Quantification and statistical analysis, 'Spatial data analysis' |
| segments removed (reported) | 10 (gene detection rate < 10%); 50 kept | Results, paragraph after Table 1 / Figure 2 |
| detection-rate bins (Figure 2A) | 1-5%: 6; 5-10%: 4; 10-15%: 19; >15%: 31 | Figure 2A |
| genes kept (reported) | 7,945 (detected in >=10% of segments) | Results, paragraph after Table 1 / Figure 2; Figure 2C |
| genes detected in >= x% of segments (Figure 2C) | 1%: 15,090; 5%: 9,945; 10%: 7,945; 20%: 5,616; 30%: 4,183; 50%: 2,485 | Figure 2C |
| macrophage DE (lesion vs eutopic) | 148 DEG (35 up, 113 down), FDR < 0.05 | Results 'Macrophages are altered in peritoneal lesions'; Table S3 |
| macrophage number per segment | not increased in lesions (ratio paired t, p = 0.98) | Figure S5A; Results |
| macrophage distance to epithelium | not different (paired t, p = 0.59) | Figure S5B |
| segment areas | shown only as box plots by segment type x tissue; order stroma > epithelium > macrophage | Figure S2; Results |
| per-AOI nuclei counts | not published | main text, Figures S1-S6, Tables S1-S6 |
| identity of removed segments | not published (only the bar chart of Figure 2A) | Figure 2A |

**Per-AOI nuclei counts and AOI areas are not published as numbers.** Segment areas appear only as box plots by segment type x tissue (Figure S2); the number of macrophages in each macrophage segment appears as dots per patient (Figure S5A). Both figures are vector graphics, so R4a recovered the plotted values from the PDF drawing objects. The per-AOI dots cannot be linked to individual GSM accessions, only to patient x tissue.

Macrophages per macrophage segment, Figure S5A (digitised; `geomx_burns2025_figS5A_macrophage_counts.csv`):

| patient | eutopic segments | eutopic mean | lesion segments | lesion mean |
|---|---|---|---|---|
| 2756 | [67, 87] | 77.0 | [86, 180] | 133.0 |
| 5322 | [66, 67] | 66.5 | [95, 128] | 111.5 |
| 12529 | [42, 44] | 43.0 | [44, 49] | 46.5 |
| 4909 | [33, 66] | 49.5 | [25, 25] | 25.0 |
| 9997 | [50, 78] | 64.0 | [38, 45] | 41.5 |

The digitised values fall within 0.0010 of whole numbers, and the per-patient means agree with the left-hand panel of Figure S5A (R4a asserts agreement to within one cell).

Segment area, Figure S2 (group box plots only; `geomx_burns2025_figS2_area_boxplots.csv`; natural log of um^2 assumed; edges approximate):

| segment | tissue | median log(area) | median area (um^2) | box (log) | whiskers (log) |
|---|---|---|---|---|---|
| Epithelium | eutopic | 10.52 | 37,092 | 10.20-10.79 | 9.59-11.44 |
| Epithelium | lesion | 10.20 | 26,813 | 9.83-10.40 | 9.34-10.72 |
| Stroma | eutopic | 11.51 | 100,105 | 11.28-11.83 | 11.26-12.06 |
| Stroma | lesion | 11.33 | 83,296 | 11.05-11.53 | 10.58-11.59 |
| Macrophages | eutopic | 8.51 | 4,951 | 8.21-8.75 | 8.21 (no whisker drawn; box edge)-9.02 |
| Macrophages | lesion | 8.05 | 3,131 | 7.84-8.94 | 7.62-9.27 |

The probe file itself carries MinArea = 16,000 um^2 and MinNuclei = 200. By Figure S2 the largest macrophage segment (upper whisker; no outlier points are drawn) is about 10,607 um^2, and by Figure S5A the largest macrophage count is 180, so every macrophage segment is below both values. The original authors used minArea = 1000 and minNuclei = 20, which all plotted segments meet (smallest macrophage count 25).

## 2. SP2 - quality control rebuilt from the raw DCC files

- Technical flags with the authors' thresholds (`geomx_segment_qc.csv`): LowReads 0, LowTrimmed 0, LowStitched 0, LowAligned 0, LowSaturation 0, LowNegatives 0 of 60. Raw reads 234,171-13,587,511; aligned 91.7-97.5%; sequencing saturation 43.1-96.9% (computed as 100 x (1 - deduplicated/aligned), deduplicated = sum of UMI counts, because these DCC files have no DeduplicatedReads field). NTC count, nuclei and area could not be applied (no NTC file on GEO; nuclei and area unpublished).
- Negative-probe QC (GeomxTools rules, `geomx_negprobe_qc.csv`): 0 probes with ratio <= 0.1, 0 global Grubbs outliers, 6 local outlier values masked (44 segments had a maximum negative count >= 10 and were tested).
- LOQ = max(2, geomean x geoSD^2 of the negative probes): range 2.00-92.05; macrophage segments median 2.97.
- Gene detection rate (genes above LOQ / 18,677): our bins <1%:0;1-5%:6;5-10%:4;10-15%:19;>15%:31 versus the authors' Figure 2A 1-5%:6;5-10%:4;10-15%:19;>15%:31. **10 segments fall below 10% (the authors report 10)** - by segment type Macrophages:6;Epithelium:2;Stroma:2; by tissue eutopic:7;lesion:3:

| GSM | patient | tissue | segment | ROI | detection rate | LOQ | composite genes > LOQ | composite (submitted data) |
|---|---|---|---|---|---|---|---|---|
| GSM8206913 | 2756 | eutopic | Macrophages | S1_ROI002 | 2.9% | 2.00 | 3/9 | -1.348 |
| GSM8206910 | 2756 | eutopic | Macrophages | S1_ROI001 | 3.3% | 2.00 | 3/9 | -1.308 |
| GSM8206935 | 12529 | eutopic | Epithelium | S3_ROI001 | 3.5% | 29.05 | 0/9 | -0.372 |
| GSM8206936 | 12529 | eutopic | Stroma | S3_ROI001 | 4.6% | 41.20 | 0/9 | -0.329 |
| GSM8206934 | 12529 | eutopic | Macrophages | S3_ROI001 | 4.7% | 3.05 | 1/9 | -0.940 |
| GSM8206961 | 9997 | eutopic | Macrophages | S4_ROI002 | 4.7% | 8.56 | 3/9 | +0.737 |
| GSM8206916 | 2756 | lesion | Macrophages | S1_ROI003 | 6.0% | 2.00 | 6/9 | +0.798 |
| GSM8206958 | 9997 | eutopic | Macrophages | S4_ROI001 | 8.0% | 8.25 | 7/9 | +1.168 |
| GSM8206952 | 4909 | lesion | Epithelium | S3_ROI007 | 8.1% | 9.09 | 0/9 | -0.624 |
| GSM8206921 | 2756 | lesion | Stroma | S1_ROI004 | 9.8% | 23.70 | 2/9 | -0.165 |

- Genes above LOQ in >= 10% of the 50 remaining segments: **7,945** (authors: 7,945); overlap with the gene list of their Table S3: 7,945 (only ours 0, only theirs 0). Detection-threshold curve, ours: 1%: 15,090; 5%: 9,945; 10%: 7,945; 20%: 5,616; 30%: 4,183; 50%: 2,485; theirs (Figure 2C): 1%:15090; 5%:9945; 10%:7945; 20%:5616; 30%:4183; 50%:2485. The original QC is therefore reproduced exactly.
- Over all 60 segments (the filter used with the submitted data), 7,405 genes pass. Composite genes passing: all 60 segments - CD163;MRC1;MSR1;TGFB1;C1QA;C1QB;MERTK;STAB1; QC-passing segments - CD163;MRC1;MSR1;TGFB1;C1QA;C1QB;MERTK;STAB1. **IL10 is above LOQ in 3 of 60 segments** and is dropped by the filter; MSLN, UPK3B and CALB2 (mesothelial) are above LOQ in 3, 3, 1 segments respectively (`geomx_gene_loq_filter.csv`).
- Macrophage segments: gene detection rate median 9.9% (eutopic) vs 18.5% (lesion); 7 of the 10 excluded segments are eutopic, and both eutopic macrophage segments of patients 2756 and 9997 are excluded, so these patients cannot enter a paired macrophage comparison after QC. The two eutopic macrophage segments of 2756, the patient with the largest submitted difference, have detection rates of 3.3%, 2.9% and composite values -1.308, -1.348.

All 20 macrophage segments (`geomx_segment_qc.csv`):

| GSM | patient | tissue | ROI | raw reads | dedup. reads | neg. geomean | LOQ | detection rate | composite genes > LOQ | pan-myeloid genes > LOQ | QC pass | composite (submitted data) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| GSM8206910 | 2756 | eutopic | S1_ROI001 | 291,787 | 13,186 | 1.02 | 2.00 | 3.3% | 3/9 | 5/8 | no | -1.308 |
| GSM8206913 | 2756 | eutopic | S1_ROI002 | 252,219 | 11,628 | 1.06 | 2.00 | 2.9% | 3/9 | 3/8 | no | -1.348 |
| GSM8206916 | 2756 | lesion | S1_ROI003 | 486,928 | 18,143 | 1.04 | 2.00 | 6.0% | 6/9 | 8/8 | no | +0.798 |
| GSM8206919 | 2756 | lesion | S1_ROI004 | 1,369,788 | 41,383 | 1.19 | 2.56 | 17.6% | 9/9 | 8/8 | yes | +1.373 |
| GSM8206922 | 5322 | eutopic | S1_ROI005 | 1,449,759 | 52,642 | 1.25 | 3.04 | 14.7% | 7/9 | 8/8 | yes | +0.904 |
| GSM8206925 | 5322 | eutopic | S1_ROI006 | 911,940 | 42,303 | 1.16 | 2.33 | 19.3% | 7/9 | 8/8 | yes | +0.786 |
| GSM8206928 | 5322 | lesion | S1_ROI007 | 1,107,147 | 47,336 | 1.23 | 2.70 | 23.9% | 7/9 | 8/8 | yes | +1.367 |
| GSM8206931 | 5322 | lesion | S1_ROI008 | 297,620 | 63,384 | 1.26 | 2.97 | 32.9% | 9/9 | 8/8 | yes | +1.711 |
| GSM8206934 | 12529 | eutopic | S3_ROI001 | 675,385 | 26,434 | 1.26 | 3.05 | 4.7% | 1/9 | 2/8 | no | -0.940 |
| GSM8206937 | 12529 | eutopic | S3_ROI002 | 1,224,877 | 42,730 | 1.33 | 3.40 | 11.8% | 6/9 | 6/8 | yes | +0.685 |
| GSM8206940 | 12529 | lesion | S3_ROI003 | 1,084,704 | 38,745 | 1.30 | 3.28 | 11.9% | 5/9 | 8/8 | yes | +0.207 |
| GSM8206943 | 12529 | lesion | S3_ROI004 | 976,730 | 32,078 | 1.16 | 2.30 | 16.9% | 7/9 | 8/8 | yes | +0.910 |
| GSM8206946 | 4909 | eutopic | S3_ROI005 | 2,451,030 | 102,233 | 1.78 | 6.71 | 12.8% | 7/9 | 8/8 | yes | +0.933 |
| GSM8206949 | 4909 | eutopic | S3_ROI006 | 1,041,934 | 32,418 | 1.23 | 2.86 | 14.7% | 7/9 | 5/8 | yes | +0.391 |
| GSM8206956 | 4909 | lesion | S3_ROI009 | 1,335,903 | 44,968 | 1.27 | 3.18 | 13.4% | 7/9 | 8/8 | yes | +1.059 |
| GSM8206957 | 4909 | lesion | S3_ROI010 | 1,201,491 | 41,887 | 1.28 | 2.97 | 23.8% | 7/9 | 8/8 | yes | +0.334 |
| GSM8206958 | 9997 | eutopic | S4_ROI001 | 2,774,080 | 83,177 | 2.06 | 8.25 | 8.0% | 7/9 | 6/8 | no | +1.168 |
| GSM8206961 | 9997 | eutopic | S4_ROI002 | 1,855,459 | 64,980 | 1.89 | 8.56 | 4.7% | 3/9 | 6/8 | no | +0.737 |
| GSM8206964 | 9997 | lesion | S4_ROI003 | 1,457,132 | 50,089 | 1.36 | 3.68 | 19.3% | 6/9 | 8/8 | yes | +0.852 |
| GSM8206967 | 9997 | lesion | S4_ROI004 | 1,071,229 | 35,927 | 1.20 | 2.62 | 21.1% | 8/9 | 8/8 | yes | +1.250 |

**SP1 repeated on the QC-passing data** (submitted normalisation recomputed on the 50 segments and LOQ-passing genes; `geomx_paired_tests.csv`, data_version = qc_pass):

| score | segment | genes | pairs | up | mean diff | HL [exact CI] (coverage) | Wilcoxon exact 2-sided P | paired t 2-sided P [95% CI] |
|---|---|---|---|---|---|---|---|---|
| composite9 | Macrophages | 8 | 3 | 3/3 | +0.258 | +0.207 [+0.053, +0.667] (75.00%) | 0.25 (min 0.25) | 0.3346 [-0.622, +1.137] |
| composite9 | Stroma | 8 | 5 | 3/5 | -0.037 | -0.042 [-0.465, +0.353] (93.75%) | 1 (min 0.0625) | 0.8042 [-0.427, +0.353] |
| composite9 | Epithelium | 8 | 5 | 1/5 | -0.121 | -0.122 [-0.245, +0.001] (93.75%) | 0.125 (min 0.0625) | 0.04558 [-0.238, -0.004] |

Macrophage pairs after QC: 5322:+0.6666, 12529:+0.0533, 4909:+0.0533.

Implementation check, not pre-specified: GeomxTools-style Q3 normalisation (zeros shifted to one, 75th percentile of all retained features, scaled to the geometric mean of Q3) of the same QC-passing data:

| score | segment | genes | pairs | up | mean diff | HL [exact CI] (coverage) | Wilcoxon exact 2-sided P | paired t 2-sided P [95% CI] |
|---|---|---|---|---|---|---|---|---|
| composite9 | Macrophages | 8 | 3 | 2/3 | +0.137 | +0.110 [-0.109, +0.496] (75.00%) | 0.75 (min 0.25) | 0.5317 [-0.651, +0.926] |
| composite9 | Stroma | 8 | 5 | 3/5 | -0.034 | -0.040 [-0.483, +0.381] (93.75%) | 1 (min 0.0625) | 0.8295 [-0.446, +0.378] |
| composite9 | Epithelium | 8 | 5 | 2/5 | -0.110 | -0.106 [-0.257, +0.045] (93.75%) | 0.3125 (min 0.0625) | 0.1314 [-0.272, +0.051] |

## 3. SP1 and compartment specificity (submitted data, all 60 segments)

| score | segment | genes | pairs | up | mean diff | HL [exact CI] (coverage) | Wilcoxon exact 2-sided P | paired t 2-sided P [95% CI] |
|---|---|---|---|---|---|---|---|---|
| composite9 | Macrophages | 9 | 5 | 5/5 | +0.785 | +0.686 [+0.034, +2.414] (93.75%) | 0.0625 (min 0.0625) | 0.1421 [-0.410, +1.980] |
| composite9 | Stroma | 9 | 5 | 3/5 | -0.054 | +0.027 [-0.465, +0.091] (93.75%) | 0.8125 (min 0.0625) | 0.6287 [-0.344, +0.235] |
| composite9 | Epithelium | 9 | 5 | 1/5 | -0.152 | -0.174 [-0.286, +0.112] (93.75%) | 0.125 (min 0.0625) | 0.09569 [-0.347, +0.042] |

- Macrophages: 2756:+2.4136, 5322:+0.6939, 12529:+0.6860, 4909:+0.0345, 9997:+0.0984

- Stroma: 2756:+0.0730, 5322:+0.0907, 12529:-0.0186, 4909:-0.4647, 9997:+0.0472

- Epithelium: 2756:-0.1612, 5322:-0.2863, 12529:-0.1740, 4909:-0.2528, 9997:+0.1122

With 5 pairs the exact two-sided Wilcoxon P cannot be below 0.0625 and the exact Hodges-Lehmann interval of highest coverage is [smallest, largest] Walsh average, coverage 93.75%. Source: `geomx_paired_tests.csv`.

## 4. SP3 - purity

Pan-myeloid score (PTPRC, TYROBP, FCER1G, CD74, LYZ, CD68, CSF1R, AIF1) scored identically; the purity-adjusted score is composite minus pan-myeloid.

| score | segment | genes | pairs | up | mean diff | HL [exact CI] (coverage) | Wilcoxon exact 2-sided P | paired t 2-sided P [95% CI] |
|---|---|---|---|---|---|---|---|---|
| composite9_minus_panmyeloid8 | Macrophages | 17 | 5 | 3/5 | +0.256 | +0.259 [-0.316, +0.833] (93.75%) | 0.4375 (min 0.0625) | 0.2848 [-0.321, +0.833] |
| panmyeloid8 | Macrophages | 8 | 5 | 3/5 | +0.529 | +0.431 [-0.145, +1.834] (93.75%) | 0.625 (min 0.0625) | 0.245 [-0.550, +1.607] |
| composite9_minus_panmyeloid8 | Macrophages | 16 | 3 | 1/3 | -0.015 | -0.049 [-0.649, +0.756] (75.00%) | 1 (min 0.25) | 0.9749 [-1.784, +1.755] |
| panmyeloid8 | Macrophages | 8 | 3 | 2/3 | +0.272 | +0.255 [-0.089, +0.703] (75.00%) | 0.5 (min 0.25) | 0.3599 [-0.722, +1.267] |

- Purity-adjusted, submitted data: 2756:+0.5799, 5322:+0.8332, 12529:-0.3159, 4909:-0.0579, 9997:+0.2429.
- Pan-myeloid, submitted data: 2756:+1.8337, 5322:-0.1393, 12529:+1.0019, 4909:+0.0924, 9997:-0.1446.

**Size proxies** (pre-specified substitute for nuclei and area, which are not published), macrophage segments, lesion minus eutopic per patient (`geomx_paired_tests.csv`, analysis = SP3-size-proxy; per-segment values in `geomx_segment_qc.csv`):

| score | segment | genes | pairs | up | mean diff | HL [exact CI] (coverage) | Wilcoxon exact 2-sided P | paired t 2-sided P [95% CI] |
|---|---|---|---|---|---|---|---|---|
| log2_raw_reads | Macrophages | 0 | 5 | 2/5 | -0.086 | -0.335 [-1.002, +1.590] (93.75%) | 0.8125 (min 0.0625) | 0.8633 [-1.385, +1.213] |
| log2_aligned_reads | Macrophages | 0 | 5 | 2/5 | -0.116 | -0.346 [-1.024, +1.564] (93.75%) | 0.8125 (min 0.0625) | 0.8165 [-1.411, +1.180] |
| log2_deduplicated_reads | Macrophages | 0 | 5 | 3/5 | +0.046 | +0.069 [-0.793, +1.146] (93.75%) | 1 (min 0.0625) | 0.8956 [-0.864, +0.956] |
| neg_geomean_shifted_allprobes | Macrophages | 0 | 5 | 2/5 | -0.180 | -0.099 [-0.698, +0.075] (93.75%) | 0.3125 (min 0.0625) | 0.2682 [-0.568, +0.209] |
| neg_geomean_after_probeqc | Macrophages | 0 | 5 | 2/5 | -0.176 | -0.094 [-0.698, +0.075] (93.75%) | 0.4375 (min 0.0625) | 0.2805 [-0.568, +0.216] |
| loq | Macrophages | 0 | 5 | 2/5 | -1.392 | -0.779 [-5.255, +0.282] (93.75%) | 0.3125 (min 0.0625) | 0.2471 [-4.246, +1.462] |
| gene_detection_rate | Macrophages | 0 | 5 | 5/5 | +0.090 | +0.088 [+0.049, +0.139] (93.75%) | 0.0625 (min 0.0625) | 0.005549 [+0.044, +0.136] |
| log2_q3_submitted_nonzero | Macrophages | 0 | 5 | 3/5 | +0.028 | +0.108 [-0.576, +0.292] (93.75%) | 0.75 (min 0.0625) | 0.8734 [-0.431, +0.488] |
| log2_macrophages_per_segment | Macrophages | 0 | 5 | 3/5 | +0.007 | +0.060 [-0.985, +0.788] (93.75%) | 1 (min 0.0625) | 0.9846 [-0.984, +0.999] |

Read depth and negative-probe background do not differ systematically between lesion and eutopic macrophage segments, but the gene detection rate is higher in the lesion segment in 5/5 patients (mean +0.090, i.e. 9.0 percentage points; paired t P = 0.005549). The published macrophage counts (Figure S5A) show no average increase (2756:+0.7885, 5322:+0.7456, 12529:+0.1129, 4909:-0.9855, 9997:-0.6250 on the log2 scale), matching the authors' own result: not increased in lesions (ratio paired t, p = 0.98).

**Post hoc, not pre-specified** (`geomx_posthoc_composite_vs_published_macrophage_counts.csv`): per patient, the submitted composite difference set beside the change in published macrophage count.

| patient | composite diff (submitted) | pan-myeloid diff | log2 dedup. reads diff | macrophages eutopic -> lesion | log2 ratio |
|---|---|---|---|---|---|
| 2756 | +2.414 | +1.834 | +1.146 | 77.0 -> 133.0 | +0.788 |
| 5322 | +0.694 | -0.139 | +0.215 | 66.5 -> 111.5 | +0.746 |
| 12529 | +0.686 | +1.002 | +0.069 | 43.0 -> 46.5 | +0.113 |
| 4909 | +0.034 | +0.092 | -0.408 | 49.5 -> 25.0 | -0.985 |
| 9997 | +0.098 | -0.145 | -0.793 | 64.0 -> 41.5 | -0.625 |

The rank order of the composite difference across the five patients is the same as the rank order of the change in macrophage count (Spearman rho = 1.00, exact permutation P = 0.01667 two-sided, n = 5). This was noticed during this re-analysis after the per-patient composite differences were already known; it is a descriptive observation, not a pre-specified test, and is consistent with the composite tracking macrophage content of the segment.

## 5. SP4 - competitive null

- **submitted_all60** (pre-specified (primary)): 10,000 sets, seed 2020897, 5 pairs. Composite genes and their mean-expression deciles: CD163:8, MRC1:5, MSR1:3, IL10:1, TGFB1:9, C1QA:9, C1QB:10, MERTK:1, STAB1:8; pool 7,397 LOQ-passing genes (composite genes excluded; per decile 1:740, 2:740, 3:740, 4:740, 5:739, 6:741, 7:740, 8:739, 9:738, 10:740). Observed paired mean difference +0.785; null mean +0.113 (SD 0.176), 95th percentile +0.403, maximum +0.747; 0 sets >= observed; **empirical P = 0** ((b+1)/(m+1) = 9.999e-05).
- **qc_pass** (secondary (QC data)): 10,000 sets, seed 2020897, 3 pairs. Composite genes and their mean-expression deciles: CD163:8, MRC1:5, MSR1:3, TGFB1:9, C1QA:9, C1QB:10, MERTK:1, STAB1:8; pool 7,937 LOQ-passing genes (composite genes excluded; per decile 1:794, 2:794, 3:794, 4:794, 5:793, 6:795, 7:794, 8:793, 9:792, 10:794). Observed paired mean difference +0.258; null mean +0.035 (SD 0.296), 95th percentile +0.519, maximum +1.332; 2,241 sets >= observed; **empirical P = 0.2241** ((b+1)/(m+1) = 0.2242).

The primary null is centred above zero (mean +0.113): expression-matched random genes are on average also higher in lesion than in eutopic macrophage segments, in line with the higher gene detection rate of lesion macrophage segments (section 4).

Distributions: `geomx_competitive_null.csv` (primary), `geomx_competitive_null_qcdata.csv`; summary `geomx_competitive_null_summary.csv`. IL10 fails the LOQ filter but stays in the observed composite on the submitted data (matched in the lowest decile) because SP4 tests the composite as submitted; on the QC-passing data the composite has eight genes.

## 6. SP5 - single-cell M2 programme (CD163, MRC1, MSR1, C1QA, C1QB, C1QC, SELENOP, FOLR2)

SELENOP (current symbol of SEPP1) is on the panel and passes the LOQ filter (52 of 60 segments).

| score | segment | genes | pairs | up | mean diff | HL [exact CI] (coverage) | Wilcoxon exact 2-sided P | paired t 2-sided P [95% CI] |
|---|---|---|---|---|---|---|---|---|
| m2_sc8 | Macrophages | 8 | 5 | 4/5 | +0.617 | +0.538 [-0.130, +1.778] (93.75%) | 0.1875 (min 0.0625) | 0.1464 [-0.335, +1.570] |
| m2_sc8 | Macrophages | 8 | 3 | 2/3 | +0.209 | +0.216 [-0.044, +0.437] (75.00%) | 0.5 (min 0.25) | 0.2719 [-0.390, +0.809] |

- Submitted data: 2756:+1.7785, 5322:+0.3635, 12529:+0.9679, 4909:-0.1304, 9997:+0.1072.

## 7. SP6 - transcriptome-wide paired differential expression (macrophage segments)

- **submitted_all60**: 7,405 LOQ-passing genes, 5 pairs (patients as blocks, paired t on ROI-averaged log2 values). BH q < 0.05: **0**; q < 0.10: 0; lowest q 0.893; nominal P < 0.05: 320 genes (about 370 expected by chance). Moderated paired t (implementation check): q < 0.05: 0, lowest q 0.279 (prior df 50.9).
- **qc_pass**: 7,945 LOQ-passing genes, 3 pairs (patients as blocks, paired t on ROI-averaged log2 values). BH q < 0.05: **0**; q < 0.10: 0; lowest q 0.821; nominal P < 0.05: 354 genes (about 397 expected by chance). Moderated paired t (implementation check): q < 0.05: 0, lowest q 0.966 (prior df 8.9).

Composite genes in the primary DE (`geomx_macrophage_paired_DE_summary.csv`):

| gene | submitted data | QC-passing data |
|---|---|---|
| CD163 | log2FC=+0.916;p=0.0717;q=0.986;rank=481 | log2FC=+0.291;p=0.6839;q=0.968;rank=5609 |
| MRC1 | log2FC=+0.782;p=0.3924;q=0.986;rank=2904 | log2FC=+0.747;p=0.3613;q=0.964;rank=2887 |
| MSR1 | log2FC=+0.780;p=0.3429;q=0.986;rank=2494 | log2FC=+0.306;p=0.5108;q=0.964;rank=4160 |
| IL10 | not tested (fails LOQ filter) | not tested (fails LOQ filter) |
| TGFB1 | log2FC=+1.255;p=0.1999;q=0.986;rank=1420 | log2FC=+0.308;p=0.5859;q=0.965;rank=4816 |
| C1QA | log2FC=+0.506;p=0.2030;q=0.986;rank=1440 | log2FC=-0.089;p=0.5726;q=0.965;rank=4708 |
| C1QB | log2FC=+0.756;p=0.1913;q=0.986;rank=1364 | log2FC=+0.478;p=0.4069;q=0.964;rank=3257 |
| MERTK | log2FC=+0.922;p=0.2922;q=0.986;rank=2114 | log2FC=-0.339;p=0.3771;q=0.964;rank=3026 |
| STAB1 | log2FC=+1.074;p=0.1225;q=0.986;rank=865 | log2FC=+0.648;p=0.2156;q=0.964;rank=1631 |

The Python moderated t matches limma 3.62.1 to 6e-15 in P (`geomx_DE_limma_crosscheck.csv`). In the authors' own macrophage analysis (Table S3; limma on ROI-level segments with patient covariate) the composite genes were: CD163 logFC +0.59, adj.P 0.48, MRC1 logFC +0.92, adj.P 0.16, MSR1 logFC +0.13, adj.P 0.91, TGFB1 logFC +0.27, adj.P 0.78, C1QA logFC +0.01, adj.P 0.99, C1QB logFC +0.45, adj.P 0.50, MERTK logFC -0.21, adj.P 0.88, STAB1 logFC +0.83, adj.P 0.26; IL10 is absent from their gene universe (below LOQ). Full tables: `geomx_macrophage_paired_DE.csv`, `geomx_macrophage_paired_DE_qcdata.csv`.

## 8. SP7 - contamination scores in macrophage segments

| score | segment | genes | pairs | up | mean diff | HL [exact CI] (coverage) | Wilcoxon exact 2-sided P | paired t 2-sided P [95% CI] |
|---|---|---|---|---|---|---|---|---|
| stromal3 | Macrophages | 3 | 5 | 2/5 | -0.232 | -0.299 [-1.301, +0.461] (93.75%) | 0.625 (min 0.0625) | 0.4941 [-1.088, +0.625] |
| mesothelial3 | Macrophages | 3 | 5 | 3/5 | +0.082 | +0.089 [-0.224, +0.436] (93.75%) | 0.625 (min 0.0625) | 0.522 [-0.244, +0.408] |
| epithelial2 | Macrophages | 2 | 5 | 1/5 | -0.164 | -0.156 [-0.827, +0.458] (93.75%) | 0.4375 (min 0.0625) | 0.4668 [-0.730, +0.403] |
| stromal3 | Macrophages | 3 | 3 | 0/3 | -0.506 | -0.447 [-1.206, -0.038] (75.00%) | 0.25 (min 0.25) | 0.2922 [-2.041, +1.030] |
| mesothelial3 | Macrophages | 0 | 0 | NA/0 | NA | NA [NA, NA] () | NA (min NA) | NA [NA, NA] |
| epithelial2 | Macrophages | 2 | 3 | 1/3 | -0.064 | -0.067 [-0.762, +0.650] (75.00%) | 0.75 (min 0.25) | 0.8903 [-1.818, +1.691] |

The mesothelial genes are below LOQ in nearly all segments, so the mesothelial score on the submitted data reflects background counts, and on the QC-passing data no mesothelial gene remains (not computable).

## 9. Decision rule

Plan: *a purity-independent macrophage shift is claimed only if SP3 and SP4 both give P < 0.05; otherwise the shift is described as consistent with higher macrophage content or purity in lesion segments.* The P value of SP3 is its exact two-sided Wilcoxon P, the test SP1 defines (fixed in the script before any result was computed); this P cannot be below 0.0625 with 5 pairs, so the rule cannot be met with this design. Observed: SP3 P = 0.4375; SP3 paired t P = 0.2848; SP4 P = 0. Criterion met (Wilcoxon reading): False; (paired-t reading): False.

**Verdict: shift described as consistent with higher macrophage content or purity in lesion segments.** On the submitted data the nine-gene set moves more than expression-matched random sets (SP4), but after subtracting the pan-myeloid score the mean difference falls from +0.785 to +0.256 with 3/5 patients up (SP3), and after the original authors' QC only 3 pairs remain (SP2). The result is reported as exploratory and hypothesis-generating.

## 10. Deviations, interpretations and limitations (declared)

1. Segment QC criteria that could not be applied: maxNTCCount (no NTC DCC on GEO), minNuclei and minArea (per-AOI values unpublished). Sequencing saturation was computed from the sum of UMI counts because the DCC files carry no DeduplicatedReads field.
2. Nuclei counts and areas are unpublished; read depth, deduplicated reads and negative-probe background are used as size proxies, as the plan specifies. The authors' plotted macrophage counts (Figure S5A) and area box plots (Figure S2) were digitised from the vector PDF; the per-AOI dots cannot be matched to GSM accessions.
3. The Europe PMC supplementary archive arrived truncated twice; the two members used (Document S1 and Table S3) were complete. Tables S1, S2, S4-S6 were not needed.
4. The plan does not say whether SP3-SP7 run on the submitted or the QC-passing data. They were run on the submitted data (same data as SP1; primary) and repeated on the QC-passing data (secondary). 'LOQ-passing genes' means >= 10% of all segments for the submitted data and >= 10% of the QC-passing segments (the authors' order) for the QC data.
5. Not pre-specified, added as implementation checks and labelled as such: GeomxTools-style Q3 normalisation of the QC data; limma-style moderated paired t in SP6 (cross-checked against limma).
6. Not pre-specified, post hoc: the per-patient comparison with the published macrophage counts (section 4).
7. SP4 deciles are of the mean log2 expression over all segments of the data version; composite genes are excluded from the pool and no gene repeats within a set. The empirical P is the plan's fraction b/m (b = sets >= observed, m = sets); (b+1)/(m+1) is given alongside.
8. For the decision rule the SP3 P is the exact Wilcoxon P (fixed before the analysis); the paired-t reading is shown and leads to the same verdict.
9. The DCC headers state GeoMx_NGS_Pipeline_2.0.0 whereas the paper and GEO record state v2.3.3.10.
10. The old processed objects (`data/interim/dsp_*.pkl`) were used only to verify the reproduction.

## 11. Files

- `results/tables/revision/geomx_DE_limma_crosscheck.csv`
- `results/tables/revision/geomx_burns2025_figS2_area_boxplots.csv`
- `results/tables/revision/geomx_burns2025_figS5A_macrophage_counts.csv`
- `results/tables/revision/geomx_burns2025_qc_parameters.csv`
- `results/tables/revision/geomx_burns2025_tableS3_universe.csv`
- `results/tables/revision/geomx_competitive_null.csv`
- `results/tables/revision/geomx_competitive_null_qcdata.csv`
- `results/tables/revision/geomx_competitive_null_summary.csv`
- `results/tables/revision/geomx_decision_rule.csv`
- `results/tables/revision/geomx_figure_data_manifest.csv`
- `results/tables/revision/geomx_figure_data_scores_long.csv`
- `results/tables/revision/geomx_gene_loq_filter.csv`
- `results/tables/revision/geomx_macrophage_paired_DE.csv`
- `results/tables/revision/geomx_macrophage_paired_DE_qcdata.csv`
- `results/tables/revision/geomx_macrophage_paired_DE_summary.csv`
- `results/tables/revision/geomx_negprobe_qc.csv`
- `results/tables/revision/geomx_paired_tests.csv`
- `results/tables/revision/geomx_patient_level_values.csv`
- `results/tables/revision/geomx_posthoc_composite_vs_published_macrophage_counts.csv`
- `results/tables/revision/geomx_qc_summary.csv`
- `results/tables/revision/geomx_reproduction_check.csv`
- `results/tables/revision/geomx_segment_qc.csv`
- `results/tables/revision/geomx_segment_titles.csv`

Columns of `geomx_patient_level_values.csv` (one row per patient x tissue x segment type; scores are means over that patient's ROIs; suffix = data version: submitted_all60 = submitted normalisation, all 60 segments; qc_pass = authors' QC, 50 segments, submitted normalisation recomputed; qc_pass_geomxtools_norm = same segments, GeomxTools-style Q3):

- `patient_id`: patient
- `tissue`: eutopic or lesion
- `segment`: segment type
- `n_rois`: ROIs profiled
- `gsms`: GEO accessions
- `roi_ids`: slide/ROI
- `n_rois_qc_pass`: ROIs passing QC
- `gsms_qc_pass`: accessions passing QC
- `composite9__submitted_all60`: score composite9, data version submitted_all60
- `panmyeloid8__submitted_all60`: score panmyeloid8, data version submitted_all60
- `m2_sc8__submitted_all60`: score m2_sc8, data version submitted_all60
- `stromal3__submitted_all60`: score stromal3, data version submitted_all60
- `mesothelial3__submitted_all60`: score mesothelial3, data version submitted_all60
- `epithelial2__submitted_all60`: score epithelial2, data version submitted_all60
- `composite9_minus_panmyeloid8__submitted_all60`: score composite9_minus_panmyeloid8, data version submitted_all60
- `composite9__qc_pass`: score composite9, data version qc_pass
- `panmyeloid8__qc_pass`: score panmyeloid8, data version qc_pass
- `m2_sc8__qc_pass`: score m2_sc8, data version qc_pass
- `stromal3__qc_pass`: score stromal3, data version qc_pass
- `mesothelial3__qc_pass`: score mesothelial3, data version qc_pass
- `epithelial2__qc_pass`: score epithelial2, data version qc_pass
- `composite9_minus_panmyeloid8__qc_pass`: score composite9_minus_panmyeloid8, data version qc_pass
- `composite9__qc_pass_geomxtools_norm`: score composite9, data version qc_pass_geomxtools_norm
- `panmyeloid8__qc_pass_geomxtools_norm`: score panmyeloid8, data version qc_pass_geomxtools_norm
- `m2_sc8__qc_pass_geomxtools_norm`: score m2_sc8, data version qc_pass_geomxtools_norm
- `stromal3__qc_pass_geomxtools_norm`: score stromal3, data version qc_pass_geomxtools_norm
- `mesothelial3__qc_pass_geomxtools_norm`: score mesothelial3, data version qc_pass_geomxtools_norm
- `epithelial2__qc_pass_geomxtools_norm`: score epithelial2, data version qc_pass_geomxtools_norm
- `composite9_minus_panmyeloid8__qc_pass_geomxtools_norm`: score composite9_minus_panmyeloid8, data version qc_pass_geomxtools_norm
- `mean_log2_raw_reads`: size proxy / QC metric averaged over the patient's ROIs (all ROIs)
- `mean_log2_aligned_reads`: size proxy / QC metric averaged over the patient's ROIs (all ROIs)
- `mean_log2_deduplicated_reads`: size proxy / QC metric averaged over the patient's ROIs (all ROIs)
- `mean_neg_geomean_shifted_allprobes`: size proxy / QC metric averaged over the patient's ROIs (all ROIs)
- `mean_neg_geomean_after_probeqc`: size proxy / QC metric averaged over the patient's ROIs (all ROIs)
- `mean_loq`: size proxy / QC metric averaged over the patient's ROIs (all ROIs)
- `mean_gene_detection_rate`: size proxy / QC metric averaged over the patient's ROIs (all ROIs)
- `mean_log2_q3_submitted_nonzero`: size proxy / QC metric averaged over the patient's ROIs (all ROIs)
- `mean_raw_reads`: size proxy / QC metric averaged over the patient's ROIs (all ROIs)
- `mean_aligned_reads`: size proxy / QC metric averaged over the patient's ROIs (all ROIs)
- `mean_deduplicated_reads`: size proxy / QC metric averaged over the patient's ROIs (all ROIs)
- `Burns2025_FigS5A_macrophages_per_segment`: published macrophages per segment, mean of the two segments (digitised)

The patient-level table requested by the reviewer is `geomx_patient_level_values.csv` (30 rows = 5 patients x 2 tissues x 3 segment types; every score on every data version, ROI counts, QC status, size proxies and the published macrophage counts). Figure data for the revised spatial figure: `geomx_figure_data_scores_long.csv` with the panel map in `geomx_figure_data_manifest.csv`.
