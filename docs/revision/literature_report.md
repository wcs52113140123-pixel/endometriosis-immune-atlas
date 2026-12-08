# Literature, survey and donor clinical metadata: revision track report

Manuscript 2020897 (Frontiers in Immunology), revision. Report generated on 2026-12-04 by `scripts/revision/lit_14_write_report.py`, which reads every count, identifier and quotation from the tables listed in section 8; quotations are used only if the verbatim check against the source text passed. Nothing in `docs/ANALYSIS_PLAN_revision.md` or `data/interim/donor_metadata_revision.csv` was changed; discrepancies are listed for the lead to decide. The survey (section 4) is provisional because 42 of 109 full texts could not be obtained.

## Answers to the three questions

### (a) Are GSE214411 N5–N7 (GSM7277296–GSM7277298) women without endometriosis?

**The primary publication counts seven controls and calls them disease-free, and GEO lists exactly seven control-titled samples (N1–N7), so N5–N7 are the publication's controls. How the absence of endometriosis was established for any of the seven controls (laparoscopy or otherwise) could not be read: the Methods and Table S1 of the publication were not accessible.** Whether this meets Addendum A.2 ("the primary publication confirms that the women had no endometriosis") is for the lead to decide. Evidence:

1. Huang et al. 2023, Clin Exp Immunol 212(3):285–295 (PMID 36869723), abstract: "We profiled single-cell RNA transcriptomes of 138 057 endometrial cells from endometriosis patients ( n = 6) and control ( n = 7), respectively, using 10x Genomics platform."
2. Same article, summary: "We systematically revealed the eutopic endometrial single-cell transcriptome immune landscape in minimal/mild endometriosis and compared it with that of disease-free controls."
3. GEO GSE214411, current overall design: "Single-cell RNA sequence of 138, 057 endometrial cells from 6 endometriosis patients (3 samples from proliferative phase and 3 samples from secretory phase) and 7 control (3 samples from proliferative phase and 4 samples from secretory phase)." The series summary keeps the original wording: "We profiled the transcriptomes of 128, 243 endometrial cells from 6 infertile minimal/mild endometriosis patients and 4 controls."
4. GEO sample records of N5–N7 (submitted May 01 2023) carry only the fields age, cell type, tissue (ages: N5 30, N6 26, N7 24); no disease, stage or cycle-phase field.
5. Secondary sources do not settle the question. HECA (Marečková et al. 2024) lists EMS1, EMS2, EMS3, EMS4, EMS5, EMS6, N1, N2, N3, N4 but not N5, N6, N7. Sarsenova et al. 2024 analysed "including EuE from women with endometriosis (N = 3) and EuE from women without endometriosis (controls, N = 3) in the proliferative phase of menstrual cycle" without naming samples. With GEO phase labels the proliferative controls are N3, N4; with HECA's labels they are N2, N3, N4 (N2 is 'secretory' in GEO but 'Proliferative' in HECA), so their selection does not show whether any of N5–N7 was used.

If N5–N7 are admitted, P1 gains three GSE214411 controls for which only age is known; cycle phase, stage and hormone status are not available in any accessible source.

### (b) Are donor-level case/control labels available for GSE203191?

**Yes, but not from the GEO sample records.** The 11 GEO samples are 10x lanes, each pooling several subjects who were separated by genotype (Shih et al. 2022, BMC Med 20:315, PMID 36104692): "Five subjects were pooled together into a single 10X lane with at least one of each phenotype per run with a total of 8 runs for ME-tissue and 3 runs of whole ME." "Individuals were demultiplexed via Demuxlet [19] using genotypes taken from SNPs on the Illumina GSAv3 genotyping array, run on DNA prepared from neutrophils isolated from ME." The authors' series-level file `GSE203191_Shih_endo_meta_frame.tsv.gz` gives a subject ID and phenotype for every cell: 43,054 cells from 31 subjects — Control 8 subjects (14,327 cells); Diagnosed 11 subjects (11,924 cells); Symptomatic 12 subjects (16,803 cells). Lanes hold 1–6 subjects each in this file, and 3 lanes (MEtissue4, MEtissue6, MEtissue7) contain cells of a single subject, which differs from the stated design of five subjects per lane; the reason is not stated. The paper's counts (controls N = 9, endometriosis N = 11, symptomatic N = 13) are reproduced if the 2 subjects present in both preparations (Control, Symptomatic) are counted twice.

Group definitions: controls "Control subjects living in North America who self-reported no gynecologic history suggestive of a diagnosis of endometriosis (and the absence of polycystic ovarian syndrome, and pelvic inflammatory disease) were recruited mainly via social media and enrolled as “controls” (N = 9)."; cases "Women with histologically confirmed endometriosis (determined following excision laparoscopic surgery and documented in a pathology report without revised American Society for Reproductive Medicine (rASRM) staging/classification) were enrolled as “endometriosis” subjects (N = 11)." Controls were therefore not examined by laparoscopy, unlike the controls of GSE179640 and GSE266265, and cases have no rASRM stage. Per-subject age, hormone use and cycle day are not in the subject file. `data/interim/donor_metadata_revision.csv` currently treats the 11 lanes as donors; the 31 subject-level labels are in `results/tables/revision/gse203191_subject_labels.csv` and `data/interim/donor_clinical_revision.csv`.

### (c) How does GSE266265 define mild versus severe endometriosis?

**By revised ASRM stage: mild = stages I–II, severe = stages III–IV.** Duempelmann et al. 2026, Nat Commun (PMID 42161907): "Samples from different menstrual cycle phases were included, as were mild (rASRM stages I-II, mild-ENDO) and severe (rASRM stages III-IV, severe-ENDO) endometriosis cases (Fig. 1b)." and "Any donors taking exogenous hormones within 3 months before surgery were excluded". Of the 60 GEO donors, 15 are mild-ENDO, 20 severe-ENDO and 25 non-ENDO (Supplementary Data 1). The individual stage number is not published, only the group. All 60 are recorded with Hormonal treatment/IUD = False. Adenomyosis is recorded in 9 endometriosis donors and in no non-ENDO donor ("Donors without endometriosis but with adenomyosis were excluded."). Six donors carry the authors' minor exclusion flag (endometriosis: endometritis, endometrial polyp, endometrial intraepithelial neoplasm; non-ENDO: endometrial polyp, minor cervicitis, cervicitis).

Source inconsistency: sample73 (GSM8244074), a P1 control, is listed as 'non-ENDO' but with lesion type 'endometrioma' (Endometrioma = True) in Supplementary Data 1 (age 28, cycle phase proliferative); the authors used this donor in their DEG analysis (used_in_authors_DEG_analysis = True).

## 1. Findings that bear on the locked sample lists (for the lead)

1. **GSE213216 — four women without endometriosis are labelled as cases.** Fonseca et al. 2023: "From a cohort of 17 patients with endometriosis and 4 patients without endometriosis, 54 specimens were collected"; Supplementary Tables 1–2 identify them as Patient 3 (age 62), Patient 6 (age 58), Patient 12 (age 48), Patient 15 (age 52). `donor_metadata_revision.csv` lists all four as endometriosis. Their age is 55 (48-62) years (median, range) and 3 of the four were on hormonal treatment before surgery (Supplementary Table 2). None is in P1 or S2, but all are in the atlas rebuild, and GSM6574512 (pt6, eutopic) and GSM6574535 (pt12, eutopic) were in the submitted Table S1 under the endometriosis label. The atlas labels and the response letter need the correction.
2. **GSE203191 — GEO samples are multiplexed lanes, not donors** (answer b). Any donor-level use needs the authors' subject IDs; controls are self-reported.
3. **GSE266265 — sample73** is a P1 control recorded with an endometrioma in the authors' own table (answer c). Options: keep (as the authors did) or a sensitivity analysis without it.
4. **GSE214411 — phase labels disagree for N2** ('secretory' in GEO, 'Proliferative' in HECA), and N5–N7 have no phase in any accessible source; the P1 cycle-phase adjustment (S7) should state which label it uses.
5. **GSE179640 — hormone exposure is cohort-specific.** In P1, 8/9 GSE179640 cases and 2/3 controls were on hormonal treatment (Tan et al.: "The majority of the patients (in both control and endometriosis cohorts) were treated with similar hormonal treatments at the time of sample collection, and as detailed in Supplementary Table 1."), whereas no GSE214411 or GSE266265 donor was. In S2, 7/8 GSE179640 donors were on hormones, against none of the GSE213216 or GSE247695 donors. Hormone use is therefore confounded with cohort and should be named as a limitation; the dataset stratum in P1 absorbs it only partly.
6. **GSE263897 — the original authors removed 10 of 60 segments.** "Based on the limit of quantification, 10 segments were removed with a gene detection rate of lower than 10% (Figure 2A)." The segments are not identified in the paper; reading Figure 2A (colour blocks of the bars below 10% detection) gives 2 epithelium, 6 macrophages, 2 stroma segments removed. SP2 must reconstruct the exclusions from the stated rule; the macrophage contrast loses the most segments. He et al. 2026, the other published reanalysis, kept all segments under a different definition: "All 60 spatial segments passed the quality control (gene detection rate > 30%)."

## 2. References requested by the reviewers

All records were resolved in PubMed (E-utilities) and checked against Crossref (year, volume, pages, DOI). Relevance summaries were written from the abstracts and, where noted in `summary_basis`, the full text.

| Requested as | Role | Verified record | PMID / DOI | Crossref | Cited in submitted MS | Relevance |
|---|---|---|---|---|---|---|
| Berbic 2010 | selected | Berbic M et al. The role of Foxp3+ regulatory T-cells in endometriosis: a potential controlling mechanism for a complex, chronic immunological condition. Hum Reprod 2010;25:900-907 | 20150173 / 10.1093/humrep/deq020 | consistent | no | Immunohistochemistry of Foxp3+ cells in 127 eutopic endometrial samples and 59 peritoneal lesions: Foxp3+ cells stayed high in secretory-phase eutopic endometrium of women with endometriosis but fell in women without endometriosis (P < 0.001), and were found in the stroma of 18 of 59 lesions but not in surrounding or control peritoneum. Tissue-level (per-sample) evidence that the eutopic Treg difference is cycle-phase dependent and, if anything, an increase in cases. |
| Olkowska-Truchanowicz 2013 | selected | Olkowska-Truchanowicz J et al. CD4⁺ CD25⁺ FOXP3⁺ regulatory T cells in peripheral blood and peritoneal fluid of patients with endometriosis. Hum Reprod 2013;28:119-124 | 23019301 / 10.1093/humrep/des346 | year PubMed 2013 vs Crossref issued 2012-9-27 (online-first date) | no | Flow cytometry in 17 women with laparoscopically and histologically confirmed ovarian endometriosis and 15 laparoscopic controls: CD25high FOXP3+ Treg cells were decreased in peripheral blood and increased in peritoneal fluid of cases. Per-woman evidence of a compartment-specific (peritoneal, not systemic) Treg increase; endometrium was not studied. |
| Hanada 2018 | selected | Hanada T et al. Suppressive regulatory T cells and latent transforming growth factor-β-expressing macrophages are altered in the peritoneal fluid of patients with endometriosis. Reprod Biol Endocrinol 2018;16:9 | 29391020 / 10.1186/s12958-018-0325-2 | consistent | no | Flow cytometry of peripheral blood and peritoneal fluid from 28 women with endometriosis and 20 disease-free women: resting and effector (suppressive) Treg proportions were higher in peritoneal fluid of cases (P = 0.02 and P < 0.01) but not in blood, and CD11b+LAP+ macrophages were lower in peritoneal fluid (P < 0.01). Per-woman evidence that Treg and macrophage changes are local to the peritoneal cavity. |
| Bacci 2009 | selected | Bacci M et al. Macrophages are alternatively activated in patients with endometriosis and required for growth and vascularization of lesions in a mouse model of disease. Am J Pathol 2009;175:547-556 | 19574425 / 10.2353/ajpath.2009.081011 | consistent | no | Peritoneal and lesion macrophages from women with endometriosis, but not from women operated for leiomyomas, expressed alternative-activation markers (scavenger receptors CD163 and CD206), and macrophages in peritoneal fluid and lesions were equally polarised; in mice, macrophage depletion prevented lesion organisation and vascularisation and transferred alternatively activated macrophages enhanced lesion growth. Prior patient-level and mechanistic support for M2-like lesion macrophages. |
| Hogg 2021 | selected | Hogg C et al. Macrophages inhibit and enhance endometriosis depending on their origin. Proc Natl Acad Sci U S A 2021;118:e2013776118 | 33536334 / 10.1073/pnas.2013776118 | consistent | no | In a mouse model, lesion-resident macrophages derived from eutopic endometrium, large peritoneal macrophages and recruited monocytes; endometrial macrophages were 'pro-endometriosis' and monocyte-derived macrophages 'anti-endometriosis'. Implies that lesion-versus-eutopic macrophage expression differences can reflect a change in macrophage origin/composition, the purity caveat relevant to our GeoMx contrast; no per-patient human data. |
| Hogg 2021 | alternative candidate | Hogg C et al. Endometriosis-Associated Macrophages: Origin, Phenotype, and Function. Front Endocrinol (Lausanne) 2020;11:7 | 32038499 / 10.3389/fendo.2020.00007 | consistent | no | Review of the origin, phenotype and function of endometriosis-associated macrophages (tissue-resident versus recruited), arguing that macrophages of different origins play different roles in lesion growth, vascularisation, innervation and pain. |
| Mareckova 2024 | selected | Marečková M et al. An integrated single-cell reference atlas of the human endometrium. Nat Genet 2024;56:1925-1937 | 39198675 / 10.1038/s41588-024-01873-w | consistent | no | Human Endometrial Cell Atlas (HECA): 313,527 cells from 63 women with and without endometriosis plus a 312,246-nucleus single-nucleus dataset from 63 donors; after accounting for cycle phase and excluding donors on exogenous hormones, Milo differential abundance on the nuclei found lower decidualised stromal (dStromal mid) and higher uM1 macrophage abundance in cases. Larger than our integration in donors, the natural reference for cycle-phase assignment (S7), and an example of donor-aware composition testing in endometriosis. |
| Wang 2020 | selected | Wang W et al. Single-cell transcriptomic atlas of the human endometrium during the menstrual cycle. Nat Med 2020;26:1644-1653 | 32929266 / 10.1038/s41591-020-1040-z | consistent | no | Single-cell transcriptomic atlas of the human endometrium across the menstrual cycle (seven cell types, including a previously uncharacterised ciliated type, over four major phases), showing that the window of implantation opens with an abrupt epithelial transcriptomic activation. A cycle-phase reference for eutopic and control endometrium (S7); Duempelmann et al. 2026 used its phase markers. |
| Garcia-Alonso 2021 | selected | Garcia-Alonso L et al. Mapping the temporal and spatial dynamics of the human endometrium in vivo and in vitro. Nat Genet 2021;53:1698-1711 | 34857954 / 10.1038/s41588-021-00972-2 | consistent | no | Dense single-cell and spatial reference maps of the human uterus and of endometrial organoids, resolving epithelial lineage signalling (WNT, NOTCH) across the cycle and used to deconvolute bulk endometriotic-lesion data. A second cycle/cell-state reference for S7 and part of the atlas literature against which our integration size must be stated. |
| Squair 2021 | selected | Squair JW et al. Confronting false discoveries in single-cell differential expression. Nat Commun 2021;12:5692 | 34584091 / 10.1038/s41467-021-25960-2 | consistent | yes (ref. 19) | Shows that the relative performance of single-cell differential-expression methods depends on accounting for variation between biological replicates; methods that ignore it are biased and the most widely used ones can report hundreds of differentially expressed genes in the absence of biological differences (already cited as ref. 19). |
| Zimmerman 2021 | selected | Zimmerman KD et al. A practical solution to pseudoreplication bias in single-cell studies. Nat Commun 2021;12:738 | 33531494 / 10.1038/s41467-021-21038-1 | consistent | yes (ref. 18) | Cells from the same individual are pseudoreplicates; ignoring the hierarchical structure (including treating individual as a batch covariate) inflates type 1 error; proposes a GLMM with a random effect for individual and reports pseudobulk as conservative and underpowered relative to mixed models. |
| Zimmerman 2021 | alternative candidate | Zimmerman KD et al. Hierarchicell: an R-package for estimating power for tests of differential expression with single-cell data. BMC Genomics 2021;22:319 | 33932993 / 10.1186/s12864-021-07635-w | consistent | no | Hierarchicell: power for single-cell differential expression must be computed on the number of independent experimental units (individuals), not cells; without modelling within-sample correlation, power estimates are falsely inflated. Directly relevant to the donor-scale power analysis (S6). |
| Crowell 2020 | selected | Crowell HL et al. muscat detects subpopulation-specific state transitions from multi-sample multi-condition single-cell transcriptomics data. Nat Commun 2020;11:6077 | 33257685 / 10.1038/s41467-020-19894-4 | consistent | no | Defines sample-level 'differential state' analysis for multi-sample, multi-condition scRNA-seq, compares cell-level mixed models with pseudobulk aggregation in a simulation that mimics multi-sample data, and provides the muscat package for sample-level inference (used by Duempelmann et al. 2026). |
| Junttila 2022 | selected | Junttila S et al. Benchmarking methods for detecting differential states between conditions from multi-subject single-cell RNA-seq data. Brief Bioinform 2022;23:bbac286 | 35880426 / 10.1093/bib/bbac286 | consistent | no | Benchmark of 18 differential-state methods on multi-subject scRNA-seq: pseudobulk methods performed best; pseudobulk and mixed models with subject as a random effect beat naive single-cell methods, which had higher sensitivity but many false positives, and adding subject as a latent variable did not fix the naive methods. |
| Murphy & Skene 2022 | selected | Murphy AE et al. A balanced measure shows superior performance of pseudobulk methods in single-cell RNA-sequencing analysis. Nat Commun 2022;13:7851 | 36550119 / 10.1038/s41467-022-35519-4 | consistent | no | Matters Arising re-running Zimmerman et al.'s simulation with a balanced metric (Matthews correlation coefficient) and ROC at fixed type 1 error: pseudobulk (especially mean aggregation) outperformed mixed models, and pseudoreplication models performed worse as the number of cells per individual grew. |
| Burns 2025 | source of GSE263897 (read in full; see report section 3) | Burns GW et al. Spatial transcriptomic analysis identifies epithelium-macrophage crosstalk in endometriotic lesions. iScience 2025;28:111790 | 39935459 / 10.1016/j.isci.2025.111790 | consistent | yes (ref. 48) | Patient-matched GeoMx profiling of superficial peritoneal lesions and secretory-phase eutopic endometrium from five women: 10 of 60 segments removed at a 10% gene-detection threshold, limma with patient as covariate found 148 DEGs in lesion macrophages (35 up, 113 down) with inflammatory hallmark sets increased, no change in macrophage number or distance to epithelium, and a 3.70-fold increase in CellChat epithelium-to-macrophage signalling, from which the authors propose a C3-driven pro-repair phenotype. |

Ambiguous requests: 'Hogg 2021' and 'Zimmerman 2021' each match two records; the selected record is the one on the reviewers' topic and the other is listed as an alternative. 'Squair 2021' also matches Nat Protoc 2021;16:3836-3873 (PMID 34172974), which is not on topic.

## 3. Burns et al. 2025 (iScience 28:111790; source of GSE263897)

### 3.1 What the authors did and reported (verbatim; `burns2025_extracted_facts.csv`)

- *cohort*: "Superficial peritoneal lesions and eutopic uterine tissue were collected from women in the secretory phase of the menstrual cycle."
- *cohort*: "Matched lesion and eutopic tissues from five women ( n = 10) were selected based on the histological presence of endometrial gland-like structures in lesions confirmed by trichrome staining ( Figure 1 )."
- *cohort*: "Duplicate ROI were collected for each tissue and stroma, epithelium, and macrophages were segmented from each for a total of 20 ROI and 60 segments."
- *QC*: "Each AOI, or segment, was assessed for sequencing and tissue quality using the following parameters: minSegmentReads = 1000, percentTrimmed = 80, percentStitched = 80, percentAligned = 75, percentSaturation = 40, minNegativeCount = 1, maxNTCCount = 9000, minNuclei = 20, minArea = 1000."
- *QC*: "The limit of quantification (LOQ) was determined per segment based on the distribution of negative control probes and set at two geometric standard deviations above the geometric mean with a minimum value of two."
- *QC*: "Segments with a gene detection rate less than 10% were filtered before removing genes detected in less than 10% of segments."
- *exclusions*: "Based on the limit of quantification, 10 segments were removed with a gene detection rate of lower than 10% (Figure 2A)."
- *exclusions*: "Read counts were normalized for the remaining 50 segments using the quartile 3 (Q3) method."
- *exclusions*: "Next, genes detected in less than 10% of segments were removed leaving 7,945 genes (Figure 2C)."
- *statistics*: "A linear model was fit for each gene with lmFit before an empirical Bayes test was completed using patient as a covariate."
- *macrophages*: "Differential expression analysis found 148 DEG with 35 increased and 113 decreased in the lesion macrophages (Figure 5B)."
- *macrophages*: "The seven increased terms were associated with inflammation and included TNFα signaling via NF-κB, inflammatory response, allograft rejection, and IL2 STAT5 signaling."
- *macrophages*: "Neither macrophage number nor proximity to the epithelium was altered in lesions compared to eutopic endometrium ( Figure S5 )."
- *macrophages*: "Particularly striking was a 3.70-fold increase in epithelium-to-macrophage signaling in lesions compared to eutopic endometrium."
- *macrophages*: "The differences in macrophage gene expression are likely attributable to the presence of peritoneal and monocyte-derived macrophages in lesions, as opposed to the tissue-resident macrophages found in the eutopic endometrium."
- *macrophages*: "We propose that the superficial endometriotic lesion epithelium orchestrates inflammatory signaling and promotes a pro-repair phenotype in macrophages, providing a new role for complement 3 in lesion pathobiology."
- *macrophages*: "This provides a mechanism by which C3 activation from the superficial peritoneal endometriotic lesion epithelium promotes the pro-lesion macrophage phenotype described as pro-repair, tumor-associated, or M2 which contributes to tissue remodeling including neovascularization and fibrosis."
- *patient effect*: "PC analysis further indicated that patient-specific factors, rather than tissue type, primarily drive gene expression differences."
- *limitations*: "The absence of healthy control endometrium and the unknown duration of symptom onset are notable considerations, particularly for understanding early disease initiation."
- *limitations*: "Limited clinical information, including hormonal therapy details, may further influence the interpretation of gene expression profiles."

### 3.2 Segments removed by the authors (reading of Figure 2A; not a reported value)

| Gene detection bin | Printed bar total | Segment type | Segments (pixel estimate) | Segments (rounded) | Removed by authors |
|---|---|---|---|---|---|
| 1-5% | 6 | Epithelium | 0.97 | 1 | True |
| 1-5% | 6 | Macrophages | 4.06 | 4 | True |
| 1-5% | 6 | Stroma | 0.97 | 1 | True |
| 5-10% | 4 | Epithelium | 1.0 | 1 | True |
| 5-10% | 4 | Macrophages | 2.0 | 2 | True |
| 5-10% | 4 | Stroma | 1.0 | 1 | True |
| 10-15% | 19 | Epithelium | 7.1 | 7 | False |
| 10-15% | 19 | Macrophages | 5.95 | 6 | False |
| 10-15% | 19 | Stroma | 5.95 | 6 | False |
| >15% | 31 | Epithelium | 10.98 | 11 | False |
| >15% | 31 | Macrophages | 7.89 | 8 | False |
| >15% | 31 | Stroma | 12.13 | 12 | False |

Removed (bins below 10%): Epithelium 2, Macrophages 6, Stroma 2; retained: Epithelium 18, Macrophages 14, Stroma 18. The rounded block heights sum to the printed bar totals; segment identities are not published and the supplementary tables could not be downloaded.

### 3.3 What our reanalysis adds beyond Burns et al.

Burns et al. already reported that lesion macrophages differ from eutopic macrophages (segment-level limma with patient as a covariate, hallmark GSEA, CellChat) and proposed a complement-3-driven pro-repair phenotype, which they relate in the Discussion to the M2 phenotype: "This provides a mechanism by which C3 activation from the superficial peritoneal endometriotic lesion epithelium promotes the pro-lesion macrophage phenotype described as pro-repair, tumor-associated, or M2 which contributes to tissue remodeling including neovascularization and fibrosis." The article body mentions none of CD163, MRC1 or CD206 (counts 0, 0, 0), and contains no purity adjustment, deconvolution or random-gene-set comparison (counts 0, 0, 0). The increment the revision can claim is therefore not the existence of a lesion macrophage difference but a test of one pre-specified M2/immunosuppression hypothesis with the patient as the unit: (i) ROIs averaged per patient and an exact paired test across the five women (SP1), (ii) the authors' own LOQ and segment exclusions reproduced as a sensitivity analysis (SP2), (iii) adjustment for pan-myeloid content and contamination scores (SP3, SP7), which address the alternative the authors themselves raise — "The differences in macrophage gene expression are likely attributable to the presence of peritoneal and monocyte-derived macrophages in lesions, as opposed to the tissue-resident macrophages found in the eutopic endometrium." — (iv) an expression-matched competitive null (SP4), and (v) the single-cell M2 programme scored identically (SP5), linking the spatial contrast to the patient-level single-cell results. Our result should be written as supporting or qualifying Burns et al.'s pro-repair interpretation. If SP3 or SP4 does not reach the plan's threshold, the shift should be described as consistent with higher macrophage content or a change in macrophage origin, which is what Burns et al. and the mouse data of Hogg et al. 2021 would also predict. The authors' own limitations (no healthy control endometrium, limited hormonal information) apply equally to our reanalysis.

### 3.4 Other published reanalysis of GSE263897

He et al. 2026 (BMC Womens Health; PMID 42010552) integrated GSE179640 with the same GeoMx data: "We performed an integrative analysis of published single-cell RNA sequencing (n = 81,676 cells) from control endometrium (Ctrl), eutopic endometrium (EuE), peritoneal endometriosis (EcP), and ovarian endometriosis (EcO), and spatial transcriptomic (n = 60 segments) data from Ecp and match EuE." Their unit was the segment: "For spatial transcriptomic analyses, all 60 quality-controlled segments from three slides (Slide_1:24 segments, Slide_3:24 segments, and Slide_4:12 segments) were included, comprising 30 EcP segments and 30 EuE segments." "Gene-gene correlations were calculated using Spearman’s method on log-normalized expression values across all spatial segments." A search of Europe PMC for further reuse of GSE263897 could not be run (service errors), so other reanalyses may exist.

## 4. Survey: statistical unit in endometriosis single-cell studies

### 4.1 Protocol

PubMed was searched through NCBI E-utilities on 2026-12-04 with three strings (`survey_search_log.csv`):

- S1_tiab (216 records): `(endometriosis[tiab] OR endometrioma[tiab] OR endometriomas[tiab] OR endometriotic[tiab] OR endometriosis[mh]) AND ("single-cell"[tiab] OR "single cell"[tiab] OR "single-nucleus"[tiab] OR "single nucleus"[tiab] OR "single-nuclei"[tiab] OR "single nuclei"[tiab] OR scRNA-seq[tiab] OR snRNA-seq[tiab] OR scRNAseq[tiab] OR snRNAseq[tiab] OR scRNA[tiab] OR snRNA[tiab])`
- S2_mesh (62 records): `(endometriosis[tiab] OR endometrioma[tiab] OR endometriomas[tiab] OR endometriotic[tiab] OR endometriosis[mh]) AND ("Single-Cell Analysis"[mh] OR "Single-Cell Gene Expression Analysis"[mh])`
- S3_allfields (250 records): `(endometriosis OR endometrioma OR endometriomas OR endometriotic) AND ("single-cell" OR "single cell" OR "single-nucleus" OR "single nucleus" OR "single-nuclei" OR "single nuclei" OR scRNA OR snRNA OR scRNA-seq OR snRNA-seq OR scRNAseq OR snRNAseq)`

The union gave 250 records. Criteria were fixed before screening: I1 original research article (not review, preprint, protocol or comment); I2 human single-cell or single-nucleus RNA-seq of eutopic endometrium, lesions, menstrual effluent, peritoneal fluid or blood (new or public data); I3 a comparison between endometriosis-defined groups (case vs control, lesion vs eutopic, subtype, stage or treatment) made with the single-cell data. Titles and abstracts were screened by a language model (decisions: 52 include, 42 uncertain, 156 exclude) and reviewed by the analyst (19 overrides, reasons in `survey_screening.csv`; final 51 include, 58 uncertain, 141 exclude). Included and uncertain records were sought in full text (PubMed Central XML). For each article the model extracted the data origin, the comparisons, the statistical unit and test for composition and for expression state, and the exact sentence supporting each; every sentence was then checked programmatically against the article text and every classification of an included study was reviewed by the analyst (34 rows changed; reasons in column `analyst_override`). All 42 composition sentences and 44 state sentences of included studies were found verbatim.

### 4.2 Flow

| Step | n |
|---|---|
| records identified (PubMed, 3 strings, union) | 250 |
| excluded at title/abstract | 141 |
| sought for full-text review | 109 |
| full text not accessible | 42 |
| excluded from abstract at full-text stage (material) | 1 |
| full text assessed | 66 |
| excluded at full text | 18 |
| included | 48 |
| included, new single-cell data | 20 |
| included, public data only | 28 |

Full-text exclusions:

| Reason | n | PMIDs |
|---|---|---|
| I3: single-cell data not used for any comparison between endometriosis-defined groups | 14 | 35069565;36547083;37860112;38115253;38370978;38850428;39587559;41127572;42040898;42064072;42141251;42196513;42713565;42978900 |
| I2: material outside the pre-specified list (follicular fluid / oocytes) | 2 | 40693455;42411754 |
| I2: no single-cell or single-nucleus RNA-seq data analysed | 1 | 42745853 |
| I2: single-cell data not from endometriosis-related material (Asherman syndrome organoids) | 1 | 41462508 |
| I3: endometrioma used only as a comparator along an ovarian clear-cell carcinoma series | 1 | 40764744 |

### 4.3 Results

| Comparison | Category | All included (n = 48) | New data (n = 20) | Public data only (n = 28) |
|---|---|---|---|---|
| composition | not tested, unit unclear | 16 | 5 | 11 |
| composition | not tested, pooled-cell proportions described | 10 | 4 | 6 |
| composition | no composition comparison (state only) | 6 | 2 | 4 |
| composition | not tested, per-sample values shown | 6 | 3 | 3 |
| composition | tested, sample/donor as unit | 5 | 3 | 2 |
| composition | tested, cells pooled | 3 | 2 | 1 |
| composition | tested, cell-level model (donor term not stated) | 1 | 1 | 0 |
| composition | tested, unit unclear | 1 | 0 | 1 |
| state | cells pooled | 24 | 11 | 13 |
| state | unclear | 12 | 4 | 8 |
| state | pseudobulk / donor level | 6 | 2 | 4 |
| state | no state comparison | 4 | 1 | 3 |
| state | mixed model with donor effect | 2 | 2 | 0 |

Per-donor values shown in a figure or table: yes 8, no 33, unclear 7 (of 48).

Studies that tested composition:

| First author | Year | PMID | Data | Category | Test |
|---|---|---|---|---|---|
| Shih AJ | 2022 | 36104692 | new_sc_data | tested, cell-level model (donor term not stated) | MASC (mixed-effects modeling of associations of single cells), with technical covariates (10X library batch, sample preparation, nUMI per cell, % mitochondrial reads, cell cycle phase) |
| Fonseca MAS | 2023 | 36624343 | new_sc_data | tested, cells pooled | chi-squared test on pooled cell counts across tissue classes; also chi-squared residuals for endothelial cluster frequencies by ARID1A status |
| Sarsenova M | 2024 | 39169201 | both | tested, cells pooled | two-sided Fisher's exact test on cell counts (pooled across donors per group) |
| He F | 2026 | 42010552 | public_sc_data | tested, cells pooled | Two-proportion z-test / proportion test on pooled cell counts (e.g. for CCL19+ cell proportions, immune cell proportions); supplemented by per-patient descriptive range/mean±SD (no formal per-donor statistical test reported for most composition comparisons) |
| Marečková M | 2024 | 39198675 | both | tested, sample/donor as unit | Milo (RMilo) differential cell abundance test (neighborhood-based, k-NN graph with sample/donor as replicate unit) applied to snRNA-seq dataset; also used for proliferative vs secretory comparison in scRNA-seq |
| Duempelmann L | 2026 | 42161907 | new_sc_data | tested, sample/donor as unit | two-tailed Student's t-test, adjusted for multiple testing (Benjamini-Hochberg), on sample-wise cell-type frequencies |
| Leap K | 2026 | 42381032 | new_sc_data | tested, sample/donor as unit | edgeR (negative binomial GLM on cell counts), propeller (speckle, arcsin-sqrt proportions + moderated t-test across samples), Milo/miloR (neighborhood differential abundance), MASC (cell-level mixed model with donor or batch random effect) |
| Li W | 2026 | 43061089 | public_sc_data | tested, sample/donor as unit | test not named; P values reported for specimen-level fractions (Fig. 1H) |
| Min J | 2026 | 43087839 | public_sc_data | tested, sample/donor as unit | Kruskal-Wallis test on sample-level macrophage/high-score fraction and PainScore1 across 5 disease groups; Spearman correlation between macrophage fraction and PainScore1 at sample and patient level |
| Du J | 2025 | 41150779 | public_sc_data | tested, unit unclear | Wilcoxon test |

Studies whose expression-state comparison used donors (pseudobulk or a donor random effect):

| First author | Year | PMID | Data | Category | Method |
|---|---|---|---|---|---|
| Sarsenova M | 2024 | 39169201 | both | pseudobulk / donor level | Pseudobulk DESeq2 (samples as replicates, 4 per group) |
| Andrieu T | 2024 | 39684780 | new_sc_data | pseudobulk / donor level | muscat pseudobulk DGE (sum of counts per patient and cell type) |
| Schafir A | 2025 | 41301684 | public_sc_data | pseudobulk / donor level | GSEA on average per-sample expression per cell type (Comparative Markers Selection-style differential expression, FC>2, FDR<0.01) |
| He F | 2026 | 42010552 | public_sc_data | pseudobulk / donor level | Welch's t-test with Benjamini-Hochberg correction on cell-level log-normalized expression (exploratory, cell-level); DESeq2 on patient-level pseudo-bulk aggregated counts (confirmatory, donor-level) for pairwise group comparisons |
| Duempelmann L | 2026 | 42161907 | new_sc_data | mixed model with donor effect | Muscat (pseudobulk/cell-level mixed model framework with 10x capture batch as covariate) for DEG analysis; CellChat permutation test for ligand-receptor interactions |
| Leap K | 2026 | 42381032 | new_sc_data | mixed model with donor effect | NEBULA (negative binomial mixed model with donor-level random/overdispersion terms, REML, NBLMM) |
| Yang J | 2026 | 42731417 | public_sc_data | pseudobulk / donor level | Spearman correlation (rho) on myeloid library-level program scores; library summaries used as independent unit for single-cell between-context comparisons |
| Min J | 2026 | 43087839 | public_sc_data | pseudobulk / donor level | DESeq2 on pseudobulk profiles aggregated per biopsy (n=31), contrast high-score vs low-score macrophages; also cell-level Wilcoxon (FindMarkers) reported descriptively |

### 4.4 What the survey supports

The submitted Introduction states: "In almost all published comparisons, cells from all donors of a group are pooled and the resulting cell-level distributions are compared between cases and controls." The Abstract states: "Because almost all of these comparisons pool cells across donors, and public data hold far more cases than controls, we asked which alteration survives when the patient rather than the cell is the unit of replication."

This is not supported as written. Of the 42 included studies that compared composition, 32 reported differences without any statistical test and 10 tested them; among the tested, 4 used cells as the unit and 5 used samples or donors. For expression state, 24 of 44 studies treated cells as replicates, 8 used pseudobulk or a donor random effect, and 12 did not state the unit. Wording the survey does support, for example: *"In a structured PubMed survey (2026-12-04), 32 of 42 endometriosis single-cell studies that compared cell-type composition reported differences without a statistical test, and 24 of 44 that compared expression treated cells as replicates."* 42 of the 48 included studies were published in 2024 or later, so the survey cannot show a trend over time.

### 4.5 Limitations of the survey

- Full text was not accessible for 42 of 109 records sought: 20 included at screening (1 new and public data, 13 new single-cell data, 5 public data only, 1 origin unclear, by the screening model's reading of the abstract) and 22 uncertain. These are listed as 'not assessable' and are not counted; a regular-expression screen of their abstracts found a sentence reporting a composition difference in 29 of them (`survey_not_assessable_summary.csv`).
- PubMed only; Embase, Web of Science and preprint servers were not searched; Europe PMC was unavailable.
- Screening and extraction were model-assisted; the analyst reviewed every included study, but a second independent human reviewer was not available.
- 'Unclear' categories are frequent; they mean that the article does not say how proportions or tests were computed, not that cells were pooled.

## 5. Donor clinical metadata (`data/interim/donor_clinical_revision.csv`)

| Dataset | Donors | Matched to sample list | Status from publication | Age | rASRM stage or group | Lesion type/site | Cycle phase | Hormones | Source |
|---|---|---|---|---|---|---|---|---|---|
| GSE179640 | 23 | 23/23 | 23 | 23 | 23 | 14 | 23 | 23 | Tan et al. 2022 Nat Cell Biol, Supplementary Tables 1-2; PID from GEO file names |
| GSE203191 | 31 | 0/31 | 31 | 0 | 0 | 0 | 31 | 0 | Shih et al. 2022 BMC Med (Methods, Table 1); per-cell table GSE203191_Shih_endo_meta_frame.tsv.gz on GEO |
| GSE213216 | 23 | 23/23 | 21 | 21 | 16 | 17 | 16 | 21 | Fonseca et al. 2023 Nat Genet, Supplementary Tables 1-2; GEO only (sorted-cell library; not in Supplementary Tables 1-2) |
| GSE214411 | 13 | 13/13 | 0 | 13 | 10 | 0 | 10 | 10 | GEO GSE214411 sample records; HECA (Marečková et al. 2024) Supplementary Table 1 for GSM6605431-40 |
| GSE247695 | 4 | 4/4 | 4 | 0 | 0 | 4 | 4 | 4 | Sarsenova et al. 2024 Commun Biol, Methods 'Patient selection and sample processing' |
| GSE263897 | 5 | 5/5 | 5 | 5 | 0 | 5 | 5 | 0 | Burns et al. 2025 iScience, Table 1 |
| GSE266265 | 60 | 60/60 | 60 | 60 | 60 | 35 | 60 | 60 | Duempelmann et al. 2026 Nat Commun, Supplementary Data 1 |

Counts are donors with a non-empty field. 'Matched to sample list' counts donor IDs found in `donor_metadata_revision.csv` or `donor_metadata_geomx.csv`; GSE203191 subjects cannot match because the sample list holds lanes. Summary by cohort: `donor_clinical_summary_by_cohort.csv`; P1/S2 donors: `donor_clinical_P1_S2_profile.csv`.

- GSE179640 (Tan et al. 2022): rASRM stage 4 in 13, stage 3 in 2, stage 2 in 1 of 16 cases; controls had "visual inspection of absence of endometriosis (via laparoscopy with expert surgical evaluation of endometriosis absence)". Age 33 (26-45) (cases) and 36 (22-42) (controls), median (range). Cycle phase is a pathologist's description, often 'inactive' or 'exogenous hormonal effect'.
- GSE213216 (Fonseca et al. 2023): 17 endometriosis donors (stage 4: 6, stage 3: 3, stage 2: 5, stage 1: 2), 4 without; lesion type, site and pathology per specimen; phase from days since last menstrual period.
- GSE214411 (Huang et al. 2023): ages and r-AFS-derived stage from HECA Supplementary Table 1 (secondary; the original Table S1 was not accessible); EMS1 stage 2, EMS2–EMS6 stage 1; no hormones for at least three months for the ten HECA donors.
- GSE247695 (Sarsenova et al. 2024): group-level only — "All women were in their follicular phase of the menstrual cycle (days 7–11), 33 ± 6.4 years old (mean ± standard deviation), with normal body mass index of 21 ± 1.8 kg/m2 and had not received any hormonal treatments for at least 3 months prior to the time of laparoscopy."; "According to the revised American Society for Reproductive Medicine classification system71, three women had minimal-mild endometriosis and one woman had moderate-severe endometriosis." Stage per donor is not given.
- GSE266265 (Duempelmann et al. 2026): per-donor group, lesion types, cycle day, serum progesterone, histology, hormones and the authors' analysis flags; age 37 (22-44) (cases) and 34 (25-43) (controls).
- GSE203191 (Shih et al. 2022): subject phenotype only (answer b).
- GSE263897 (Burns et al. 2025): age 44 (36-49), secretory phase, indication for surgery; no stage or hormone data. Added beyond the six requested cohorts.

## 6. Deviations from the task as specified

1. Survey full texts: 42 of 109 could not be obtained (no PubMed Central XML; publisher pages and PMC web pages require a browser check; Europe PMC returned server errors). Survey counts are provisional and cover only the assessable studies.
2. Screening and extraction used a language model with programmatic quotation checks and analyst review; the abstract screen of the inaccessible records used regular expressions because the model budget of this task was exhausted.
3. Huang et al. 2023 (GSE214411): only the abstract and front matter were accessible; per-donor age and stage come from HECA's curated table, and question (a) is answered from the abstract, summary and GEO.
4. Burns et al. 2025: the supplementary tables and Figures S2 and S5 (segment areas, macrophage counts) were not obtained; the composition of the 10 removed segments is a reading of Figure 2A.
5. GSE263897 was added to the clinical table (an addition to the six requested cohorts).
6. Shih et al. 2022 (GSE203191): per-subject age, hormone use and cycle day are not available; only phenotype.

## 7. Open issues for the lead

1. Decide N5–N7 under Addendum A.2 using answer (a).
2. Correct the GSE213216 status of patients 3, 6, 12 and 15 in the atlas labels, Table S1 and the response letter.
3. Decide whether GSE203191 enters any donor-level analysis with the subject labels (controls self-reported).
4. Decide how to handle sample73 (GSE266265) in P1.
5. Spatial track: reconstruct the 10 segments removed by Burns et al. (expected types in section 3.2) for SP2.
6. Replace the 'almost all' sentences in the Abstract and Introduction with survey-based wording (section 4.4).
7. If institutional access is available, obtain Huang et al. 2023 Methods/Table S1 to confirm how controls were defined, and the remaining full texts to complete the survey.

## 8. Files

- `docs/revision/literature_verified.csv` — verified bibliography and relevance summaries
- `docs/revision/survey_statistical_unit.csv` — survey records with classifications and supporting sentences
- `data/interim/donor_clinical_revision.csv` — per-donor clinical metadata with sources
- `results/tables/revision/survey_search_log.csv` — search strings, date, counts
- `results/tables/revision/survey_screening.csv` — title/abstract decisions and overrides
- `results/tables/revision/survey_flow.csv` — flow counts
- `results/tables/revision/survey_counts_by_category.csv` — category counts
- `results/tables/revision/survey_fulltext_exclusions.csv` — full-text exclusion reasons
- `results/tables/revision/survey_not_assessable_summary.csv` — records without full text
- `results/tables/revision/burns2025_extracted_facts.csv` — verbatim statements from Burns et al. 2025
- `results/tables/revision/burns2025_term_counts.csv` — term counts in Burns et al. 2025
- `results/tables/revision/burns2025_fig2A_segment_types.csv` — Figure 2A reading
- `results/tables/revision/he2026_geomx_statements.csv` — verbatim statements from He et al. 2026
- `results/tables/revision/gse203191_subject_labels.csv` — GSE203191 subject labels
- `results/tables/revision/gse203191_lane_by_phenotype.csv` — GSE203191 lanes by phenotype
- `results/tables/revision/donor_clinical_status_discrepancies.csv` — donor status disagreements
- `results/tables/revision/donor_clinical_crosschecks.csv` — sample-level checks against the sample list
- `results/tables/revision/donor_clinical_quote_check.csv` — verbatim check of clinical quotations
- `results/tables/revision/donor_clinical_summary_by_cohort.csv` — clinical summary by cohort
- `results/tables/revision/donor_clinical_P1_S2_profile.csv` — clinical profile of P1 and S2 donors
- `results/tables/revision/lit_geo_sample_characteristics.csv` — GEO sample characteristics

Scripts: `scripts/revision/litlib.py`, `lit_01` … `lit_14` (run in order from the repository root; lit_05 and lit_07 call a language model and are not needed to regenerate the tables from the saved outputs).
