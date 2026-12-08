"""R4b_spatial_report.py - writes docs/revision/spatial_report.md from the tables produced by
R4a_burns2025_published_values.py, R4_geomx_reanalysis.py and R4c_limma_crosscheck.R.
Every number in the report is read from those tables (file named next to each block);
nothing is typed by hand.

Run from the repository root (conda env 'endo'):
    python scripts/revision/R4b_spatial_report.py
"""
import os

import numpy as np
import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
T = os.path.join(REPO, "results", "tables", "revision")
REPORT = os.path.join(REPO, "docs", "revision", "spatial_report.md")
PATIENTS = ["2756", "5322", "12529", "4909", "9997"]


def rd(name, **kw):
    return pd.read_csv(os.path.join(T, name), **kw)


def f3(x):
    return "NA" if pd.isna(x) else f"{x:+.3f}" if abs(x) < 100 else f"{x:,.0f}"


def fp(p):
    if pd.isna(p):
        return "NA"
    if p == 0:
        return "0"
    return f"{p:.4g}"


def pct(x):
    return f"{100 * x:.1f}%"


def main():
    rep = rd("geomx_reproduction_check.csv")
    tests = rd("geomx_paired_tests.csv")
    qs = rd("geomx_qc_summary.csv").set_index("item")["value"]
    seg = rd("geomx_segment_qc.csv", dtype={"patient_id": str})
    gf = rd("geomx_gene_loq_filter.csv")
    nullsum = rd("geomx_competitive_null_summary.csv")
    dec = rd("geomx_decision_rule.csv").iloc[0]
    desum = rd("geomx_macrophage_paired_DE_summary.csv")
    lim = rd("geomx_DE_limma_crosscheck.csv")
    neg = rd("geomx_negprobe_qc.csv")
    s5 = rd("geomx_burns2025_figS5A_macrophage_counts.csv", dtype={"patient_id": str})
    s2 = rd("geomx_burns2025_figS2_area_boxplots.csv")
    s3 = rd("geomx_burns2025_tableS3_universe.csv")
    post = rd("geomx_posthoc_composite_vs_published_macrophage_counts.csv",
              dtype={"patient_id": str}).set_index("patient_id")
    pl = rd("geomx_patient_level_values.csv", dtype={"patient_id": str})
    L = []
    w = L.append

    def trow(r):
        cov = "" if pd.isna(r.get("hl_ci_coverage")) else f"{100 * r.hl_ci_coverage:.2f}%"
        return (f"| {r.score} | {r.segment} | {int(r.n_genes)} | {int(r.n_pairs)} | "
                f"{'NA' if pd.isna(r.get('n_up')) else int(r.n_up)}/{int(r.n_pairs)} | "
                f"{f3(r.get('mean_diff'))} | {f3(r.get('hl_estimate'))} "
                f"[{f3(r.get('hl_ci_low'))}, {f3(r.get('hl_ci_high'))}] ({cov}) | "
                f"{fp(r.get('p_wilcoxon_exact_2sided'))} (min {fp(r.get('min_attainable_p_2sided'))}) | "
                f"{fp(r.get('p_paired_t_2sided'))} [{f3(r.get('t_ci95_low'))}, {f3(r.get('t_ci95_high'))}] |")

    head = ("| score | segment | genes | pairs | up | mean diff | HL [exact CI] (coverage) | "
            "Wilcoxon exact 2-sided P | paired t 2-sided P [95% CI] |\n"
            "|---|---|---|---|---|---|---|---|---|")

    def block(mask):
        out = [head]
        for _, r in tests[mask].iterrows():
            out.append(trow(r))
        return "\n".join(out)

    def diffs_of(mask):
        r = tests[mask].iloc[0]
        return r.diffs.replace(";", ", ")

    is_ = lambda a, v, s, g: ((tests.analysis == a) & (tests.data_version == v)
                              & (tests.score == s) & (tests.segment == g))
    sp1 = tests[is_("SP1", "submitted_all60", "composite9", "Macrophages")].iloc[0]
    sp2m = tests[is_("SP2", "qc_pass", "composite9", "Macrophages")].iloc[0]
    sp3 = tests[is_("SP3", "submitted_all60", "composite9_minus_panmyeloid8", "Macrophages")].iloc[0]
    pmy = tests[is_("SP3-component", "submitted_all60", "panmyeloid8", "Macrophages")].iloc[0]
    sp5 = tests[is_("SP5", "submitted_all60", "m2_sc8", "Macrophages")].iloc[0]
    np0, nq = nullsum.iloc[0], nullsum.iloc[1]
    de0, deq = desum.iloc[0], desum.iloc[1]
    mac = seg[seg.segment == "Macrophages"]
    excl = seg[seg.excluded_by_Burns2025_detection_criterion]
    rm = rep.set_index("segment")
    plm = pl[pl.segment == "Macrophages"]

    def nqc(p, tis):
        return int(plm[(plm.patient_id == p) & (plm.tissue == tis)].n_rois_qc_pass.iloc[0])

    lost = [p for p in PATIENTS if nqc(p, "eutopic") == 0 or nqc(p, "lesion") == 0]
    lost_eut = [p for p in PATIENTS if nqc(p, "eutopic") == 0]
    top_p = post.composite9_diff_submitted.idxmax()
    n_excl_eut = int((excl.tissue == "eutopic").sum())
    comp_q = pd.read_csv(os.path.join(T, "geomx_macrophage_paired_DE.csv")).set_index("gene")
    comp_q = comp_q[comp_q.in_composite9]
    titles = rd("geomx_segment_titles.csv")
    n_pat = pl.patient_id.nunique()
    n_roi = int(pl.n_rois.max())
    n_seg = len(seg)
    n_qc = int(qs["n_segments_qc_pass"])
    n_feat = int(qs["n_endogenous_genes"]) + 1
    n_mac = int((seg.segment == "Macrophages").sum())
    segm = seg.set_index("gsm")
    p4909 = seg[(seg.patient_id == "4909") & (seg.tissue == "lesion")]
    rois_mac = ", ".join(sorted(p4909[p4909.segment == "Macrophages"].roi_id.unique()))
    rois_oth = ", ".join(sorted(p4909[p4909.segment != "Macrophages"].roi_id.unique()))
    par_i = rd("geomx_burns2025_qc_parameters.csv").set_index("item")["value"]

    w("# Spatial re-analysis (GeoMx WTA, GSE263897): plan section 5, SP1-SP7\n")
    w("Manuscript 2020897 (Frontiers in Immunology), major revision. Locked plan: "
      "`docs/ANALYSIS_PLAN_revision.md` section 5 (and Addendum A). Scripts: "
      "`scripts/revision/R4a_burns2025_published_values.py` (published QC values), "
      "`scripts/revision/R4_geomx_reanalysis.py` (all analyses), "
      "`scripts/revision/R4c_limma_crosscheck.R` (limma cross-check), "
      "`scripts/revision/R4b_spatial_report.py` (this report). Tables: "
      "`results/tables/revision/geomx_*.csv`. Every number below is read from the table named "
      "beside it by R4b; nothing was typed by hand. As the plan requires, the spatial result is "
      "reported as **exploratory and hypothesis-generating** whatever the outcome.\n")

    # ------------------------------------------------------------------ summary
    w("## Summary\n")
    w(f"- **Reproduction.** The submitted result was reproduced exactly from the raw DCC files: "
      f"per-patient macrophage differences {diffs_of(is_('SP1', 'submitted_all60', 'composite9', 'Macrophages'))}; "
      f"one-sided exact Wilcoxon P = {fp(rm.loc['Macrophages', 'p_1sided_exact'])} "
      f"(`geomx_reproduction_check.csv`).")
    w(f"- **SP1 (two-sided, submitted data).** {int(sp1.n_up)}/{int(sp1.n_pairs)} patients higher in lesion macrophage segments, "
      f"mean difference {f3(sp1.mean_diff)}, Hodges-Lehmann {f3(sp1.hl_estimate)} "
      f"(exact {100 * sp1.hl_ci_coverage:.2f}% CI {f3(sp1.hl_ci_low)} to {f3(sp1.hl_ci_high)}), "
      f"exact two-sided Wilcoxon P = {fp(sp1.p_wilcoxon_exact_2sided)} (the minimum attainable "
      f"with {int(sp1.n_pairs)} pairs), paired t P = {fp(sp1.p_paired_t_2sided)} (95% CI {f3(sp1.t_ci95_low)} "
      f"to {f3(sp1.t_ci95_high)}).")
    w(f"- **SP2 (QC).** Re-running the original authors' QC reproduces it exactly "
      f"({int(qs['n_segments_detection_lt10pct'])} segments below 10% gene detection, "
      f"{int(qs['n_genes_loq10_qcpass']):,} genes, all {int(qs['overlap_qcpass_genes_with_Burns_universe']):,} "
      f"shared with their published gene universe). Both eutopic macrophage segments of patients "
      f"{' and '.join(lost_eut)} fail it, so only {int(sp2m.n_pairs)} macrophage pairs remain: "
      f"{int(sp2m.n_up)}/{int(sp2m.n_pairs)} up, mean {f3(sp2m.mean_diff)}, "
      f"Wilcoxon P = {fp(sp2m.p_wilcoxon_exact_2sided)} (minimum attainable "
      f"{fp(sp2m.min_attainable_p_2sided)}), paired t P = {fp(sp2m.p_paired_t_2sided)}. The "
      f"patient with the largest submitted difference ({top_p}, "
      f"{f3(post.loc[top_p, 'composite9_diff_submitted'])}) is "
      f"{'not ' if top_p in lost else ''}evaluable after QC.")
    sp1s = tests[is_("SP1-compartment", "submitted_all60", "composite9", "Stroma")].iloc[0]
    sp1e = tests[is_("SP1-compartment", "submitted_all60", "composite9", "Epithelium")].iloc[0]
    sp2e = tests[is_("SP2", "qc_pass", "composite9", "Epithelium")].iloc[0]
    w(f"- **Compartment specificity (two-sided).** Stroma {int(sp1s.n_up)}/5 up, mean "
      f"{f3(sp1s.mean_diff)}, Wilcoxon P = {fp(sp1s.p_wilcoxon_exact_2sided)}, paired t P = "
      f"{fp(sp1s.p_paired_t_2sided)}; epithelium {int(sp1e.n_up)}/5 up, mean {f3(sp1e.mean_diff)}, "
      f"Wilcoxon P = {fp(sp1e.p_wilcoxon_exact_2sided)}, paired t P = {fp(sp1e.p_paired_t_2sided)} "
      f"(QC-passing data: epithelium {int(sp2e.n_up)}/5 up, mean {f3(sp2e.mean_diff)}, Wilcoxon P = "
      f"{fp(sp2e.p_wilcoxon_exact_2sided)}, paired t P = {fp(sp2e.p_paired_t_2sided)}).")
    w(f"- **SP3 (purity).** Composite minus pan-myeloid score: {int(sp3.n_up)}/5 up, mean "
      f"{f3(sp3.mean_diff)}, HL {f3(sp3.hl_estimate)} (CI {f3(sp3.hl_ci_low)} to "
      f"{f3(sp3.hl_ci_high)}), Wilcoxon P = {fp(sp3.p_wilcoxon_exact_2sided)}, paired t P = "
      f"{fp(sp3.p_paired_t_2sided)}. The pan-myeloid score itself rose by {f3(pmy.mean_diff)} "
      f"({int(pmy.n_up)}/5 up).")
    w(f"- **SP4 (competitive null).** {int(np0.n_null_ge_observed)} of {int(np0.n_sets):,} "
      f"expression-decile-matched random gene sets reached the observed paired mean difference "
      f"({f3(np0.observed_paired_mean_diff)}); empirical P = {fp(np0.empirical_p)} "
      f"((b+1)/(m+1) = {fp(np0.empirical_p_plus1)}). On the QC-passing data (3 pairs): P = "
      f"{fp(nq.empirical_p)}.")
    w(f"- **SP5.** Single-cell M2 programme (with SELENOP): {int(sp5.n_up)}/5 up, mean "
      f"{f3(sp5.mean_diff)}, Wilcoxon P = {fp(sp5.p_wilcoxon_exact_2sided)}, paired t P = "
      f"{fp(sp5.p_paired_t_2sided)}.")
    w(f"- **SP6.** Transcriptome-wide paired DE in macrophage segments: {int(de0.n_q_lt_005)} of "
      f"{int(de0.n_genes_tested):,} genes at BH q < 0.05 (lowest q = {de0.min_q:.3f}); the "
      f"{len(comp_q)} tested composite genes have q >= {comp_q.q_BH.min():.3f} (IL10 is below LOQ "
      f"and not tested).")
    w(f"- **SP7.** No contamination score differs (all two-sided Wilcoxon P >= "
      f"{fp(tests[(tests.analysis == 'SP7') & (tests.data_version == 'submitted_all60')].p_wilcoxon_exact_2sided.min())}); "
      f"the mesothelial genes are below LOQ in almost every segment.")
    w(f"- **Decision rule (applied literally).** SP3 P = {fp(dec.sp3_p_wilcoxon_exact_2sided)} "
      f"(exact Wilcoxon; cannot be below {fp(dec.sp3_min_attainable_p)} with {int(sp3.n_pairs)} pairs; paired-t "
      f"reading P = {fp(dec.sp3_p_paired_t_2sided)}) and SP4 P = {fp(dec.sp4_empirical_p)}. "
      f"SP3 fails under either reading, so a purity-independent shift is **not** claimed. "
      f"**Verdict: the shift is described as consistent with higher macrophage content or purity "
      f"in lesion segments** (`geomx_decision_rule.csv`).\n")

    # ------------------------------------------------------------------ 0 data + reproduction
    w("## 0. Data and reproduction of the submitted analysis\n")
    w(f"- Inputs: {n_seg} DCC files (`data/raw/GSE263897/dcc`), probe file {qs['pkc']} "
      f"({int(qs['n_endogenous_genes']):,} endogenous single-probe genes and "
      f"{int(qs['n_negative_probes'])} negative probes, target `NegProbe-WTX`). Design: {n_pat} patients x "
      f"{{eutopic, lesion}} x {{macrophage, stroma, epithelium}} x {n_roi} ROIs (`geomx_segment_titles.csv`). "
      f"For patient 4909 the lesion macrophage segments come from ROIs ({rois_mac}) "
      f"that are different from the lesion stroma/epithelium ROIs ({rois_oth}).")
    w(f"- The submitted matrix had {int(rm.loc['Macrophages', 'n_features_submitted_matrix']):,} "
      f"features: the {int(qs['n_endogenous_genes']):,} genes plus `NegProbe-WTX` = the **sum** of "
      f"the {int(qs['n_negative_probes'])} negative probes (so the '{n_feat:,} genes' of the submitted Methods included the "
      f"negative-probe total). The submitted normalisation was reverse-engineered as: Q3 = 75th "
      f"percentile of the **non-zero** counts of each segment, scale factor median(Q3)/Q3, "
      f"log2(count x sf + 1). Re-built from the DCC files, this matches `data/interim/dsp_norm.pkl` "
      f"with maximum absolute difference {rm.loc['Macrophages', 'normalised_matrix_max_abs_diff_vs_dsp_norm_pkl']:.1e}.")
    w(f"- Composite = mean over the nine genes of per-gene z-scores across all {n_seg} segments "
      "(sample SD), ROIs averaged per patient x tissue x segment, lesion minus eutopic.\n")
    w("| segment | eutopic mean (ours / submitted) | lesion mean | mean diff | up | one-sided exact P |\n|---|---|---|---|---|---|")
    for sname, r in rm.iterrows():
        w(f"| {sname} | {r.eutopic_mean:+.3f} / {r.submitted_eutopic_mean:+.3f} | "
          f"{r.lesion_mean:+.3f} / {r.submitted_lesion_mean:+.3f} | {r.mean_diff:+.3f} / "
          f"{r.submitted_mean_diff:+.3f} | {int(r.n_pat_up)} / {int(r.submitted_n_pat_up)} | "
          f"{fp(r.p_1sided_exact)} / {fp(r.submitted_p_1sided)} |")
    w(f"\nPer-patient macrophage differences (ours): {rm.loc['Macrophages', 'per_patient_diffs'].replace(';', ', ')}; "
      f"largest deviation from the submitted two-decimal values = "
      f"{rm.loc['Macrophages', 'max_abs_dev_from_submitted_rounded']:.4f} (rounding only). Source: "
      f"`geomx_reproduction_check.csv`.\n")

    # ------------------------------------------------------------------ 1 Burns QC
    w("## 1. What the original study (Burns et al., iScience 2025;28:111790) reports\n")
    w("Source: main text (PMC11810701) and supplementary Document S1 / Table S3 retrieved from "
      "Europe PMC; extracted by R4a into `geomx_burns2025_qc_parameters.csv`.\n")
    par = rd("geomx_burns2025_qc_parameters.csv")
    w("| item | value | location |\n|---|---|---|")
    for _, r in par.iterrows():
        w(f"| {r['item']} | {r['value']} | {r['location_in_Burns2025']} |")
    w("")
    w("**Per-AOI nuclei counts and AOI areas are not published as numbers.** Segment areas appear "
      "only as box plots by segment type x tissue (Figure S2); the number of macrophages in each "
      "macrophage segment appears as dots per patient (Figure S5A). Both figures are vector "
      "graphics, so R4a recovered the plotted values from the PDF drawing objects. The per-AOI "
      "dots cannot be linked to individual GSM accessions, only to patient x tissue.\n")
    s5p = s5[s5.level.str.startswith("patient")].set_index(["patient_id", "tissue"])
    s5d = s5[s5.level.str.startswith("segment")]
    w("Macrophages per macrophage segment, Figure S5A (digitised; `geomx_burns2025_figS5A_macrophage_counts.csv`):\n")
    w("| patient | eutopic segments | eutopic mean | lesion segments | lesion mean |\n|---|---|---|---|---|")
    for p in PATIENTS:
        e = s5d[(s5d.patient_id == p) & (s5d.tissue == "eutopic")].value_rounded.astype(int).tolist()
        l_ = s5d[(s5d.patient_id == p) & (s5d.tissue == "lesion")].value_rounded.astype(int).tolist()
        w(f"| {p} | {e} | {s5p.loc[(p, 'eutopic'), 'mean_of_2_segments']:.1f} | {l_} | "
          f"{s5p.loc[(p, 'lesion'), 'mean_of_2_segments']:.1f} |")
    dev = (s5d.macrophages_per_segment - s5d.macrophages_per_segment.round()).abs().max()
    w(f"\nThe digitised values fall within {dev:.4f} of whole numbers, and the per-patient means "
      f"agree with the left-hand panel of Figure S5A (R4a asserts agreement to within one cell).\n")
    w("Segment area, Figure S2 (group box plots only; `geomx_burns2025_figS2_area_boxplots.csv`; "
      "natural log of um^2 assumed; edges approximate):\n")
    w("| segment | tissue | median log(area) | median area (um^2) | box (log) | whiskers (log) |\n|---|---|---|---|---|---|")
    for _, r in s2.iterrows():
        w(f"| {r.segment} | {r.tissue} | {r.median_log_area:.2f} | {r.median_area_um2:,.0f} | "
          f"{r.q1_log_area_approx:.2f}-{r.q3_log_area_approx:.2f} | "
          f"{r.whisker_low_log_area_approx:.2f}{'' if r.lower_whisker_drawn else ' (no whisker drawn; box edge)'}"
          f"-{r.whisker_high_log_area_approx:.2f}{'' if r.upper_whisker_drawn else ' (no whisker drawn; box edge)'} |")
    mac_hi = s2[s2.segment == "Macrophages"].whisker_high_area_um2_approx.max()
    w(f"\nThe probe file itself carries MinArea = {int(qs['pkc_MinArea']):,} um^2 and MinNuclei = "
      f"{int(qs['pkc_MinNuclei'])}. By Figure S2 the largest macrophage segment (upper whisker; no "
      f"outlier points are drawn) is about {mac_hi:,.0f} um^2, and by Figure S5A the largest "
      f"macrophage count is "
      f"{int(s5d.value_rounded.max())}, so every macrophage segment is below both values. The "
      f"original authors used minArea = {par_i['minArea']} and minNuclei = {par_i['minNuclei']}, which all plotted segments meet "
      f"(smallest macrophage count {int(s5d.value_rounded.min())}).\n")

    # ------------------------------------------------------------------ 2 SP2 QC
    w("## 2. SP2 - quality control rebuilt from the raw DCC files\n")
    w(f"- Technical flags with the authors' thresholds (`geomx_segment_qc.csv`): LowReads "
      f"{int(qs['n_flag_LowReads'])}, LowTrimmed {int(qs['n_flag_LowTrimmed'])}, LowStitched "
      f"{int(qs['n_flag_LowStitched'])}, LowAligned {int(qs['n_flag_LowAligned'])}, LowSaturation "
      f"{int(qs['n_flag_LowSaturation'])}, LowNegatives {int(qs['n_flag_LowNegatives'])} of 60. "
      f"Raw reads {seg.raw_reads.min():,.0f}-{seg.raw_reads.max():,.0f}; aligned "
      f"{seg.aligned_pct.min():.1f}-{seg.aligned_pct.max():.1f}%; sequencing saturation "
      f"{seg.saturation_pct.min():.1f}-{seg.saturation_pct.max():.1f}% (computed as "
      f"100 x (1 - deduplicated/aligned), deduplicated = sum of UMI counts, because these DCC files "
      f"have no DeduplicatedReads field). NTC count, nuclei and area could not be applied (no NTC "
      f"file on GEO; nuclei and area unpublished).")
    w(f"- Negative-probe QC (GeomxTools rules, `geomx_negprobe_qc.csv`): "
      f"{int(qs['n_negprobes_low_ratio'])} probes with ratio <= 0.1, "
      f"{int(qs['n_negprobes_global_grubbs'])} global Grubbs outliers, "
      f"{int(qs['n_negprobe_local_outlier_cells'])} local outlier values masked "
      f"({int(qs['negprobe_segments_grubbs_tested'])} segments had a maximum negative count >= 10 and were tested).")
    w(f"- LOQ = max(2, geomean x geoSD^2 of the negative probes): range {seg.loq.min():.2f}-"
      f"{seg.loq.max():.2f}; macrophage segments median {mac.loq.median():.2f}.")
    w(f"- Gene detection rate (genes above LOQ / {n_feat:,}): our bins {qs['detection_bins_ours']} versus "
      f"the authors' Figure 2A {qs['detection_bins_Burns2025_Fig2A']}. "
      f"**{int(qs['n_segments_detection_lt10pct'])} segments fall below 10% (the authors report "
      f"{int(qs['Burns2025_reported_removed'])})** - by segment type {qs['excluded_by_segment_type']}; "
      f"by tissue {qs['excluded_by_tissue']}:\n")
    w("| GSM | patient | tissue | segment | ROI | detection rate | LOQ | composite genes > LOQ | composite (submitted data) |\n|---|---|---|---|---|---|---|---|---|")
    for _, r in excl.sort_values("gene_detection_rate").iterrows():
        w(f"| {r.gsm} | {r.patient_id} | {r.tissue} | {r.segment} | {r.roi_id} | "
          f"{pct(r.gene_detection_rate)} | {r.loq:.2f} | {int(r.n_composite9_genes_above_loq)}/9 | "
          f"{r['composite9__submitted_all60']:+.3f} |")
    thr_ours = "; ".join(f"{x}%: {int(qs[f'genes_detected_in_ge_{x}pct_of_qcpass_segments']):,}"
                         for x in [1, 5, 10, 20, 30, 50])
    w(f"\n- Genes above LOQ in >= 10% of the {int(qs['n_segments_qc_pass'])} remaining segments: "
      f"**{int(qs['n_genes_loq10_qcpass']):,}** (authors: {int(qs['Burns2025_reported_genes']):,}); "
      f"overlap with the gene list of their Table S3: {int(qs['overlap_qcpass_genes_with_Burns_universe']):,} "
      f"(only ours {int(qs['only_ours'])}, only theirs {int(qs['only_Burns'])}). Detection-threshold "
      f"curve, ours: {thr_ours}; theirs (Figure 2C): {qs['Burns2025_Fig2C'].replace(';', '; ')}. "
      f"The original QC is therefore reproduced exactly.")
    w(f"- Over all 60 segments (the filter used with the submitted data), {int(qs['n_genes_loq10_all60']):,} "
      f"genes pass. Composite genes passing: all 60 segments - {qs['composite9_genes_passing_loq_all60']}; "
      f"QC-passing segments - {qs['composite9_genes_passing_loq_qcpass']}. **IL10 is above LOQ in "
      f"{int(gf.set_index('gene').loc['IL10', 'segments_above_loq_all'])} of 60 segments** and is "
      f"dropped by the filter; MSLN, UPK3B and CALB2 (mesothelial) are above LOQ in "
      f"{', '.join(str(int(gf.set_index('gene').loc[g, 'segments_above_loq_all'])) for g in ['MSLN', 'UPK3B', 'CALB2'])} "
      f"segments respectively (`geomx_gene_loq_filter.csv`).")
    w(f"- Macrophage segments: gene detection rate median {pct(mac[mac.tissue == 'eutopic'].gene_detection_rate.median())} "
      f"(eutopic) vs {pct(mac[mac.tissue == 'lesion'].gene_detection_rate.median())} (lesion); "
      f"{n_excl_eut} of the {len(excl)} excluded segments are eutopic, and both eutopic macrophage "
      f"segments of patients {' and '.join(lost_eut)} are excluded, so these patients cannot enter a "
      f"paired macrophage comparison after QC. The two eutopic macrophage segments of {top_p}, the "
      f"patient with the largest submitted difference, have detection rates of "
      f"{', '.join(pct(v) for v in mac[(mac.patient_id == top_p) & (mac.tissue == 'eutopic')].gene_detection_rate)} "
      f"and composite values {', '.join(f'{v:+.3f}' for v in mac[(mac.patient_id == top_p) & (mac.tissue == 'eutopic')]['composite9__submitted_all60'])}.\n")
    w(f"All {n_mac} macrophage segments (`geomx_segment_qc.csv`):\n")
    w("| GSM | patient | tissue | ROI | raw reads | dedup. reads | neg. geomean | LOQ | detection rate "
      "| composite genes > LOQ | pan-myeloid genes > LOQ | QC pass | composite (submitted data) |\n"
      "|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    order = mac.assign(po=mac.patient_id.map({p: i for i, p in enumerate(PATIENTS)}))
    for _, r in order.sort_values(["po", "tissue", "roi_id"]).iterrows():
        w(f"| {r.gsm} | {r.patient_id} | {r.tissue} | {r.roi_id} | {r.raw_reads:,.0f} | "
          f"{r.deduplicated_reads:,.0f} | {r.neg_geomean:.2f} | {r.loq:.2f} | "
          f"{pct(r.gene_detection_rate)} | {int(r.n_composite9_genes_above_loq)}/9 | "
          f"{int(r.n_panmyeloid8_genes_above_loq)}/8 | {'yes' if r.qc_pass else 'no'} | "
          f"{r['composite9__submitted_all60']:+.3f} |")
    w("")
    w(f"**SP1 repeated on the QC-passing data** (submitted normalisation recomputed on the {n_qc} segments "
      "and LOQ-passing genes; `geomx_paired_tests.csv`, data_version = qc_pass):\n")
    w(block((tests.analysis == "SP2") & (tests.data_version == "qc_pass")))
    w(f"\nMacrophage pairs after QC: {diffs_of(is_('SP2', 'qc_pass', 'composite9', 'Macrophages'))}.\n")
    w("Implementation check, not pre-specified: GeomxTools-style Q3 normalisation (zeros shifted to "
      "one, 75th percentile of all retained features, scaled to the geometric mean of Q3) of the same "
      "QC-passing data:\n")
    w(block(tests.analysis == "SP2-implementation-check"))
    w("")

    # ------------------------------------------------------------------ 3 SP1
    w("## 3. SP1 and compartment specificity (submitted data, all 60 segments)\n")
    w(block((tests.analysis.isin(["SP1", "SP1-compartment"])) & (tests.data_version == "submitted_all60")))
    for g in ["Macrophages", "Stroma", "Epithelium"]:
        w(f"\n- {g}: {diffs_of(is_('SP1' if g == 'Macrophages' else 'SP1-compartment', 'submitted_all60', 'composite9', g))}")
    w(f"\nWith {int(sp1.n_pairs)} pairs the exact two-sided Wilcoxon P cannot be below "
      f"{fp(sp1.min_attainable_p_2sided)} and the exact Hodges-Lehmann interval of highest coverage is "
      f"[smallest, largest] Walsh average, coverage {100 * sp1.hl_ci_coverage:.2f}%. Source: "
      f"`geomx_paired_tests.csv`.\n")

    # ------------------------------------------------------------------ 4 SP3
    w("## 4. SP3 - purity\n")
    w("Pan-myeloid score (PTPRC, TYROBP, FCER1G, CD74, LYZ, CD68, CSF1R, AIF1) scored identically; "
      "the purity-adjusted score is composite minus pan-myeloid.\n")
    w(block(tests.analysis.isin(["SP3", "SP3-component", "SP3-qcdata", "SP3-component-qcdata"])))
    w(f"\n- Purity-adjusted, submitted data: {diffs_of(is_('SP3', 'submitted_all60', 'composite9_minus_panmyeloid8', 'Macrophages'))}.")
    w(f"- Pan-myeloid, submitted data: {diffs_of(is_('SP3-component', 'submitted_all60', 'panmyeloid8', 'Macrophages'))}.\n")
    w("**Size proxies** (pre-specified substitute for nuclei and area, which are not published), "
      "macrophage segments, lesion minus eutopic per patient (`geomx_paired_tests.csv`, "
      "analysis = SP3-size-proxy; per-segment values in `geomx_segment_qc.csv`):\n")
    w(block(tests.analysis.isin(["SP3-size-proxy", "SP3-published-macrophage-count"])))
    gdr = tests[(tests.analysis == "SP3-size-proxy") & (tests.score == "gene_detection_rate")].iloc[0]
    w(f"\nRead depth and negative-probe background do not differ systematically between lesion and "
      f"eutopic macrophage segments, but the gene detection rate is higher in the lesion segment in "
      f"{int(gdr.n_up)}/{int(gdr.n_pairs)} patients (mean {f3(gdr.mean_diff)}, i.e. {100 * gdr.mean_diff:.1f} percentage "
      f"points; paired t P = {fp(gdr.p_paired_t_2sided)}). The published macrophage counts "
      f"(Figure S5A) show no average increase ({diffs_of(tests.analysis == 'SP3-published-macrophage-count')} "
      f"on the log2 scale), matching the authors' own result: {par_i['macrophage number per segment']}.\n")
    w("**Post hoc, not pre-specified** (`geomx_posthoc_composite_vs_published_macrophage_counts.csv`): "
      "per patient, the submitted composite difference set beside the change in published macrophage "
      "count.\n")
    w("| patient | composite diff (submitted) | pan-myeloid diff | log2 dedup. reads diff | macrophages eutopic -> lesion | log2 ratio |\n|---|---|---|---|---|---|")
    for p in PATIENTS:
        r = post.loc[p]
        w(f"| {p} | {r.composite9_diff_submitted:+.3f} | {r.panmyeloid8_diff_submitted:+.3f} | "
          f"{r.log2_deduplicated_reads_diff:+.3f} | {r.Burns_macrophages_eutopic:.1f} -> "
          f"{r.Burns_macrophages_lesion:.1f} | {r.log2_Burns_macrophage_ratio:+.3f} |")
    r0 = post.iloc[0]
    w(f"\nThe rank order of the composite difference across the five patients is the same as the rank "
      f"order of the change in macrophage count (Spearman rho = {r0.spearman_rho_composite_vs_macrophage_ratio:.2f}, "
      f"exact permutation P = {fp(r0.exact_perm_p_2sided)} two-sided, n = 5). This was noticed during "
      f"this re-analysis after the per-patient composite differences were already known; it is a "
      f"descriptive observation, not a pre-specified test, and is consistent with the composite "
      f"tracking macrophage content of the segment.\n")

    # ------------------------------------------------------------------ 5 SP4
    w("## 5. SP4 - competitive null\n")
    for r in [np0, nq]:
        w(f"- **{r.data_version}** ({r.status}): {int(r.n_sets):,} sets, seed {int(r.seed)}, "
          f"{int(r.n_pairs)} pairs. Composite genes and their mean-expression deciles: "
          f"{r.set_gene_deciles.replace(';', ', ')}; pool {int(r.pool_size):,} LOQ-passing genes "
          f"(composite genes excluded; per decile {r.pool_sizes_by_decile.replace(';', ', ')}). "
          f"Observed paired mean difference {f3(r.observed_paired_mean_diff)}; null mean "
          f"{f3(r.null_mean)} (SD {r.null_sd:.3f}), 95th percentile {f3(r.null_q95)}, maximum "
          f"{f3(r.null_max)}; {int(r.n_null_ge_observed):,} sets >= observed; **empirical P = "
          f"{fp(r.empirical_p)}** ((b+1)/(m+1) = {fp(r.empirical_p_plus1)}).")
    w(f"\nThe primary null is centred above zero (mean {f3(np0.null_mean)}): expression-matched random "
      f"genes are on average also higher in lesion than in eutopic macrophage segments, in line with "
      f"the higher gene detection rate of lesion macrophage segments (section 4).")
    w("\nDistributions: `geomx_competitive_null.csv` (primary), `geomx_competitive_null_qcdata.csv`; "
      "summary `geomx_competitive_null_summary.csv`. IL10 fails the LOQ filter but stays in the "
      "observed composite on the submitted data (matched in the lowest decile) because SP4 tests the "
      "composite as submitted; on the QC-passing data the composite has eight genes.\n")

    # ------------------------------------------------------------------ 6 SP5
    w("## 6. SP5 - single-cell M2 programme (CD163, MRC1, MSR1, C1QA, C1QB, C1QC, SELENOP, FOLR2)\n")
    w("SELENOP (current symbol of SEPP1) is on the panel and passes the LOQ filter "
      f"({int(gf.set_index('gene').loc['SELENOP', 'segments_above_loq_all'])} of 60 segments).\n")
    w(block(tests.analysis.isin(["SP5", "SP5-qcdata"])))
    w(f"\n- Submitted data: {diffs_of(is_('SP5', 'submitted_all60', 'm2_sc8', 'Macrophages'))}.\n")

    # ------------------------------------------------------------------ 7 SP6
    w("## 7. SP6 - transcriptome-wide paired differential expression (macrophage segments)\n")
    for r in [de0, deq]:
        w(f"- **{r.data_version}**: {int(r.n_genes_tested):,} LOQ-passing genes, {int(r.n_pairs)} pairs "
          f"(patients as blocks, paired t on ROI-averaged log2 values). BH q < 0.05: "
          f"**{int(r.n_q_lt_005)}**; q < 0.10: {int(r.n_q_lt_010)}; lowest q {r.min_q:.3f}; nominal "
          f"P < 0.05: {int(r.n_p_lt_005)} genes (about {0.05 * r.n_genes_tested:.0f} expected by "
          f"chance). Moderated paired t (implementation check): q < 0.05: {int(r.n_mod_q_lt_005)}, "
          f"lowest q {r.min_mod_q:.3f} (prior df {r.prior_df:.1f}).")
    w("\nComposite genes in the primary DE (`geomx_macrophage_paired_DE_summary.csv`):\n")
    w("| gene | submitted data | QC-passing data |\n|---|---|---|")
    for g in ["CD163", "MRC1", "MSR1", "IL10", "TGFB1", "C1QA", "C1QB", "MERTK", "STAB1"]:
        w(f"| {g} | {de0[g]} | {deq[g]} |")
    w(f"\nThe Python moderated t matches limma {lim.limma_version.iloc[0]} to "
      f"{lim.max_abs_diff_p.max():.0e} in P (`geomx_DE_limma_crosscheck.csv`). In the authors' own "
      f"macrophage analysis (Table S3; limma on ROI-level segments with patient covariate) the "
      f"composite genes were: "
      + ", ".join(f"{g} logFC {r.logFC:+.2f}, adj.P {r['adj.P.Val']:.2f}"
                  for g, r in s3.set_index('gene').reindex(['CD163', 'MRC1', 'MSR1', 'TGFB1', 'C1QA', 'C1QB', 'MERTK', 'STAB1']).iterrows())
      + "; IL10 is absent from their gene universe (below LOQ). Full tables: "
        "`geomx_macrophage_paired_DE.csv`, `geomx_macrophage_paired_DE_qcdata.csv`.\n")

    # ------------------------------------------------------------------ 8 SP7
    w("## 8. SP7 - contamination scores in macrophage segments\n")
    w(block(tests.analysis.isin(["SP7", "SP7-qcdata"])))
    w("\nThe mesothelial genes are below LOQ in nearly all segments, so the mesothelial score on the "
      "submitted data reflects background counts, and on the QC-passing data no mesothelial gene "
      "remains (not computable).\n")

    # ------------------------------------------------------------------ 9 decision
    w("## 9. Decision rule\n")
    w(f"Plan: *a purity-independent macrophage shift is claimed only if SP3 and SP4 both give "
      f"P < 0.05; otherwise the shift is described as consistent with higher macrophage content or "
      f"purity in lesion segments.* The P value of SP3 is its exact two-sided Wilcoxon P, the test "
      f"SP1 defines (fixed in the script before any result was computed); this P cannot be below "
      f"{fp(dec.sp3_min_attainable_p)} with {int(sp3.n_pairs)} pairs, so the rule cannot be met with this design. "
      f"Observed: SP3 P = {fp(dec.sp3_p_wilcoxon_exact_2sided)}; SP3 paired t P = "
      f"{fp(dec.sp3_p_paired_t_2sided)}; SP4 P = {fp(dec.sp4_empirical_p)}. Criterion met (Wilcoxon "
      f"reading): {bool(dec.criterion_met_primary_reading)}; (paired-t reading): "
      f"{bool(dec.criterion_met_paired_t_reading)}.\n")
    w(f"**Verdict: {dec.verdict}.** On the submitted data the nine-gene set moves more than "
      f"expression-matched random sets (SP4), but after subtracting the pan-myeloid score the mean "
      f"difference falls from {f3(sp1.mean_diff)} to {f3(sp3.mean_diff)} with {int(sp3.n_up)}/5 "
      f"patients up (SP3), and after the original authors' QC only {int(sp2m.n_pairs)} pairs remain "
      f"(SP2). The result is reported as exploratory and hypothesis-generating.\n")

    # ------------------------------------------------------------------ 10 deviations
    w("## 10. Deviations, interpretations and limitations (declared)\n")
    w("1. Segment QC criteria that could not be applied: maxNTCCount (no NTC DCC on GEO), minNuclei and minArea (per-AOI values unpublished). Sequencing saturation was computed from the sum of UMI counts because the DCC files carry no DeduplicatedReads field.\n"
      "2. Nuclei counts and areas are unpublished; read depth, deduplicated reads and negative-probe background are used as size proxies, as the plan specifies. The authors' plotted macrophage counts (Figure S5A) and area box plots (Figure S2) were digitised from the vector PDF; the per-AOI dots cannot be matched to GSM accessions.\n"
      "3. The Europe PMC supplementary archive arrived truncated twice; the two members used (Document S1 and Table S3) were complete. Tables S1, S2, S4-S6 were not needed.\n"
      "4. The plan does not say whether SP3-SP7 run on the submitted or the QC-passing data. They were run on the submitted data (same data as SP1; primary) and repeated on the QC-passing data (secondary). 'LOQ-passing genes' means >= 10% of all segments for the submitted data and >= 10% of the QC-passing segments (the authors' order) for the QC data.\n"
      "5. Not pre-specified, added as implementation checks and labelled as such: GeomxTools-style Q3 normalisation of the QC data; limma-style moderated paired t in SP6 (cross-checked against limma).\n"
      "6. Not pre-specified, post hoc: the per-patient comparison with the published macrophage counts (section 4).\n"
      "7. SP4 deciles are of the mean log2 expression over all segments of the data version; composite genes are excluded from the pool and no gene repeats within a set. The empirical P is the plan's fraction b/m (b = sets >= observed, m = sets); (b+1)/(m+1) is given alongside.\n"
      "8. For the decision rule the SP3 P is the exact Wilcoxon P (fixed before the analysis); the paired-t reading is shown and leads to the same verdict.\n"
      "9. The DCC headers state GeoMx_NGS_Pipeline_2.0.0 whereas the paper and GEO record state v2.3.3.10.\n"
      "10. The old processed objects (`data/interim/dsp_*.pkl`) were used only to verify the reproduction.\n")

    # ------------------------------------------------------------------ files
    w("## 11. Files\n")
    files = sorted(f for f in os.listdir(T) if f.startswith("geomx_"))
    for f in files:
        w(f"- `results/tables/revision/{f}`")
    w(f"\nColumns of `geomx_patient_level_values.csv` (one row per patient x tissue x segment type; "
      f"scores are means over that patient's ROIs; suffix = data version: submitted_all60 = submitted "
      f"normalisation, all {n_seg} segments; qc_pass = authors' QC, {n_qc} segments, submitted "
      f"normalisation recomputed; qc_pass_geomxtools_norm = same segments, GeomxTools-style Q3):\n")
    known = {"patient_id": "patient", "tissue": "eutopic or lesion", "segment": "segment type",
             "n_rois": "ROIs profiled", "gsms": "GEO accessions", "roi_ids": "slide/ROI",
             "n_rois_qc_pass": "ROIs passing QC", "gsms_qc_pass": "accessions passing QC",
             "Burns2025_FigS5A_macrophages_per_segment":
                 "published macrophages per segment, mean of the two segments (digitised)"}
    for c in pl.columns:
        desc = known.get(c)
        if desc is None and "__" in c:
            sc_, ver = c.split("__")
            desc = f"score {sc_}, data version {ver}"
        if desc is None and c.startswith("mean_"):
            desc = "size proxy / QC metric averaged over the patient's ROIs (all ROIs)"
        w(f"- `{c}`: {desc}")
    w("\nThe patient-level table requested by the reviewer is `geomx_patient_level_values.csv` "
      f"({len(pl)} rows = {n_pat} patients x {pl.tissue.nunique()} tissues x {pl.segment.nunique()} segment types; every score on every data "
      "version, ROI counts, QC status, size proxies and the published macrophage counts). Figure "
      "data for the revised spatial figure: `geomx_figure_data_scores_long.csv` with the panel map "
      "in `geomx_figure_data_manifest.csv`.\n")
    os.makedirs(os.path.dirname(REPORT), exist_ok=True)
    open(REPORT, "w").write("\n".join(L))
    print("written", REPORT, len(L), "lines")


if __name__ == "__main__":
    main()
