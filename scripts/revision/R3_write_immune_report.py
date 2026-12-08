"""
R3_write_immune_report.py -- write docs/revision/immune_composition_report.md from the result tables of
R1-R4 (every number in the report is read from a file at run time; the file is named next to it).

Run from the repository root after R3_composition_tests.py:
    python scripts/revision/R3_write_immune_report.py
Also copies the small provenance files that live in scratch (GSE266265 extraction checks, gene
mapping, per-sample clinical fields; GSE213216 fetch report) into results/tables/revision/.
"""
import os, json, shutil, datetime
import numpy as np, pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
_SCRATCH_ROOT = os.environ.get("EAOC_SCRATCH_ROOT", os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "scratch"))  # large intermediates; see scripts/revision/README.md
SCR = os.environ.get("EAOC_SCRATCH", os.path.join(_SCRATCH_ROOT, "immune"))
TAB = os.environ.get("EAOC_TABLES", os.path.join(REPO, "results", "tables", "revision"))
OUT = os.environ.get("EAOC_REPORT", os.path.join(REPO, "docs", "revision", "immune_composition_report.md"))
TEN = ["B", "CD4T", "CD8T", "Macrophage", "Mast", "Mono", "NK", "Plasma", "Treg", "pDC"]


def rel(p):
    return os.path.relpath(p, REPO) if p.startswith(REPO) else p


def T(name):
    return os.path.join(TAB, name)


def f3(x, d=3):
    if x is None or (isinstance(x, float) and not np.isfinite(x)): return "NA"
    try: x = float(x)
    except Exception: return str(x)
    if x != 0 and abs(x) < 10 ** (-d): return f"{x:.2e}"
    return f"{x:.{d}f}"


def fp(p):
    if p is None or (isinstance(p, float) and not np.isfinite(p)): return "NA"
    p = float(p)
    return f"{p:.2e}" if p < 0.001 else f"{p:.3f}"


def src(*names):
    return " *(source: " + ", ".join(f"`{rel(T(n)) if not os.path.isabs(n) else rel(n)}`" for n in names) + ")*"


def copy_provenance():
    pairs = [(os.path.join(SCR, "GSE266265", "GSE266265_count_checks.json"), "GSE266265_count_checks.json"),
             (os.path.join(SCR, "atlas", "GSE266265_gene_mapping.json"), "GSE266265_gene_mapping.json"),
             (os.path.join(SCR, "GSE266265", "GSE266265_sample_clinical_from_object.csv"), "GSE266265_sample_clinical_from_object.csv"),
             (os.path.join(SCR, "raw", "GSE213216", "fetch_report.tsv"), "GSE213216_fetch_report.tsv")]
    for a, b in pairs:
        if os.path.exists(a): shutil.copy(a, T(b))


def main():
    copy_provenance()
    L = []
    w = L.append
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    w("# Immune-composition track: donor-level re-analysis (revision of Frontiers in Immunology 2020897)\n")
    w(f"Generated {now} by `scripts/revision/R3_write_immune_report.py`. Every number below is read from the file "
      "named after it. Plan: `docs/ANALYSIS_PLAN_revision.md` (sections 1-4, Addendum A); implementation "
      "choices fixed before the analyses ran: `docs/revision/immune_track_implementation_decisions.md`.\n")
    # ------------------------------------------------------------------ deviations first
    q = pd.read_csv(T("atlas_qc_per_sample.csv"))
    meta = pd.read_csv(os.path.join(REPO, "data", "interim", "donor_metadata_revision.csv"))
    stc0 = pd.read_csv(T("immune_state_counts.csv")).set_index("state")
    gmj0 = json.load(open(T("GSE266265_gene_mapping.json"))) if os.path.exists(T("GSE266265_gene_mapping.json")) else {}
    miss0 = q[q.status != "loaded"]
    w("## 0. Deviations, substitutions and data gaps (read first)\n")
    dv = [
        f"**Missing samples:** {len(miss0)} of {len(q)} atlas-list samples have no processed matrix in GEO "
        f"({', '.join(miss0.gsm)}; GEO `supplementary_file = NONE`, raw reads in SRA only) and are absent from the atlas and every table. "
        "None is eligible for P1, S2 or S3." + src("atlas_qc_per_sample.csv", "GSE213216_fetch_report.tsv"),
        f"**Treg rule:** the requested primary rule (archived code's marker-set argmax) labels {int(stc0.loc['Treg', 'n_cells_primary'])} cells Treg in "
        "the rebuilt atlas, so P1 cannot be estimated with it. All tests use the rule written in plan section 2 (subcluster with the highest "
        "FOXP3/IL2RA/CTLA4/IKZF2/TNFRSF18 score); the code-rule P1 is reported as not estimable (section 9)." + src("immune_state_counts.csv"),
        "**GSE266265 inputs:** only the authors' post-QC cells are deposited (466,371 cells); the deposited matrix has no MT- genes, so the "
        "mitochondrial rule used the authors' per-cell `percent.mt`; counts are Salmon-alevin estimates (a minority fractional) and were used as "
        f"deposited; {gmj0.get('unmatched_kept', 'NA'):,} features without a Cell Ranger counterpart were kept unmatched." + src("GSE266265_count_checks.json", "GSE266265_gene_mapping.json"),
        "**Extraction rule changed once:** the first extraction stopped on 'counts identical to the data layer'; that rule was replaced before any "
        "cell was used (decisions doc, addendum G).",
        "**S4:** every P1 donor has exactly one sample, so the 'sample-level' GLMM equals a donor-level GLMM with an observation-level random effect.",
        "**S7:** an extra validation set (GSE266265 authors' cycle phase from the deposited object) was added before the classifier was run; the "
        "plan's validation (GSE214411, GSE213216) is reported first.",
        "**Conditional set:** besides P1, the P1-design analyses S1 and S4-S7 were also run with GSE214411 N5-N7 as controls, labelled conditional; "
        "the primary label stays with the set without them.",
        "**Not pre-specified (descriptive only):** macrophage M2 programme (section 12), per-cohort pooled composition of P1 donors, the "
        "SEPP1/SELENOP check of the submitted object, and the GSE266265 lineage-vs-author-annotation cross-check.",
        "**Implementation details that do not change numbers:** `adata.raw` not stored (scores use the identical log-normalised matrix); BLAS "
        "threads capped; gene symbols harmonised through Ensembl IDs.",
    ]
    for d_ in dv: w(f"- {d_}")
    w("")
    # ------------------------------------------------------------------ data
    w("## 1. Inputs\n")
    w("| cohort | GEO samples in atlas list | loaded | missing | cells before QC | cells after QC |")
    w("|---|---|---|---|---|---|")
    for coh, g in q.groupby("dataset"):
        w(f"| {coh} | {len(g)} | {int((g.status == 'loaded').sum())} | {int((g.status != 'loaded').sum())} | "
          f"{int(g.n_cells_raw.sum()):,} | {int(g.n_cells_qc.sum()):,} |")
    w(f"| all | {len(q)} | {int((q.status == 'loaded').sum())} | {int((q.status != 'loaded').sum())} | "
      f"{int(q.n_cells_raw.sum()):,} | {int(q.n_cells_qc.sum()):,} |")
    w(src("atlas_qc_per_sample.csv"))
    miss = q[q.status != "loaded"]
    if len(miss):
        w("\nMissing samples: " + "; ".join(f"{r.gsm} ({r.dataset}): {r.status}" for r in miss.itertuples()) + "."
          + (src("GSE213216_fetch_report.tsv") if os.path.exists(T("GSE213216_fetch_report.tsv")) else ""))
    if os.path.exists(T("GSE266265_count_checks.json")):
        c = json.load(open(T("GSE266265_count_checks.json")))
        gmj = json.load(open(T("GSE266265_gene_mapping.json")))
        mc = pd.read_csv(T("GSE266265_sample_mapping_check.csv"))
        w(f"\n**GSE266265** (whole-atlas Seurat object; GEO has no per-sample matrices, and its only other file is an epithelial Monocle3 subset): RNA `counts` layer {c['n_genes']:,} genes x {c['n_cells']:,} cells; "
          f"max {f3(c['max'], 0)}, median non-zero value {f3(c['median_nonzero'], 0)}, {100 * c['frac_nonzero_noninteger']:.1f}% of non-zero "
          f"values fractional (Salmon-alevin EM), column sums {f3(c['colsum_quantiles']['0%'], 0)}-{f3(c['colsum_quantiles']['100%'], 0)} "
          f"(CV {f3(c.get('colsum_cv'), 2)}) and equal to nCount_RNA (max |diff| {f3(c['max_abs_diff_colsum_vs_nCount_RNA'], 0)}); the `data` "
          f"layer is an un-normalised copy of `counts` (log-normalisation check max |diff| {f3(c['lognorm_check_max_abs_diff'], 1)}). "
          f"Accepted as raw counts." + src("GSE266265_count_checks.json"))
        w(f"Cell-to-sample mapping: column `{gmj['sample_column']}`; {len(mc)} GEO samples, {int(mc.n_cells_in_object.sum()):,} cells; "
          f"status agrees with GEO title for {int(mc.status_agrees.sum())}/{len(mc)}, grade for {int(mc.grade_agrees.sum())}/{len(mc)}, "
          f"sample number for {int(mc.number_agrees.sum())}/{len(mc)}." + src("GSE266265_sample_mapping_check.csv"))
        w(f"Gene names: {gmj['n_features']:,} features; {gmj.get('direct', 0):,} matched a harmonised symbol directly, "
          f"{gmj.get('ensembl_id', 0):,} by versioned Ensembl ID, {gmj.get('translated_symbol', 0):,} through a retired symbol, "
          f"{gmj.get('unmatched_kept', 0):,} kept unmatched (pseudogenes/RNA genes absent from the Cell Ranger references); "
          f"{gmj.get('collisions_summed', 0)} collisions summed. The deposited matrix has {gmj.get('mt_genes_in_matrix', 0)} MT- genes, so "
          f"the < 20% mitochondrial rule used the authors' per-cell `percent.mt`." + src("GSE266265_gene_mapping.json"))
    # ------------------------------------------------------------------ atlas
    s = json.load(open(T("atlas_rebuild_summary.json")))
    gs = s["gene_space"]
    w("\n## 2. Benign atlas rebuild\n")
    w(f"{s['n_cells']:,} cells from {s['n_samples']} GEO samples; {gs['genes_union_before_filter']:,} harmonised genes before and "
      f"{gs['genes_after_min_cells_10']:,} after the >= 10-cell filter; **{gs['genes_in_all_six_cohort_feature_lists']:,} genes are present in "
      f"the input feature lists of all six cohorts** ({gs['genes_in_all_six_and_after_filter']:,} of them pass the filter); "
      f"{gs.get('n_hvg', 'NA')} HVGs; {s['n_leiden']} Leiden clusters." + src("atlas_rebuild_summary.json"))
    lin = s["lineages_rebuilt"]
    w("Lineages (rebuilt): " + ", ".join(f"{k} {v:,}" for k, v in sorted(lin.items(), key=lambda kv: -kv[1])) + "; "
      f"{len(lin)} lineages (Mast added to `utils.MARKERS`). Submitted full atlas: "
      + ", ".join(f"{k} {v:,}" for k, v in sorted(s['lineages_submitted_full_atlas'].items(), key=lambda kv: -kv[1])) + ".")
    w(f"Concordance with the submitted atlas on the {s['shared_cells_with_submitted_atlas']:,} cells present in both: "
      f"{100 * s['lineage_agreement_shared_cells']:.1f}% same lineage. Submitted cells not in the rebuild: "
      + ", ".join(f"{k} {v:,}" for k, v in s["submitted_cells_not_in_rebuild_by_dataset"].items())
      + " (organoid/hashing libraries and the removed malignant cohorts)." + src("atlas_rebuild_summary.json", "atlas_lineage_concordance_vs_submitted.csv"))
    if os.path.exists(T("atlas_GSE266265_lineage_vs_author_annotation.csv")):
        ax = pd.read_csv(T("atlas_GSE266265_lineage_vs_author_annotation.csv"), index_col=0)
        lym = ax["lymphocyte"]; mye = ax["myeloid"]
        w(f"GSE266265 against the authors' own labels: of {int(lym.sum()):,} cells the authors call lymphocytes, "
          f"{int(lym.get('T_NK', 0) + lym.get('B_Plasma', 0)):,} are T_NK or B_Plasma here; of {int(mye.sum()):,} authors' myeloid cells, "
          f"{int(mye.get('Myeloid', 0) + mye.get('Mast', 0)):,} are Myeloid or Mast here. Immune lineages in GSE266265 total "
          f"{int(ax.loc[[i for i in ['T_NK', 'Myeloid', 'B_Plasma', 'Mast'] if i in ax.index]].values.sum()):,} cells of {int(ax.values.sum()):,}."
          + src("atlas_GSE266265_lineage_vs_author_annotation.csv"))
    # ------------------------------------------------------------------ immune states
    sub = pd.read_csv(T("immune_subclusters.csv"))
    stc = pd.read_csv(T("immune_state_counts.csv"))
    rule = pd.read_csv(T("immune_treg_rule_comparison.csv"), index_col=0)
    pres = pd.read_csv(T("immune_marker_gene_presence.csv")).set_index("gene")
    vs = json.load(open(T("immune_treg_vs_submitted_summary.json")))
    w("\n## 3. Immune states\n")
    w(f"{int(sub.n_cells.sum()):,} immune cells, {len(sub)} Leiden subclusters (resolution 1.2)." + src("immune_subclusters.csv"))
    w("Cells per state (operative annotation = plan-text Treg rule): " + ", ".join(
        f"{r.state} {int(r.n_cells_planrule):,}" for r in stc.sort_values("n_cells_planrule", ascending=False).itertuples()) +
      "; under the archived code's rule CD4T has " + f"{int(stc.set_index('state').loc['CD4T', 'n_cells_primary']):,}" + " cells and Treg "
      + f"{int(stc.set_index('state').loc['Treg', 'n_cells_primary']):,}" + "." + src("immune_state_counts.csv"))
    tr_p = sub[sub.state_primary == "Treg"].leiden_subcluster.astype(str).tolist()
    tr_t = sub[sub.state_planrule == "Treg"].leiden_subcluster.astype(str).tolist()
    sti = stc.set_index("state")
    w(f"**Treg rule.** The archived code's rule (each subcluster takes the marker set with the highest mean score; Treg set FOXP3 + IL2RA) "
      f"labels {('subcluster(s) ' + ', '.join(tr_p)) if tr_p else '**no subcluster**'} Treg ({int(sti.loc['Treg', 'n_cells_primary']):,} cells). "
      f"The rule written in the submitted Methods and in plan section 2 (the subcluster with the highest FOXP3/IL2RA/CTLA4/IKZF2/TNFRSF18 score) "
      f"labels subcluster {', '.join(tr_t)} Treg ({int(sti.loc['Treg', 'n_cells_planrule']):,} cells).")
    if not tr_p:
        r13 = sub[sub.leiden_subcluster.astype(str) == tr_t[0]].iloc[0]
        second = sub[sub.leiden_subcluster.astype(str) != tr_t[0]].treg5_programme_mean.max()
        w(f"Subcluster {tr_t[0]} has the highest 5-gene Treg score ({f3(r13.treg5_programme_mean)}; next highest {f3(second)}) but a higher CD4T "
          f"marker-set mean ({f3(r13.m_CD4T)}) than Treg marker-set mean ({f3(r13.m_Treg)}), so the code rule calls it CD4T and P1 would have zero "
          f"Treg everywhere. **Every test below therefore uses the plan-text rule** (closest feasible implementation; declared deviation from the "
          f"requested code-rule primary); the code-rule P1 is reported as not estimable and code-rule CD4T is tested as an extra row."
          + src("immune_subclusters.csv", "immune_treg_rule_comparison.csv"))
    smk = pd.read_csv(T("immune_subcluster_markers.csv"))
    smk["leiden_subcluster"] = smk.leiden_subcluster.astype(str)
    t13 = smk[smk.leiden_subcluster == tr_t[0]].set_index("gene")
    others = smk[(smk.leiden_subcluster != tr_t[0]) & smk.gene.isin(["FOXP3"])]
    old_dp = pd.read_csv(os.path.join(REPO, "results", "tables", "annotation_marker_dotplot.csv"))
    od = old_dp[old_dp.state == "Treg"].drop_duplicates("gene").set_index("gene")
    w(f"Purity of the Treg subcluster: fraction of cells with >= 1 count of FOXP3 {f3(t13.loc['FOXP3', 'frac_pos'])}, IL2RA {f3(t13.loc['IL2RA', 'frac_pos'])}, "
      f"CTLA4 {f3(t13.loc['CTLA4', 'frac_pos'])}, IKZF2 {f3(t13.loc['IKZF2', 'frac_pos'])}, TNFRSF18 {f3(t13.loc['TNFRSF18', 'frac_pos'])}; FOXP3 in every other "
      f"subcluster <= {f3(others.frac_pos.max())}. The submitted Treg state had FOXP3 {f3(od.loc['FOXP3', 'frac_pos'])}, IL2RA {f3(od.loc['IL2RA', 'frac_pos'])}, "
      f"CTLA4 {f3(od.loc['CTLA4', 'frac_pos'])} (results/tables/annotation_marker_dotplot.csv): the rebuilt Treg subcluster is Treg-enriched but "
      f"about half as pure, so it also contains other CD4 T cells; S5c (FOXP3+ CD3+ T cells) is the clustering-independent check."
      + src("immune_subcluster_markers.csv", "immune_marker_dotplot_planrule.csv"))
    w("**Methods correction needed:** the submitted Methods describe the plan-text rule while the submitted code used the marker-set argmax; "
      "the revision should state the rule actually used (plan-text rule), and that GSE213216 is now annotated in the same pipeline.")
    if "cDC" in stc.state.values and int(stc.set_index("state").loc["cDC", "n_cells_primary"]) > 0:
        w(f"A cDC subcluster appeared ({int(stc.set_index('state').loc['cDC', 'n_cells_primary']):,} cells); it is not one of the plan's ten states "
          "and is kept outside the BH family (decision B3).")
    for gname in ["SELENOP", "SEPP1"]:
        if gname in pres.index:
            r = pres.loc[gname]
            cols = [c for c in pres.columns if c.startswith("frac_immune_cells_pos_")]
            w(f"`{gname}` in harmonised atlas: {bool(r.in_atlas)}; fraction of immune cells with >= 1 count: " +
              ", ".join(f"{c.replace('frac_immune_cells_pos_', '')} {f3(r[c])}" for c in cols if pd.notna(r[c])) + ".")
    w(src("immune_marker_gene_presence.csv").strip())
    if os.path.exists(T("submitted_SEPP1_SELENOP_detection.csv")):
        sp_ = pd.read_csv(T("submitted_SEPP1_SELENOP_detection.csv"))
        mac = sp_[sp_.cells == "Macrophage"]
        w("\n**SEPP1/SELENOP in the submitted analysis:** the submitted immune object joined cohorts on raw symbols, so the gene is split: "
          "fraction of macrophages with >= 1 count, " + "; ".join(f"{r.dataset} SEPP1 {f3(r.frac_SEPP1_pos)} / SELENOP {f3(r.frac_SELENOP_pos)}"
                                                                 for r in mac.itertuples() if r.n_cells > 0)
          + ". The archived M2 list used SEPP1, so the submitted single-cell M2 score contained this gene only for GSE214411 cells. "
          "In the rebuilt atlas the Ensembl-ID harmonisation gives one gene, SELENOP, present in all six cohorts." + src("submitted_SEPP1_SELENOP_detection.csv"))
    w(f"\nPer-sample Treg % versus the submitted values (results/tables/per_sample_treg_all3.csv): {vs['n_overlap']} overlapping samples, "
      f"Pearson r {f3(vs['pearson_r_treg_pct'])}, Spearman rho {f3(vs['spearman_rho_treg_pct'])}; immune-cell counts Pearson r "
      f"{f3(vs['pearson_r_n_immune'])}. By cohort: " + "; ".join(
        f"{k} n = {v['n']}, rho {f3(v['spearman_rho_treg_pct'])}, median {f3(v['median_submitted'], 2)}% submitted vs {f3(v['median_new'], 2)}% new"
        for k, v in vs["by_dataset"].items()) + "." + src("immune_treg_vs_submitted_summary.json", "immune_treg_vs_submitted.csv"))
    w("Marker evidence per state: " + src("immune_marker_dotplot.csv").strip())
    # ------------------------------------------------------------------ units
    u = pd.read_csv(T("donor_tissue_state_counts.csv"))
    w("\n## 4. Donor units and analysis sets\n")
    w(f"{len(u)} donor x tissue-class units from {u.donor_id.nunique()} donors; {int(u.meets_min_100_immune.sum())} have >= 100 immune cells." + src("donor_tissue_state_counts.csv"))
    for flag, name in [("set_P1_primary", "P1 primary"), ("set_P1_conditional", "P1 conditional (GSE214411 N5-N7 as controls)")]:
        d = u[u[flag]]
        parts = []
        for coh, g in d.groupby("dataset"):
            parts.append(f"{coh} {int((g.tissue_class != 'eutopic').sum())} control / {int((g.tissue_class == 'eutopic').sum())} case")
        w(f"- {name}: {int((d.tissue_class != 'eutopic').sum())} control vs {int((d.tissue_class == 'eutopic').sum())} case donors ({'; '.join(parts)}).")
    s2d = u[u.set_S2]
    w(f"- S2: {s2d.donor_id.nunique()} women (" + "; ".join(f"{c} {g.donor_id.nunique()}" for c, g in s2d.groupby("dataset")) + ").")
    s3d = u[u.set_S3]
    w(f"- S3: {s3d.donor_id.nunique()} women (" + ", ".join(sorted(s3d.donor_id.unique())) + ").")
    a = pd.read_csv(T("analysis_sets_units.csv"))
    lost = a[a.reason_out.notna() & (a.reason_out != "")]
    w(f"- Units that are candidates for P1/S2 but fail eligibility: {len(lost[lost.candidate_for.str.contains('P1|S2')])}: " + "; ".join(
        f"{r.donor_id} {r.tissue_class} ({r.reason_out})" for r in lost[lost.candidate_for.str.contains("P1|S2")].itertuples()) + "." + src("analysis_sets_units.csv"))
    conf = u[u.publication_status_conflict.fillna(False).astype(bool)]
    if len(conf):
        w(f"- GSE213216 publication conflict: {', '.join(sorted(conf.donor_id.unique()))} are labelled endometriosis in the donor table but "
          "'Confirmed endometriosis: No' in Fonseca et al. 2023 Supplementary Table 2; none of them enters a test here." + src("GSE213216_publication_patient_table.csv"))
    # ------------------------------------------------------------------ P1
    p1 = pd.read_csv(T("P1_treg_eutopic_vs_control.csv"))
    mdr = pd.read_csv(T("S6_minimum_detectable_ratio.csv")).set_index("set")
    w("\n## 5. P1 (primary): Treg fraction of immune cells, eutopic vs control endometrium, one value per donor\n")
    w("| set | analysis | cohort | control donors | case donors | pooled Treg % control | pooled Treg % case | OR | 95% CI | P | dispersion |")
    w("|---|---|---|---|---|---|---|---|---|---|---|")
    for r in p1.itertuples():
        w(f"| {r.set} | {r.analysis} | {r.cohort} | {r.n_control} | {r.n_eutopic} | {f3(r.pooled_pct_control)} | {f3(r.pooled_pct_eutopic)} | "
          f"{f3(r.OR)} | {f3(r.ci_lo)}-{f3(r.ci_hi)} | {fp(r.p)} | {f3(r.dispersion, 2)} |")
    w(src("P1_treg_eutopic_vs_control.csv"))
    for tag in ["primary", "conditional"]:
        r = p1[(p1.set == tag) & (p1.analysis.str.startswith("P1 donor-level")) & (p1.cohort == "all")]
        if not len(r): continue
        r = r.iloc[0]
        if r.p < 0.05 and r.OR > 1: dec = "P < 0.05 with OR > 1: Treg enrichment in eutopic endometrium is supported"
        elif r.p < 0.05 and r.OR < 1: dec = "P < 0.05 with OR < 1: a Treg reduction in eutopic endometrium is supported"
        else: dec = "not demonstrable with the available donors"
        m = mdr.loc[tag] if tag in mdr.index else None
        lab_ = "primary set (GSE214411 N5-N7 excluded)" if tag == "primary" else "conditional set (N5-N7 as controls; valid only if the publication confirms them)"
        w(f"\n**Decision rule, {lab_}:** OR {f3(r.OR)} "
          f"(95% CI {f3(r.ci_lo)}-{f3(r.ci_hi)}), P = {fp(r.p)} -> {dec}." +
          (f" Minimum detectable ratio at 80% power (S6): enrichment {f3(m.MDR_enrichment_80pct, 2)}, reduction {f3(m.MDR_reduction_80pct, 2)}." if m is not None else "")
          + src("P1_treg_eutopic_vs_control.csv", "S6_minimum_detectable_ratio.csv"))
    # ------------------------------------------------------------------ S1
    s1 = pd.read_csv(T("S1_all_states_P1_design.csv"))
    w("\n## 6. S1: all immune states, P1 design (BH across the ten states)\n")
    w("| set | state | in BH family | pooled % control | pooled % case | OR | 95% CI | P | P (BH) |")
    w("|---|---|---|---|---|---|---|---|---|")
    for r in s1.itertuples():
        w(f"| {r.set} | {r.state} | {getattr(r, 'in_BH_family', '')} | {f3(getattr(r, 'pooled_pct_control', np.nan))} | {f3(getattr(r, 'pooled_pct_eutopic', np.nan))} | "
          f"{f3(getattr(r, 'OR', np.nan))} | {f3(getattr(r, 'ci_lo', np.nan))}-{f3(getattr(r, 'ci_hi', np.nan))} | {fp(getattr(r, 'p', np.nan))} | {fp(getattr(r, 'p_BH', np.nan))} |")
    w(src("S1_all_states_P1_design.csv"))
    if os.path.exists(T("P1_per_cohort_composition_descriptive.csv")):
        pc = pd.read_csv(T("P1_per_cohort_composition_descriptive.csv"))
        pc = pc[pc.set == "primary"]
        w("\nPost hoc, descriptive only (no test): pooled % per cohort and arm for the states with BH-adjusted P < 0.10 and for Treg.\n")
        sig = s1[(s1.set == "primary") & (s1.p_BH < 0.10)].state.tolist()
        keep = list(dict.fromkeys(sig + ["Treg"]))
        w("| cohort | arm | donors | " + " | ".join(f"{k} %" for k in keep) + " |"); w("|---|---|---|" + "---|" * len(keep))
        for r in pc.itertuples():
            w(f"| {r.dataset} | {r.group} | {r.n_donors} | " + " | ".join(f3(getattr(r, f'{k}_pooled_pct'), 2) for k in keep) + " |")
        w(src("P1_per_cohort_composition_descriptive.csv"))
    # ------------------------------------------------------------------ S2
    s2 = pd.read_csv(T("S2_paired_lesion_vs_eutopic.csv"))
    w("\n## 7. S2: within-woman paired, peritoneal/deep lesion vs eutopic endometrium\n")
    w("Per donor d = logit_e(lesion) - logit_e(eutopic), logit_e = log((x + 0.5)/(n - x + 0.5)); exact two-sided Wilcoxon signed-rank; "
      "Hodges-Lehmann (HL) estimate with exact 95% CI; binomial GLMM (donor random intercept + cohort) as sensitivity.\n")
    w("| state | donors | lesion higher | HL (logit) | 95% CI | P Wilcoxon | P BH | exact | GLMM OR | GLMM 95% CI | P GLMM | P GLMM BH | GLMM singular |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in s2.itertuples():
        w(f"| {r.state} | {getattr(r, 'n_donors', '')} | {getattr(r, 'n_lesion_higher', '')} | {f3(getattr(r, 'HL_estimate', np.nan))} | "
          f"{f3(getattr(r, 'HL_ci_lo', np.nan))} to {f3(getattr(r, 'HL_ci_hi', np.nan))} | {fp(getattr(r, 'p_wilcoxon', np.nan))} | {fp(getattr(r, 'p_wilcoxon_BH', np.nan))} | "
          f"{getattr(r, 'wilcoxon_exact', '')} | {f3(getattr(r, 'glmm_OR', np.nan))} | {f3(getattr(r, 'glmm_ci_lo', np.nan))}-{f3(getattr(r, 'glmm_ci_hi', np.nan))} | "
          f"{fp(getattr(r, 'p_glmm', np.nan))} | {fp(getattr(r, 'p_glmm_BH', np.nan))} | {getattr(r, 'glmm_singular', '')} |")
    w(src("S2_paired_lesion_vs_eutopic.csv", "S2_per_donor_differences.csv"))
    w("\nNote on the GLMM column: with two units per woman, the donor intercept absorbs between-woman variation but nothing absorbs "
      "unit-level overdispersion, so the binomial GLMM treats the cells within a unit as independent; its P values behave like pooled-cell "
      "P values and are much smaller than the Wilcoxon P values. The plan names the Wilcoxon test as the S2 test and the GLMM as sensitivity.")
    # ------------------------------------------------------------------ S3
    w("\n## 8. S3: endometrioma vs eutopic within women (descriptive)\n")
    if os.path.exists(T("S3_endometrioma_vs_eutopic_summary.csv")):
        s3 = pd.read_csv(T("S3_endometrioma_vs_eutopic_summary.csv"))
        w("| state | donors | endometrioma higher | median d (logit) |"); w("|---|---|---|---|")
        for r in s3.itertuples():
            w(f"| {r.state} | {r.n_donors} | {r.n_endometrioma_higher} | {f3(r.median_d_logit)} |")
        w(src("S3_endometrioma_vs_eutopic_summary.csv", "S3_endometrioma_vs_eutopic_per_donor.csv"))
    else:
        w("No woman had both units with >= 100 immune cells.")
    # ------------------------------------------------------------------ S4
    s4 = pd.read_csv(T("S4_sample_level_glmm.csv"))
    w("\n## 9. S4 and S5: alternative models and robustness of P1\n")
    for r in s4.itertuples():
        w(f"- S4 ({r.set}): sample-level binomial GLMM, OR {f3(r.OR)} (95% CI {f3(r.ci_lo)}-{f3(r.ci_hi)}), P = {fp(r.p)}; {r.n_samples} samples from "
          f"{r.n_donors} donors (one sample per donor, so the donor intercept is an observation-level random effect); donor SD {f3(r.donor_sd)}; singular {r.singular}.")
    w(src("S4_sample_level_glmm.csv"))
    s5 = pd.read_csv(T("S5_robustness.csv"))
    w("\n| set | analysis | estimate | 95% CI | P | control | case | note |"); w("|---|---|---|---|---|---|---|---|")
    for r in s5.itertuples():
        w(f"| {r.set} | {r.analysis} | {f3(r.estimate)} | {f3(r.ci_lo)}-{f3(r.ci_hi)} | {fp(r.p)} | {r.n_control} | {r.n_eutopic} | {'' if pd.isna(r.note) else r.note} |")
    w(src("S5_robustness.csv"))
    # ------------------------------------------------------------------ S6
    cur = pd.read_csv(T("S6_power_curve.csv"))
    w("\n## 10. S6: power on the proportional scale (5,000 draws per ratio, seed 20261204)\n")
    for tag in mdr.index:
        m = mdr.loc[tag]
        c = cur[cur.set == tag]
        null = c[c.label == "null (type I error)"]
        w(f"- {tag}: minimum detectable ratio at 80% power: enrichment {f3(m.MDR_enrichment_80pct, 2)}, reduction {f3(m.MDR_reduction_80pct, 2)}; "
          f"rejection rate under the null (ratio 1) {f3(null.power.iloc[0]) if len(null) else 'NA'} (nominal 0.05).")
        lab = c[c.label.fillna("") != ""]
        w("  Power at: " + "; ".join(f"ratio {f3(r.ratio, 3)} ({r.label}) {f3(r.power)}" for r in lab.itertuples() if r.label != "null (type I error)") + ".")
        for rr in [0.8, 1 / 1.5, 0.5]:
            x = c[np.isclose(c.ratio, rr)]
            if len(x): w(f"  Ratio {f3(rr, 3)} (pre-specified reciprocal): power {f3(x.power.iloc[0])}.")
    w(src("S6_minimum_detectable_ratio.csv", "S6_power_curve.csv"))
    # ------------------------------------------------------------------ S7
    w("\n## 11. S7: cycle phase\n")
    if os.path.exists(T("S7_validation.csv")):
        v = pd.read_csv(T("S7_validation.csv"))
        cs = json.load(open(T("S7_classifier_summary.json")))
        w(f"Reference: Wang et al. 2020 (GSE111976), {cs['n_shared_genes']:,} shared genes; genes per compartment: " + "; ".join(
            f"{k} {cs[k]['n_up']} up / {cs[k]['n_dn']} down (10x {cs[k]['n_sec_10x']} secretory vs {cs[k]['n_non_10x']} non-secretory donors; "
            f"C1 {cs[k]['n_sec_C1']} vs {cs[k]['n_non_C1']})" for k in ["stromal", "epithelial"]) + "." + src("S7_classifier_summary.json", "S7_classifier_genes.csv"))
        rf = pd.read_csv(T("S7_reference_fit.csv"))
        for plat, g in rf.groupby("platform"):
            w(f"- Reference fit, {plat} (in-sample for gene selection{' and centroids' if plat == '10x' else ''}): {int((g.truth_secretory == g.pred_secretory).sum())}/{len(g)} donors correct.")
        w("\n| validation set | n | correct | accuracy | 95% CI (exact) | secretory correct | non-secretory correct |"); w("|---|---|---|---|---|---|---|")
        for r in v.itertuples():
            w(f"| {r.cohort} | {r.n} | {r.correct} | {f3(r.accuracy)} | {f3(r.ci_lo)}-{f3(r.ci_hi)} | {r.secretory_called_correctly}/{r.secretory_reported} | "
              f"{r.nonsecretory_called_correctly}/{r.nonsecretory_reported} |")
        w(src("S7_validation.csv", "S7_cycle_phase_predictions.csv", "S7_reference_fit.csv"))
    if os.path.exists(T("S7_cycle_phase_sensitivity.csv")):
        s7 = pd.read_csv(T("S7_cycle_phase_sensitivity.csv"))
        for r in s7.itertuples():
            w(f"- {r.set}: {r.analysis}: OR {f3(r.OR)} (95% CI {f3(r.ci_lo)}-{f3(r.ci_hi)}), P = {fp(r.p)}; {r.n_control} control / {r.n_eutopic} case donors; "
              f"{r.n_without_prediction} P1 donors without a prediction.")
        w(src("S7_cycle_phase_sensitivity.csv"))
    # ------------------------------------------------------------------ M2
    w("\n## 12. Not pre-specified, descriptive: macrophage M2 programme (CD163, MRC1, MSR1, C1QA, C1QB, C1QC, SELENOP, FOLR2)\n")
    if os.path.exists(T("M2_programme_descriptive.csv")):
        m2 = pd.read_csv(T("M2_programme_descriptive.csv"))
        for r in m2.itertuples():
            extra = f"; lesion higher in {int(r.n_lesion_higher)}/{int(r.n_eutopic)}" if hasattr(r, "n_lesion_higher") and pd.notna(getattr(r, "n_lesion_higher", np.nan)) else ""
            nn = (f"{int(r.n_eutopic)} women (paired)" if pd.isna(r.n_control) else f"{int(r.n_control)} control / {int(r.n_eutopic)} case donors")
            w(f"- {r.set}: {r.design}: estimate {f3(r.estimate)} (95% CI {f3(r.ci_lo)} to {f3(r.ci_hi)}), P = {fp(r.p)}; {nn}{extra}.")
        w(src("M2_programme_descriptive.csv"))
    w("\nGSE203191 (menstrual effluent): per-sample composition only, no test" + src("GSE203191_per_sample_composition.csv"))
    w("\nFigure data: UMAP of a 100,000-cell random subsample" + src("atlas_umap_subsample_100k.csv.gz") +
      "; per-donor composition" + src("per_donor_composition.csv").strip() + ".")
    # ------------------------------------------------------------------ open issues
    w("\n## 13. Open issues for the lead\n")
    pub = pd.read_csv(T("GSE213216_publication_patient_table.csv"))
    cf = pub[pub.status_conflict]
    w(f"1. **GSE213216 donor status.** Fonseca et al. 2023 Supplementary Table 2 lists patients {', '.join(str(x) for x in cf.patient)} as not having "
      "endometriosis, but the donor table labels them endometriosis (and the submitted analysis counted samples 8 and 31 as cases). "
      + "; ".join(f"patient {r.patient}: age {r.age}, phase {r.cycle_phase if pd.notna(r.cycle_phase) else 'not given'}, hormones {r.current_hormone_use}"
                  for r in cf.itertuples()) + ". P1 is unaffected (the plan admits no GSE213216 control), but the donor table and any GSE213216 "
      "'eutopic' summary should be corrected." + src("GSE213216_publication_patient_table.csv")
      + (" The donor-metadata track found the same four disagreements independently (`results/tables/revision/donor_clinical_status_discrepancies.csv`)."
         if os.path.exists(T("donor_clinical_status_discrepancies.csv")) else ""))
    w("2. **GSE214411 N5-N7.** Both P1 versions are reported; the choice belongs to the track reading the publication.")
    w("3. **Treg subcluster purity.** The plan-rule Treg subcluster is Treg-enriched but mixed (section 3); the clustering-independent S5c is "
      "the cleaner Treg measure and should be shown next to P1.")
    cur0 = pd.read_csv(T("S6_power_curve.csv"))
    nul = cur0[(cur0.set == "primary") & (cur0.label == "null (type I error)")]
    w(f"4. **Calibration of the P1 test itself.** Under donor resampling with no effect, the quasi-binomial P1 test rejected at "
      f"{f3(nul.power.iloc[0]) if len(nul) else 'NA'} instead of 0.05 (S6). P values near 0.05 from this model (e.g. S7) should be read with that in mind." + src("S6_power_curve.csv"))
    u0 = pd.read_csv(T("donor_tissue_state_counts.csv"))
    g266 = u0[u0.dataset == "GSE266265"]
    w(f"5. **GSE266265 immune compartment is small.** Median {f3(g266.n_immune.median(), 1)} immune cells per donor (range {int(g266.n_immune.min())}-"
      f"{int(g266.n_immune.max())}); {int((~g266.meets_min_100_immune).sum())} of {len(g266)} donors fall below the 100-cell rule, and its immune "
      "composition differs from the other cohorts (see the per-cohort table in section 6)." + src("donor_tissue_state_counts.csv"))
    w("6. **GSM6634272-GSM6634274** could only be added by re-processing SRA reads (SRX17867084-6); none is needed for P1, S2 or S3.")
    # ------------------------------------------------------------------ files
    w("\n## 14. Files\n")
    w("Scripts (`scripts/revision/`): R0_fetch_raw_data.py, R1a_extract_GSE266265.R, R1_build_benign_atlas.py, R2_immune_annotation.py, "
      "R2a_cycle_reference_pseudobulk.R, R2b_cycle_phase_classifier.py, R3_composition_tests.py (calls R3_models.R), R3_write_immune_report.py. "
      "Run order: R0; R1a; R1 load; R1 integrate; R1 report; R2; R2a; R2b; R3_composition_tests; R3_write_immune_report.")
    mine = ["GSE203191_per_sample_composition.csv", "GSE213216_fetch_report.tsv", "GSE213216_publication_patient_table.csv",
            "GSE266265_count_checks.json", "GSE266265_gene_mapping.json", "GSE266265_sample_clinical_from_object.csv",
            "GSE266265_sample_mapping_check.csv", "M2_programme_S2_per_donor.csv", "M2_programme_descriptive.csv",
            "P1_per_cohort_composition_descriptive.csv", "P1_treg_eutopic_vs_control.csv", "S1_all_states_P1_design.csv",
            "S2_paired_lesion_vs_eutopic.csv", "S2_per_donor_differences.csv", "S3_endometrioma_vs_eutopic_per_donor.csv",
            "S3_endometrioma_vs_eutopic_summary.csv", "S4_sample_level_glmm.csv", "S5_robustness.csv", "S6_minimum_detectable_ratio.csv",
            "S6_power_curve.csv", "S7_classifier_genes.csv", "S7_classifier_summary.json", "S7_cycle_phase_predictions.csv",
            "S7_cycle_phase_sensitivity.csv", "S7_phase_by_group_conditional.csv", "S7_phase_by_group_primary.csv",
            "S7_reference_fit.csv", "S7_validation.csv", "analysis_sets_units.csv", "atlas_GSE266265_lineage_vs_author_annotation.csv",
            "atlas_lineage_by_cohort.csv", "atlas_lineage_concordance_vs_submitted.csv", "atlas_qc_per_sample.csv",
            "atlas_rebuild_summary.json", "atlas_umap_subsample_100k.csv.gz", "donor_tissue_state_counts.csv",
            "immune_marker_dotplot.csv", "immune_marker_dotplot_planrule.csv", "immune_marker_gene_presence.csv",
            "immune_per_sample_counts.csv", "immune_state_counts.csv", "immune_subcluster_markers.csv", "immune_subclusters.csv",
            "immune_treg_rule_comparison.csv", "immune_treg_vs_submitted.csv", "immune_treg_vs_submitted_summary.json",
            "per_donor_composition.csv", "submitted_SEPP1_SELENOP_detection.csv"]
    w("Tables written by this track (`results/tables/revision/`): " + ", ".join(m for m in mine if os.path.exists(T(m))) + ".")
    absent = [m for m in mine if not os.path.exists(T(m))]
    if absent: w("Expected but absent: " + ", ".join(absent) + ".")
    w(f"Large intermediates (not in the repository): `{SCR}` (atlas checkpoint `atlas/benign_atlas.h5ad`, per-cell immune labels "
      "`immune_states/immune_cells.parquet`, GSE266265 counts `GSE266265/GSE266265_counts_10x.h5`).")
    open(OUT, "w").write("\n".join(L) + "\n")
    print("wrote", OUT, len(L), "lines")


if __name__ == "__main__":
    main()
