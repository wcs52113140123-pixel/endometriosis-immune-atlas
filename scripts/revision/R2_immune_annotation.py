"""
R2_immune_annotation.py -- immune sub-clustering and immune-state annotation on the rebuilt
benign atlas (plan section 2; docs/revision/immune_track_implementation_decisions.md, part B).

Run from the repository root after R1_build_benign_atlas.py:
    python scripts/revision/R2_immune_annotation.py

Reproduces the archived interactive code (docs/revision/archived_pipeline_code.json, keys
immune_sub_453 and immune_annot_455) exactly:
  immune cells = lineages T_NK, Myeloid, B_Plasma, Mast; counts -> normalize_total(1e4) -> log1p;
  2,000 HVG (batch_key='dataset'); scale(max_value=10); 40 PCs; harmonypy on 'gsm'
  (max_iter_harmony=20); 15 neighbours; Leiden 1.2 (igraph, 2 iterations, undirected);
  programme scores (score_genes) and, per subcluster, the label of the imm_mk marker set with the
  highest mean score (PRIMARY rule; Treg set = FOXP3, IL2RA).
Also computed (decisions B2, B5, E):
  * plan-text Treg rule: the one subcluster with the highest mean FOXP3/IL2RA/CTLA4/IKZF2/TNFRSF18
    score is Treg (every other subcluster keeps its argmax label, or its second-best label if its
    argmax was Treg);
  * clustering-independent Treg: T_NK cells with >= 1 CD3D/CD3E/CD3G count and >= 1 FOXP3 count;
  * M2 programme with SELENOP (the archived list used the retired symbol SEPP1).
The only implementation difference: scores use the log-normalised immune matrix with
use_raw=False; in the archived code imm.raw held the identical log-normalised values.

Outputs
  scratch ($EAOC_SCRATCH/immune_states/): immune_cells.parquet (per-cell labels and scores),
           immune_embedding.npz (Harmony PCs), R2_log.txt
  results/tables/revision/: immune_subclusters.csv, immune_state_counts.csv,
           immune_marker_dotplot.csv, immune_treg_rule_comparison.csv,
           immune_marker_gene_presence.csv, immune_per_sample_counts.csv,
           immune_treg_vs_submitted.csv (+ _summary.json), atlas_umap_subsample_100k.csv.gz
"""
import os, sys, json, time, warnings
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_v, "32")
import numpy as np, pandas as pd, scipy.sparse as sp, scipy.stats as ss
import scanpy as sc, anndata as ad, harmonypy

warnings.simplefilter("ignore"); sc.settings.verbosity = 1
REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
_SCRATCH_ROOT = os.environ.get("EAOC_SCRATCH_ROOT", os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "scratch"))  # large intermediates; see scripts/revision/README.md
SCR = os.environ.get("EAOC_SCRATCH", os.path.join(_SCRATCH_ROOT, "immune"))
ATLAS = os.path.join(SCR, "atlas", "benign_atlas.h5ad")
OUT = os.path.join(SCR, "immune_states"); os.makedirs(OUT, exist_ok=True)
TAB = os.environ.get("EAOC_TABLES", os.path.join(REPO, "results", "tables", "revision")); os.makedirs(TAB, exist_ok=True)
LOG = os.path.join(OUT, "R2_log.txt")
IMMUNE_LINEAGES = ["T_NK", "Myeloid", "B_Plasma", "Mast"]

# ---- gene sets exactly as in immune_annot_455 (SEPP1 -> SELENOP, see docstring) ----
PROG = {
    "M2_macrophage": ["CD163", "MRC1", "MSR1", "C1QA", "C1QB", "C1QC", "SELENOP", "FOLR2"],
    "M1_macrophage": ["IL1B", "TNF", "CXCL9", "CXCL10", "CXCL11", "SOCS3", "IL6"],
    "CD8_exhaustion": ["PDCD1", "HAVCR2", "LAG3", "TIGIT", "CTLA4", "TOX", "ENTPD1"],
    "NK_cytotoxicity": ["NKG7", "GNLY", "PRF1", "GZMB", "KLRD1", "NCAM1", "FCGR3A"],
    "Treg": ["FOXP3", "IL2RA", "CTLA4", "IKZF2", "TNFRSF18"],
    "cDC": ["CLEC9A", "CD1C", "FCER1A", "LAMP3"],
}
IMM_MK = {"CD8T": ["CD8A", "CD8B"], "CD4T": ["CD4", "IL7R", "CD40LG"], "Treg": ["FOXP3", "IL2RA"],
          "NK": ["NKG7", "GNLY", "NCAM1", "KLRD1"], "Macrophage": ["CD68", "C1QA", "LYZ"],
          "Mono": ["FCN1", "VCAN", "S100A8"], "cDC": ["CLEC9A", "CD1C", "FCER1A"],
          "pDC": ["LILRA4", "GZMB", "IRF7"], "B": ["MS4A1", "CD79A"], "Plasma": ["MZB1", "IGHG1"],
          "Mast": ["TPSAB1", "CPA3", "MS4A2"]}
TEN_STATES = ["B", "CD4T", "CD8T", "Macrophage", "Mast", "Mono", "NK", "Plasma", "Treg", "pDC"]
# dot-plot genes: the submitted annotation_marker_dotplot.csv sets, + cDC and TNFRSF18
DOT = {"CD4T": ["CD3D", "CD3E", "IL7R", "CCR7"], "CD8T": ["CD8A", "CD8B", "GZMK"],
       "Treg": ["FOXP3", "IL2RA", "CTLA4", "IKZF2", "TNFRSF18"], "NK": ["NKG7", "GNLY", "KLRD1", "NCAM1"],
       "B": ["MS4A1", "CD79A", "CD19"], "Plasma": ["MZB1", "JCHAIN", "XBP1"],
       "Macrophage": ["CD68", "CD163", "MRC1", "C1QA"], "Mono": ["LYZ", "S100A8", "FCN1", "VCAN"],
       "cDC": ["CLEC9A", "CD1C", "FCER1A"], "pDC": ["LILRA4", "CLEC4C", "IRF7"],
       "Mast": ["TPSAB1", "CPA3", "KIT"]}


def log(*a):
    s = time.strftime("%H:%M:%S ") + " ".join(str(x) for x in a)
    print(s, flush=True)
    with open(LOG, "a") as f: f.write(s + "\n")


def main():
    A = ad.read_h5ad(ATLAS, backed="r")   # X = raw counts (float32), obs incl. celltype, obsm X_umap
    log("atlas", A.shape)
    # ---------------- figure data: 100k-cell UMAP subsample (labels added below) -------------
    rng = np.random.default_rng(20261204)
    sub_idx = np.sort(rng.choice(A.n_obs, size=min(100_000, A.n_obs), replace=False))
    umap_sub = pd.DataFrame(A.obsm["X_umap"][sub_idx], index=A.obs_names[sub_idx], columns=["UMAP1", "UMAP2"])
    for c in ["dataset", "gsm", "donor_id", "donor_status", "tissue_class", "celltype"]:
        umap_sub[c] = A.obs[c].values[sub_idx]

    # ---------------- immune_sub_453 --------------------------------------------------------
    imm = A[A.obs.celltype.isin(IMMUNE_LINEAGES).values].to_memory(); A.file.close(); del A
    imm.X = sp.csr_matrix(imm.X, dtype=np.float32)
    log("immune cells:", imm.n_obs)
    counts = imm.X.copy()
    sc.pp.normalize_total(imm, 1e4); sc.pp.log1p(imm)
    sc.pp.highly_variable_genes(imm, n_top_genes=2000, batch_key="dataset")
    iw = imm[:, imm.var.highly_variable].copy(); sc.pp.scale(iw, max_value=10); sc.tl.pca(iw, n_comps=40)
    ho = harmonypy.run_harmony(iw.obsm["X_pca"], imm.obs, ["gsm"], max_iter_harmony=20)
    Zc = np.asarray(ho.Z_corr); imm.obsm["X_ph"] = Zc if Zc.shape[0] == imm.n_obs else Zc.T
    del iw, ho
    sc.pp.neighbors(imm, use_rep="X_ph", n_neighbors=15)
    sc.tl.leiden(imm, resolution=1.2, flavor="igraph", n_iterations=2, directed=False)
    log("immune subclusters:", imm.obs.leiden.nunique())

    # ---------------- immune_annot_455 --------------------------------------------------------
    vn = set(imm.var_names)
    used = {}
    for k, v in PROG.items():
        g = [x for x in v if x in vn]; used[f"prog_{k}"] = g
        sc.tl.score_genes(imm, g, score_name=k, use_raw=False)
    for k, v in IMM_MK.items():
        g = [x for x in v if x in vn]; used[f"mk_{k}"] = g
        sc.tl.score_genes(imm, g, score_name=f"m_{k}", use_raw=False)
    mcols = [f"m_{k}" for k in IMM_MK]
    cl_means = imm.obs.groupby("leiden", observed=True)[mcols].mean()
    assign = cl_means.idxmax(axis=1).str[2:]
    imm.obs["immune_state"] = imm.obs.leiden.map(assign).astype(str)

    # plan-text rule: single subcluster with the highest 5-gene Treg programme mean
    treg5 = imm.obs.groupby("leiden", observed=True)["Treg"].mean()
    top = treg5.idxmax()
    second = cl_means.apply(lambda r: r.drop("m_Treg").idxmax()[2:], axis=1)
    plan_assign = assign.copy()
    for cl in plan_assign.index:
        if cl == top: plan_assign[cl] = "Treg"
        elif plan_assign[cl] == "Treg": plan_assign[cl] = second[cl]
    imm.obs["immune_state_planrule"] = imm.obs.leiden.map(plan_assign).astype(str)

    # clustering-independent Treg (decision B5) on raw counts
    gi = {g: i for i, g in enumerate(imm.var_names)}
    C = counts.tocsc()
    def pos(g):
        return (np.asarray(C[:, gi[g]].todense()).ravel() > 0) if g in gi else np.zeros(imm.n_obs, bool)
    cd3 = pos("CD3D") | pos("CD3E") | pos("CD3G")
    foxp3 = pos("FOXP3")
    imm.obs["T_cd3pos"] = (imm.obs.celltype.astype(str).values == "T_NK") & cd3
    imm.obs["Treg_foxp3"] = imm.obs["T_cd3pos"].values & foxp3
    del C

    # ---------------- per-cell table ------------------------------------------------------------
    keep = ["dataset", "gsm", "donor_id", "donor_status", "tissue_class", "celltype", "leiden",
            "immune_state", "immune_state_planrule", "T_cd3pos", "Treg_foxp3", "n_genes_by_counts",
            "total_counts", "pct_counts_mt"] + list(PROG) + mcols
    cells = imm.obs[keep].copy(); cells["leiden"] = cells.leiden.astype(str)
    for c in ["dataset", "gsm", "donor_id", "donor_status", "tissue_class", "celltype"]:
        cells[c] = cells[c].astype(str)
    cells.to_parquet(os.path.join(OUT, "immune_cells.parquet"))
    np.savez_compressed(os.path.join(OUT, "immune_embedding.npz"), X_ph=imm.obsm["X_ph"].astype(np.float32),
                        obs_names=np.asarray(imm.obs_names))
    json.dump(used, open(os.path.join(OUT, "gene_sets_used.json"), "w"), indent=1)

    # ---------------- QC tables -----------------------------------------------------------------
    sub = pd.DataFrame({"n_cells": imm.obs.groupby("leiden", observed=True).size()})
    sub["state_primary"] = assign; sub["state_planrule"] = plan_assign
    sub["treg5_programme_mean"] = treg5
    sub = sub.join(cl_means)
    # margin between best and second-best marker set (annotation confidence)
    srt = np.sort(cl_means.values, axis=1)
    sub["margin_best_vs_second"] = srt[:, -1] - srt[:, -2]
    comp = imm.obs.groupby(["leiden", "dataset"], observed=True).size().unstack(fill_value=0)
    sub = sub.join(comp.add_prefix("n_"))
    sub.index.name = "leiden_subcluster"
    sub.sort_values("n_cells", ascending=False).to_csv(os.path.join(TAB, "immune_subclusters.csv"))

    sc_counts = pd.DataFrame({"n_cells_primary": imm.obs.immune_state.value_counts(),
                              "n_cells_planrule": imm.obs.immune_state_planrule.value_counts()}).fillna(0).astype(int)
    sc_counts["in_plan_ten_states"] = sc_counts.index.isin(TEN_STATES)
    for s in TEN_STATES:
        if s not in sc_counts.index:
            sc_counts.loc[s] = [0, 0, True]
    sc_counts.index.name = "state"
    sc_counts.to_csv(os.path.join(TAB, "immune_state_counts.csv"))

    rule = pd.crosstab(imm.obs.immune_state.rename("primary_code_rule"),
                       imm.obs.immune_state_planrule.rename("plan_text_rule"))
    rule.to_csv(os.path.join(TAB, "immune_treg_rule_comparison.csv"))
    same = bool((imm.obs.immune_state == "Treg").values.tolist() == (imm.obs.immune_state_planrule == "Treg").values.tolist())
    log("Treg primary clusters:", sorted(assign[assign == "Treg"].index.tolist()), "| plan-text cluster:", top,
        "| identical Treg cells:", same)

    # marker dot-plot tables (log-normalised expression): per state under each rule, and per subcluster
    X = imm.X.tocsc() if sp.issparse(imm.X) else sp.csc_matrix(imm.X)
    for fname, labels in [("immune_marker_dotplot.csv", imm.obs.immune_state.values),
                          ("immune_marker_dotplot_planrule.csv", imm.obs.immune_state_planrule.values),
                          ("immune_subcluster_markers.csv", imm.obs.leiden.astype(str).values)]:
        rows = []
        groups = sorted(pd.unique(labels))
        for gs, genes in DOT.items():
            for g in genes:
                if g not in gi:
                    rows.append(dict(group="ALL", gene=g, gene_state=gs, n_cells=0, mean_expr=np.nan, frac_pos=np.nan, note="gene absent")); continue
                col = np.asarray(X[:, gi[g]].todense()).ravel()
                for s in groups:
                    m = labels == s
                    rows.append(dict(group=s, gene=g, gene_state=gs, n_cells=int(m.sum()), mean_expr=float(col[m].mean()),
                                     frac_pos=float((col[m] > 0).mean()), note=""))
        d = pd.DataFrame(rows)
        if fname == "immune_subcluster_markers.csv":
            d = d.rename(columns={"group": "leiden_subcluster"})
            d["state_primary"] = d.leiden_subcluster.map(assign); d["state_planrule"] = d.leiden_subcluster.map(plan_assign)
        else:
            d = d.rename(columns={"group": "state"})
        d.to_csv(os.path.join(TAB, fname), index=False)
    del X

    # marker-gene presence per cohort (features detected in each cohort's input)
    feats = {}
    for fn in os.listdir(os.path.join(SCR, "atlas")):
        if fn.startswith("features_") and fn.endswith(".json"):
            feats.update(json.load(open(os.path.join(SCR, "atlas", fn))))
    allg = sorted({g for v in list(PROG.values()) + list(IMM_MK.values()) + list(DOT.values()) for g in v} | {"CD3D", "CD3E", "CD3G", "FOXP3"})
    det = imm.obs.groupby("dataset", observed=True).size()
    pres = []
    for g in allg:
        r = {"gene": g, "in_atlas": g in gi}
        for coh, fs in feats.items(): r[f"feature_in_{coh}"] = g in set(fs)
        if g in gi:
            col = np.asarray(counts[:, gi[g]].todense()).ravel() > 0
            for coh in det.index: r[f"frac_immune_cells_pos_{coh}"] = float(col[imm.obs.dataset.values == coh].mean())
        pres.append(r)
    pd.DataFrame(pres).to_csv(os.path.join(TAB, "immune_marker_gene_presence.csv"), index=False)

    # per-sample counts (sample level; donor aggregation is done in R3). Operative annotation =
    # plan-text rule (decisions doc, addendum H); code-rule CD4T/Treg kept as extra columns.
    ps = cells.groupby(["dataset", "gsm", "immune_state_planrule"], observed=True).size().unstack(fill_value=0)
    for s in TEN_STATES + ["cDC"]:
        if s not in ps: ps[s] = 0
    ps["n_immune"] = ps[[c for c in ps.columns]].sum(1)
    g_ = ps.index.get_level_values("gsm")
    ps["CD4T_coderule"] = cells.assign(t=cells.immune_state == "CD4T").groupby("gsm").t.sum().reindex(g_).values
    ps["Treg_coderule"] = cells.assign(t=cells.immune_state == "Treg").groupby("gsm").t.sum().reindex(g_).values
    ps["Treg_foxp3"] = cells.groupby("gsm").Treg_foxp3.sum().reindex(g_).values
    ps["T_cd3pos"] = cells.groupby("gsm").T_cd3pos.sum().reindex(g_).values
    ps.reset_index().to_csv(os.path.join(TAB, "immune_per_sample_counts.csv"), index=False)

    # correlation with the submitted per-sample Treg % (overlapping samples)
    old = pd.read_csv(os.path.join(REPO, "results", "tables", "per_sample_treg_all3.csv"))
    new = ps.reset_index()[["dataset", "gsm", "n_immune"]].copy()
    new["Treg_pct_new"] = 100 * ps["Treg"].values / ps["n_immune"].values          # plan-text rule
    new["Treg_pct_new_coderule"] = 100 * ps["Treg_coderule"].values / ps["n_immune"].values
    new["Treg_pct_new_foxp3"] = 100 * ps["Treg_foxp3"].values / ps["n_immune"].values
    mm = old.merge(new, on=["gsm"], how="inner", suffixes=("_submitted", "_new"))
    mm.to_csv(os.path.join(TAB, "immune_treg_vs_submitted.csv"), index=False)
    summ = {"n_overlap": int(len(mm)),
            "annotation_used_for_new": "plan-text rule (Leiden subcluster with the highest 5-gene Treg score)",
            "treg_cells_code_rule_total": int(ps["Treg_coderule"].sum()),
            "spearman_rho_treg_pct_foxp3_definition": float(ss.spearmanr(mm.Treg_pct, mm.Treg_pct_new_foxp3)[0]) if len(mm) > 2 else None,
            "pearson_r_treg_pct": float(ss.pearsonr(mm.Treg_pct, mm.Treg_pct_new)[0]) if len(mm) > 2 else None,
            "spearman_rho_treg_pct": float(ss.spearmanr(mm.Treg_pct, mm.Treg_pct_new)[0]) if len(mm) > 2 else None,
            "pearson_r_n_immune": float(ss.pearsonr(mm.n_immune_submitted, mm.n_immune_new)[0]) if len(mm) > 2 else None,
            "by_dataset": {d: {"n": int(len(g)),
                               "spearman_rho_treg_pct": float(ss.spearmanr(g.Treg_pct, g.Treg_pct_new)[0]) if len(g) > 2 else None,
                               "median_submitted": float(g.Treg_pct.median()), "median_new": float(g.Treg_pct_new.median())}
                           for d, g in mm.groupby("dataset_submitted")}}
    json.dump(summ, open(os.path.join(TAB, "immune_treg_vs_submitted_summary.json"), "w"), indent=1)
    log("vs submitted:", summ)

    # UMAP subsample with state labels: 'state' = operative plan-text rule, 'state_coderule' = archived rule
    st = cells["immune_state_planrule"].reindex(umap_sub.index)
    umap_sub["state"] = np.where(st.isna(), umap_sub.celltype.astype(str), st.astype(str))
    st2 = cells["immune_state"].reindex(umap_sub.index)
    umap_sub["state_coderule"] = np.where(st2.isna(), umap_sub.celltype.astype(str), st2.astype(str))
    umap_sub.index.name = "cell"
    umap_sub.to_csv(os.path.join(TAB, "atlas_umap_subsample_100k.csv.gz"))
    log("done")


if __name__ == "__main__":
    main()
