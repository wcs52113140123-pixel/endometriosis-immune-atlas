"""
R2b_cycle_phase_classifier.py -- S7 reference-based menstrual-cycle phase classifier (plan section 4, S7),
specified in docs/revision/immune_track_implementation_decisions.md part D before it was run.

Run from the repository root after R1_build_benign_atlas.py and R2a_cycle_reference_pseudobulk.R:
    python scripts/revision/R2b_cycle_phase_classifier.py

Reference: Wang et al. 2020 Nat Med (GSE111976), C1 (19 women) and 10x (10 women) data, the
authors' donor-level phase_canonical; target = secretory vs non-secretory (menstrual+proliferative).
Compartments: stromal fibroblasts and unciliated epithelium (query: atlas lineages Stromal_Fib and
Epithelial). Pseudobulk log2(CPM + 1) over the genes shared by the reference and the atlas.
Genes: Welch t per platform (donors as units); same sign and |t| > 2 in both platforms; ranked by
the smaller |t|; 50 up + 50 down per compartment. Classifier: nearest centroid on the 10x reference,
score = Pearson r between (query - midpoint) and (secretory centroid - non-secretory centroid),
averaged over compartments with >= 20 cells; secretory if score > 0. Applied only to eutopic and
control endometrium. Validation: reported phases in GSE214411 (GEO) and GSE213216 (Fonseca et al.
2023 Supplementary Table 2; eutopic samples of women with a reported phase and no hormone use).

Outputs (results/tables/revision/): S7_cycle_phase_predictions.csv, S7_classifier_genes.csv,
S7_validation.csv, S7_reference_fit.csv
"""
import os, json
import numpy as np, pandas as pd, scipy.sparse as sp, scipy.stats as ss
import anndata as ad

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
_SCRATCH_ROOT = os.environ.get("EAOC_SCRATCH_ROOT", os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "scratch"))  # large intermediates; see scripts/revision/README.md
SCR = os.environ.get("EAOC_SCRATCH", os.path.join(_SCRATCH_ROOT, "immune"))
REF = os.path.join(SCR, "refs", "GSE111976")
TAB = os.environ.get("EAOC_TABLES", os.path.join(REPO, "results", "tables", "revision")); os.makedirs(TAB, exist_ok=True)
N_GENES, T_MIN, MIN_CELLS = 50, 2.0, 20
QUERY_CLASSES = ["eutopic", "control_endometrium", "control_endometrium_unconfirmed"]
LIN2COMP = {"Stromal_Fib": "stromal", "Epithelial": "epithelial"}


def logcpm(M):           # genes x samples counts -> log2(CPM + 1)
    return np.log2(M / M.sum(0, keepdims=True) * 1e6 + 1)


def welch(L, lab):
    a, b = L[:, lab], L[:, ~lab]
    t, _ = ss.ttest_ind(a, b, axis=1, equal_var=False)
    return t


def main():
    gm = pd.read_csv(os.path.join(SCR, "atlas", "gene_harmonisation_map.csv.gz"))
    obs = pd.read_csv(os.path.join(SCR, "atlas", "benign_atlas_obs.csv.gz"), index_col=0, low_memory=False)
    A = ad.read_h5ad(os.path.join(SCR, "atlas", "benign_atlas.h5ad"), backed="r")
    atlas_genes = pd.Index(A.var_names)
    # ---- reference 10x pseudobulk (Cell Ranger 3.0.0 symbols -> harmonised names) ----
    r10 = pd.read_csv(os.path.join(REF, "ref10x_pseudobulk.csv.gz")).set_index("gene")
    s30 = gm.dropna(subset=["symbol_GRCh38-3.0.0"]).drop_duplicates("symbol_GRCh38-3.0.0")
    map30 = dict(zip(s30["symbol_GRCh38-3.0.0"], s30.gene))
    r10.index = [map30.get(g, g) for g in r10.index]
    r10 = r10.groupby(level=0).sum()
    ph10 = pd.read_csv(os.path.join(REF, "GSE111976_summary_10x_donor_phase.csv.gz"))
    ph10 = dict(zip(ph10.donor.astype(str), ph10.phase_canonical))
    # ---- reference C1 pseudobulk ----
    c1 = pd.read_csv(os.path.join(REF, "GSE111976_ct.csv.gz"), index_col=0)
    c1a = pd.read_csv(os.path.join(REF, "GSE111976_summary_C1_day_donor_ctype.csv.gz")).rename(columns={"Unnamed: 0": "cell"})
    c1a["comp"] = c1a.cell_type.map({"Stromal fibroblasts": "stromal", "Unciliated epithelia": "epithelial"})
    c1a = c1a.dropna(subset=["comp"])
    tr = {}
    for col in [c for c in gm.columns if c.startswith("symbol_GRCh38")]:
        for s, g in zip(gm[col], gm.gene):
            if isinstance(s, str): tr.setdefault(s, g)
    c1.index = [g if g in set(gm.gene) else tr.get(g, g) for g in c1.index]
    c1 = c1.groupby(level=0).sum()
    pc1 = {f"{d}|{c}": c1[g.cell.tolist()].sum(1) for (d, c), g in c1a.groupby(["donor", "comp"])}
    pc1 = pd.DataFrame(pc1)
    ph1 = pd.read_csv(os.path.join(REF, "GSE111976_summary_C1_donor_phase.csv.gz"))
    ph1 = dict(zip(ph1.donor.astype(str), ph1.phase_canonical))
    # ---- shared gene universe ----
    U = sorted(set(r10.index) & set(pc1.index) & set(atlas_genes))
    # ---- query pseudobulks (sample x compartment) ----
    q = obs[obs.tissue_class.isin(QUERY_CLASSES) & obs.celltype.isin(LIN2COMP)].copy()
    q["comp"] = q.celltype.map(LIN2COMP)
    q["key"] = q.gsm + "|" + q.comp
    keys = sorted(q.key.unique())
    kidx = {k: i for i, k in enumerate(keys)}
    uidx = atlas_genes.get_indexer(U)
    QB = np.zeros((len(U), len(keys)))
    q["pos"] = obs.index.get_indexer(q.index)
    for gsm, g in q.groupby("gsm"):          # each sample's cells are one contiguous block of the atlas
        a, b = int(g.pos.min()), int(g.pos.max()) + 1
        X = sp.csr_matrix(A.X[a:b])[g.pos.values - a][:, uidx]
        rows_ = np.array([kidx[k] for k in g.key.values])
        G = sp.csr_matrix((np.ones(len(g)), (rows_, np.arange(len(g)))), shape=(len(keys), len(g)))
        QB += (G @ X).T.toarray()
    ncell = q.groupby("key").size()
    # ---- log-CPM on the shared universe ----
    R10 = r10.loc[U]; C1 = pc1.loc[U]
    L10, L1, LQ = logcpm(R10.values.astype(float)), logcpm(C1.values.astype(float)), logcpm(QB)
    genes_out, centroids = [], {}
    for comp in ["stromal", "epithelial"]:
        j10 = [i for i, c in enumerate(R10.columns) if c.split("|")[1] == comp]
        j1 = [i for i, c in enumerate(C1.columns) if c.split("|")[1] == comp]
        lab10 = np.array([ph10[R10.columns[i].split("|")[0]].startswith("secretory") for i in j10])
        lab1 = np.array([ph1[C1.columns[i].split("|")[0]].startswith("secretory") for i in j1])
        t10 = welch(L10[:, j10], lab10); t1 = welch(L1[:, j1], lab1)
        ok = np.isfinite(t10) & np.isfinite(t1) & (np.sign(t10) == np.sign(t1)) & (np.abs(t10) > T_MIN) & (np.abs(t1) > T_MIN)
        tmin = np.minimum(np.abs(t10), np.abs(t1))
        up = [i for i in np.argsort(-tmin) if ok[i] and t10[i] > 0][:N_GENES]
        dn = [i for i in np.argsort(-tmin) if ok[i] and t10[i] < 0][:N_GENES]
        sel = np.array(up + dn)
        for i in up: genes_out.append(dict(compartment=comp, gene=U[i], direction="up_in_secretory", t_10x=t10[i], t_C1=t1[i]))
        for i in dn: genes_out.append(dict(compartment=comp, gene=U[i], direction="down_in_secretory", t_10x=t10[i], t_C1=t1[i]))
        csec = L10[np.ix_(sel, j10)][:, lab10].mean(1); cnon = L10[np.ix_(sel, j10)][:, ~lab10].mean(1)
        centroids[comp] = dict(sel=sel, mid=(csec + cnon) / 2, diff=csec - cnon,
                               n_up=len(up), n_dn=len(dn), n_sec_10x=int(lab10.sum()), n_non_10x=int((~lab10).sum()),
                               n_sec_C1=int(lab1.sum()), n_non_C1=int((~lab1).sum()))

    def score(L, cols, comp):
        c = centroids[comp]
        return {col: float(np.corrcoef(L[c["sel"], i] - c["mid"], c["diff"])[0, 1]) for i, col in enumerate(cols)}

    # ---- reference fit (in-sample for 10x centroids and for gene selection; reported as such) ----
    rf = []
    for name, L, cols, ph in [("10x", L10, list(R10.columns), ph10), ("C1", L1, list(C1.columns), ph1)]:
        for comp in ["stromal", "epithelial"]:
            jj = [i for i, c in enumerate(cols) if c.split("|")[1] == comp]
            sc_ = score(L[:, jj], [cols[i] for i in jj], comp)
            for k, v in sc_.items():
                rf.append(dict(platform=name, donor=k.split("|")[0], compartment=comp, score=v,
                               phase_canonical=ph[k.split("|")[0]]))
    rf = pd.DataFrame(rf)
    rfd = rf.groupby(["platform", "donor", "phase_canonical"]).score.mean().reset_index()
    rfd["truth_secretory"] = rfd.phase_canonical.str.startswith("secretory")
    rfd["pred_secretory"] = rfd.score > 0
    rfd.to_csv(os.path.join(TAB, "S7_reference_fit.csv"), index=False)
    # ---- query scores ----
    sq = {}
    for comp in ["stromal", "epithelial"]:
        jj = [i for i, k in enumerate(keys) if k.endswith("|" + comp) and ncell.get(k, 0) >= MIN_CELLS]
        sq[comp] = score(LQ[:, jj], [keys[i] for i in jj], comp)
    meta = pd.read_csv(os.path.join(REPO, "data", "interim", "donor_metadata_revision.csv"))
    pub = pd.read_csv(os.path.join(TAB, "GSE213216_publication_patient_table.csv"))
    pub = pub.set_index("donor_id")
    clin_f = os.path.join(SCR, "GSE266265", "GSE266265_sample_clinical_from_object.csv")
    clin = pd.read_csv(clin_f) if os.path.exists(clin_f) else pd.DataFrame(columns=["sample"])
    clin["num"] = clin["sample"].astype(str).str.extract(r"(\d+)$")[0]
    clin = clin.drop_duplicates("num").set_index("num")
    rows = []
    for gsm in sorted(set(q.gsm)):
        m = meta[meta.gsm == gsm].iloc[0]
        s_st = sq["stromal"].get(f"{gsm}|stromal"); s_ep = sq["epithelial"].get(f"{gsm}|epithelial")
        vals = [v for v in (s_st, s_ep) if v is not None]
        sc_ = float(np.mean(vals)) if vals else np.nan
        rep, src = np.nan, ""
        if isinstance(m.cycle_phase_reported, str) and m.dataset == "GSE214411":
            rep, src = ("secretory" if m.cycle_phase_reported == "secretory" else "non-secretory"), "GEO characteristics"
        if m.dataset == "GSE213216" and m.donor_id in pub.index:
            pr = pub.loc[m.donor_id]
            if pr.cycle_phase in ("Luteal", "Follicular") and str(pr.current_hormone_use).strip() == "No":
                rep, src = ("secretory" if pr.cycle_phase == "Luteal" else "non-secretory"), "Fonseca 2023 Suppl. Table 2"
        auth, auth_raw, cday, prog = np.nan, "", np.nan, np.nan
        if m.dataset == "GSE266265":
            num = str(m.title).split("sample")[-1]
            if num in clin.index:
                auth_raw = str(clin.loc[num, "MenstrualCyclePhase"]); cday = clin.loc[num].get("CycleDay", np.nan)
                prog = clin.loc[num].get("ProgesteroneSerum", np.nan)
                auth = "secretory" if auth_raw.startswith("secretory") else ("non-secretory" if auth_raw == "proliferative" else np.nan)
        rows.append(dict(dataset=m.dataset, gsm=gsm, donor_id=m.donor_id, tissue_class=m.tissue_class,
                         n_stromal=int(ncell.get(f"{gsm}|stromal", 0)), n_epithelial=int(ncell.get(f"{gsm}|epithelial", 0)),
                         score_stromal=s_st, score_epithelial=s_ep, score=sc_,
                         phase_pred=("secretory" if sc_ > 0 else "non-secretory") if np.isfinite(sc_) else "none",
                         reported_phase=rep, reported_source=src,
                         gse266265_author_phase=auth_raw, gse266265_author_phase_binary=auth,
                         gse266265_cycle_day=cday, gse266265_serum_progesterone=prog))
    P = pd.DataFrame(rows)
    P.to_csv(os.path.join(TAB, "S7_cycle_phase_predictions.csv"), index=False)
    pd.DataFrame(genes_out).to_csv(os.path.join(TAB, "S7_classifier_genes.csv"), index=False)
    # ---- validation ----
    v = P[P.reported_phase.notna() & (P.phase_pred != "none")].copy()
    v["correct"] = v.reported_phase == v.phase_pred
    v3 = P[P.gse266265_author_phase_binary.notna() & (P.phase_pred != "none")].copy()
    v3["reported_phase"] = v3.gse266265_author_phase_binary
    v3["correct"] = v3.reported_phase == v3.phase_pred
    out = []
    for nm, g in [("GSE214411", v[v.dataset == "GSE214411"]), ("GSE213216", v[v.dataset == "GSE213216"]),
                  ("GSE214411+GSE213216 (plan validation)", v),
                  ("GSE266265 authors' phase (added, not pre-specified; periovulatory not scored)", v3)]:
        k, n = int(g.correct.sum()), len(g)
        ci = ss.binomtest(k, n).proportion_ci(confidence_level=0.95, method="exact") if n else None
        out.append(dict(cohort=nm, n=n, correct=k, accuracy=k / n if n else np.nan,
                        ci_lo=ci.low if ci else np.nan, ci_hi=ci.high if ci else np.nan,
                        secretory_reported=int((g.reported_phase == "secretory").sum()),
                        secretory_called_correctly=int(((g.reported_phase == "secretory") & g.correct).sum()),
                        nonsecretory_reported=int((g.reported_phase == "non-secretory").sum()),
                        nonsecretory_called_correctly=int(((g.reported_phase == "non-secretory") & g.correct).sum())))
    pd.DataFrame(out).to_csv(os.path.join(TAB, "S7_validation.csv"), index=False)
    json.dump({k: {kk: vv for kk, vv in c.items() if kk not in ("sel", "mid", "diff")} for k, c in centroids.items()} | {
        "n_shared_genes": len(U)}, open(os.path.join(TAB, "S7_classifier_summary.json"), "w"), indent=1)
    print(pd.DataFrame(out).to_string())


if __name__ == "__main__":
    main()
