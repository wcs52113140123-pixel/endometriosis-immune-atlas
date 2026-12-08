"""
R1_build_benign_atlas.py -- rebuild the integrated single-cell atlas on the six BENIGN cohorts
(GSE179640, GSE203191, GSE213216, GSE214411, GSE247695, GSE266265) for the revision
(docs/ANALYSIS_PLAN_revision.md section 2 and Addendum A).

Sample list: data/interim/donor_metadata_revision.csv, rows with in_atlas_rebuild == True
(organoid/cell-hashing, sorted-population and bulk libraries are out; the malignant and
non-tissue cohorts GSE224333/GSE224334/GSE291389 are never loaded).

Parameters reproduce scripts/01_load_qc_integrate.py exactly:
  QC 300 <= detected genes < 8000 and mitochondrial fraction < 20%; genes detected in >= 10 cells;
  normalize_total(1e4) + log1p; 3,000 HVG with batch_key='dataset' (scanpy default flavour);
  scale(max_value=10); 50 PCs; Harmony on 'gsm' (scripts/utils.run_harmony, max_iter 20);
  15 neighbours on the Harmony embedding; Leiden resolution 1.0 (igraph, 2 iterations, undirected);
  UMAP min_dist 0.3; lineage = per-Leiden-cluster argmax of mean marker scores
  (scripts/utils.annotate_lineage) with utils.MARKERS extended by Mast = TPSAB1, CPA3, KIT, MS4A2
  (the submitted atlas has a Mast lineage and an obs column sc_Mast, but utils.MARKERS lists seven).

Implementation differences from 01_load_qc_integrate.py (forced by the new inputs; no parameter
changes):
  * Gene symbols are harmonised through Ensembl gene IDs, because three Cell Ranger references are
    mixed (GRCh38-1.2.0 in GSE214411; 3.0.0 in most GSE179640/GSE213216/GSE203191 libraries;
    2020-A in GSE247695 and some GSE179640/GSE213216 libraries). Each Ensembl ID takes its 2020-A
    symbol, else its 3.0.0 symbol, else its 1.2.0 symbol; duplicate symbols are made unique in a
    fixed order. GSE266265 (Salmon-alevin, symbols only) is mapped by symbol, with retired symbols
    translated through the older references. The original script joined on raw symbols, which
    split renamed genes (e.g. SEPP1/SELENOP) into separate zero-filled features.
  * adata.raw is not stored. In 01_load_qc_integrate.py raw is set after log1p and the full
    object is never subset, so raw.X == X when annotate_lineage scores genes; scoring with
    use_raw=False is numerically identical and avoids a third copy of a ~1M-cell matrix.
  * The checkpoint stores raw counts as X (float32) plus obs/obsm; log-normalised values are
    recomputed from counts on load (normalize_total + log1p is per cell and deterministic).
  * BLAS/OpenMP threads are capped (shared machine); this does not change any parameter.

Stages (each writes under $EAOC_SCRATCH/atlas, default $EAOC_SCRATCH_ROOT/immune/atlas):
  python scripts/revision/R1_build_benign_atlas.py load        # per-cohort QC'd count matrices
  python scripts/revision/R1_build_benign_atlas.py integrate   # concat ... lineage annotation
  python scripts/revision/R1_build_benign_atlas.py report      # QC / concordance tables
Tables go to results/tables/revision/ (atlas_*.csv).
"""
import os, sys, glob, json, re, time, warnings
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_v, "32")
import numpy as np, pandas as pd, scipy.sparse as sp
import scanpy as sc, anndata as ad, h5py

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(REPO, "scripts"))
from utils import run_harmony, annotate_lineage, MARKERS  # noqa: E402

warnings.simplefilter("ignore"); sc.settings.verbosity = 1; sc.settings.n_jobs = 32
_SCRATCH_ROOT = os.environ.get("EAOC_SCRATCH_ROOT", os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "scratch"))  # large intermediates; see scripts/revision/README.md
SCR = os.environ.get("EAOC_SCRATCH", os.path.join(_SCRATCH_ROOT, "immune"))
OUT = os.path.join(SCR, "atlas"); os.makedirs(OUT, exist_ok=True)
TAB = os.environ.get("EAOC_TABLES", os.path.join(REPO, "results", "tables", "revision")); os.makedirs(TAB, exist_ok=True)
META = pd.read_csv(os.path.join(REPO, "data", "interim", "donor_metadata_revision.csv"))
COHORTS = ["GSE179640", "GSE203191", "GSE213216", "GSE214411", "GSE247695", "GSE266265"]
MARKERS_8 = dict(MARKERS); MARKERS_8["Mast"] = ["TPSAB1", "CPA3", "KIT", "MS4A2"]
LOG = os.path.join(OUT, "R1_log.txt")


def log(*a):
    s = time.strftime("%H:%M:%S ") + " ".join(str(x) for x in a)
    print(s, flush=True)
    with open(LOG, "a") as f: f.write(s + "\n")


# ------------------------------------------------------------------------------ raw file locator
def raw_path(acc, gsm):
    cands = [os.path.join(REPO, "data", "raw", acc, f"{gsm}.h5"), os.path.join(REPO, "data", "raw", acc, gsm),
             os.path.join(SCR, "raw", acc, f"{gsm}.h5"), os.path.join(SCR, "raw", acc, gsm)]
    for c in cands:
        if os.path.isfile(c) or (os.path.isdir(c) and glob.glob(os.path.join(c, "matrix.mtx*"))):
            return c
    return None


def read_raw(path):
    """Return AnnData (cells x genes, raw counts) with var_names = Ensembl IDs, var['symbol']."""
    if os.path.isdir(path):
        a = sc.read_10x_mtx(path, var_names="gene_ids", make_unique=False)
        a.var["symbol"] = a.var["gene_symbols"].astype(str)
    else:
        a = sc.read_10x_h5(path)
        a.var["symbol"] = a.var_names.astype(str)
        a.var_names = a.var["gene_ids"].astype(str).values
    a.var = a.var[["symbol"]]
    a.X = sp.csr_matrix(a.X, dtype=np.float32)
    return a


# ------------------------------------------------------------------------------ gene harmonisation
def reference_tables():
    """Collect (Ensembl ID -> symbol) for each Cell Ranger reference present among the inputs."""
    refs = {}
    for acc in COHORTS[:-1]:
        for gsm in META[(META.dataset == acc) & META.in_atlas_rebuild].gsm:
            p = raw_path(acc, gsm)
            if p is None: continue
            if os.path.isdir(p):
                f = pd.read_csv(glob.glob(os.path.join(p, "features.tsv*"))[0], sep="\t", header=None)
                ids, names = f[0].astype(str).values, f[1].astype(str).values
            else:
                with h5py.File(p, "r") as h:
                    ids = np.array([x.decode() for x in h["matrix/features/id"][:]])
                    names = np.array([x.decode() for x in h["matrix/features/name"][:]])
            key = {33694: "GRCh38-1.2.0", 33538: "GRCh38-3.0.0", 36601: "GRCh38-2020-A"}.get(len(ids), f"n{len(ids)}")
            if key not in refs: refs[key] = pd.DataFrame({"id": ids, "symbol": names})
    return refs


def build_gene_map(refs):
    order = ["GRCh38-2020-A", "GRCh38-3.0.0", "GRCh38-1.2.0"] + sorted(k for k in refs if not k.startswith("GRCh38"))
    rows, seen = [], set()
    for k in order:
        if k not in refs: continue
        for i, s in zip(refs[k].id, refs[k].symbol):
            if i not in seen: rows.append((i, s, k)); seen.add(i)
    gm = pd.DataFrame(rows, columns=["gene_id", "symbol_master", "symbol_source"])
    # make unique in this fixed order (as scanpy var_names_make_unique: second occurrence -> '-1')
    cnt, uniq = {}, []
    for s in gm.symbol_master:
        if s in cnt: cnt[s] += 1; uniq.append(f"{s}-{cnt[s]}")
        else: cnt[s] = 0; uniq.append(s)
    gm["gene"] = uniq
    for k in order:
        if k in refs:
            d = dict(zip(refs[k].id, refs[k].symbol)); gm[f"symbol_{k}"] = gm.gene_id.map(d)
    return gm


def symbol_translation(gm):
    """Old/alternative symbol -> harmonised name, for symbol-only inputs (GSE266265)."""
    direct = set(gm.gene)
    tr = {}
    for c in [c for c in gm.columns if c.startswith("symbol_GRCh38")]:
        for s, g in zip(gm[c], gm.gene):
            if isinstance(s, str) and s not in direct:
                tr.setdefault(s, set()).add(g)
    return {s: next(iter(v)) for s, v in tr.items() if len(v) == 1}


# ------------------------------------------------------------------------------ QC
def qc_filter(a, pct_override=None):
    """Submitted QC: 300 <= detected genes < 8000 and mitochondrial % < 20. GSE266265 carries no
    MT- genes in its matrix (removed by the authors); its per-cell % comes from the authors'
    'percent.mt' (pct_override)."""
    mt = a.var_names.str.startswith(("MT-", "mt-"))
    X = a.X
    ngenes = np.asarray((X > 0).sum(1)).ravel()   # detected = strictly positive count
    tot = np.asarray(X.sum(1)).ravel()
    totmt = np.asarray(X[:, np.where(mt)[0]].sum(1)).ravel()
    pct = np.where(tot > 0, totmt / np.maximum(tot, 1e-12) * 100, 0.0)
    if pct_override is not None:
        assert mt.sum() == 0, "override only meant for matrices without MT- genes"
        pct = np.asarray(pct_override, dtype=float)
    a.obs["n_genes_by_counts"] = ngenes; a.obs["total_counts"] = tot
    a.obs["total_counts_mt"] = totmt; a.obs["pct_counts_mt"] = pct
    keep = (ngenes >= 300) & (ngenes < 8000) & (pct < 20)
    return a[keep].copy(), int(keep.sum()), int(len(keep))


def annotate_obs(a, row):
    for c in ["dataset", "gsm", "donor_id", "donor_status", "tissue_class", "anatomic_site", "grade",
              "cycle_phase_reported"]:
        v = row[c]
        a.obs[c] = "" if (isinstance(v, float) and np.isnan(v)) else str(v)
    a.obs["tissue"] = a.obs["tissue_class"]


def to_harmonised(a, gm_id2gene):
    g = pd.Index(a.var_names).map(gm_id2gene)
    assert not pd.isna(g).any(), "unmapped Ensembl IDs"
    a.var_names = np.asarray(g); a.var = a.var[[]]
    return a


# ------------------------------------------------------------------------------ GSE266265
G266 = os.path.join(SCR, "GSE266265")


def gse266265_sample_map(md):
    """Find the meta.data column identifying the 60 GEO samples and map it to GSM accessions.
    GEO titles are CTL_sampleNN / ENDO_sampleNN; the mapping must be one-to-one for all 60."""
    m = META[META.dataset == "GSE266265"].copy()
    m["num"] = m.title.str.extract(r"sample(\d+)$")[0].astype(int)
    m["arm"] = m.title.str.extract(r"^(CTL|ENDO)_")[0]
    best = None
    for c in md.columns:
        u = pd.Series(md[c].astype(str).unique())
        if not (55 <= len(u) <= 70): continue
        nums = u.str.extract(r"(\d+)\s*$")[0]
        if nums.isna().any(): continue
        if set(nums.astype(int)) == set(m.num):
            best = c; break
    if best is None:
        raise RuntimeError("no meta.data column maps one-to-one onto the 60 GEO sample numbers")
    key = md[best].astype(str)
    num = key.str.extract(r"(\d+)\s*$")[0].astype(int)
    gsm = num.map(dict(zip(m.num, m.gsm)))
    return best, gsm


def load_gse266265(gm, tr):
    h5p = os.path.join(G266, "GSE266265_counts_10x.h5")
    md = pd.read_csv(os.path.join(G266, "GSE266265_cell_metadata.csv.gz"), low_memory=False)
    a = sc.read_10x_h5(h5p)
    assert a.n_obs == len(md) and (a.obs_names == md.cell_barcode.astype(str).values).all()
    col, gsm = gse266265_sample_map(md)
    a.obs["gsm"] = gsm.values
    # explicit verification of the cell -> GEO sample mapping against the object's own clinical fields
    m = META[META.dataset == "GSE266265"].set_index("gsm")
    chk = pd.DataFrame({"gsm": gsm.values, "object_sample": md[col].astype(str).values,
                        "object_status": md.get("EndometriosisStatus", pd.Series([""] * len(md))).astype(str).values,
                        "object_grade": md.get("EndometriosisGrade", pd.Series([""] * len(md))).astype(str).values})
    chk = chk.groupby(["gsm", "object_sample", "object_status", "object_grade"]).size().rename("n_cells_in_object").reset_index()
    chk["geo_title"] = chk.gsm.map(m.title); chk["geo_grade"] = chk.gsm.map(m.grade)
    chk["title_arm"] = chk.geo_title.str.extract(r"^(CTL|ENDO)_")[0]
    chk["status_agrees"] = ((chk.title_arm == "CTL") & (chk.object_status == "CTL")) | ((chk.title_arm == "ENDO") & (chk.object_status == "Endo"))
    gmap = {"non-ENDO": "CTL", "mild-ENDO": "mild", "severe-ENDO": "severe"}
    chk["grade_agrees"] = chk.geo_grade.map(gmap) == chk.object_grade
    chk["number_agrees"] = chk.geo_title.str.extract(r"sample(\d+)$")[0] == chk.object_sample.str.extract(r"(\d+)$")[0]
    chk.to_csv(os.path.join(TAB, "GSE266265_sample_mapping_check.csv"), index=False)
    assert chk.gsm.nunique() == 60 and len(chk) == 60, "mapping is not one row per GEO sample"
    assert chk.status_agrees.all() and chk.grade_agrees.all() and chk.number_agrees.all(), "GEO vs object disagreement"
    a.obs["pct_mt_author"] = md["percent.mt"].values
    # symbol harmonisation; features named by versioned Ensembl ID are mapped by ID; collisions summed
    syms = pd.Index(a.var_names.astype(str))
    direct = set(gm.gene); id2gene = dict(zip(gm.gene_id, gm.gene))

    def harm(s):
        if s in direct: return s, "direct"
        if s in tr: return tr[s], "translated_symbol"
        m_ = re.match(r"^(ENSG\d+)\.\d+$", s)
        if m_ and m_.group(1) in id2gene: return id2gene[m_.group(1)], "ensembl_id"
        return s, "unmatched_kept"
    hm = [harm(s) for s in syms]
    mapped = np.array([h[0] for h in hm]); how = pd.Series([h[1] for h in hm]).value_counts().to_dict()
    stats = {"n_features": int(len(syms)), **{k: int(v) for k, v in how.items()}, "sample_column": col,
             "mt_genes_in_matrix": int(pd.Index(mapped).str.startswith("MT-").sum()),
             "mito_fraction_source": "authors' per-cell percent.mt (no MT- genes in the deposited matrix)"}
    uniq, inv = np.unique(mapped, return_inverse=True)
    stats["collisions_summed"] = int(len(mapped) - len(uniq))
    if len(uniq) < len(mapped):
        P = sp.csr_matrix((np.ones(len(mapped), np.float32), (np.arange(len(mapped)), inv)), shape=(len(mapped), len(uniq)))
        X = (a.X @ P).tocsr()
        a = ad.AnnData(X=X, obs=a.obs.copy(), var=pd.DataFrame(index=uniq))
    else:
        a.var_names = mapped; a.var = a.var[[]]
    a.X = sp.csr_matrix(a.X, dtype=np.float32)
    nonint = float(np.mean(np.abs(a.X.data - np.round(a.X.data)) > 1e-6))
    stats["frac_nonzero_noninteger"] = nonint
    return a, md, stats


# ------------------------------------------------------------------------------ stage: load
def stage_load(only=None):
    refs = reference_tables()
    gm = build_gene_map(refs)
    gm.to_csv(os.path.join(OUT, "gene_harmonisation_map.csv.gz"), index=False)
    id2gene = dict(zip(gm.gene_id, gm.gene)); tr = symbol_translation(gm)
    log("references:", {k: len(v) for k, v in refs.items()}, "| harmonised IDs:", len(gm),
        "| renamed symbols translatable:", len(tr))
    qc_rows, feat_sets = [], {}
    for acc in COHORTS:
        if only and acc not in only: continue
        rows = META[(META.dataset == acc) & META.in_atlas_rebuild].sort_values("gsm")
        if acc == "GSE266265":
            a, md, st = load_gse266265(gm, tr)
            log("GSE266265:", st)
            json.dump(st, open(os.path.join(OUT, "GSE266265_gene_mapping.json"), "w"), indent=1)
            feat_sets[acc] = set(a.var_names)
            parts = []
            for _, r in rows.iterrows():
                b = a[a.obs.gsm == r.gsm].copy()
                b.obs_names = [f"{r.gsm}_{x}" for x in b.obs_names]
                n0 = b.n_obs
                b, nk, _ = qc_filter(b, pct_override=b.obs["pct_mt_author"].values); annotate_obs(b, r)
                qc_rows.append(dict(dataset=acc, gsm=r.gsm, status="loaded", n_cells_raw=n0, n_cells_qc=nk))
                parts.append(b)
            del a
        else:
            parts = []
            for _, r in rows.iterrows():
                p = raw_path(acc, r.gsm)
                if p is None:
                    qc_rows.append(dict(dataset=acc, gsm=r.gsm, status="raw data unavailable", n_cells_raw=0, n_cells_qc=0))
                    log(acc, r.gsm, "MISSING raw data"); continue
                b = read_raw(p)
                b = to_harmonised(b, id2gene)
                b.obs_names = [f"{r.gsm}_{x}" for x in b.obs_names]
                n0 = b.n_obs
                b, nk, _ = qc_filter(b); annotate_obs(b, r)
                feat_sets.setdefault(acc, set()).update(b.var_names)
                qc_rows.append(dict(dataset=acc, gsm=r.gsm, status="loaded", n_cells_raw=n0, n_cells_qc=nk))
                parts.append(b)
        coh = ad.concat(parts, join="outer", index_unique=None); del parts
        coh.X = sp.csr_matrix(coh.X, dtype=np.float32)
        coh.write(os.path.join(OUT, f"qc_{acc}.h5ad"))
        log(acc, "cells after QC:", coh.n_obs, "genes:", coh.n_vars)
        del coh
    q = pd.DataFrame(qc_rows)
    qf = os.path.join(OUT, "qc_per_sample.csv")
    if os.path.exists(qf) and only:
        old = pd.read_csv(qf); q = pd.concat([old[~old.dataset.isin(only)], q])
    q.to_csv(qf, index=False)
    json.dump({k: sorted(v) for k, v in feat_sets.items()},
              open(os.path.join(OUT, f"features_{'_'.join(only) if only else 'all'}.json"), "w"))


# ------------------------------------------------------------------------------ stage: integrate
def lognorm(adata):
    sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata)


def load_counts():
    parts = [ad.read_h5ad(os.path.join(OUT, f"qc_{acc}.h5ad")) for acc in COHORTS]
    adata = ad.concat(parts, join="outer", index_unique=None); del parts
    adata.X = sp.csr_matrix(adata.X, dtype=np.float32)
    return adata


def stage_integrate():
    adata = load_counts()
    log("combined:", adata.shape, "| samples:", adata.obs.gsm.nunique())
    # genes present in every cohort's input feature list (symbol harmonisation report)
    feats = {}
    for fn in os.listdir(OUT):
        if fn.startswith("features_") and fn.endswith(".json"):
            feats.update({k: set(v) for k, v in json.load(open(os.path.join(OUT, fn))).items()})
    shared = set.intersection(*[feats[c] for c in COHORTS]) if all(c in feats for c in COHORTS) else set()
    n_genes_before = adata.n_vars
    sc.pp.filter_genes(adata, min_cells=10)
    log("genes detected in >=10 cells:", adata.n_vars, "of", n_genes_before)
    json.dump({"genes_union_before_filter": int(n_genes_before), "genes_after_min_cells_10": int(adata.n_vars),
               "genes_in_all_six_cohort_feature_lists": int(len(shared)),
               "genes_in_all_six_and_after_filter": int(len(shared & set(adata.var_names))),
               "per_cohort_feature_count": {k: len(v) for k, v in feats.items()}},
              open(os.path.join(OUT, "gene_space_summary.json"), "w"), indent=1)
    genes_kept = adata.var_names.copy()
    lognorm(adata)       # X now log-normalised; counts are re-read from the QC files at the end
    sc.pp.highly_variable_genes(adata, n_top_genes=3000, batch_key="dataset")
    gsum = json.load(open(os.path.join(OUT, "gene_space_summary.json")))
    gsum["n_hvg"] = int(adata.var.highly_variable.sum())
    json.dump(gsum, open(os.path.join(OUT, "gene_space_summary.json"), "w"), indent=1)
    aw = adata[:, adata.var.highly_variable].copy()
    sc.pp.scale(aw, max_value=10); sc.tl.pca(aw, n_comps=50)
    log("PCA done"); t = time.time()
    run_harmony(aw, batch_key="gsm")
    log("Harmony done in", round((time.time() - t) / 60, 1), "min")
    adata.obsm["X_pca"] = aw.obsm["X_pca"]; adata.obsm["X_pca_harmony"] = aw.obsm["X_pca_harmony"]
    adata.uns["pca_variance_ratio"] = aw.uns["pca"]["variance_ratio"]
    del aw
    sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=15)
    sc.tl.leiden(adata, resolution=1.0, flavor="igraph", n_iterations=2, directed=False)
    log("leiden clusters:", adata.obs.leiden.nunique())
    sc.tl.umap(adata, min_dist=0.3)
    log("UMAP done")
    import utils as U
    U.MARKERS.clear(); U.MARKERS.update(MARKERS_8)
    annotate_lineage(adata, use_raw=False)
    log("lineages:", adata.obs.celltype.value_counts().to_dict())
    # checkpoint: counts as X, embeddings, obs
    obs, obsm, var = adata.obs.copy(), {k: adata.obsm[k] for k in adata.obsm}, adata.var.copy()
    obs.to_csv(os.path.join(OUT, "benign_atlas_obs.csv.gz"))
    np.save(os.path.join(OUT, "benign_atlas_umap.npy"), adata.obsm["X_umap"])
    del adata
    cnt = load_counts()
    assert (cnt.obs_names == obs.index).all()
    cnt = cnt[:, genes_kept].copy()
    out = ad.AnnData(X=sp.csr_matrix(cnt.X, dtype=np.float32), obs=obs, var=var)
    del cnt
    for k, v in obsm.items(): out.obsm[k] = v
    out.write(os.path.join(OUT, "benign_atlas.h5ad"))
    log("wrote", os.path.join(OUT, "benign_atlas.h5ad"))


# ------------------------------------------------------------------------------ stage: report
def stage_report():
    obs = pd.read_csv(os.path.join(OUT, "benign_atlas_obs.csv.gz"), index_col=0, low_memory=False)
    gs = json.load(open(os.path.join(OUT, "gene_space_summary.json")))
    nvar, hv = gs["genes_after_min_cells_10"], gs.get("n_hvg")
    # per-sample QC table
    q = pd.read_csv(os.path.join(OUT, "qc_per_sample.csv"))
    lin = obs.groupby(["gsm", "celltype"], observed=True).size().unstack(fill_value=0)
    q = q.merge(lin, left_on="gsm", right_index=True, how="left")
    q.to_csv(os.path.join(TAB, "atlas_qc_per_sample.csv"), index=False)
    # lineage by cohort
    obs.groupby(["dataset", "celltype"], observed=True).size().unstack(fill_value=0).to_csv(
        os.path.join(TAB, "atlas_lineage_by_cohort.csv"))
    # concordance with the submitted atlas (shared cells only; obs read in backed mode)
    S = ad.read_h5ad(os.path.join(REPO, "checkpoints", "full_atlas.h5ad"), backed="r")
    sub = S.obs[["dataset", "celltype"]].copy(); del S
    shared = obs.index.intersection(sub.index)
    ct = pd.crosstab(sub.loc[shared, "celltype"].rename("submitted"), obs.loc[shared, "celltype"].rename("rebuilt"))
    ct.to_csv(os.path.join(TAB, "atlas_lineage_concordance_vs_submitted.csv"))
    agree = float((sub.loc[shared, "celltype"].astype(str).values == obs.loc[shared, "celltype"].astype(str).values).mean())
    summ = {"n_cells": int(len(obs)), "n_samples": int(obs.gsm.nunique()), "n_genes_after_filter": nvar,
            "n_hvg": hv, "n_leiden": int(obs.leiden.nunique()),
            "shared_cells_with_submitted_atlas": int(len(shared)),
            "lineage_agreement_shared_cells": agree,
            "submitted_cells_not_in_rebuild": int(len(sub.index.difference(obs.index))),
            "submitted_cells_not_in_rebuild_by_dataset": sub.loc[sub.index.difference(obs.index), "dataset"].astype(str).value_counts().to_dict(),
            "gene_space": gs,
            "lineages_rebuilt": obs.celltype.value_counts().to_dict(),
            "lineages_submitted_full_atlas": sub.celltype.astype(str).value_counts().to_dict()}
    json.dump(summ, open(os.path.join(TAB, "atlas_rebuild_summary.json"), "w"), indent=1)
    log("report:", summ)
    # GSE266265: rebuilt lineage vs the authors' own AnnotationMain (cells matched by sample + barcode)
    mdf = os.path.join(G266, "GSE266265_cell_metadata.csv.gz")
    if os.path.exists(mdf):
        md = pd.read_csv(mdf, usecols=["cell_barcode", "orig.ident", "AnnotationMain"], low_memory=False)
        m = META[META.dataset == "GSE266265"].copy(); m["num"] = m.title.str.extract(r"sample(\d+)$")[0]
        md["gsm"] = md["orig.ident"].astype(str).str.extract(r"(\d+)$")[0].map(dict(zip(m.num, m.gsm)))
        md.index = md.gsm + "_" + md.cell_barcode.astype(str)
        o = obs[obs.dataset == "GSE266265"].join(md[["AnnotationMain"]], how="left")
        pd.crosstab(o.celltype, o.AnnotationMain.fillna("no author label")).to_csv(
            os.path.join(TAB, "atlas_GSE266265_lineage_vs_author_annotation.csv"))


if __name__ == "__main__":
    st = sys.argv[1] if len(sys.argv) > 1 else "all"
    only = sys.argv[2].split(",") if len(sys.argv) > 2 else None
    if st in ("load", "all"): stage_load(only)
    if st in ("integrate", "all"): stage_integrate()
    if st in ("report", "all"): stage_report()
