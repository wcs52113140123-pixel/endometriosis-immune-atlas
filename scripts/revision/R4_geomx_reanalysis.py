"""R4_geomx_reanalysis.py - spatial (GeoMx WTA, GSE263897) re-analysis for the revision of
Frontiers in Immunology manuscript 2020897.  Implements docs/ANALYSIS_PLAN_revision.md section 5
(SP1-SP7 and the decision rule) and the compartment-specificity comparison (stroma, epithelium).

Run from the repository root, conda env 'endo' (numpy, pandas, scipy, statsmodels):
    python scripts/revision/R4a_burns2025_published_values.py   # once, published values
    python scripts/revision/R4_geomx_reanalysis.py
    python scripts/revision/R4b_spatial_report.py               # writes docs/revision/spatial_report.md

Inputs
  data/raw/GSE263897/dcc/*.dcc             60 DCC files from GEO (Code_Summary: RTS_ID,count)
  data/raw/GSE263897/pkc                   Hs_R_NGS_WTA_v1.0 probe definition (JSON)
  data/interim/donor_metadata_geomx.csv    fixed segment metadata (patient, tissue, segment)
  results/tables/revision/geomx_segment_titles.csv, geomx_burns2025_*.csv  (from R4a)
  data/interim/dsp_norm.pkl, results/tables/dsp_patientlevel_paired.csv  (cross-check only)

Step 0 - reproduction of the submitted analysis.  The submitted matrix had 18,677 features:
  18,676 endogenous genes plus 'NegProbe-WTX' = the SUM of the 139 negative probes.  The submitted
  normalisation was: Q3 = 75th percentile of the NON-ZERO counts of each segment over those
  18,677 features; scale factor = median(Q3 over segments) / Q3; value = log2(count x sf + 1).
  Nine-gene composite = mean over genes of per-gene z-scores across all 60 segments (pandas
  std, ddof = 1); replicate ROIs averaged per patient x tissue x segment; lesion - eutopic.

Analyses (plan section 5).  'submitted data' = the step-0 matrix (all 60 segments).
  SP1  composite, macrophage segments, five pairs: exact two-sided Wilcoxon signed-rank P
       (minimum attainable 0.0625), Hodges-Lehmann estimate with the exact CI of highest
       available coverage ([min, max] Walsh average; 93.75% with five pairs), two-sided paired t.
       The same statistics for stromal and epithelial segments (compartment specificity).
  SP2  QC.  Segment flags with the original authors' thresholds (Burns et al. 2025): raw reads
       >= 1000, trimmed/stitched >= 80%, aligned >= 75%, sequencing saturation >= 40%
       (100 x (1 - deduplicated/aligned); deduplicated = sum of UMI counts because these DCC
       files carry no DeduplicatedReads field), negative geometric mean >= 1.  NTC count,
       nuclei and area are not available (no NTC DCC on GEO; nuclei/area not published) and
       cannot be applied.  Negative-probe QC as GeomxTools (probe ratio <= 0.1; two-sided Grubbs
       test on log10 counts, alpha 0.01, tested when the maximum count >= 10; outlier in >= 20%
       of segments = global outlier, otherwise masked locally).  Zero counts shifted to one.
       LOQ = max(2, geomean(neg) x geoSD(neg)^2) per segment.  Segment gene-detection rate =
       genes with count > LOQ / 18,677 (GeomxTools vignette denominator); the authors' stated
       exclusion (detection < 10%) is applied.  Genes above LOQ in >= 10% of the remaining
       segments are kept ('QC-passing data'), then the submitted normalisation is recomputed on
       that matrix and SP1 repeated (composite genes failing the LOQ filter drop out).
       For the analyses run on the submitted data (SP3-SP7 primary), 'LOQ-passing genes' are
       genes above LOQ in >= 10% of all 60 segments.
       Implementation check (not pre-specified, declared): GeomxTools-style Q3 normalisation of
       the QC-passing data (zeros -> 1, 75th percentile of all retained features, scaled to the
       geometric mean of Q3) before scoring.
  SP3  purity: composite minus pan-myeloid score (PTPRC, TYROBP, FCER1G, CD74, LYZ, CD68, CSF1R,
       AIF1), both scored identically; SP1 statistics.  Size proxies (read depth, deduplicated
       reads, negative-probe background) reported per segment and compared lesion vs eutopic
       because per-AOI nuclei and areas are not published; the authors' published macrophage
       counts per segment (Figure S5A, digitised by R4a) are reported alongside.
  SP4  competitive null: 10,000 random gene sets, one gene per composite gene drawn from the same
       decile of mean log2 expression (deciles over the LOQ-passing genes; composite genes
       excluded from the pool; no repeated gene within a set; seed 2020897), scored identically;
       empirical P = fraction of sets with paired mean difference >= observed.
  SP5  single-cell M2 programme (CD163, MRC1, MSR1, C1QA, C1QB, C1QC, SELENOP, FOLR2).
  SP6  transcriptome-wide paired DE in macrophage segments: per gene, ROI-averaged log2 values,
       lesion - eutopic within patient (patients as blocks; paired t, df = n - 1), BH-FDR over
       the LOQ-passing genes.  Implementation check (declared): limma-style empirical-Bayes
       moderated paired t (fitFDist/squeezeVar ported from limma).
  SP7  contamination scores in macrophage segments: stromal (DCN, COL1A1, PDGFRA), mesothelial
       (MSLN, UPK3B, CALB2), epithelial (EPCAM, KRT8).
  SP3, SP4, SP5, SP6, SP7 are run on the submitted data (primary, same data as SP1) and repeated
  on the QC-passing data (secondary).
  Decision rule: a purity-independent shift is claimed only if SP3 and SP4 both give P < 0.05.
  'P' for SP3 is its exact two-sided Wilcoxon P (the P value SP1 defines), which cannot fall
  below 0.0625 with five pairs; the paired-t reading is reported alongside for transparency.

Outputs: results/tables/revision/geomx_*.csv (see OUTPUT FILES at the end of main()).
"""
import glob
import itertools
import json
import os
import re

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import digamma, polygamma

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DCC_DIR = os.path.join(REPO, "data", "raw", "GSE263897", "dcc")
PKC = os.path.join(REPO, "data", "raw", "GSE263897", "pkc")
META = os.path.join(REPO, "data", "interim", "donor_metadata_geomx.csv")
OUT = os.path.join(REPO, "results", "tables", "revision")
OLD_NORM = os.path.join(REPO, "data", "interim", "dsp_norm.pkl")
OLD_S2 = os.path.join(REPO, "results", "tables", "dsp_patientlevel_paired.csv")

SEED = 2020897
N_NULL = 10_000
PATIENTS = ["2756", "5322", "12529", "4909", "9997"]
SEGMENTS = ["Macrophages", "Stroma", "Epithelium"]
TISSUE = {"eutopic endometrium": "eutopic", "endometriotic lesion": "lesion"}

GENESETS = {
    "composite9": ["CD163", "MRC1", "MSR1", "IL10", "TGFB1", "C1QA", "C1QB", "MERTK", "STAB1"],
    "panmyeloid8": ["PTPRC", "TYROBP", "FCER1G", "CD74", "LYZ", "CD68", "CSF1R", "AIF1"],
    "m2_sc8": ["CD163", "MRC1", "MSR1", "C1QA", "C1QB", "C1QC", "SELENOP", "FOLR2"],
    "stromal3": ["DCN", "COL1A1", "PDGFRA"],
    "mesothelial3": ["MSLN", "UPK3B", "CALB2"],
    "epithelial2": ["EPCAM", "KRT8"],
}
SUBMITTED_DIFFS = {"4909": 0.03, "9997": 0.10, "12529": 0.69, "5322": 0.69, "2756": 2.41}

# Burns et al. 2025 segment QC thresholds
QC = dict(minSegmentReads=1000, percentTrimmed=80, percentStitched=80, percentAligned=75,
          percentSaturation=40, minNegativeCount=1, maxNTCCount=9000, minNuclei=20,
          minArea=1000, minProbeRatio=0.1, percentFailGrubbs=20, minProbeCount=10,
          loq_sd_cutoff=2, min_loq=2, seg_detect_min=0.10, gene_detect_min=0.10)


# ========================================================================================
# 0. Reading DCC + PKC
# ========================================================================================
def load_pkc(path=PKC):
    pkc = json.load(open(path))
    rows = []
    for t in pkc["Targets"]:
        for p in t["Probes"]:
            rows.append(dict(rts=p["RTS_ID"], target=t["DisplayName"], codeclass=t["CodeClass"],
                             probe=p["DisplayName"]))
    probes = pd.DataFrame(rows).set_index("rts")
    assert probes.index.is_unique
    return probes, {k: pkc[k] for k in ["Name", "Version", "MinArea", "MinNuclei"]}


def parse_dcc(path):
    txt = open(path).read()

    def section(name):
        m = re.search(rf"<{name}>\s*(.*?)\s*</{name}>", txt, re.S)
        return m.group(1).strip().splitlines() if m else []

    attrs = {}
    for sec in ["Header", "Scan_Attributes", "NGS_Processing_Attributes"]:
        for line in section(sec):
            if "," in line:
                k, v = line.split(",", 1)
                attrs[k.strip()] = v.strip().strip('"')
    counts = {}
    for line in section("Code_Summary"):
        if line.strip():
            k, v = line.split(",", 1)
            counts[k.strip()] = int(v)
    return attrs, counts


def load_data():
    probes, pkc_info = load_pkc()
    files = sorted(glob.glob(os.path.join(DCC_DIR, "*.dcc")))
    assert len(files) == 60, len(files)
    arows, cnt = [], {}
    for f in files:
        gsm = os.path.basename(f).split("_")[0]
        a, c = parse_dcc(f)
        a["gsm"], a["dcc_file"] = gsm, os.path.basename(f)
        arows.append(a)
        cnt[gsm] = c
    attrs = pd.DataFrame(arows).set_index("gsm")
    for c in ["Raw", "Trimmed", "Stitched", "Aligned"]:
        attrs[c] = attrs[c].astype(float)
    pc = pd.DataFrame(cnt).fillna(0).astype(int)           # probes x segments
    assert set(pc.index) <= set(probes.index)
    pc = pc.reindex(probes.index).fillna(0).astype(int)
    meta = pd.read_csv(META, dtype={"patient_id": str}).set_index("gsm")
    meta["tissue"] = meta["tissue"].map(TISSUE)
    titles = pd.read_csv(os.path.join(OUT, "geomx_segment_titles.csv")).set_index("gsm")
    meta = meta.join(titles[["title", "slide", "roi", "roi_id"]])
    assert set(meta.index) == set(pc.columns) == set(attrs.index)
    assert meta.title.str.split("-").str[0].eq(meta.segment).all()
    order = meta.sort_values(["patient_id", "tissue", "segment", "roi"]).index
    return probes, pkc_info, pc[order], attrs.loc[order], meta.loc[order]


# ========================================================================================
# Submitted pipeline (reproduction)
# ========================================================================================
def submitted_matrix(pc, probes):
    endo = probes.codeclass.eq("Endogenous01")
    g = pc[endo.values].copy()
    g.index = probes.loc[endo, "target"].values
    g.loc["NegProbe-WTX"] = pc[(~endo).values].sum(0)     # submitted version: SUM of neg probes
    return g.T                                              # segments x 18,677


def submitted_normalise(counts):
    """Q3 of non-zero counts per segment; sf = median(Q3)/Q3; log2(count*sf + 1)."""
    q3 = counts.apply(lambda r: r[r > 0].quantile(0.75), axis=1)
    sf = q3.median() / q3
    return np.log2(counts.mul(sf, axis=0) + 1), q3


# ========================================================================================
# Scores and paired statistics
# ========================================================================================
def zscore(X):
    sd = X.std(0, ddof=1)
    return (X - X.mean(0)) / sd.replace(0, np.nan)


def score(logX, genes):
    """Mean over genes of per-gene z-scores across all segments in logX."""
    present = [g for g in genes if g in logX.columns]
    Z = zscore(logX[present]).dropna(axis=1, how="all")
    return Z.mean(1), list(Z.columns)


def patient_means(values, meta):
    """values: Series indexed by gsm -> DataFrame (patient, tissue, segment) mean over ROIs."""
    d = meta[["patient_id", "tissue", "segment"]].join(values.rename("v"), how="inner")
    return d.groupby(["patient_id", "tissue", "segment"]).v.agg(["mean", "size"])


def paired_diffs(values, meta, segment):
    pm = patient_means(values, meta)["mean"].unstack("tissue")
    pm = pm.xs(segment, level="segment").dropna()
    return (pm["lesion"] - pm["eutopic"]).reindex([p for p in PATIENTS if p in pm.index])


def exact_signed_rank(d):
    """Exact signed-rank test by enumeration of the 2^n sign patterns (zeros dropped,
    average ranks for ties).  Returns (T+, P two-sided, P one-sided greater)."""
    d = np.asarray(d, float)
    d = d[d != 0]
    n = len(d)
    r = stats.rankdata(np.abs(d))
    tplus = r[d > 0].sum()
    allt = np.array([sum(rr for rr, s in zip(r, signs) if s)
                     for signs in itertools.product([0, 1], repeat=n)])
    e = r.sum() / 2
    p2 = np.mean(np.abs(allt - e) >= abs(tplus - e) - 1e-12)
    p1 = np.mean(allt >= tplus - 1e-12)
    return tplus, p2, p1


def hodges_lehmann(d):
    d = np.asarray(d, float)
    w = np.array([(d[i] + d[j]) / 2 for i in range(len(d)) for j in range(i, len(d))])
    n = len(d)
    # exact CI of the highest coverage available: [W(1), W(N)], coverage 1 - 2/2^n
    return np.median(w), w.min(), w.max(), 1 - 2 / 2 ** n


def paired_stats(d):
    d = pd.Series(d).dropna()
    n = len(d)
    out = dict(n_pairs=n, patients=";".join(d.index.astype(str)),
               diffs=";".join(f"{p}:{v:+.4f}" for p, v in d.items()))
    if n == 0:
        return out
    out.update(n_up=int((d > 0).sum()), n_down=int((d < 0).sum()), mean_diff=d.mean(),
               median_diff=d.median())
    if n >= 2:
        hl, lo, hi, cov = hodges_lehmann(d.values)
        tplus, p2, p1 = exact_signed_rank(d.values)
        sd = d.std(ddof=1)
        t = d.mean() / (sd / np.sqrt(n)) if sd > 0 else np.nan
        tcrit = stats.t.ppf(0.975, n - 1)
        out.update(hl_estimate=hl, hl_ci_low=lo, hl_ci_high=hi, hl_ci_coverage=cov,
                   wilcoxon_T_plus=tplus, p_wilcoxon_exact_2sided=p2,
                   p_wilcoxon_exact_1sided_greater=p1, min_attainable_p_2sided=2 / 2 ** n,
                   t_stat=t, t_df=n - 1,
                   p_paired_t_2sided=2 * stats.t.sf(abs(t), n - 1) if np.isfinite(t) else np.nan,
                   t_ci95_low=d.mean() - tcrit * sd / np.sqrt(n),
                   t_ci95_high=d.mean() + tcrit * sd / np.sqrt(n))
    return out


def bh(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    m = len(pv)
    order = np.argsort(pv)
    ranked = pv[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    qq = np.empty(m)
    qq[order] = np.minimum(ranked, 1)
    q[ok] = qq
    return q


# ========================================================================================
# SP2: GeomxTools-faithful QC
# ========================================================================================
def ngeomean(x, axis=None):
    return np.exp(np.nanmean(np.log(x), axis=axis))


def ngeosd(x, axis=None):
    return np.exp(np.nanstd(np.log(x), axis=axis, ddof=1))


def grubbs_two_sided(x):
    """outliers::grubbs.test(x, type = 10, two.sided = TRUE): returns (p, index of the value
    farthest from the mean)."""
    x = np.asarray(x, float)
    n = len(x)
    m, s = x.mean(), x.std(ddof=1)
    if s == 0 or n < 3:
        return np.nan, None
    dev = np.abs(x - m)
    i = int(dev.argmax())
    g = dev[i] / s
    s2 = (g ** 2 * n * (2 - n)) / (g ** 2 * n - (n - 1) ** 2)
    if not np.isfinite(s2) or s2 < 0:
        res = 0.0
    else:
        res = min(n * stats.t.sf(np.sqrt(s2), n - 2), 1.0)
    p = 2 * res
    if p > 1:
        p = 2 - p
    return p, i


def segment_qc(attrs, pc, probes):
    neg = pc[probes.codeclass.eq("Negative01").values]
    q = pd.DataFrame(index=attrs.index)
    q["raw_reads"] = attrs.Raw
    q["trimmed_pct"] = 100 * attrs.Trimmed / attrs.Raw
    q["stitched_pct"] = 100 * attrs.Stitched / attrs.Raw
    q["aligned_pct"] = 100 * attrs.Aligned / attrs.Raw
    q["aligned_reads"] = attrs.Aligned
    q["deduplicated_reads"] = pc.sum(0)            # sum of UMI-deduplicated counts, all probes
    q["saturation_pct"] = 100 * (1 - q.deduplicated_reads / attrs.Aligned)
    q["neg_zero_fraction"] = (neg == 0).mean(0)
    q["neg_mean_raw"] = neg.mean(0)
    q["neg_geomean_shifted_allprobes"] = ngeomean(neg.clip(lower=1).values, axis=0)
    q["umiQ30"] = attrs.umiQ30.astype(float)
    q["rtsQ30"] = attrs.rtsQ30.astype(float)
    q["dcc_software"] = attrs.SoftwareVersion
    q["flag_LowReads"] = q.raw_reads < QC["minSegmentReads"]
    q["flag_LowTrimmed"] = q.trimmed_pct < QC["percentTrimmed"]
    q["flag_LowStitched"] = q.stitched_pct < QC["percentStitched"]
    q["flag_LowAligned"] = q.aligned_pct < QC["percentAligned"]
    q["flag_LowSaturation"] = q.saturation_pct < QC["percentSaturation"]
    q["flag_LowNegatives"] = q.neg_geomean_shifted_allprobes < QC["minNegativeCount"]
    q["flag_HighNTC"] = "not evaluable (no NTC DCC on GEO)"
    q["flag_LowNuclei"] = "not evaluable (nuclei not published)"
    q["flag_LowArea"] = "not evaluable (per-AOI area not published)"
    tech = ["flag_LowReads", "flag_LowTrimmed", "flag_LowStitched", "flag_LowAligned",
            "flag_LowSaturation", "flag_LowNegatives"]
    q["tech_qc_pass"] = ~q[tech].any(axis=1)
    return q


def negprobe_qc(pc, probes, segs):
    """GeomxTools setBioProbeQCFlags on the multi-probe target NegProbe-WTX."""
    neg = pc.loc[probes.codeclass.eq("Negative01").values, segs].clip(lower=1).astype(float)
    target_seg = ngeomean(neg.values, axis=0)                   # per segment
    target_mean = ngeomean(target_seg)
    probe_mean = ngeomean(neg.values, axis=1)
    ratio = probe_mean / target_mean
    local = pd.DataFrame(False, index=neg.index, columns=neg.columns)
    tested = 0
    for s in neg.columns:
        x = neg[s].values
        if x.max() < QC["minProbeCount"]:
            continue
        tested += 1
        p, i = grubbs_two_sided(np.log10(x))
        if p is not None and np.isfinite(p) and p < 0.01:
            local.iloc[i, local.columns.get_loc(s)] = True
    frac = local.mean(1)
    tab = pd.DataFrame({"probe": probes.loc[neg.index, "probe"], "geomean_across_segments":
                        probe_mean, "probe_ratio": ratio, "flag_LowProbeRatio":
                        ratio <= QC["minProbeRatio"], "grubbs_outlier_segments": local.sum(1),
                        "grubbs_outlier_fraction": frac,
                        "flag_GlobalGrubbsOutlier": frac >= QC["percentFailGrubbs"] / 100})
    tab["global_removed"] = tab.flag_LowProbeRatio | tab.flag_GlobalGrubbsOutlier
    tab.attrs["segments_tested"] = tested
    keep = neg.loc[~tab.global_removed]
    keep = keep.mask(local.loc[keep.index])                     # local outliers -> NA
    return tab, keep


def loq_detection(pc, probes, segs, neg_kept):
    g = pc.loc[probes.codeclass.eq("Endogenous01").values, segs].clip(lower=1)
    g.index = probes.loc[g.index, "target"].values
    negmean = ngeomean(neg_kept.values, axis=0)
    negsd = ngeosd(neg_kept.values, axis=0)
    loq = np.maximum(QC["min_loq"], negmean * negsd ** QC["loq_sd_cutoff"])
    above = g.gt(pd.Series(loq, index=segs), axis=1)
    out = pd.DataFrame({"neg_geomean": negmean, "neg_geosd": negsd, "loq": loq}, index=segs)
    out["genes_above_loq"] = above.sum(0)
    out["gene_detection_rate"] = out.genes_above_loq / (len(g) + 1)   # vignette: nrow incl. Neg
    return out, above, g


# ========================================================================================
# SP4 competitive null and SP6 DE
# ========================================================================================
def per_gene_patient_diffs(logX, meta, genes, segment="Macrophages"):
    """D[g, patient] = ROI-averaged z-score (lesion - eutopic) in one segment type."""
    Z = zscore(logX[genes])
    d = meta.loc[Z.index, ["patient_id", "tissue", "segment"]]
    m = Z.groupby([d.patient_id, d.tissue, d.segment]).mean()
    m = m.xs(segment, level="segment")
    les = m.xs("lesion", level="tissue")
    eut = m.xs("eutopic", level="tissue")
    common = [p for p in PATIENTS if p in les.index and p in eut.index]
    return (les.loc[common] - eut.loc[common]).T                  # genes x patients


def competitive_null(logX, meta, pool_genes, set_genes, label):
    rng = np.random.default_rng(SEED)
    mean_expr = logX.mean(0)
    pool_genes = [g for g in pool_genes if g in logX.columns]
    edges = np.quantile(mean_expr[pool_genes], np.linspace(0, 1, 11))
    dec = lambda v: int(np.clip(np.searchsorted(edges, v, side="right"), 1, 10))
    pool_dec = pd.Series({g: dec(mean_expr[g]) for g in pool_genes})
    set_genes = [g for g in set_genes if g in logX.columns]
    set_dec = pd.Series({g: dec(mean_expr[g]) for g in set_genes})
    pool_ex = pool_dec.drop([g for g in set_genes if g in pool_dec.index])
    D = per_gene_patient_diffs(logX, meta, list(pool_ex.index) + set_genes)
    dbar = D.mean(1)                                                # per-gene mean over patients
    observed = dbar[set_genes].mean()
    n_pat = D.shape[1]
    chosen = np.empty((N_NULL, len(set_genes)), dtype=object)
    col = 0
    for dcl, gs in set_dec.groupby(set_dec):
        cand = np.array(pool_ex.index[pool_ex == dcl])
        k = len(gs)
        draws = np.argsort(rng.random((N_NULL, len(cand))), axis=1)[:, :k]
        chosen[:, col:col + k] = cand[draws]
        col += k
    ordered_set = [g for dcl, gs in set_dec.groupby(set_dec) for g in gs.index]
    null = np.array([dbar[list(row)].mean() for row in chosen])
    tab = pd.DataFrame(chosen, columns=[f"gene_matched_to_{g}" for g in ordered_set])
    tab.insert(0, "set_id", np.arange(1, N_NULL + 1))
    tab["paired_mean_diff"] = null
    n_ge = int((null >= observed - 1e-12).sum())
    summ = dict(data_version=label, n_sets=N_NULL, seed=SEED, n_pairs=n_pat,
                set_genes=";".join(set_genes),
                set_gene_deciles=";".join(f"{g}:{set_dec[g]}" for g in set_genes),
                pool_size=len(pool_ex),
                pool_sizes_by_decile=";".join(f"{k}:{v}" for k, v in
                                              pool_ex.value_counts().sort_index().items()),
                observed_paired_mean_diff=observed, n_null_ge_observed=n_ge,
                empirical_p=n_ge / N_NULL, empirical_p_plus1=(n_ge + 1) / (N_NULL + 1),
                null_mean=null.mean(), null_sd=null.std(ddof=1),
                null_q025=np.quantile(null, .025), null_q50=np.quantile(null, .5),
                null_q95=np.quantile(null, .95), null_q975=np.quantile(null, .975),
                null_max=null.max())
    return tab, summ


def trigamma_inverse(x):
    y = 0.5 + 1 / x
    for _ in range(60):
        tri = polygamma(1, y)
        dif = tri * (1 - tri / x) / polygamma(2, y)
        y = y + dif
        if np.max(-dif / y) < 1e-8:
            break
    return y


def fit_f_dist(s2, df1):
    """limma::fitFDist without covariate."""
    x = np.maximum(np.asarray(s2, float), 0)
    m = np.median(x)
    if m == 0:
        m = 1
    x = np.maximum(x, 1e-5 * m)
    z = np.log(x)
    e = z - digamma(df1 / 2) + np.log(df1 / 2)
    emean = e.mean()
    evar = ((e - emean) ** 2).sum() / (len(e) - 1) - polygamma(1, df1 / 2)
    if evar > 0:
        df2 = 2 * trigamma_inverse(evar)
        s20 = np.exp(emean + digamma(df2 / 2) - np.log(df2 / 2))
    else:
        df2, s20 = np.inf, np.exp(emean)
    return s20, df2


def paired_de(logX, meta, genes, segment="Macrophages"):
    d = meta.loc[logX.index, ["patient_id", "tissue", "segment"]]
    m = logX[genes].groupby([d.patient_id, d.tissue, d.segment]).mean().xs(segment, level="segment")
    les, eut = m.xs("lesion", level="tissue"), m.xs("eutopic", level="tissue")
    common = [p for p in PATIENTS if p in les.index and p in eut.index]
    D = (les.loc[common] - eut.loc[common])                         # patients x genes
    n = len(common)
    mean_d, sd_d = D.mean(0), D.std(0, ddof=1)
    t = (mean_d / (sd_d / np.sqrt(n))).where(sd_d > 0)
    p = 2 * stats.t.sf(np.abs(t), n - 1)
    res = pd.DataFrame({"n_pairs": n, "mean_log2_expr_all_segments": logX[genes].mean(0),
                        "mean_log2_expr_eutopic": eut.loc[common].mean(0),
                        "mean_log2_expr_lesion": les.loc[common].mean(0),
                        "log2FC_lesion_minus_eutopic": mean_d, "sd_of_diffs": sd_d,
                        "n_patients_up": (D > 0).sum(0), "t_paired": t, "p_paired_t": p})
    res["q_BH"] = bh(res.p_paired_t.values)
    ok = np.isfinite(sd_d.values) & (sd_d.values > 0)
    s20, d0 = fit_f_dist(sd_d.values[ok] ** 2, n - 1)
    s2post = ((n - 1) * sd_d ** 2 + d0 * s20) / (n - 1 + d0) if np.isfinite(d0) else s20
    tmod = (mean_d / np.sqrt(s2post / n)).where(sd_d > 0)
    dft = min((n - 1) + d0, (n - 1) * ok.sum())
    res["t_moderated"] = tmod
    res["p_moderated"] = 2 * stats.t.sf(np.abs(tmod), dft)
    res["q_moderated_BH"] = bh(res.p_moderated.values)
    info = dict(prior_df=d0, prior_s2=s20, df_total=dft, patients=common)
    for p_ in common:
        res[f"diff_{p_}"] = D.loc[p_]
    return res.sort_values("p_paired_t"), info


# ========================================================================================
# main
# ========================================================================================
def run_scores(logX, meta, label):
    seg_scores, used = {}, {}
    for name, genes in GENESETS.items():
        s, u = score(logX, genes)
        seg_scores[name], used[name] = s, u
    seg_scores["composite9_minus_panmyeloid8"] = (seg_scores["composite9"]
                                                  - seg_scores["panmyeloid8"])
    used["composite9_minus_panmyeloid8"] = used["composite9"] + ["minus"] + used["panmyeloid8"]
    return pd.DataFrame(seg_scores), used


def test_rows(seg_scores, used, meta, label, spec):
    """spec: list of (analysis_id, score_name, segment, prespecified_label)."""
    rows = []
    for aid, sname, seg, pre in spec:
        v = seg_scores[sname].dropna()
        r = dict(analysis=aid, data_version=label, score=sname, segment=seg,
                 status=pre, genes_used=";".join(g for g in used[sname]),
                 n_genes=len([g for g in used[sname] if g != "minus"]))
        if len(v) == 0:
            r.update(n_pairs=0, note="no gene of this set passes the LOQ filter; not computable")
        else:
            r.update(paired_stats(paired_diffs(v, meta, seg)))
        rows.append(r)
    return rows


def main():
    os.makedirs(OUT, exist_ok=True)
    probes, pkc_info, pc, attrs, meta = load_data()
    segs = list(pc.columns)

    # ---------------- step 0: reproduction ------------------------------------------------
    counts_sub = submitted_matrix(pc, probes)
    logS, q3_sub = submitted_normalise(counts_sub)
    old = pd.read_pickle(OLD_NORM)
    repro_maxdiff = float((logS.loc[old.index, old.columns] - old).abs().values.max())
    comp_sub, _ = score(logS, GENESETS["composite9"])
    rep_rows = []
    old_s2 = pd.read_csv(OLD_S2).set_index("segment")
    for seg in SEGMENTS:
        pmx = patient_means(comp_sub, meta)["mean"].unstack("tissue").xs(seg, level="segment")
        d = (pmx.lesion - pmx.eutopic)
        tplus, p2, p1 = exact_signed_rank(d.values)
        rep_rows.append(dict(segment=seg, n_patients=len(d), eutopic_mean=pmx.eutopic.mean(),
                             lesion_mean=pmx.lesion.mean(), mean_diff=d.mean(),
                             n_pat_up=int((d > 0).sum()), p_1sided_exact=p1,
                             per_patient_diffs=";".join(f"{p}:{d[p]:+.4f}" for p in PATIENTS),
                             submitted_eutopic_mean=old_s2.loc[seg, "eutopic_mean"],
                             submitted_lesion_mean=old_s2.loc[seg, "lesion_mean"],
                             submitted_mean_diff=float(str(old_s2.loc[seg, "mean_diff"])),
                             submitted_n_pat_up=old_s2.loc[seg, "n_pat_up"],
                             submitted_p_1sided=old_s2.loc[seg, "p_paired_1sided"]))
    rep = pd.DataFrame(rep_rows)
    dm = paired_diffs(comp_sub, meta, "Macrophages")
    rep["max_abs_dev_from_submitted_rounded"] = np.nan
    rep.loc[rep.segment == "Macrophages", "max_abs_dev_from_submitted_rounded"] = max(
        abs(dm[p] - v) for p, v in SUBMITTED_DIFFS.items())
    rep["normalised_matrix_max_abs_diff_vs_dsp_norm_pkl"] = repro_maxdiff
    rep["n_features_submitted_matrix"] = counts_sub.shape[1]
    rep["submitted_q3_definition"] = "75th pct of non-zero counts; sf = median(Q3)/Q3; log2(x*sf+1)"
    rep.to_csv(os.path.join(OUT, "geomx_reproduction_check.csv"), index=False)
    assert repro_maxdiff < 1e-9
    assert all(abs(dm[p] - v) < 0.006 for p, v in SUBMITTED_DIFFS.items())

    # ---------------- SP2: QC -------------------------------------------------------------
    sq = segment_qc(attrs, pc, probes)
    tech_pass = list(sq.index[sq.tech_qc_pass])
    negtab, neg_kept = negprobe_qc(pc, probes, tech_pass)
    loqtab, above, gshift = loq_detection(pc, probes, tech_pass, neg_kept)
    sq = sq.join(loqtab)
    sq["flag_LowGeneDetection_lt10pct"] = sq.gene_detection_rate < QC["seg_detect_min"]
    sq["qc_pass"] = sq.tech_qc_pass & ~sq.flag_LowGeneDetection_lt10pct.fillna(True)
    sq["detection_bin_Burns_Fig2A"] = pd.cut(100 * sq.gene_detection_rate,
                                             [0, 1, 5, 10, 15, 100], right=False,
                                             labels=["<1%", "1-5%", "5-10%", "10-15%", ">15%"])
    sq["q3_submitted_nonzero"] = q3_sub
    sq["excluded_by_Burns2025_detection_criterion"] = sq.flag_LowGeneDetection_lt10pct
    for name, genes in GENESETS.items():          # descriptive: panel genes above LOQ
        present = [g for g in genes if g in above.index]
        sq[f"n_{name}_genes_above_loq"] = above.loc[present].sum(0).reindex(sq.index)
    qc_segs = list(sq.index[sq.qc_pass])
    # gene filters
    det60 = above[tech_pass].mean(1)                  # over all (tech-passing) segments
    detqc = above[qc_segs].mean(1)                    # Burns order: after segment exclusion
    burns_u = pd.read_csv(os.path.join(OUT, "geomx_burns2025_tableS3_universe.csv"))
    burns_genes = set(burns_u.gene) - {"NegProbe-WTX"}
    gf = pd.DataFrame({"segments_above_loq_all": above[tech_pass].sum(1),
                       "detection_rate_all_segments": det60,
                       "pass_loq10_all_segments": det60 >= QC["gene_detect_min"],
                       "segments_above_loq_qcpass": above[qc_segs].sum(1),
                       "detection_rate_qcpass_segments": detqc,
                       "pass_loq10_qcpass_segments": detqc >= QC["gene_detect_min"]})
    gf["in_Burns2025_TableS3_universe"] = gf.index.isin(burns_genes)
    gf["mean_log2_submitted_norm_all60"] = logS.mean(0).reindex(gf.index)
    loq_genes_60 = list(gf.index[gf.pass_loq10_all_segments])
    loq_genes_qc = list(gf.index[gf.pass_loq10_qcpass_segments])
    for name, genes in GENESETS.items():
        gf[f"in_{name}"] = gf.index.isin(genes)

    # QC-passing data (primary SP2 normalisation = submitted procedure on the filtered matrix)
    raw_endo = pc.loc[probes.codeclass.eq("Endogenous01").values]
    raw_endo.index = probes.loc[raw_endo.index, "target"].values
    cqc = raw_endo.loc[loq_genes_qc, qc_segs].T
    logQ, q3_qc = submitted_normalise(cqc)
    # implementation check: GeomxTools-style Q3 on the same matrix (+ NegProbe-WTX geomean)
    gx = gshift.loc[loq_genes_qc, qc_segs].T.astype(float)
    gx["NegProbe-WTX"] = ngeomean(neg_kept[qc_segs].values, axis=0)
    q3g = gx.quantile(0.75, axis=1)
    logG = np.log2(gx.div(q3g / ngeomean(q3g.values), axis=0) + 1).drop(columns="NegProbe-WTX")
    sq["q3_qcdata_nonzero"] = q3_qc
    sq["q3_geomxtools_style"] = q3g

    # ---------------- scores on every data version ------------------------------------------
    versions = {"submitted_all60": logS.drop(columns="NegProbe-WTX"),
                "qc_pass": logQ, "qc_pass_geomxtools_norm": logG}
    seg_scores, used = {}, {}
    for lab, X in versions.items():
        seg_scores[lab], used[lab] = run_scores(X, meta.loc[X.index], lab)

    # ---------------- paired tests -----------------------------------------------------------
    spec_primary = [("SP1", "composite9", "Macrophages", "pre-specified"),
                    ("SP1-compartment", "composite9", "Stroma", "pre-specified (task step 2)"),
                    ("SP1-compartment", "composite9", "Epithelium", "pre-specified (task step 2)"),
                    ("SP3", "composite9_minus_panmyeloid8", "Macrophages", "pre-specified"),
                    ("SP3-component", "panmyeloid8", "Macrophages", "pre-specified component"),
                    ("SP5", "m2_sc8", "Macrophages", "pre-specified"),
                    ("SP7", "stromal3", "Macrophages", "pre-specified"),
                    ("SP7", "mesothelial3", "Macrophages", "pre-specified"),
                    ("SP7", "epithelial2", "Macrophages", "pre-specified")]
    rows = test_rows(seg_scores["submitted_all60"], used["submitted_all60"], meta,
                     "submitted_all60", spec_primary)
    spec_qc = [(("SP2" if a in ("SP1", "SP1-compartment") else a + "-qcdata"), s, g,
                ("pre-specified" if a in ("SP1", "SP1-compartment") else "secondary (QC data)"))
               for a, s, g, _ in spec_primary]
    rows += test_rows(seg_scores["qc_pass"], used["qc_pass"], meta, "qc_pass", spec_qc)
    spec_gx = [("SP2-implementation-check", "composite9", g,
                "not pre-specified (normalisation flavour check)") for g in SEGMENTS]
    rows += test_rows(seg_scores["qc_pass_geomxtools_norm"], used["qc_pass_geomxtools_norm"],
                      meta, "qc_pass_geomxtools_norm", spec_gx)

    # size proxies (SP3) on all 60 segments, macrophage segments
    prox = pd.DataFrame({"log2_raw_reads": np.log2(sq.raw_reads),
                         "log2_aligned_reads": np.log2(sq.aligned_reads),
                         "log2_deduplicated_reads": np.log2(sq.deduplicated_reads),
                         "neg_geomean_shifted_allprobes": sq.neg_geomean_shifted_allprobes,
                         "neg_geomean_after_probeqc": sq.neg_geomean, "loq": sq.loq,
                         "gene_detection_rate": sq.gene_detection_rate,
                         "log2_q3_submitted_nonzero": np.log2(sq.q3_submitted_nonzero)})
    for c in prox.columns:
        d = paired_diffs(prox[c].dropna(), meta, "Macrophages")
        r = dict(analysis="SP3-size-proxy", data_version="all60", score=c,
                 segment="Macrophages", status="pre-specified (reported proxy)", genes_used="",
                 n_genes=0)
        r.update(paired_stats(d))
        rows.append(r)
    # published macrophage counts (Burns 2025 Fig S5A, digitised)
    s5 = pd.read_csv(os.path.join(OUT, "geomx_burns2025_figS5A_macrophage_counts.csv"),
                     dtype={"patient_id": str})
    s5p = s5[s5.level.str.startswith("patient")].pivot(index="patient_id", columns="tissue",
                                                         values="mean_of_2_segments")
    dmac = np.log2(s5p.lesion) - np.log2(s5p.eutopic)
    r = dict(analysis="SP3-published-macrophage-count", data_version="Burns2025_FigS5A_digitised",
             score="log2_macrophages_per_segment", segment="Macrophages",
             status="published values (digitised); descriptive", genes_used="", n_genes=0)
    r.update(paired_stats(dmac.reindex(PATIENTS)))
    rows.append(r)
    tests = pd.DataFrame(rows)

    # ---------------- SP4 competitive null ----------------------------------------------------
    nullP, summP = competitive_null(versions["submitted_all60"], meta, loq_genes_60,
                                    GENESETS["composite9"], "submitted_all60")
    qc_set = [g for g in GENESETS["composite9"] if g in loq_genes_qc]
    nullQ, summQ = competitive_null(versions["qc_pass"], meta.loc[qc_segs], loq_genes_qc,
                                    qc_set, "qc_pass")
    summP["status"], summQ["status"] = "pre-specified (primary)", "secondary (QC data)"
    nullP.to_csv(os.path.join(OUT, "geomx_competitive_null.csv"), index=False)
    nullQ.to_csv(os.path.join(OUT, "geomx_competitive_null_qcdata.csv"), index=False)
    pd.DataFrame([summP, summQ]).to_csv(os.path.join(OUT, "geomx_competitive_null_summary.csv"),
                                        index=False)

    # ---------------- SP6 DE ------------------------------------------------------------------
    burns_s3 = burns_u.set_index("gene")[["logFC", "adj.P.Val"]].rename(
        columns={"logFC": "Burns2025_logFC", "adj.P.Val": "Burns2025_adjP"})
    de_out, de_info = {}, {}
    for lab, X, genes, fn in [("submitted_all60", versions["submitted_all60"], loq_genes_60,
                               "geomx_macrophage_paired_DE.csv"),
                              ("qc_pass", versions["qc_pass"], loq_genes_qc,
                               "geomx_macrophage_paired_DE_qcdata.csv")]:
        de, de_info[lab] = paired_de(X, meta.loc[X.index], genes)
        for name, gs in GENESETS.items():
            de[f"in_{name}"] = de.index.isin(gs)
        de = de.join(burns_s3)
        de.index.name = "gene"
        de.to_csv(os.path.join(OUT, fn))
        de_out[lab] = de

    # ---------------- decision rule --------------------------------------------------------
    sp3 = tests[(tests.analysis == "SP3") & (tests.data_version == "submitted_all60")].iloc[0]
    sp4p = summP["empirical_p"]
    crit_w = (sp3.p_wilcoxon_exact_2sided < 0.05) and (sp4p < 0.05)
    crit_t = (sp3.p_paired_t_2sided < 0.05) and (sp4p < 0.05)
    decision = pd.DataFrame([dict(
        rule="purity-independent macrophage shift claimed only if SP3 and SP4 both P < 0.05",
        sp3_p_wilcoxon_exact_2sided=sp3.p_wilcoxon_exact_2sided,
        sp3_min_attainable_p=sp3.min_attainable_p_2sided,
        sp3_p_paired_t_2sided=sp3.p_paired_t_2sided, sp4_empirical_p=sp4p,
        criterion_met_primary_reading=crit_w, criterion_met_paired_t_reading=crit_t,
        verdict=("purity-independent macrophage shift supported" if crit_w else
                 "shift described as consistent with higher macrophage content or purity "
                 "in lesion segments"))])
    decision.to_csv(os.path.join(OUT, "geomx_decision_rule.csv"), index=False)

    # ---------------- patient-level values table ------------------------------------------------
    pl = []
    for lab, sc in seg_scores.items():
        pmx = sc.join(meta[["patient_id", "tissue", "segment"]], how="inner").groupby(
            ["patient_id", "tissue", "segment"]).mean()
        pmx.columns = [f"{c}__{lab}" for c in pmx.columns]
        pl.append(pmx)
    base = meta.groupby(["patient_id", "tissue", "segment"]).apply(
        lambda d: pd.Series({"n_rois": len(d), "gsms": ";".join(d.index),
                             "roi_ids": ";".join(d.roi_id),
                             "n_rois_qc_pass": int(sq.loc[d.index, "qc_pass"].sum()),
                             "gsms_qc_pass": ";".join(d.index[sq.loc[d.index, "qc_pass"]])}),
        include_groups=False)
    proxm = prox.join(sq[["raw_reads", "aligned_reads", "deduplicated_reads"]]).join(
        meta[["patient_id", "tissue", "segment"]]).groupby(
        ["patient_id", "tissue", "segment"]).mean()
    proxm.columns = [f"mean_{c}" for c in proxm.columns]
    plv = base.join(pl).join(proxm).reset_index()
    s5m = s5[s5.level.str.startswith("patient")][["patient_id", "tissue", "mean_of_2_segments"]]
    s5m = s5m.rename(columns={"mean_of_2_segments": "Burns2025_FigS5A_macrophages_per_segment"})
    s5m["segment"] = "Macrophages"
    plv = plv.merge(s5m, on=["patient_id", "tissue", "segment"], how="left")
    plv["patient_id"] = pd.Categorical(plv.patient_id, PATIENTS, ordered=True)
    plv["segment"] = pd.Categorical(plv.segment, SEGMENTS, ordered=True)
    plv = plv.sort_values(["segment", "patient_id", "tissue"])
    plv.to_csv(os.path.join(OUT, "geomx_patient_level_values.csv"), index=False)

    # ---------------- segment QC table ------------------------------------------------------
    segtab = meta[["patient_id", "tissue", "segment", "title", "roi_id"]].join(sq)
    for lab, sc in seg_scores.items():
        segtab = segtab.join(sc.add_suffix(f"__{lab}"))
    segtab.index.name = "gsm"
    segtab.to_csv(os.path.join(OUT, "geomx_segment_qc.csv"))
    negtab.index.name = "rts_id"
    negtab.to_csv(os.path.join(OUT, "geomx_negprobe_qc.csv"))
    gf.index.name = "gene"
    gf.to_csv(os.path.join(OUT, "geomx_gene_loq_filter.csv"))

    # ---------------- QC summary --------------------------------------------------------------
    bins = sq.detection_bin_Burns_Fig2A.value_counts().reindex(
        ["<1%", "1-5%", "5-10%", "10-15%", ">15%"]).fillna(0).astype(int)
    excluded = sq.index[~sq.qc_pass]
    thr = {f"genes_detected_in_ge_{x}pct_of_qcpass_segments": int((detqc >= x / 100 - 1e-12).sum())
           for x in [1, 5, 10, 20, 30, 50]}
    qs = dict(n_segments=len(sq), pkc=f"{pkc_info['Name']} v{pkc_info['Version']}",
              pkc_MinArea=pkc_info["MinArea"], pkc_MinNuclei=pkc_info["MinNuclei"],
              n_endogenous_genes=int(probes.codeclass.eq("Endogenous01").sum()),
              n_negative_probes=int(probes.codeclass.eq("Negative01").sum()),
              n_flag_LowReads=int(sq.flag_LowReads.sum()),
              n_flag_LowTrimmed=int(sq.flag_LowTrimmed.sum()),
              n_flag_LowStitched=int(sq.flag_LowStitched.sum()),
              n_flag_LowAligned=int(sq.flag_LowAligned.sum()),
              n_flag_LowSaturation=int(sq.flag_LowSaturation.sum()),
              n_flag_LowNegatives=int(sq.flag_LowNegatives.sum()),
              n_tech_qc_pass=int(sq.tech_qc_pass.sum()),
              negprobe_segments_grubbs_tested=negtab.attrs["segments_tested"],
              n_negprobes_low_ratio=int(negtab.flag_LowProbeRatio.sum()),
              n_negprobes_global_grubbs=int(negtab.flag_GlobalGrubbsOutlier.sum()),
              n_negprobe_local_outlier_cells=int(negtab.grubbs_outlier_segments.sum()),
              n_segments_detection_lt10pct=int(sq.flag_LowGeneDetection_lt10pct.sum()),
              Burns2025_reported_removed=10,
              detection_bins_ours=";".join(f"{k}:{v}" for k, v in bins.items()),
              detection_bins_Burns2025_Fig2A="1-5%:6;5-10%:4;10-15%:19;>15%:31",
              n_segments_qc_pass=len(qc_segs),
              excluded_segments=";".join(excluded),
              excluded_by_segment_type=";".join(f"{k}:{v}" for k, v in
                                               meta.loc[excluded].segment
                                               .value_counts().items()),
              excluded_by_tissue=";".join(f"{k}:{v}" for k, v in
                                          meta.loc[excluded].tissue.value_counts().items()),
              n_genes_loq10_all60=len(loq_genes_60), n_genes_loq10_qcpass=len(loq_genes_qc),
              Burns2025_reported_genes=7945,
              overlap_qcpass_genes_with_Burns_universe=len(set(loq_genes_qc) & burns_genes),
              only_ours=len(set(loq_genes_qc) - burns_genes),
              only_Burns=len(burns_genes - set(loq_genes_qc)),
              composite9_genes_passing_loq_all60=";".join(
                  g for g in GENESETS["composite9"] if g in loq_genes_60),
              composite9_genes_passing_loq_qcpass=";".join(qc_set),
              Burns2025_Fig2C="1%:15090;5%:9945;10%:7945;20%:5616;30%:4183;50%:2485",
              de_prior_df_submitted=de_info["submitted_all60"]["prior_df"],
              de_prior_df_qc=de_info["qc_pass"]["prior_df"])
    qs.update(thr)
    for name in GENESETS:
        for lab in versions:
            qs[f"genes_used__{name}__{lab}"] = ";".join(used[lab][name])
    pd.Series(qs).rename("value").to_csv(os.path.join(OUT, "geomx_qc_summary.csv"),
                                         index_label="item")

    # ---------------- DE summary into tests table -------------------------------------------
    de_rows = []
    for lab, de in de_out.items():
        r = dict(data_version=lab, n_genes_tested=int(de.p_paired_t.notna().sum()),
                 n_pairs=int(de.n_pairs.iloc[0]),
                 n_q_lt_005=int((de.q_BH < 0.05).sum()), n_q_lt_010=int((de.q_BH < 0.10).sum()),
                 min_q=float(de.q_BH.min()), min_p=float(de.p_paired_t.min()),
                 n_p_lt_005=int((de.p_paired_t < 0.05).sum()),
                 n_mod_q_lt_005=int((de.q_moderated_BH < 0.05).sum()),
                 n_mod_q_lt_010=int((de.q_moderated_BH < 0.10).sum()),
                 min_mod_q=float(de.q_moderated_BH.min()),
                 prior_df=de_info[lab]["prior_df"], df_total=de_info[lab]["df_total"])
        for g in GENESETS["composite9"]:
            if g in de.index:
                rr = de.loc[g]
                r[f"{g}"] = (f"log2FC={rr.log2FC_lesion_minus_eutopic:+.3f};p={rr.p_paired_t:.4f};"
                             f"q={rr.q_BH:.3f};rank={int(de.index.get_loc(g)) + 1}")
            else:
                r[f"{g}"] = "not tested (fails LOQ filter)"
        de_rows.append(r)
    pd.DataFrame(de_rows).to_csv(os.path.join(OUT, "geomx_macrophage_paired_DE_summary.csv"),
                                 index=False)
    tests.to_csv(os.path.join(OUT, "geomx_paired_tests.csv"), index=False)

    # ---------------- post hoc descriptive: composite shift vs published macrophage counts ---
    cmp_ = pd.DataFrame({"composite9_diff_submitted": paired_diffs(
        seg_scores["submitted_all60"]["composite9"], meta, "Macrophages"),
        "panmyeloid8_diff_submitted": paired_diffs(
        seg_scores["submitted_all60"]["panmyeloid8"], meta, "Macrophages"),
        "log2_deduplicated_reads_diff": paired_diffs(prox["log2_deduplicated_reads"], meta,
                                                     "Macrophages"),
        "Burns_macrophages_eutopic": s5p.eutopic, "Burns_macrophages_lesion": s5p.lesion,
        "log2_Burns_macrophage_ratio": dmac}).reindex(PATIENTS)
    perms = list(itertools.permutations(range(5)))
    rk_a = stats.rankdata(cmp_.composite9_diff_submitted)
    rk_b = stats.rankdata(cmp_.log2_Burns_macrophage_ratio)
    rho = stats.spearmanr(rk_a, rk_b).statistic
    perm_rho = np.array([stats.spearmanr(rk_a, rk_b[list(p)]).statistic for p in perms])
    cmp_.index.name = "patient_id"
    cmp_["spearman_rho_composite_vs_macrophage_ratio"] = rho
    cmp_["exact_perm_p_2sided"] = np.mean(np.abs(perm_rho) >= abs(rho) - 1e-12)
    cmp_["status"] = ("post hoc, not pre-specified; descriptive cross-reference of published "
                      "(digitised) macrophage counts")
    cmp_.to_csv(os.path.join(OUT, "geomx_posthoc_composite_vs_published_macrophage_counts.csv"))

    # ---------------- figure data (revised spatial figure) --------------------------------------
    fig_rows = []
    for lab, sc in seg_scores.items():
        long = sc.join(meta[["patient_id", "tissue", "segment", "roi_id"]], how="inner").melt(
            id_vars=["patient_id", "tissue", "segment", "roi_id"], var_name="score",
            value_name="value")
        long["level"], long["data_version"] = "segment (ROI)", lab
        fig_rows.append(long)
        pm_ = long.groupby(["patient_id", "tissue", "segment", "score"]).value.mean().reset_index()
        pm_["level"], pm_["data_version"] = "patient (ROIs averaged)", lab
        fig_rows.append(pm_)
    figdata = pd.concat(fig_rows, ignore_index=True)
    figdata.to_csv(os.path.join(OUT, "geomx_figure_data_scores_long.csv"), index=False)
    manifest = pd.DataFrame([
        ("paired composite by segment type (SP1 + compartment)", "geomx_figure_data_scores_long.csv",
         "level == 'patient (ROIs averaged)', score == 'composite9'; stats in geomx_paired_tests.csv"),
        ("QC: detection rate / LOQ / excluded segments (SP2)", "geomx_segment_qc.csv",
         "gene_detection_rate, loq, neg_geomean, qc_pass, detection_bin_Burns_Fig2A"),
        ("purity: pan-myeloid and adjusted composite (SP3)", "geomx_figure_data_scores_long.csv",
         "scores panmyeloid8, composite9_minus_panmyeloid8"),
        ("size proxies and published macrophage counts (SP3)", "geomx_patient_level_values.csv",
         "mean_log2_* columns; Burns2025_FigS5A_macrophages_per_segment"),
        ("competitive null histogram (SP4)", "geomx_competitive_null.csv",
         "paired_mean_diff; observed in geomx_competitive_null_summary.csv"),
        ("single-cell M2 programme (SP5)", "geomx_figure_data_scores_long.csv", "score m2_sc8"),
        ("volcano, macrophage paired DE (SP6)", "geomx_macrophage_paired_DE.csv",
         "log2FC_lesion_minus_eutopic, p_paired_t, q_BH, in_composite9"),
        ("contamination scores (SP7)", "geomx_figure_data_scores_long.csv",
         "scores stromal3, mesothelial3, epithelial2"),
    ], columns=["suggested_panel", "file", "columns_or_filter"])
    manifest.to_csv(os.path.join(OUT, "geomx_figure_data_manifest.csv"), index=False)
    print("OUTPUT FILES:", sorted(f for f in os.listdir(OUT) if f.startswith("geomx_")))


if __name__ == "__main__":
    main()
