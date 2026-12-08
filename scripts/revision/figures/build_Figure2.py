"""Figure 2 - benign atlas and donor-level design.

A  UMAP of the 100,000-cell random subsample, coloured by the eight lineages.
B  the same cells coloured by cohort.
C  design matrix: donors per cohort by tissue class and by analysis set (primary P1 =
   set_P1_conditional, i.e. GSE214411 N5-N7 included). GSE213216 patients 6 and 12
   (women without endometriosis, Fonseca et al. 2023) are shown as their own row and
   enter no test.
D  marker dot plot of the immune states (plan-rule annotation).

Run from the repository root:  python scripts/revision/figures/build_Figure2.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (COH, COL, INK, LIGHT, LIN, LINLAB, NOTE, STATELAB, TIER,  # noqa: E402
                     add_axes_in, layout, plt, read, run, thousands)
import matplotlib as mpl  # noqa: E402
import matplotlib.colors as mcolors  # noqa: E402
import numpy as np  # noqa: E402

NAME = "Figure2"

um = read("atlas_umap_subsample_100k.csv.gz")
qc = read("atlas_qc_per_sample.csv")
ars = read("atlas_rebuild_summary.json")
dts = read("donor_tissue_state_counts.csv")
asu = read("analysis_sets_units.csv")
dot = read("immune_marker_dotplot_planrule.csv")

assert len(um) == 100_000
N_ATLAS = int(ars["n_cells"])
assert N_ATLAS == int(qc.n_cells_qc.sum()) == 1_119_371
cells_by_cohort = qc.groupby("dataset").n_cells_qc.sum()

# ---------------- design matrix (donor counts, trivial) ----------------
COHORT_ORDER = ["GSE179640", "GSE203191", "GSE213216", "GSE214411", "GSE247695", "GSE266265"]
TISSUE_ROWS = [
    ("control_endometrium", "Control endometrium (no endometriosis)", "control"),
    ("control_endometrium_unconfirmed", "Control endometrium, GSE214411 N5–N7*", "control"),
    ("control_endometrium_not_in_P1", "Endometrium, no endometriosis (not eligible)†", "control"),
    ("eutopic", "Eutopic endometrium", "eutopic"),
    ("peritoneal_or_deep_lesion", "Peritoneal or deep lesion", "lesion"),
    ("endometrioma", "Endometrioma", "lesion"),
    ("ovarian_surface_lesion", "Ovarian surface lesion", "lesion"),
    ("lesion_adjacent_peritoneum", "Lesion-adjacent peritoneum", "other"),
    ("lesion_free_biopsy_from_patient", "Lesion-free biopsy from a patient", "other"),
    ("ovary", "Ovary‡", "other"),
    ("menstrual_effluent", "Menstrual effluent", "other"),
]
assert set(dts.tissue_class) == {k for k, *_ in TISSUE_ROWS}, set(dts.tissue_class)
assert not dts[dts.tissue_class == "control_endometrium_not_in_P1"][["set_P1_primary", "set_P1_conditional",
                                                                     "set_S2", "set_S3"]].any().any()
assert dts[dts.tissue_class == "control_endometrium_not_in_P1"].donor_status.str.startswith("no endometriosis").all()


def design_matrix():
    M = {}
    M["Donors in the atlas"] = dts.groupby("dataset").donor_id.nunique()
    for k, lab, _ in TISSUE_ROWS:
        M[lab] = dts[dts.tissue_class == k].groupby("dataset").donor_id.nunique()
    p1 = dts[dts.set_P1_conditional]
    p1c = p1[p1.tissue_class.isin(["control_endometrium", "control_endometrium_unconfirmed"])]
    p1e = p1[p1.tissue_class == "eutopic"]
    assert set(p1.tissue_class) <= {"control_endometrium", "control_endometrium_unconfirmed", "eutopic"}
    M["P1 control, primary (N5–N7 included)*"] = p1c.groupby("dataset").donor_id.nunique()
    M["P1 eutopic endometrium"] = p1e.groupby("dataset").donor_id.nunique()
    M["S2 paired women (lesion and eutopic)"] = dts[dts.set_S2].groupby("dataset").donor_id.nunique()
    M["S3 women (endometrioma and eutopic)"] = dts[dts.set_S3].groupby("dataset").donor_id.nunique()
    inany = dts.groupby("donor_id")[["set_P1_conditional", "set_P1_primary", "set_S2", "set_S3"]].any().any(axis=1)
    ao = dts[dts.donor_id.isin(inany[~inany].index)]
    M["Atlas only (in no test)"] = ao.groupby("dataset").donor_id.nunique()
    out = {k: [int(v.get(c, 0)) for c in COHORT_ORDER] for k, v in M.items()}
    # cross-check against analysis_sets_units.csv
    a = asu[asu.in_P1_conditional]
    assert len(p1c) + len(p1e) == len(a) == 71
    assert p1c.shape[0] == 30 and p1e.shape[0] == 41
    assert dts[dts.set_S2].donor_id.nunique() == asu[asu.in_S2].donor_id.nunique() == 15
    assert dts[dts.set_S3].donor_id.nunique() == asu[asu.in_S3].donor_id.nunique() == 3
    return out


DM = design_matrix()
N_LT100 = int((asu.reason_out == "< 100 immune cells").sum())
P1S_CTRL = int(dts[dts.set_P1_primary & dts.tissue_class.eq("control_endometrium")].shape[0])
NOT_ELIG = sorted(dts[dts.tissue_class == "control_endometrium_not_in_P1"].donor_id.str.replace(
    "GSE213216_pt", "", regex=False).astype(int).tolist())
_ov = dts[(dts.tissue_class == "ovary") & dts.donor_status.str.startswith("no endometriosis")]
assert set(_ov.dataset) == {"GSE213216"} and not _ov[["set_P1_primary", "set_P1_conditional", "set_S2", "set_S3"]].any().any()
OVARY_NO_ENDO = sorted(_ov.donor_id.str.replace("GSE213216_pt", "", regex=False).astype(int).tolist())
assert OVARY_NO_ENDO == [6, 15], OVARY_NO_ENDO

# ---------------- dot plot ----------------
GENE_ORDER = ["CD4T", "CD8T", "Treg", "NK", "B", "Plasma", "Macrophage", "Mono", "cDC", "pDC", "Mast"]
genes = []
for gs in GENE_ORDER:
    genes += list(dict.fromkeys(dot[dot.gene_state == gs].gene))
assert len(genes) == 39


def tint(hexc, a):
    r, g, b = mcolors.to_rgb(hexc)
    return (1 - a * (1 - r), 1 - a * (1 - g), 1 - a * (1 - b))


def render(w_in):
    H = 9.1
    fig = plt.figure(figsize=(w_in, H))
    AX = {}
    # ---------------- row 1: UMAPs ----------------
    y1, h1 = 6.75, 1.95
    AX["A"] = add_axes_in(fig, 0.035, y1, 0.44, h1, H)
    AX["B"] = add_axes_in(fig, 0.545, y1, 0.44, h1, H)
    rng = np.random.default_rng(20261204)
    order = rng.permutation(len(um))          # draw order only: no cohort/lineage painted last
    u = um.iloc[order]
    a, b = AX["A"], AX["B"]
    a.scatter(u.UMAP1, u.UMAP2, s=0.25, c=u.celltype.map(LIN), lw=0, rasterized=True)
    b.scatter(u.UMAP1, u.UMAP2, s=0.25, c=u.dataset.map(COH), lw=0, rasterized=True)
    for ax in (a, b):
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_xlim(um.UMAP1.min() - 0.6, um.UMAP1.max() + 0.6)
        ax.set_ylim(um.UMAP2.min() - 0.6, um.UMAP2.max() + 0.6)
        ax.annotate("", xy=(0.13, 0.0), xytext=(0.0, 0.0), xycoords="axes fraction",
                    arrowprops=dict(arrowstyle="->", lw=0.8, color=NOTE))
        ax.annotate("", xy=(0.0, 0.13), xytext=(0.0, 0.0), xycoords="axes fraction",
                    arrowprops=dict(arrowstyle="->", lw=0.8, color=NOTE))
        ax.text(0.145, 0.0, "UMAP 1", transform=ax.transAxes, fontsize=TIER[2], color=NOTE, va="center")
        ax.text(0.0, 0.145, "UMAP 2", transform=ax.transAxes, fontsize=TIER[2], color=NOTE, ha="center",
                rotation=90, va="bottom")
    cent = um.groupby("celltype")[["UMAP1", "UMAP2"]].median()
    n_lin = um.celltype.value_counts()
    # label positions in data units (offsets from the lineage median); leaders where the label sits outside
    place = {"Stromal_Fib": (0.0, 1.0, False), "T_NK": (0.0, -0.4, False), "Myeloid": (0.2, -0.6, False),
             "Epithelial": (0.2, 0.2, False), "Endothelial": (-1.8, 1.6, False),
             "SmoothMuscle": (0.6, 3.6, True), "B_Plasma": (4.2, 3.0, True), "Mast": (1.0, -3.6, True)}
    bb = dict(fc="white", ec="none", alpha=0.78, pad=1.0)
    for l, (dx, dy, lead) in place.items():
        x0, y0 = cent.loc[l]
        if lead:
            a.annotate(LINLAB[l], xy=(x0, y0), xytext=(x0 + dx, y0 + dy), fontsize=TIER[1], ha="center",
                       va="center", bbox=bb, arrowprops=dict(arrowstyle="-", lw=0.6, color=NOTE, shrinkA=0,
                                                             shrinkB=2))
        else:
            a.text(x0 + dx, y0 + dy, LINLAB[l], fontsize=TIER[1], ha="center", va="center", bbox=bb)
    a.set_title("Eight lineages in the benign atlas")
    b.set_title("The same cells by cohort")
    hs = [plt.Line2D([], [], marker="o", ls="", ms=5, mfc=COH[c], mec="none") for c in COHORT_ORDER]
    b.legend(hs, [f"{c} ({cells_by_cohort[c] / 1000:.0f}k)" for c in COHORT_ORDER], loc="upper left",
             bbox_to_anchor=(0.0, -0.04), ncol=2, fontsize=TIER[2], handletextpad=0.2, columnspacing=0.8,
             labelspacing=0.25, borderaxespad=0, title="Cohort (cells after QC)", title_fontsize=TIER[2],
             alignment="left")
    a.text(0.0, -0.06, f"{thousands(N_ATLAS)} cells from {int(ars['n_samples'])} GEO samples after QC;\n"
           f"random subsample of {thousands(len(um))} cells shown",
           transform=a.transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE)

    # ---------------- row 2: C design matrix ----------------
    y2, h2 = 2.85, 2.95
    AX["C"] = add_axes_in(fig, 0.035, y2, 0.95, h2, H)
    c = AX["C"]
    for s in c.spines.values():
        s.set_visible(False)
    c.set_xticks([]); c.set_yticks([])
    rows = list(DM.items())
    nrow = len(rows)
    gap_rows = {0: 0.0, 1: 1.0, 12: 1.0}       # extra space before the tissue and the analysis-set blocks
    ys, y = [], 0.0
    for i in range(nrow):
        y += gap_rows.get(i, 0.0)
        ys.append(y)
        y += 1.0
    ytot = y
    c.set_ylim(ytot + 0.1, -2.25)
    x_lab, x0, dx = 0.0, 0.44, 0.0757
    c.set_xlim(0, 1)
    cols = COHORT_ORDER + ["All"]
    for j, coh in enumerate(cols):
        c.text(x0 + dx * (j + 0.5), -0.25, coh.replace("GSE", "GSE\n") if coh != "All" else "All", ha="center",
               va="bottom", fontsize=TIER[2], color=INK, linespacing=1.0)
    c.plot([0, 1], [-0.12, -0.12], color=INK, lw=0.6)
    sem = {lab: kind for _, lab, kind in TISSUE_ROWS}
    sem.update({"P1 control, primary (N5–N7 included)*": "control", "P1 eutopic endometrium": "eutopic",
                "S2 paired women (lesion and eutopic)": "lesion", "S3 women (endometrioma and eutopic)": "lesion",
                "Atlas only (in no test)": "other", "Donors in the atlas": "total"})
    alpha = {"control": 0.45, "eutopic": 0.30, "lesion": 0.30}
    for i, (lab, vals) in enumerate(rows):
        yc = ys[i] + 0.5
        c.text(x_lab, yc, lab, ha="left", va="center", fontsize=TIER[2], color=INK)
        allv = sum(vals)
        for j, v in enumerate(vals + [allv]):
            xl = x0 + dx * j
            kind = sem[lab]
            if v > 0 and kind in alpha:
                fc = tint(COL[kind], alpha[kind])
            elif v > 0 and kind == "other":
                fc = tint(LIGHT, 0.7)
            else:
                fc = None
            if fc is not None:
                c.add_patch(mpl.patches.Rectangle((xl + 0.004, ys[i] + 0.07), dx - 0.008, 0.86, fc=fc, ec="none",
                                                  zorder=1))
            txt = str(v) if v > 0 else "–"
            c.text(xl + dx / 2, yc, txt, ha="center", va="center", fontsize=TIER[2],
                   color=INK if v > 0 else "#9AA0A6", fontweight="bold" if (j == len(cols) - 1 and v > 0) else "normal",
                   zorder=2)
    c.text(x_lab, ys[1] - 0.12, "Tissue class (donors)", ha="left", va="bottom", fontsize=TIER[2], color=NOTE,
           style="italic")
    c.text(x_lab, ys[12] - 0.12, "Analysis set (donors)", ha="left", va="bottom", fontsize=TIER[2], color=NOTE,
           style="italic")
    c.plot([0, 1], [ys[12] - 1.08, ys[12] - 1.08], color="#BFC5CA", lw=0.5)
    c.plot([0, 1], [ys[1] - 1.08, ys[1] - 1.08], color="#BFC5CA", lw=0.5)
    c.text(0.0, -0.035,
           f"* N5–N7: controls in the primary analysis; excluded in the sensitivity analysis ({P1S_CTRL} P1 controls).\n"
           f"† GSE213216 patients {NOT_ELIG[0]} and {NOT_ELIG[1]}: women without endometriosis (Fonseca et al. 2023); "
           "not eligible,\n   because P1 admits no GSE213216 controls; now in no test.\n"
           f"‡ Includes GSE213216 patients {OVARY_NO_ENDO[0]} and {OVARY_NO_ENDO[1]} (women without endometriosis), "
           "who are in no test.\n"
           f"Atlas only: donors in no test, including the {N_LT100} GSE266265 donors with < 100 immune cells.",
           transform=c.transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE, linespacing=1.15)
    c.set_title("Donors per cohort, tissue class and analysis set")

    # ---------------- row 3: D dot plot ----------------
    y3, h3 = 0.75, 1.47
    AX["D"] = add_axes_in(fig, 0.12, y3, 0.765, h3, H)
    d = AX["D"]
    states = GENE_ORDER
    piv_e = dot.pivot(index="state", columns="gene", values="mean_expr").loc[states, genes]
    piv_f = dot.pivot(index="state", columns="gene", values="frac_pos").loc[states, genes]
    mn, mx = piv_e.min(axis=0), piv_e.max(axis=0)
    scaled = (piv_e - mn) / (mx - mn)
    cmap = mpl.colormaps["Greys"]
    norm = mcolors.Normalize(0, 1)
    X, Y = np.meshgrid(np.arange(len(genes)), np.arange(len(states)))
    sizes = (1.0 + 8.5 * piv_f.values) ** 2
    d.scatter(X.ravel(), Y.ravel(), s=sizes.ravel(), c=cmap(0.12 + 0.88 * scaled.values.ravel()),
              ec="#6B6B6B", lw=0.25, zorder=3)
    x = 0
    for i, gs in enumerate(GENE_ORDER):
        k = int((dot[dot.gene_state == gs].gene.nunique()))
        d.add_patch(mpl.patches.Rectangle((x - 0.5, i - 0.5), k, 1, fc="none", ec=INK,
                                          lw=1.3 if gs == "Treg" else 0.6, zorder=2))
        x += k
    d.set_xticks(range(len(genes))); d.set_xticklabels(genes, rotation=90, fontstyle="italic")
    d.set_yticks(range(len(states))); d.set_yticklabels([STATELAB[s] for s in states])
    d.set_xlim(-0.7, len(genes) - 0.3); d.set_ylim(len(states) - 0.5, -0.5)
    for s in ("top", "right"):
        d.spines[s].set_visible(False)
    d.tick_params(axis="x", length=2, pad=1.5)
    d.set_title("Marker genes of the immune states (boxes: each state's marker set; bold: Treg)")
    # legends: size (fraction) and grey level (scaled mean)
    lg = d.inset_axes([1.035, 0.50, 0.06, 0.50])
    lg.set_xlim(0, 1); lg.set_ylim(-0.6, 2.4)
    for s in lg.spines.values():
        s.set_visible(False)
    lg.set_xticks([]); lg.set_yticks([])
    # k = 0 (100%) is drawn lowest: the legend axes' y runs upwards, so 10% sits at the top
    for k, f in enumerate([1.0, 0.5, 0.1]):
        lg.scatter([0.2], [k], s=(1.0 + 8.5 * f) ** 2, color="white", ec="#6B6B6B", lw=0.5, clip_on=False)
        lg.text(0.55, k, f"{int(f * 100)}%", va="center", fontsize=TIER[2])
    lg.text(0.0, 2.75, "Cells\ndetecting", va="bottom", fontsize=TIER[2])
    cb = d.inset_axes([1.035, 0.0, 0.025, 0.24])
    mpl.colorbar.ColorbarBase(cb, cmap=mcolors.ListedColormap(cmap(np.linspace(0.12, 1.0, 256))),
                              norm=norm, orientation="vertical", ticks=[0, 1])
    cb.set_yticklabels(["min", "max"]); cb.tick_params(labelsize=TIER[2], length=2)
    cb.text(0.0, 1.22, "Mean\n(per gene)", transform=cb.transAxes, va="bottom", fontsize=TIER[2])

    layout(fig, AX, "ABCD", rows=[["A", "B"], ["C"], ["D"]], gap_mm=4.0)
    return fig, AX


PANELS = {
    "A": dict(sources=["results/tables/revision/atlas_umap_subsample_100k.csv.gz",
                       "results/tables/revision/atlas_rebuild_summary.json",
                       "results/tables/revision/atlas_qc_per_sample.csv"],
              columns=["UMAP1", "UMAP2", "celltype"],
              filters="all 100,000 subsampled cells; label positions = per-lineage median UMAP coordinates "
                      "(offsets and leader lines for SmoothMuscle, B_Plasma, Mast); draw order randomised "
                      "(seed 20261204)"),
    "B": dict(sources=["results/tables/revision/atlas_umap_subsample_100k.csv.gz",
                       "results/tables/revision/atlas_qc_per_sample.csv"],
              columns=["UMAP1", "UMAP2", "dataset", "n_cells_qc (summed per dataset for the legend)"],
              filters="all 100,000 subsampled cells; legend counts = cells after QC in the full atlas"),
    "C": dict(sources=["results/tables/revision/donor_tissue_state_counts.csv",
                       "results/tables/revision/analysis_sets_units.csv"],
              columns=["dataset", "donor_id", "tissue_class", "set_P1_conditional", "set_P1_primary", "set_S2",
                       "set_S3", "donor_status", "reason_out"],
              filters="unique donors per dataset and tissue_class; P1 control = set_P1_conditional and tissue "
                      "class control_endometrium or control_endometrium_unconfirmed; P1 eutopic = "
                      "set_P1_conditional and eutopic; S2/S3 = unique donors with set_S2/set_S3; atlas only = "
                      "donors with no unit in any set; counts cross-checked against analysis_sets_units.csv "
                      "(71 P1 units, 15 S2 women, 3 S3 women). GSE213216 patients 6 and 12 "
                      "(tissue_class control_endometrium_not_in_P1) are their own row and in no case count; the "
                      "Ovary row (marked ‡) includes the ovary samples of GSE213216 patients 6 and 15 "
                      "(donor_status 'no endometriosis'), who are in no test"),
    "D": dict(sources=["results/tables/revision/immune_marker_dotplot_planrule.csv"],
              columns=["state", "gene", "gene_state", "mean_expr", "frac_pos"],
              filters="all 11 states x 39 genes; grey level = mean_expr min-max scaled per gene across the "
                      "11 states (display scaling only); dot size = frac_pos"),
}

if __name__ == "__main__":
    run(render, NAME, PANELS)
