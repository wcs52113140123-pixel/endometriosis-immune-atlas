"""Supplementary Figure S7 - spatial QC and secondary tests (GeoMx, GSE263897).

A  gene detection rate of all 60 segments by segment type and tissue, 10% threshold (SP2).
B  single-cell M2 programme in macrophage segments, paired (SP5).
C  contamination scores in macrophage segments, lesion - eutopic per patient (SP7).
D  transcriptome-wide paired differential expression in macrophage segments (SP6).

Run from the repository root:  python scripts/revision/figures/build_FigureS7.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (COL, INK, LIGHT, NOTE, TIER, add_axes_in, fmt_p, layout, plt, read,  # noqa: E402
                     run, spread, swarm, thousands)
import numpy as np  # noqa: E402

NAME = "FigureS7"
PATIENTS = ["2756", "5322", "12529", "4909", "9997"]
CONN = "#A9AFB4"
sq = read("geomx_segment_qc.csv", dtype={"patient_id": str})
plv = read("geomx_patient_level_values.csv", dtype={"patient_id": str})
tests = read("geomx_paired_tests.csv")
de = read("geomx_macrophage_paired_DE.csv")
des = read("geomx_macrophage_paired_DE_summary.csv").set_index("data_version")


def T(analysis, score, segment="Macrophages", version="submitted_all60"):
    r = tests[(tests.analysis == analysis) & (tests.score == score) & (tests.segment == segment)
              & (tests.data_version == version)]
    assert len(r) == 1
    return r.iloc[0]


t5 = T("SP5", "m2_sc8")
t7 = {s: T("SP7", s) for s in ("stromal3", "mesothelial3", "epithelial2")}
ds = des.loc["submitted_all60"]
assert int(ds.n_q_lt_005) == 0 and int(ds.n_genes_tested) == len(de) == 7405
assert abs(float(ds.min_q) - float(de.q_BH.min())) < 1e-12


def render(w_in):
    H = 7.4
    fig = plt.figure(figsize=(w_in, H))
    AX = {}
    AX["A"] = add_axes_in(fig, 0.09, 4.6, 0.52, 2.1, H)
    AX["B"] = add_axes_in(fig, 0.74, 4.6, 0.20, 2.1, H)
    AX["C"] = add_axes_in(fig, 0.09, 0.6, 0.34, 2.15, H)
    AX["D"] = add_axes_in(fig, 0.56, 0.6, 0.42, 2.15, H)

    # ---- A ----
    a = AX["A"]
    a.set_xlim(-0.6, 7.3); a.set_ylim(0, 40)
    groups = [(seg, tis) for seg in ("Macrophages", "Stroma", "Epithelium") for tis in ("eutopic", "lesion")]
    xs = [0, 1.1, 2.8, 3.9, 5.6, 6.7]
    labs = []
    for x, (seg, tis) in zip(xs, groups):
        g = sq[(sq.segment == seg) & (sq.tissue == tis)]
        y = g.gene_detection_rate.values * 100
        ok = g.qc_pass.values.astype(bool)
        jx = swarm(a, y, marker_pt=4.6, max_halfwidth=0.36)
        a.scatter(x + jx[ok], y[ok], s=18, color=COL[tis], ec="white", lw=0.3, zorder=3)
        a.scatter(x + jx[~ok], y[~ok], s=18, facecolor="white", ec=COL[tis], lw=1.0, zorder=3)
        labs.append(f"{'Eutopic' if tis == 'eutopic' else 'Lesion'}\n{int((~ok).sum())} fail")
    for xc, seg in zip((0.55, 3.35, 6.15), ("Macrophage", "Stroma", "Epithelium")):
        a.text(xc, 39, seg, ha="center", va="top", fontsize=TIER[2], color=INK)
    a.axhline(10, color=NOTE, ls=(0, (4, 2.5)), lw=0.8)
    a.set_xticks(xs); a.set_xticklabels(labs)
    a.set_yticks([0, 10, 20, 30])
    a.set_ylabel("Genes detected (%)")
    a.set_title(f"Segment QC: {int((~sq.qc_pass.astype(bool)).sum())} of {len(sq)} segments below 10% detection")
    a.text(0.0, -0.30, "10 segments per group. Dashed: the authors' 10% threshold (Burns et al. 2025);\n"
           "open: segments below it.",
           transform=a.transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE)

    # ---- B ----
    b = AX["B"]
    d = plv[plv.segment == "Macrophages"].pivot(index="patient_id", columns="tissue", values="m2_sc8__submitted_all60").loc[PATIENTS]
    b.set_xlim(-0.4, 1.9); b.set_ylim(-1.0, 2.4)
    for pid, r in d.iterrows():
        b.plot([0, 1], [r.eutopic, r.lesion], color=CONN, lw=1.0, zorder=2)
        b.scatter([0], [r.eutopic], s=20, color=COL["eutopic"], ec="white", lw=0.3, zorder=3)
        b.scatter([1], [r.lesion], s=20, color=COL["lesion"], ec="white", lw=0.3, zorder=3)
    h_in = b.get_position().height * fig.get_size_inches()[1]
    gap = TIER[2] * 1.2 / 72 / h_in * 3.4
    for (pid, r), yl in zip(d.iterrows(), spread(d.lesion.values, gap)):
        b.annotate(pid, xy=(1.03, r.lesion), xytext=(1.14, yl), ha="left", va="center", fontsize=TIER[2], color=NOTE,
                   arrowprops=dict(arrowstyle="-", lw=0.5, color=CONN, relpos=(0, 0.5)) if abs(yl - r.lesion) > 1e-6 else None)
    b.set_xticks([0, 1]); b.set_xticklabels(["Eutopic", "Lesion"])
    b.axhline(0, color="#E3E6E8", lw=0.6, zorder=0)
    b.set_ylabel("M2 programme score (z)")
    b.text(0.5, 2.3, f"{int(t5.n_up)}/5 up\nP = {fmt_p(t5.p_wilcoxon_exact_2sided, exact=True)}", ha="center", va="top",
           fontsize=TIER[2], color=INK)
    b.set_title("SP5: single-cell M2 programme")

    # ---- C ----
    c = AX["C"]
    scores = [("stromal3", "Stromal"), ("mesothelial3", "Mesothelial*"), ("epithelial2", "Epithelial")]
    c.set_xlim(-0.6, 2.6); c.set_ylim(-1.9, 1.6)
    for i, (sc_, lab) in enumerate(scores):
        dd = plv[plv.segment == "Macrophages"].pivot(index="patient_id", columns="tissue",
                                                      values=f"{sc_}__submitted_all60").loc[PATIENTS]
        diff = (dd.lesion - dd.eutopic).values
        stored = dict(x.split(":") for x in t7[sc_].diffs.split(";"))
        assert all(abs(diff[k] - float(stored[p])) < 6e-5 for k, p in enumerate(PATIENTS))
        jx = swarm(c, diff, marker_pt=4.6, max_halfwidth=0.25)
        c.scatter(i + jx, diff, s=20, color=INK, lw=0, zorder=3)
        c.text(i, 1.5, f"P = {fmt_p(t7[sc_].p_wilcoxon_exact_2sided, exact=True)}", ha="center", va="top",
               fontsize=TIER[2], color=INK)
    c.axhline(0, color=NOTE, lw=0.7, zorder=1)
    c.set_xticks(range(3)); c.set_xticklabels([l for _, l in scores])
    c.set_ylabel("Lesion − eutopic, per patient")
    c.set_title("SP7: contamination scores")
    c.text(0.0, -0.20, "Stromal: DCN, COL1A1, PDGFRA; mesothelial: MSLN, UPK3B,\nCALB2; epithelial: EPCAM, KRT8. "
           "* Mesothelial genes are below\nthe limit of quantification in almost every segment.",
           transform=c.transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE)

    # ---- D ----
    dx = AX["D"]
    lp = -np.log10(de.p_paired_t.values)
    comp = de.in_composite9.values.astype(bool)
    dx.scatter(de.log2FC_lesion_minus_eutopic.values[~comp], lp[~comp], s=4, color=LIGHT, lw=0, rasterized=True,
               zorder=2)
    dx.scatter(de.log2FC_lesion_minus_eutopic.values[comp], lp[comp], s=16, color=INK, lw=0, zorder=4)
    sub = de[comp].assign(lp=lambda t: -np.log10(t.p_paired_t)).sort_values("lp")
    h_in = dx.get_position().height * fig.get_size_inches()[1]
    gap = TIER[2] * 1.25 / 72 / h_in * 4.2
    ly = spread(sub.lp.values, gap) + 0.5
    for (r, yl) in zip(sub.itertuples(), ly):
        dx.annotate(r.gene, xy=(r.log2FC_lesion_minus_eutopic, r.lp), xytext=(2.75, yl), ha="left", va="center",
                    fontsize=TIER[2], color=INK, fontstyle="italic",
                    arrowprops=dict(arrowstyle="-", lw=0.5, color=NOTE, shrinkA=1, shrinkB=2, relpos=(0, 0.5)))
    dx.hlines(-np.log10(0.05), -4.5, 2.6, color=NOTE, ls=(0, (4, 2.5)), lw=0.8, zorder=1)  # stops short of the gene labels
    dx.set_xlabel("log₂ fold change, lesion − eutopic")
    dx.set_ylabel("−log₁₀ P (paired t)")
    dx.set_xlim(-4.5, 4.5); dx.set_ylim(0, 4.2)
    dx.text(0.02, 0.98, f"{thousands(len(de))} genes, 5 pairs\nBH q < 0.05: {int(ds.n_q_lt_005)} genes\n"
            f"lowest q = {float(ds.min_q):.3f}", transform=dx.transAxes, ha="left", va="top", fontsize=TIER[2],
            color=INK)
    dx.text(-4.4, -np.log10(0.05) + 0.05, "P = 0.05", ha="left", va="bottom", fontsize=TIER[2], color=NOTE)
    dx.set_title("SP6: paired differential expression")

    layout(fig, AX, "ABCD", rows=[["A", "B"], ["C", "D"]], gap_mm=6.0)
    return fig, AX


PANELS = {
    "A": dict(sources=["results/tables/revision/geomx_segment_qc.csv"],
              columns=["segment", "tissue", "gene_detection_rate", "qc_pass"],
              filters="all 60 segments; open = qc_pass False"),
    "B": dict(sources=["results/tables/revision/geomx_patient_level_values.csv", "results/tables/revision/geomx_paired_tests.csv"],
              columns=["m2_sc8__submitted_all60", "n_up", "p_wilcoxon_exact_2sided"],
              filters="segment Macrophages, all 60 segments as submitted; test row analysis SP5"),
    "C": dict(sources=["results/tables/revision/geomx_patient_level_values.csv", "results/tables/revision/geomx_paired_tests.csv"],
              columns=["stromal3/mesothelial3/epithelial2__submitted_all60", "diffs", "p_wilcoxon_exact_2sided"],
              filters="segment Macrophages; per-patient lesion - eutopic (checked against the stored diffs); "
                      "test rows analysis SP7, data_version submitted_all60"),
    "D": dict(sources=["results/tables/revision/geomx_macrophage_paired_DE.csv",
                       "results/tables/revision/geomx_macrophage_paired_DE_summary.csv"],
              columns=["gene", "log2FC_lesion_minus_eutopic", "p_paired_t", "q_BH", "in_composite9", "n_q_lt_005",
                       "min_q", "n_genes_tested"],
              filters="all 7,405 LOQ-passing genes (submitted data, 5 pairs); the 8 tested composite genes labelled "
                      "(IL10 fails the LOQ filter and is not tested)"),
}

if __name__ == "__main__":
    run(render, NAME, PANELS)
