"""Figure 4 - the spatial (GeoMx, GSE263897) macrophage signal re-examined, 5 paired patients.

A  nine-gene composite in macrophage segments, eutopic vs lesion, per patient (ROIs averaged;
   all 60 segments as submitted); patients whose eutopic macrophage segments fail the original
   authors' QC are marked; exact two-sided Wilcoxon P for 5 pairs and for the 3 QC-passing pairs.
B  stroma and epithelium segments, same composite.
C  composite minus pan-myeloid score (purity adjustment).
D  competitive null: paired mean difference of 10,000 expression-matched random nine-gene sets.
E  gene detection rate of each macrophage segment with the 10% QC threshold.
F  POST HOC: per-patient composite difference vs the change in the authors' published
   macrophage counts (digitised from Burns et al. 2025 Figure S5A).

Every P printed is read from geomx_paired_tests.csv / geomx_competitive_null_summary.csv /
geomx_posthoc_composite_vs_published_macrophage_counts.csv (asserted below).

Run from the repository root:  python scripts/revision/figures/build_Figure4.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (COL, INK, LIGHT, NOTE, TIER, add_axes_in, align_row_frames,  # noqa: E402
                     fmt_p, layout, plt, read, run, spread, swarm, thousands)
import numpy as np  # noqa: E402

NAME = "Figure4"
PATIENTS = ["2756", "5322", "12529", "4909", "9997"]
CONN = "#A9AFB4"

plv = read("geomx_patient_level_values.csv", dtype={"patient_id": str})
tests = read("geomx_paired_tests.csv")
longs = read("geomx_figure_data_scores_long.csv", dtype={"patient_id": str})
dec = read("geomx_decision_rule.csv")
nul = read("geomx_competitive_null.csv")
nulq = read("geomx_competitive_null_qcdata.csv")
nsum = read("geomx_competitive_null_summary.csv").set_index("data_version")
sq = read("geomx_segment_qc.csv", dtype={"patient_id": str})
ph = read("geomx_posthoc_composite_vs_published_macrophage_counts.csv", dtype={"patient_id": str})


def T(analysis, score, segment, version):
    r = tests[(tests.analysis == analysis) & (tests.score == score) & (tests.segment == segment)
              & (tests.data_version == version)]
    assert len(r) == 1, (analysis, score, segment, version)
    return r.iloc[0]


t_sp1 = T("SP1", "composite9", "Macrophages", "submitted_all60")
t_qc3 = T("SP2", "composite9", "Macrophages", "qc_pass")
t_str = T("SP1-compartment", "composite9", "Stroma", "submitted_all60")
t_epi = T("SP1-compartment", "composite9", "Epithelium", "submitted_all60")
t_sp3 = T("SP3", "composite9_minus_panmyeloid8", "Macrophages", "submitted_all60")
t_det = T("SP3-size-proxy", "gene_detection_rate", "Macrophages", "all60")
# the values the brief names, checked against the table rather than typed
assert (t_sp1.p_wilcoxon_exact_2sided, t_qc3.p_wilcoxon_exact_2sided, t_sp3.p_wilcoxon_exact_2sided) == \
       (0.0625, 0.25, 0.4375)
assert int(t_sp1.n_pairs) == 5 and int(t_qc3.n_pairs) == 3
assert float(dec.iloc[0].sp3_p_wilcoxon_exact_2sided) == 0.4375

# patients whose eutopic macrophage segments all fail the authors' QC (derived from the QC table)
mac = sq[sq.segment == "Macrophages"]
fail_eut = sorted(p for p, g in mac[mac.tissue == "eutopic"].groupby("patient_id") if not g.qc_pass.any())
assert fail_eut == ["2756", "9997"], fail_eut
qc3 = t_qc3.patients.split(";")


def pv(score, segment):
    d = plv[plv.segment == segment].pivot(index="patient_id", columns="tissue", values=f"{score}__submitted_all60")
    return d.loc[PATIENTS]


def paired(ax, d, x0, color_e=COL["eutopic"], color_l=COL["lesion"], flag=(), label_right=True, min_gap=None):
    """Patient lines eutopic -> lesion; flagged patients dashed with open eutopic markers.

    Patient IDs sit right of the lesion point, spread apart (1-D repel) with a leader if moved."""
    for pid, r in d.iterrows():
        f = pid in flag
        ax.plot([x0, x0 + 1], [r.eutopic, r.lesion], color=CONN, lw=1.0, ls=(0, (3, 2)) if f else "-", zorder=2)
        ax.scatter([x0], [r.eutopic], s=22, facecolor="white" if f else color_e, ec=color_e, lw=1.0, zorder=3)
        ax.scatter([x0 + 1], [r.lesion], s=22, color=color_l, ec="white", lw=0.4, zorder=3)
    if label_right:
        if min_gap is None:      # one text line (9 pt x 1.2) in data units of this axes
            h_in = ax.get_position().height * ax.figure.get_size_inches()[1]
            min_gap = TIER[2] * 1.2 / 72 / h_in * abs(ax.get_ylim()[1] - ax.get_ylim()[0])
        ly = spread(d.lesion.values, min_gap)
        for (pid, r), yl in zip(d.iterrows(), ly):
            ax.annotate(pid, xy=(x0 + 1.03, r.lesion), xytext=(x0 + 1.16, yl), ha="left", va="center",
                        fontsize=TIER[2], color=NOTE,
                        arrowprops=dict(arrowstyle="-", lw=0.5, color=CONN, shrinkA=0, shrinkB=0)
                        if abs(yl - r.lesion) > 1e-6 else None)


def p_line(ax, x, y, txt, ha="center"):
    ax.text(x, y, txt, ha=ha, va="bottom", fontsize=TIER[2], color=INK)


def render(w_in):
    H = 7.9
    fig = plt.figure(figsize=(w_in, H))
    AX = {}
    xl, xr, wl, wr = 0.10, 0.60, 0.36, 0.385
    hrow = 1.55
    y1, y2, y3 = 5.6, 3.05, 0.55
    AX["A"] = add_axes_in(fig, xl, y1, wl, hrow, H)
    AX["B"] = add_axes_in(fig, xr, y1, wr, hrow, H)
    AX["C"] = add_axes_in(fig, xl, y2, wl, hrow, H)
    AX["D"] = add_axes_in(fig, xr, y2 + hrow * 0.56, wr, hrow * 0.44, H)
    AX["D2"] = add_axes_in(fig, xr, y2, wr, hrow * 0.44, H)
    AX["E"] = add_axes_in(fig, xl, y3, wl, hrow, H)
    AX["F"] = add_axes_in(fig, xr, y3, wr, hrow, H)

    # ---- A ----
    a = AX["A"]
    d = pv("composite9", "Macrophages")
    a.set_xlim(-0.45, 1.75); a.set_ylim(-1.75, 3.25)
    paired(a, d, 0, flag=fail_eut)
    a.set_xticks([0, 1]); a.set_xticklabels(["Eutopic", "Lesion"])
    a.set_ylabel("Nine-gene composite (z)")
    a.axhline(0, color="#E3E6E8", lw=0.6, zorder=0)
    p_line(a, 0.5, 2.78, f"5 pairs: P = {fmt_p(t_sp1.p_wilcoxon_exact_2sided, exact=True)}")
    p_line(a, 0.5, 2.38, f"3 QC-passing pairs*: P = {fmt_p(t_qc3.p_wilcoxon_exact_2sided, exact=True)}")
    a.set_title("Macrophage segments: composite")
    hs = [plt.Line2D([], [], marker="o", ls=(0, (3, 2)), ms=4.6, color=CONN, mfc="white", mec=COL["eutopic"])]
    a.legend(hs, [f"Eutopic segments fail the authors'\nQC (patients {fail_eut[0]} and {fail_eut[1]})"], loc="upper left",
             bbox_to_anchor=(-0.02, -0.16), fontsize=TIER[2], handlelength=2.0, handletextpad=0.4,
             borderaxespad=0)
    a.text(-0.02, -0.42, "* authors' QC, renormalised. P: exact\ntwo-sided Wilcoxon signed-rank",
           transform=a.transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE)

    # ---- B ----
    b = AX["B"]
    ds, de = pv("composite9", "Stroma"), pv("composite9", "Epithelium")
    paired(b, ds, 0, label_right=False)
    paired(b, de, 2.4, label_right=False)
    b.set_xlim(-0.45, 3.85); b.set_ylim(-1.75, 3.25)
    b.set_xticks([0, 1, 2.4, 3.4]); b.set_xticklabels(["Eutopic", "Lesion", "Eutopic", "Lesion"])
    b.axhline(0, color="#E3E6E8", lw=0.6, zorder=0)
    b.text(0.5, 2.3, f"Stroma\nP = {fmt_p(t_str.p_wilcoxon_exact_2sided, exact=True)}", ha="center",
           va="bottom", fontsize=TIER[2], color=INK)
    b.text(2.9, 2.3, f"Epithelium\nP = {fmt_p(t_epi.p_wilcoxon_exact_2sided, exact=True)}", ha="center",
           va="bottom", fontsize=TIER[2], color=INK)
    b.set_ylabel("Nine-gene composite (z)")
    b.set_title("Stroma and epithelium segments")

    # ---- C ----
    c = AX["C"]
    dc = pv("composite9_minus_panmyeloid8", "Macrophages")
    c.set_xlim(-0.45, 1.75); c.set_ylim(-0.85, 0.95)
    paired(c, dc, 0)
    c.set_xticks([0, 1]); c.set_xticklabels(["Eutopic", "Lesion"])
    c.axhline(0, color="#E3E6E8", lw=0.6, zorder=0)
    c.set_ylabel("Composite − pan-myeloid")
    p_line(c, 0.5, 0.62, f"5 pairs: P = {fmt_p(t_sp3.p_wilcoxon_exact_2sided, exact=True)}")
    c.set_title("Purity-adjusted composite")

    # ---- D: two stacked null distributions ----
    for key, data, ver, lab in (("D", nul, "submitted_all60", "All 60 segments,\n5 pairs"),
                                ("D2", nulq, "qc_pass", "QC-passing\nsegments, 3 pairs")):
        ax = AX[key]
        sm = nsum.loc[ver]
        bins = np.linspace(-1.2, 1.6, 57)
        cnt, _, _ = ax.hist(data.paired_mean_diff.values, bins=bins, color=LIGHT, ec="none")
        ax.set_ylim(0, cnt.max() / 0.55)
        obs = float(sm.observed_paired_mean_diff)
        ax.axvline(obs, color=INK, lw=1.3)
        n_ge = int(sm.n_null_ge_observed)
        ptxt = "P < 0.0001" if n_ge == 0 else f"P = {sm.empirical_p:.2f}"
        ax.text(obs - 0.06, 0.97, f"observed +{obs:.3f}", transform=ax.get_xaxis_transform(), ha="right",
                va="top", fontsize=TIER[2], color=INK)
        ax.text(obs + 0.06, 0.97, ptxt, transform=ax.get_xaxis_transform(), ha="left", va="top",
                fontsize=TIER[2], color=INK)
        ax.text(1.0, 0.45, lab, transform=ax.transAxes, ha="right", va="center", fontsize=TIER[2], color=NOTE)
        ax.set_xlim(-1.2, 2.3); ax.set_xticks([-1, 0, 1, 2])
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
    AX["D"].set_xticklabels([])
    AX["D2"].set_xlabel("Paired mean difference, lesion − eutopic")
    AX["D"].set_title("Competitive null (10,000 gene sets)")

    # ---- E: detection rate per macrophage segment ----
    e = AX["E"]
    nfail = {}
    e.set_xlim(-0.6, 1.6); e.set_ylim(0, 40)
    for j, tis in enumerate(["eutopic", "lesion"]):
        g = mac[mac.tissue == tis].sort_values("gene_detection_rate")
        y = g.gene_detection_rate.values * 100
        jx = swarm(e, y, marker_pt=5.0, max_halfwidth=0.35)
        ok = g.qc_pass.values.astype(bool)
        col = COL[tis]
        e.scatter(j + jx[ok], y[ok], s=22, color=col, ec="white", lw=0.4, zorder=3)
        e.scatter(j + jx[~ok], y[~ok], s=22, facecolor="white", ec=col, lw=1.0, zorder=3)
        nfail[tis] = (int((~ok).sum()), len(ok))
    e.axhline(10, color=NOTE, ls=(0, (4, 2.5)), lw=0.8)
    e.set_xticks([0, 1]); e.set_yticks([0, 10, 20, 30])
    e.set_xticklabels([f"Eutopic\n{nfail['eutopic'][0]}/{nfail['eutopic'][1]} fail",
                       f"Lesion\n{nfail['lesion'][0]}/{nfail['lesion'][1]} fail"])
    e.text(0.5, 39, f"Patient means: {int(t_det.n_up)}/5 higher in lesion,\n"
           f"P = {fmt_p(t_det.p_wilcoxon_exact_2sided, exact=True)}", ha="center", va="top", fontsize=TIER[2], color=INK)
    e.set_ylabel("Genes detected (%)")
    e.set_title("Gene detection, each macrophage segment")
    e.text(0.0, -0.30, "Dashed: authors' 10% threshold;\nopen: segments below it",
           transform=e.transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE)

    # ---- F: post hoc ----
    f = AX["F"]
    phh = ph.set_index("patient_id").loc[PATIENTS]
    f.scatter(phh.log2_Burns_macrophage_ratio, phh.composite9_diff_submitted, s=26, color=INK, zorder=3)
    off = {"2756": (6, -1), "5322": (6, 6), "12529": (6, -6), "4909": (0, 10), "9997": (6, -6)}
    for pid, r in phh.iterrows():
        f.annotate(pid, (r.log2_Burns_macrophage_ratio, r.composite9_diff_submitted), xytext=off[pid],
                   textcoords="offset points", fontsize=TIER[2], color=NOTE, va="center",
                   ha="center" if pid == "4909" else "left")
    rho = float(phh.spearman_rho_composite_vs_macrophage_ratio.iloc[0])
    prho = float(phh.exact_perm_p_2sided.iloc[0])
    f.text(0.03, 0.97, f"Spearman ρ = {rho:.2f} (n = 5)\nexact P = {prho:.3f}", transform=f.transAxes,
           ha="left", va="top", fontsize=TIER[2], color=INK, zorder=4,
           bbox=dict(boxstyle="square,pad=0.1", facecolor="white", edgecolor="none"))
    f.axhline(0, color="#E3E6E8", lw=0.6, zorder=0); f.axvline(0, color="#E3E6E8", lw=0.6, zorder=0)
    f.set_xlim(-1.25, 1.25); f.set_ylim(-0.3, 2.75)
    f.set_xticks([-1, -0.5, 0, 0.5, 1]); f.set_yticks([0, 1, 2])
    f.set_xlabel("log₂ macrophage ratio, lesion / eutopic")
    f.set_ylabel("Composite, lesion − eutopic")
    f.set_title("POST HOC: vs published macrophages")
    f.text(0.0, -0.31, "Macrophage counts digitised from\nBurns et al. 2025 Figure S5A",
           transform=f.transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE)

    layout(fig, AX, "ABCDEF", rows=[["A", "B"], ["C", "D", "D2"], ["E", "F"]], gap_mm=5.0)
    return fig, AX


PANELS = {
    "A": dict(sources=["results/tables/revision/geomx_patient_level_values.csv",
                       "results/tables/revision/geomx_paired_tests.csv",
                       "results/tables/revision/geomx_segment_qc.csv"],
              columns=["patient_id", "tissue", "segment", "composite9__submitted_all60", "p_wilcoxon_exact_2sided",
                       "qc_pass"],
              filters="segment = Macrophages, data version submitted_all60 (all 60 segments, ROIs averaged); "
                      "P: rows analysis = SP1 (5 pairs) and analysis = SP2, segment = Macrophages, data_version = "
                      "qc_pass (3 QC-passing pairs; computed on the QC-passing data, renormalised, so its pair "
                      "differences are not the lines drawn); flagged patients = those whose eutopic macrophage "
                      "segments all have qc_pass = False (2756, 9997)"),
    "B": dict(sources=["results/tables/revision/geomx_patient_level_values.csv",
                       "results/tables/revision/geomx_paired_tests.csv"],
              columns=["composite9__submitted_all60", "p_wilcoxon_exact_2sided"],
              filters="segment = Stroma and Epithelium, submitted_all60; P rows analysis = SP1-compartment"),
    "C": dict(sources=["results/tables/revision/geomx_patient_level_values.csv",
                       "results/tables/revision/geomx_paired_tests.csv",
                       "results/tables/revision/geomx_decision_rule.csv"],
              columns=["composite9_minus_panmyeloid8__submitted_all60", "p_wilcoxon_exact_2sided"],
              filters="segment = Macrophages, submitted_all60; P row analysis = SP3"),
    "D": dict(sources=["results/tables/revision/geomx_competitive_null.csv",
                       "results/tables/revision/geomx_competitive_null_qcdata.csv",
                       "results/tables/revision/geomx_competitive_null_summary.csv"],
              columns=["paired_mean_diff", "observed_paired_mean_diff", "n_null_ge_observed", "n_sets",
                       "empirical_p", "empirical_p_plus1"],
              filters="all 10,000 sets per data version; histogram bins 0.05 wide from -1.2 to 1.6; 'P < 0.0001' "
                      "for 0/10,000 (b/m = 0; (b+1)/(m+1) = 9.999e-05)"),
    "E": dict(sources=["results/tables/revision/geomx_segment_qc.csv", "results/tables/revision/geomx_paired_tests.csv"],
              columns=["segment", "tissue", "gene_detection_rate", "qc_pass", "n_up", "p_wilcoxon_exact_2sided"],
              filters="the 20 macrophage segments; open markers = qc_pass False; paired test row analysis = "
                      "SP3-size-proxy, score = gene_detection_rate"),
    "F": dict(sources=["results/tables/revision/geomx_posthoc_composite_vs_published_macrophage_counts.csv"],
              columns=["patient_id", "composite9_diff_submitted", "log2_Burns_macrophage_ratio",
                       "spearman_rho_composite_vs_macrophage_ratio", "exact_perm_p_2sided"],
              filters="all 5 patients; post hoc, not pre-specified"),
}

if __name__ == "__main__":
    run(render, NAME, PANELS)
