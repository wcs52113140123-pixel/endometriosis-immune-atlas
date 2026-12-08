"""Supplementary Figure S8 - descriptive analyses.

A  S3: endometrioma vs eutopic endometrium within women (3 women; descriptive by plan, no test).
B  macrophage M2 programme (CD163, MRC1, MSR1, C1QA, C1QB, C1QC, SELENOP, FOLR2): estimates in the
   P1 design (primary and sensitivity sets) and the S2 design - NOT PRE-SPECIFIED.
C  M2 programme per woman, lesion vs eutopic (S2 donors) - NOT PRE-SPECIFIED.

Run from the repository root:  python scripts/revision/figures/build_FigureS8.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (COL, INK, NOTE, SET_FIG, STATELAB, TIER, add_axes_in, fmt_p, layout,  # noqa: E402
                     plt, read, run, spread)
import numpy as np  # noqa: E402

NAME = "FigureS8"
s3d = read("S3_endometrioma_vs_eutopic_per_donor.csv")
s3s = read("S3_endometrioma_vs_eutopic_summary.csv").set_index("state")
m2 = read("M2_programme_descriptive.csv")
m2d = read("M2_programme_S2_per_donor.csv")
CONN = "#A9AFB4"
STATES = ["B", "CD4T", "CD8T", "Macrophage", "Mast", "Mono", "NK", "Plasma", "Treg", "pDC", "cDC"]
WOMEN = sorted(s3d.donor_id.unique())
assert len(WOMEN) == 3 and set(s3s.index) == set(STATES)
MK = dict(zip(WOMEN, ["o", "s", "^"]))


def wlab(d):
    return d.replace("GSE179640_Endometriosis_", "GSE179640 ").replace("GSE213216_pt", "GSE213216 pt")


def render(w_in):
    H = 6.4
    fig = plt.figure(figsize=(w_in, H))
    AX = {}
    AX["A"] = add_axes_in(fig, 0.09, 3.75, 0.89, 1.9, H)
    AX["B"] = add_axes_in(fig, 0.035, 0.55, 0.60, 1.75, H)
    AX["C"] = add_axes_in(fig, 0.75, 0.55, 0.23, 1.75, H)

    # ---- A ----
    a = AX["A"]
    for i, st in enumerate(STATES):
        for k, w in enumerate(WOMEN):
            r = s3d[(s3d.state == st) & (s3d.donor_id == w)]
            assert len(r) == 1
            v = float(r.d_logit_endometrioma_minus_eutopic.iloc[0])
            col = COL["lesion"] if v > 0 else COL["eutopic"]
            a.scatter([i + (k - 1) * 0.17], [v], s=22, marker=MK[w], color=col, ec="white", lw=0.3, zorder=3)
        med = float(s3s.loc[st].median_d_logit)
        a.plot([i - 0.3, i + 0.3], [med, med], color=INK, lw=1.3, zorder=4)
    a.axhline(0, color=NOTE, lw=0.7, zorder=1)
    a.set_xticks(range(len(STATES)))
    a.set_xticklabels([STATELAB[s] for s in STATES])
    for i, st in enumerate(STATES):
        a.text(i, -3.35, f"{int(s3s.loc[st].n_endometrioma_higher)}/{int(s3s.loc[st].n_donors)}", ha="center",
               va="bottom", fontsize=TIER[2], color=NOTE)
    a.set_xlim(-0.6, len(STATES) - 0.4); a.set_ylim(-3.6, 3.9)
    a.set_ylabel("Endometrioma − eutopic\n(logit difference)")
    a.set_title("S3: endometrioma vs eutopic within 3 women (descriptive, no test)")
    hs = [plt.Line2D([], [], marker=MK[w], ls="", ms=5, color=INK) for w in WOMEN] + \
         [plt.Line2D([], [], color=INK, lw=1.3)]
    a.legend(hs, [wlab(w) for w in WOMEN] + ["Median"], loc="upper left", bbox_to_anchor=(0.0, -0.30), ncol=4,
             fontsize=TIER[2], handletextpad=0.2, columnspacing=1.2, borderaxespad=0)
    a.text(0.0, -0.43, "Purple: higher in the endometrioma; red: higher in eutopic endometrium.\n"
           "Numbers along the bottom of the panel: women with the higher value in the endometrioma / women.",
           transform=a.transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE)

    # ---- B ----
    b = AX["B"]
    for s in b.spines.values():
        s.set_visible(False)
    b.set_xticks([]); b.set_yticks([]); b.set_xlim(0, 1); b.set_ylim(0, 1)
    fb = b.inset_axes([0.64, 0.0, 0.34, 0.80])
    rows = [("conditional", "P1 design, primary (N5–N7 included)"),
            ("primary", "P1 design, sensitivity (N5–N7 excluded)"),
            ("S2 donors", "S2 design, lesion − eutopic")]
    fb.set_ylim(len(rows) - 0.5, -0.6); fb.set_yticks([]); fb.spines["left"].set_visible(False)
    fb.set_xlim(-0.35, 0.35); fb.axvline(0, color=NOTE, lw=0.8)
    tr = b.transAxes.inverted()
    for i, (k, lab) in enumerate(rows):
        r = m2[m2.set == k].iloc[0]
        fb.plot([r.ci_lo, r.ci_hi], [i, i], color=COL["donor"], lw=1.2)
        fb.plot([r.estimate], [i], marker="s", ms=4.4, color=COL["donor"])
        yf = tr.transform(fb.transData.transform((0, i)))[1]
        b.annotate(lab, xy=(0, yf), xycoords=b.transAxes, xytext=(0, 5), textcoords="offset points", va="center",
                   fontsize=TIER[2], color=INK)
        n = (f"{int(r.n_control)} v {int(r.n_eutopic)} donors" if k != "S2 donors"
             else f"{int(r.n_eutopic)} women, {int(r.n_lesion_higher)} higher in lesion")
        b.annotate(f"{n}; {r.estimate:+.3f}, P = {fmt_p(float(r.p))}".replace("-", "−"), xy=(0, yf),
                   xycoords=b.transAxes, xytext=(0, -6), textcoords="offset points", va="center", fontsize=TIER[2],
                   color=NOTE)
    fb.set_xlabel("Difference in mean\nM2 score (95% CI)")
    fb.set_xticks([-0.3, 0, 0.3]); fb.set_xticklabels(["−0.3", "0", "0.3"])
    b.set_title("M2 programme: NOT PRE-SPECIFIED")

    # ---- C ----
    c = AX["C"]
    c.set_xlim(-0.4, 1.9); c.set_ylim(-0.4, 2.3)
    for r in m2d.itertuples():
        c.plot([0, 1], [r.eutopic, r.lesion], color=CONN, lw=1.0, zorder=2)
        c.scatter([0], [r.eutopic], s=18, color=COL["eutopic"], ec="white", lw=0.3, zorder=3)
        c.scatter([1], [r.lesion], s=18, color=COL["lesion"], ec="white", lw=0.3, zorder=3)
    c.set_xticks([0, 1]); c.set_xticklabels(["Eutopic", "Lesion"])
    c.set_ylabel("Mean M2 score")
    c.set_yticks([0, 0.5, 1.0, 1.5])
    c.set_title(f"{len(m2d)} women, M2 score")
    c.text(0.5, 0.995, "NOT PRE-SPECIFIED", transform=c.transAxes, ha="center", va="top", fontsize=TIER[2],
           color=INK)
    layout(fig, AX, "ABC", rows=[["A"], ["B", "C"]], gap_mm=6.0)
    return fig, AX


PANELS = {
    "A": dict(sources=["results/tables/revision/S3_endometrioma_vs_eutopic_per_donor.csv",
                       "results/tables/revision/S3_endometrioma_vs_eutopic_summary.csv"],
              columns=["donor_id", "state", "d_logit_endometrioma_minus_eutopic", "n_donors", "n_endometrioma_higher",
                       "median_d_logit"],
              filters="all 3 women x 11 states (cDC included); S3 is pre-specified as descriptive (plan section 4), "
                      "so it is labelled 'descriptive, no test' rather than 'not pre-specified'"),
    "B": dict(sources=["results/tables/revision/M2_programme_descriptive.csv"],
              columns=["set", "design", "estimate", "ci_lo", "ci_hi", "p", "n_control", "n_eutopic", "n_lesion_higher"],
              filters="all 3 rows; set 'conditional' = primary (N5-N7 included), 'primary' = sensitivity (N5-N7 "
                      "excluded), 'S2 donors' = S2 design (HL estimate, exact Wilcoxon)"),
    "C": dict(sources=["results/tables/revision/M2_programme_S2_per_donor.csv"],
              columns=["donor_id", "eutopic", "lesion"], filters="all 12 women"),
}

if __name__ == "__main__":
    run(render, NAME, PANELS)
