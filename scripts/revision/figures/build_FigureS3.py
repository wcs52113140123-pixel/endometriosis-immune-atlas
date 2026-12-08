"""Supplementary Figure S3 - Treg annotation.

A  five-gene Treg score (FOXP3, IL2RA, CTLA4, IKZF2, TNFRSF18) per immune Leiden subcluster
   (immune_subclusters.csv); the plan-text rule labels the highest-scoring subcluster Treg.
B  fraction of cells detecting each of the five genes in the Treg subcluster vs the other 27
   subclusters (immune_subcluster_markers.csv).
C  per-sample Treg % in the rebuilt annotation vs the submitted analysis, by cohort
   (immune_treg_vs_submitted.csv; Spearman rho from immune_treg_vs_submitted_summary.json).

Run from the repository root:  python scripts/revision/figures/build_FigureS3.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (COH, INK, LIGHT, NOTE, STATELAB, TIER, add_axes_in, layout, plt,  # noqa: E402
                     read, run, swarm)
import numpy as np  # noqa: E402

NAME = "FigureS3"
sc = read("immune_subclusters.csv")
mk = read("immune_subcluster_markers.csv")
tv = read("immune_treg_vs_submitted.csv")
tvs = read("immune_treg_vs_submitted_summary.json")
G5 = ["FOXP3", "IL2RA", "CTLA4", "IKZF2", "TNFRSF18"]
NEUT = "#A9AFB4"

treg = sc[sc.state_planrule == "Treg"]
assert len(treg) == 1
TREG_SC = int(treg.leiden_subcluster.iloc[0])
s_sorted = sc.sort_values("treg5_programme_mean", ascending=False).reset_index(drop=True)
assert int(s_sorted.leiden_subcluster.iloc[0]) == TREG_SC


def render(w_in):
    H = 6.6
    fig = plt.figure(figsize=(w_in, H))
    AX = {}
    AX["A"] = add_axes_in(fig, 0.09, 3.95, 0.89, 1.75, H)
    AX["B"] = add_axes_in(fig, 0.09, 0.6, 0.43, 2.0, H)
    AX["C"] = add_axes_in(fig, 0.665, 0.6, 0.28, 2.0, H)

    # ---- A ----
    a = AX["A"]
    x = np.arange(len(s_sorted))
    v = s_sorted.treg5_programme_mean.values
    is_t = (s_sorted.leiden_subcluster == TREG_SC).values
    a.vlines(x, 0, v, color=LIGHT, lw=1.6, zorder=1)
    a.scatter(x[~is_t], v[~is_t], s=18, color=NEUT, zorder=3, lw=0)
    a.scatter(x[is_t], v[is_t], s=30, color=INK, zorder=4, lw=0)
    a.axhline(0, color=NOTE, lw=0.6)
    a.set_xticks(x)
    a.set_xticklabels([f"{int(r.leiden_subcluster)} {STATELAB.get(r.state_planrule, r.state_planrule)}"
                       for r in s_sorted.itertuples()], rotation=90)
    a.set_xlim(-0.8, len(x) - 0.2)
    a.set_ylabel("Treg score (mean)")
    a.set_ylim(-0.32, 0.43); a.set_yticks([-0.2, 0, 0.2])
    a.text(x[1] + 0.6, v[0] - 0.01, f"subcluster {TREG_SC} (Treg): {v[0]:.3f}; next highest {v[1]:.3f} "
           f"(subcluster {int(s_sorted.leiden_subcluster.iloc[1])})", ha="left", va="center", fontsize=TIER[2],
           color=INK)
    a.set_title("Five-gene Treg score per immune subcluster (28 subclusters, plan-text rule)")

    # ---- B ----
    b = AX["B"]
    b.set_xlim(-0.6, len(G5) - 0.4); b.set_ylim(0, 0.9)
    for i, g in enumerate(G5):
        d = mk[mk.gene == g]
        oth = d[d.leiden_subcluster != TREG_SC].frac_pos.values
        tr = float(d[d.leiden_subcluster == TREG_SC].frac_pos.iloc[0])
        assert len(oth) == 27
        jx = swarm(b, oth, marker_pt=4.0, max_halfwidth=0.3)
        b.scatter(i - 0.12 + jx, oth, s=11, color=NEUT, lw=0, zorder=2)
        b.scatter([i + 0.28], [tr], s=34, marker="D", color=INK, zorder=4, lw=0)
        b.text(i + 0.28, tr + 0.045, f"{tr:.2f}", ha="center", va="bottom", fontsize=TIER[2], color=INK)
    b.set_xticks(range(len(G5))); b.set_xticklabels(G5, fontstyle="italic")
    b.set_yticks([0, 0.2, 0.4, 0.6, 0.8])
    b.set_ylabel("Cells detecting the gene")
    b.scatter([], [], s=34, marker="D", color=INK, label=f"Treg subcluster ({TREG_SC})")
    b.scatter([], [], s=11, color=NEUT, label="Other 27 subclusters")
    b.legend(loc="upper left", fontsize=TIER[2], handletextpad=0.2, borderaxespad=0.1, labelspacing=0.25)
    b.set_title("Treg markers detected per cell")

    # ---- C ----
    c = AX["C"]
    lim = 13.5
    c.plot([0, lim], [0, lim], color=NOTE, lw=0.8, ls=(0, (4, 2.5)), zorder=1)
    for coh in ["GSE179640", "GSE213216", "GSE214411"]:
        d = tv[tv.dataset_new == coh]
        bd = tvs["by_dataset"][coh]
        assert int(bd["n"]) == len(d)
        c.scatter(d.Treg_pct, d.Treg_pct_new, s=16, color=COH[coh], ec="white", lw=0.3, zorder=3,
                  label=f"{coh} (n = {len(d)}, ρ = {bd['spearman_rho_treg_pct']:.2f})")
    c.set_xlim(0, lim); c.set_ylim(0, lim)
    c.set_xticks([0, 4, 8, 12]); c.set_yticks([0, 4, 8, 12])
    c.set_aspect("equal")
    c.set_xlabel("Submitted Treg (% of immune cells)")
    c.set_ylabel("Rebuilt Treg\n(% of immune cells)")
    c.legend(loc="upper left", bbox_to_anchor=(-0.35, -0.24), fontsize=TIER[2], handletextpad=0.2,
             borderaxespad=0, labelspacing=0.25)
    c.set_title(f"Per-sample Treg %, rebuilt vs submitted")
    c.text(0.97, 0.03, f"all {int(tvs['n_overlap'])} samples:\nρ = {tvs['spearman_rho_treg_pct']:.2f}",
           transform=c.transAxes, ha="right", va="bottom", fontsize=TIER[2], color=INK)

    layout(fig, AX, "ABC", rows=[["A"], ["B", "C"]], gap_mm=6.0)
    return fig, AX


PANELS = {
    "A": dict(sources=["results/tables/revision/immune_subclusters.csv"],
              columns=["leiden_subcluster", "state_planrule", "treg5_programme_mean"],
              filters="all 28 subclusters sorted by treg5_programme_mean; tick label = subcluster and its "
                      "plan-rule state"),
    "B": dict(sources=["results/tables/revision/immune_subcluster_markers.csv"],
              columns=["leiden_subcluster", "gene", "frac_pos"],
              filters="genes FOXP3, IL2RA, CTLA4, IKZF2, TNFRSF18; diamond = Treg subcluster (13), dots = the "
                      "other 27 subclusters"),
    "C": dict(sources=["results/tables/revision/immune_treg_vs_submitted.csv",
                       "results/tables/revision/immune_treg_vs_submitted_summary.json"],
              columns=["dataset_new", "Treg_pct", "Treg_pct_new", "spearman_rho_treg_pct (per cohort and overall)"],
              filters="all 81 overlapping samples; dashed line = identity"),
}

if __name__ == "__main__":
    run(render, NAME, PANELS)
