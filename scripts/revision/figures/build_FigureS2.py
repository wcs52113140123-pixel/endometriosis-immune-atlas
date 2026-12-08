"""Supplementary Figure S2 - benign atlas quality control.

A  cells per GEO sample after QC, by cohort (atlas_qc_per_sample.csv); the three samples without a
   processed matrix in GEO are listed, not plotted.
B  lineage composition per cohort (atlas_lineage_by_cohort.csv).
C  concordance of the rebuilt lineages with the submitted atlas on the cells present in both
   (atlas_lineage_concordance_vs_submitted.csv); row-normalised.

Run from the repository root:  python scripts/revision/figures/build_FigureS2.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (COH, INK, LIN, LINLAB, NOTE, TIER, add_axes_in, layout, plt, read,  # noqa: E402
                     run, thousands)
import matplotlib as mpl  # noqa: E402
import matplotlib.colors as mcolors  # noqa: E402
import numpy as np  # noqa: E402

NAME = "FigureS2"
qc = read("atlas_qc_per_sample.csv")
lbc = read("atlas_lineage_by_cohort.csv").set_index("dataset")
conc = read("atlas_lineage_concordance_vs_submitted.csv").set_index("submitted")
ars = read("atlas_rebuild_summary.json")

COHORTS = ["GSE179640", "GSE203191", "GSE213216", "GSE214411", "GSE247695", "GSE266265"]
LORDER = ["Stromal_Fib", "Epithelial", "Endothelial", "SmoothMuscle", "T_NK", "Myeloid", "B_Plasma", "Mast"]
loaded = qc[qc.status == "loaded"]
missing = qc[qc.status != "loaded"]
assert len(loaded) == 169 and len(missing) == 3 and int(loaded.n_cells_qc.sum()) == int(ars["n_cells"])
shared = int(conc.values.sum())
assert shared == int(ars["shared_cells_with_submitted_atlas"])
agree = float(np.trace(conc.loc[LORDER, LORDER].values)) / shared
assert abs(agree - float(ars["lineage_agreement_shared_cells"])) < 1e-12


def render(w_in):
    H = 7.0
    fig = plt.figure(figsize=(w_in, H))
    AX = {}
    AX["A"] = add_axes_in(fig, 0.09, 4.55, 0.89, 1.85, H)
    AX["B"] = add_axes_in(fig, 0.13, 0.95, 0.28, 2.45, H)
    AX["C"] = add_axes_in(fig, 0.61, 0.95, 0.30, 2.45, H)

    # ---- A ----
    a = AX["A"]
    a.set_yscale("log"); a.set_ylim(250, 40000); a.set_xlim(-0.6, 5.6)
    for i, c in enumerate(COHORTS):
        v = loaded[loaded.dataset == c].n_cells_qc.values.astype(float)
        # deterministic swarm on the log scale (offsets computed on log10 values)
        lv = np.log10(v)
        yr = np.log10(40000) - np.log10(250)
        h_in = a.get_position().height * fig.get_size_inches()[1]
        w_in_ax = a.get_position().width * fig.get_size_inches()[0]
        d_y = 4.6 / 72 / h_in * yr
        d_x = 4.6 / 72 / w_in_ax * 6.2
        order = np.argsort(lv); placed = []; off = np.zeros(len(lv))
        cands = [0.0] + [s_ * k * d_x * 0.55 for k in range(1, 60) for s_ in (1, -1)]
        for j in order:
            for cc in cands:
                if abs(cc) > 0.42:
                    continue
                if all(((cc - px) / d_x) ** 2 + ((lv[j] - py) / d_y) ** 2 >= 1 for px, py in placed):
                    off[j] = cc; break
            placed.append((off[j], lv[j]))
        a.scatter(i + off, v, s=14, color=COH[c], ec="white", lw=0.3, zorder=3)
        med = float(np.median(v))
        a.plot([i - 0.42, i + 0.42], [med, med], color=INK, lw=1.3, zorder=4)
    a.set_xticks(range(len(COHORTS)))
    a.set_xticklabels([f"{c}\n{(loaded.dataset == c).sum()} samples" for c in COHORTS])
    a.set_yticks([300, 1000, 3000, 10000, 30000])
    a.set_yticklabels(["300", "1k", "3k", "10k", "30k"])
    a.yaxis.set_minor_locator(mpl.ticker.NullLocator())
    a.set_ylabel("Cells after QC (log scale)")
    a.set_title(f"Cells per sample after QC ({thousands(int(loaded.n_cells_qc.sum()))} cells, 169 samples)")
    a.text(0.0, -0.33, "Not loaded (no processed matrix in GEO): " + ", ".join(missing.gsm) + " (GSE213216)",
           transform=a.transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE)
    a.plot([], [], color=INK, lw=1.3, label="Median")
    a.legend(loc="lower right", fontsize=TIER[2], handlelength=1.2, borderaxespad=0.2)

    # ---- B ----
    b = AX["B"]
    comp = lbc.loc[COHORTS, LORDER]
    frac = comp.div(comp.sum(axis=1), axis=0) * 100
    left = np.zeros(len(COHORTS))
    yb = np.arange(len(COHORTS))
    for l in LORDER:
        b.barh(yb, frac[l].values, left=left, color=LIN[l], height=0.68, lw=0, label=LINLAB[l])
        left += frac[l].values
    b.set_yticks(yb); b.set_yticklabels(COHORTS); b.set_ylim(len(COHORTS) - 0.45, -0.55)
    b.set_xlim(0, 100); b.set_xticks([0, 25, 50, 75, 100])
    b.set_xlabel("Cells (%)")
    for yi, c in zip(yb, COHORTS):
        b.text(101.5, yi, f"{comp.loc[c].sum() / 1000:.0f}k", va="center", ha="left", fontsize=TIER[2], color=NOTE)
    b.set_title("Lineage composition by cohort")
    b.legend(loc="upper left", bbox_to_anchor=(-0.42, -0.2), ncol=3, fontsize=TIER[2], handlelength=0.9,
             handletextpad=0.3, columnspacing=0.8, labelspacing=0.3, borderaxespad=0)

    # ---- C ----
    c = AX["C"]
    M = conc.loc[LORDER, LORDER].values.astype(float)
    R = M / M.sum(axis=1, keepdims=True) * 100
    cmap = mpl.colormaps["Greys"]
    c.imshow(R, cmap=mcolors.ListedColormap(cmap(np.linspace(0.0, 0.85, 256))), vmin=0, vmax=100, aspect="auto")
    for i in range(len(LORDER)):
        for j in range(len(LORDER)):
            v = R[i, j]
            txt = f"{v:.0f}" if v >= 0.5 else ("<1" if M[i, j] > 0 else "0")
            c.text(j, i, txt, ha="center", va="center", fontsize=TIER[2],
                   color="white" if v >= 55 else INK)
    short = {"Stromal_Fib": "Stromal", "Epithelial": "Epithelial", "Endothelial": "Endothelial",
             "SmoothMuscle": "Smooth m.", "T_NK": "T / NK", "Myeloid": "Myeloid", "B_Plasma": "B / plasma",
             "Mast": "Mast"}
    c.set_xticks(range(8)); c.set_xticklabels([short[l] for l in LORDER], rotation=90)
    c.set_yticks(range(8)); c.set_yticklabels([short[l] for l in LORDER])
    c.set_xlabel("Rebuilt atlas lineage"); c.set_ylabel("Submitted atlas lineage")
    for s in c.spines.values():
        s.set_visible(False)
    c.tick_params(length=0)
    c.set_title(f"Same lineage in {agree * 100:.1f}% of cells")
    c.text(-0.3, -0.43, f"Row-normalised %; {thousands(shared)} cells present in\nboth the rebuilt and the submitted atlas",
           transform=c.transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE)

    layout(fig, AX, "ABC", rows=[["A"], ["B", "C"]], gap_mm=6.0)
    return fig, AX


PANELS = {
    "A": dict(sources=["results/tables/revision/atlas_qc_per_sample.csv", "results/tables/revision/atlas_rebuild_summary.json"],
              columns=["dataset", "gsm", "status", "n_cells_qc"],
              filters="169 samples with status 'loaded'; 3 'raw data unavailable' listed in the panel, not plotted; "
                      "bars = per-cohort medians; points spread on the log scale (deterministic swarm)"),
    "B": dict(sources=["results/tables/revision/atlas_lineage_by_cohort.csv"],
              columns=["dataset", "B_Plasma", "Endothelial", "Epithelial", "Mast", "Myeloid", "SmoothMuscle",
                       "Stromal_Fib", "T_NK"],
              filters="all six cohorts; % of each cohort's cells; right-hand labels = cohort totals (thousands)"),
    "C": dict(sources=["results/tables/revision/atlas_lineage_concordance_vs_submitted.csv",
                       "results/tables/revision/atlas_rebuild_summary.json"],
              columns=["submitted", "eight rebuilt lineage columns", "lineage_agreement_shared_cells",
                       "shared_cells_with_submitted_atlas"],
              filters="8 x 8 table, each row divided by its total; overall agreement = diagonal / all shared cells "
                      "(equals lineage_agreement_shared_cells in the JSON, asserted)"),
}

if __name__ == "__main__":
    run(render, NAME, PANELS)
