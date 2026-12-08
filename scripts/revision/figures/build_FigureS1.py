"""Supplementary Figure S1 - structured literature survey (provisional counts).

A  flow of records (survey_flow.csv).
B  statistical unit of the composition comparisons, 48 included studies.
C  statistical unit of the expression-state comparisons.
Counts are provisional: screening, extraction and review were AI-assisted, without independent human review, and 42
records without accessible full text are not counted (literature_report.md section 4.5).

Run from the repository root:  python scripts/revision/figures/build_FigureS1.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import COL, INK, LIGHT, NOTE, TIER, add_axes_in, layout, plt, read, run  # noqa: E402
import matplotlib as mpl  # noqa: E402
import numpy as np  # noqa: E402

NAME = "FigureS1"
flow = read("survey_flow.csv").set_index("step").n
cat = read("survey_counts_by_category.csv")

F = {k: int(v) for k, v in flow.items()}
STEP = {"id": "records identified (PubMed, 3 strings, union)", "ex_ta": "excluded at title/abstract",
        "sought": "sought for full-text review", "na": "full text not accessible",
        "ex_abs": "excluded from abstract at full-text stage (material)", "assessed": "full text assessed",
        "ex_ft": "excluded at full text", "inc": "included", "new": "included, new single-cell data",
        "pub": "included, public data only"}
assert set(STEP.values()) == set(F), set(F) ^ set(STEP.values())
n = {k: F[v] for k, v in STEP.items()}
assert n["id"] - n["ex_ta"] == n["sought"] and n["sought"] - n["na"] - n["ex_abs"] == n["assessed"]
assert n["assessed"] - n["ex_ft"] == n["inc"] == n["new"] + n["pub"]

UNIT_COL = {"tested, cells pooled": COL["pooled"], "cells pooled": COL["pooled"],
            "tested, sample/donor as unit": COL["donor"], "pseudobulk / donor level": COL["donor"],
            "mixed model with donor effect": COL["donor"]}


def bars(ax, comparison):
    a = cat[(cat.scope == "all included") & (cat.comparison == comparison)].copy()
    nw = cat[(cat.scope.str.startswith("new data")) & (cat.comparison == comparison)].set_index("category").n_studies
    pb = cat[(cat.scope == "public data only") & (cat.comparison == comparison)].set_index("category").n_studies
    a = a.sort_values("n_studies", ascending=True)
    y = np.arange(len(a))
    for yi, r in zip(y, a.itertuples()):
        c = UNIT_COL.get(r.category, LIGHT)
        ax.barh(yi, r.n_studies, height=0.62, color=c, lw=0)
        ax.text(r.n_studies + 0.4, yi, f"{r.n_studies}  ({int(nw.get(r.category, 0))} + {int(pb.get(r.category, 0))})",
                va="center", ha="left", fontsize=TIER[2], color=INK)
    ax.set_yticks(y); ax.set_yticklabels([c[0].upper() + c[1:] for c in a.category])
    ax.set_xlim(0, 33); ax.set_xticks([0, 10, 20])
    ax.spines["bottom"].set_bounds(0, 25)
    ax.set_ylim(-0.6, len(a) - 0.4)
    assert int(a.n_studies.sum()) == int(a.of.iloc[0]) == n["inc"]
    return a


def render(w_in):
    H = 8.8
    fig = plt.figure(figsize=(w_in, H))
    AX = {}
    AX["A"] = add_axes_in(fig, 0.02, 4.75, 0.96, 3.75, H)
    AX["B"] = add_axes_in(fig, 0.43, 2.45, 0.40, 1.55, H)
    AX["C"] = add_axes_in(fig, 0.43, 0.95, 0.40, 1.0, H)

    # ---- A: flow diagram ----
    a = AX["A"]
    a.set_xlim(0, 1); a.set_ylim(0, 1)
    for s in a.spines.values():
        s.set_visible(False)
    a.set_xticks([]); a.set_yticks([])

    def box(x, y, w, h, txt, fc="white"):
        a.add_patch(mpl.patches.FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.006,rounding_size=0.012",
                                               fc=fc, ec=INK, lw=0.7, clip_on=False))
        a.text(x, y, txt, ha="center", va="center", fontsize=TIER[2], color=INK, linespacing=1.15)

    def arrow(x0, y0, x1, y1):
        a.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.7, color=INK,
                                                                      shrinkA=0, shrinkB=0, mutation_scale=7))

    xm, xs, wm, ws = 0.33, 0.74, 0.30, 0.25
    h2, h3 = 0.088, 0.125
    Y = {"id": 0.93, "ex_ta": 0.825, "sought": 0.72, "na": 0.627, "ex_abs": 0.498, "assessed": 0.405,
         "ex_ft": 0.30, "inc": 0.195, "split": 0.05}
    box(xm, Y["id"], wm, h3, f"Records identified\n(PubMed, 3 search strings)\nn = {n['id']}")
    box(xm, Y["sought"], wm, h2, f"Sought for full text\nn = {n['sought']}")
    box(xm, Y["assessed"], wm, h2, f"Full text assessed\nn = {n['assessed']}")
    box(xm, Y["inc"], wm, h2, f"Included\nn = {n['inc']}", fc="#F3F4F5")
    box(0.22, Y["split"], 0.18, h2, f"New single-cell\ndata, n = {n['new']}")
    box(0.44, Y["split"], 0.18, h2, f"Public data\nonly, n = {n['pub']}")
    box(xs, Y["ex_ta"], ws, h2, f"Excluded at title\nor abstract, n = {n['ex_ta']}")
    box(xs, Y["na"], ws, h2, f"Full text not\naccessible, n = {n['na']}")
    box(xs, Y["ex_abs"], ws, h2, f"Excluded (material),\nn = {n['ex_abs']}")
    box(xs, Y["ex_ft"], ws, h2, f"Excluded at full\ntext, n = {n['ex_ft']}")
    arrow(xm, Y["id"] - h3 / 2, xm, Y["sought"] + h2 / 2)
    arrow(xm, Y["sought"] - h2 / 2, xm, Y["assessed"] + h2 / 2)
    arrow(xm, Y["assessed"] - h2 / 2, xm, Y["inc"] + h2 / 2)
    arrow(xm, Y["inc"] - h2 / 2, 0.22, Y["split"] + h2 / 2)
    arrow(xm, Y["inc"] - h2 / 2, 0.44, Y["split"] + h2 / 2)
    for k in ("ex_ta", "na", "ex_abs", "ex_ft"):
        arrow(xm, Y[k], xs - ws / 2, Y[k])
    a.set_title("Survey flow (PubMed, 2026-12-04)")

    # ---- B, C ----
    bars(AX["B"], "composition")
    AX["B"].set_title("Composition: statistical unit (provisional)")
    AX["B"].set_xlabel("Studies (new + public data)")
    bars(AX["C"], "state")
    AX["C"].set_title("Expression state: statistical unit (provisional)")
    AX["C"].set_xlabel("Studies (new + public data)")
    hs = [plt.Rectangle((0, 0), 1, 1, fc=COL["pooled"]), plt.Rectangle((0, 0), 1, 1, fc=COL["donor"]),
          plt.Rectangle((0, 0), 1, 1, fc=LIGHT)]
    AX["C"].legend(hs, ["Cells as the unit", "Donor or sample as the unit", "Not tested, unclear or none"],
                   loc="upper left", bbox_to_anchor=(-1.05, -0.55), ncol=3, fontsize=TIER[2], handlelength=1.0,
                   handletextpad=0.4, columnspacing=1.2, borderaxespad=0)
    AX["C"].text(-1.05, -0.85, "Provisional counts: screening, extraction and review were AI-assisted, without independent human review;\n"
                 f"{n['na']} records without accessible full text are not counted. Bars: all {n['inc']} included "
                 f"studies;\nin brackets: {n['new']} with new single-cell data + {n['pub']} with public data only.",
                 transform=AX["C"].transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE)
    layout(fig, AX, "ABC", rows=[["A"], ["B"], ["C"]], gap_mm=5.0)
    return fig, AX


PANELS = {
    "A": dict(sources=["results/tables/revision/survey_flow.csv"], columns=["step", "n"],
              filters="all 10 steps; arithmetic of the flow asserted (250-141 = 109; 109-42-1 = 66; 66-18 = 48 = 20+28)"),
    "B": dict(sources=["results/tables/revision/survey_counts_by_category.csv"],
              columns=["scope", "comparison", "category", "n_studies", "of"],
              filters="comparison = composition; bars = scope 'all included' (48); brackets = scope 'new data (with "
                      "or without public data)' + scope 'public data only'"),
    "C": dict(sources=["results/tables/revision/survey_counts_by_category.csv"],
              columns=["scope", "comparison", "category", "n_studies", "of"],
              filters="comparison = state; as B"),
}

if __name__ == "__main__":
    run(render, NAME, PANELS)
