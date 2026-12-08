"""Supplementary Figure S5 - cycle-phase classifier (S7).

A  validation: reported vs predicted phase (secretory / non-secretory) for each validation set,
   with accuracy and exact 95% CI (S7_validation.csv).
B  predicted phase by group in the primary P1 set (S7_phase_by_group_conditional.csv;
   'conditional' = primary, N5-N7 included).

Run from the repository root:  python scripts/revision/figures/build_FigureS5.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import COL, INK, NOTE, TIER, add_axes_in, layout, plt, read, run  # noqa: E402
import matplotlib as mpl  # noqa: E402
import matplotlib.colors as mcolors  # noqa: E402
import numpy as np  # noqa: E402

NAME = "FigureS5"
val = read("S7_validation.csv")
pg = read("S7_phase_by_group_conditional.csv")
assert len(val) == 4
LAB = {"GSE214411": "GSE214411\n(pre-specified)", "GSE213216": "GSE213216\n(pre-specified)",
       "GSE214411+GSE213216 (plan validation)": "Both (plan\nvalidation set)"}


def vlabel(c):
    if c in LAB:
        return LAB[c]
    if c.startswith("GSE266265"):
        return "GSE266265, authors'\nphase (added)*"
    return c


def tint(hexc, a):
    r, g, b = mcolors.to_rgb(hexc)
    return (1 - a * (1 - r), 1 - a * (1 - g), 1 - a * (1 - b))


def render(w_in):
    H = 5.6
    fig = plt.figure(figsize=(w_in, H))
    AX = {}
    AX["A"] = add_axes_in(fig, 0.02, 3.0, 0.96, 2.05, H)
    AX["B"] = add_axes_in(fig, 0.12, 0.55, 0.60, 1.65, H)
    a = AX["A"]
    for s in a.spines.values():
        s.set_visible(False)
    a.set_xticks([]); a.set_yticks([]); a.set_xlim(0, 1); a.set_ylim(0, 1)
    cmap = mcolors.ListedColormap(mpl.colormaps["Greys"](np.linspace(0.0, 0.75, 256)))
    for k, r in enumerate(val.itertuples()):
        sub = a.inset_axes([0.10 + k * 0.235, 0.0, 0.165, 0.56])
        M = np.array([[r.secretory_called_correctly, r.secretory_reported - r.secretory_called_correctly],
                      [r.nonsecretory_reported - r.nonsecretory_called_correctly, r.nonsecretory_called_correctly]])
        assert M.sum() == r.n and np.trace(M) == r.correct
        sub.imshow(M / M.sum(axis=1, keepdims=True), cmap=cmap, vmin=0, vmax=1, aspect="auto")
        for i in range(2):
            for j in range(2):
                fr = M[i, j] / M[i].sum()
                sub.text(j, i, f"{int(M[i, j])}", ha="center", va="center", fontsize=TIER[2],
                         color="white" if fr > 0.6 else INK)
        sub.set_xticks([0, 1]); sub.set_xticklabels(["Sec.", "Non-sec."])
        sub.set_yticks([0, 1]); sub.set_yticklabels(["Sec.", "Non-sec."] if k == 0 else ["", ""])
        sub.tick_params(length=0)
        for s in sub.spines.values():
            s.set_visible(False)
        if k == 0:
            sub.set_ylabel("Reported")
        sub.set_xlabel("Predicted")
        a.text(0.10 + k * 0.235 + 0.0825, 0.995, vlabel(r.cohort), transform=a.transAxes, ha="center", va="top",
               fontsize=TIER[2], color=INK, linespacing=1.1)
        a.text(0.10 + k * 0.235 + 0.0825, 0.78, f"{int(r.correct)}/{int(r.n)} correct, {r.accuracy * 100:.0f}%\n"
               f"(95% CI {r.ci_lo * 100:.0f}–{r.ci_hi * 100:.0f}%)", transform=a.transAxes, ha="center", va="top",
               fontsize=TIER[2], color=NOTE, linespacing=1.1)
    a.set_title("Classifier validation: reported vs predicted cycle phase")
    a.text(0.08, -0.31, "* GSE266265 validation set added before the classifier was run (not pre-specified);\n"
           "periovulatory samples not scored. Sec., secretory; Non-sec., non-secretory.",
           transform=a.transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE)

    b = AX["B"]
    cohorts = ["GSE179640", "GSE214411", "GSE266265"]
    x = 0.0
    ticks, labs = [], []
    for coh in cohorts:
        for g in ["control", "eutopic"]:
            d = pg[(pg.dataset == coh) & (pg.group == g)].set_index("phase_pred").N
            sec, non = int(d.get("secretory", 0)), int(d.get("non-secretory", 0))
            b.barh(x, sec, color=COL[g], height=0.66, lw=0)
            b.barh(x, non, left=sec, color=tint(COL[g], 0.30), height=0.66, lw=0.6, ec=COL[g], hatch="////")
            b.text(sec + non + 0.4, x, f"{sec} + {non}", va="center", ha="left", fontsize=TIER[2], color=INK)
            ticks.append(x); labs.append(f"{coh} {'control' if g == 'control' else 'eutopic'}")
            x += 1
        x += 0.5
    b.set_yticks(ticks); b.set_yticklabels(labs)
    b.set_ylim(x - 0.4, -0.6)
    b.set_xlim(0, 30); b.set_xticks([0, 5, 10, 15, 20, 25])
    b.spines["bottom"].set_bounds(0, 25)
    b.set_xlabel("Donors (secretory + non-secretory)")
    hs = [plt.Rectangle((0, 0), 1, 1, fc=COL["control"], lw=0), plt.Rectangle((0, 0), 1, 1, fc=COL["eutopic"], lw=0),
          plt.Rectangle((0, 0), 1, 1, fc="white", ec=INK, hatch="////", lw=0.6)]
    b.legend(hs, ["Control, predicted secretory", "Eutopic, predicted secretory", "Predicted non-secretory (hatched)"],
             loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=TIER[2], handlelength=1.2, handletextpad=0.4,
             borderaxespad=0, labelspacing=0.4)
    b.set_title("Predicted phase, primary P1 set (N5–N7 included)")
    layout(fig, AX, "AB", rows=[["A"], ["B"]], gap_mm=6.0)
    return fig, AX


PANELS = {
    "A": dict(sources=["results/tables/revision/S7_validation.csv"],
              columns=["cohort", "n", "correct", "accuracy", "ci_lo", "ci_hi", "secretory_reported",
                       "secretory_called_correctly", "nonsecretory_reported", "nonsecretory_called_correctly"],
              filters="all four validation rows; off-diagonal cells = reported minus called correctly; shading = row "
                      "fraction; GSE266265 authors' phase set added before the classifier was run (not pre-specified; "
                      "periovulatory not scored)"),
    "B": dict(sources=["results/tables/revision/S7_phase_by_group_conditional.csv"],
              columns=["dataset", "group", "phase_pred", "N"],
              filters="all 12 rows (primary set, N5-N7 included: 30 control, 41 eutopic)"),
}

if __name__ == "__main__":
    run(render, NAME, PANELS)
