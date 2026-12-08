"""Supplementary Figure S4 - robustness of the Treg result (every P1-type estimate).

A  one forest: P1 (primary = N5-N7 included; sensitivity = N5-N7 excluded), P1 without sample73,
   S4 sample-level GLMM, S5a-e, the archived code's Treg rule, S7 with and without the predicted
   cycle phase. Filled = primary (N5-N7 included), open = sensitivity (N5-N7 excluded).
B  mast cells (the only state significant after BH in S1): per-cohort quasi-binomial estimates,
   the all-cohort S1 estimate and the van Elteren stratified rank test (added after the tracks
   reported; Addendum B.4b).

Run from the repository root:  python scripts/revision/figures/build_FigureS4.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import COL, INK, NOTE, TIER, add_axes_in, fmt_p, layout, plt, read, run  # noqa: E402
import matplotlib as mpl  # noqa: E402
import numpy as np  # noqa: E402

NAME = "FigureS4"
p1t = read("P1_treg_eutopic_vs_control.csv")
a73 = read("addendumB_P1_S1_sample73.csv")
s4 = read("S4_sample_level_glmm.csv")
s5 = read("S5_robustness.csv")
s7 = read("S7_cycle_phase_sensitivity.csv")
mast = read("addendumB_mast_sensitivity.csv")
s1 = read("S1_all_states_P1_design.csv")


def one(df, **eq):
    m = np.ones(len(df), bool)
    for k, v in eq.items():
        m &= (df[k] == v).values if not callable(v) else df[k].map(v).values
    r = df[m]
    assert len(r) == 1, (eq, len(r))
    return r.iloc[0]


def startswith(s):
    return lambda x: str(x).startswith(s)


D = "P1 donor-level quasi-binomial GLM (cohort fixed effect)"
ROWS = [  # label, primary row (set 'conditional'), sensitivity row (set 'primary'), kind
    ("P1 quasi-binomial GLM", one(p1t, set="conditional", analysis=D, cohort="all"),
     one(p1t, set="primary", analysis=D, cohort="all"), "OR"),
    ("P1 without sample73 (Addendum B)", one(a73, set="primary without sample73", state="Treg"), None, "OR"),
    ("S4 sample-level binomial GLMM", one(s4, set="conditional"), one(s4, set="primary"), "OR"),
    ("S5a van Elteren rank test", one(s5, set="conditional", analysis=startswith("S5a")),
     one(s5, set="primary", analysis=startswith("S5a")), "z"),
    ("S5b log(Treg % + 0.1), ratio", one(s5, set="conditional", analysis=startswith("S5b linear model log(Treg % + 0.1)")),
     one(s5, set="primary", analysis=startswith("S5b linear model log(Treg % + 0.1)")), "ratio"),
    ("S5b log(Treg % + 0.5), ratio", one(s5, set="conditional", analysis=startswith("S5b linear model log(Treg % + 0.5)")),
     one(s5, set="primary", analysis=startswith("S5b linear model log(Treg % + 0.5)")), "ratio"),
    ("S5c Treg = FOXP3+ CD3+ cells", one(s5, set="conditional", analysis=startswith("S5c")),
     one(s5, set="primary", analysis=startswith("S5c")), "OR"),
    ("Archived code's Treg rule", one(s5, set="conditional", analysis=startswith("P1 model with the archived")),
     None, "na"),
    ("S5d without GSE266265", one(s5, set="conditional", analysis=startswith("S5d")),
     one(s5, set="primary", analysis=startswith("S5d")), "OR"),
    ("S5e severe vs mild (GSE266265)", one(s5, set="conditional", analysis=startswith("S5e")), None, "OR"),
    ("S7 + predicted cycle phase", one(s7, set="conditional", analysis=startswith("S7 P1 model + predicted")),
     one(s7, set="primary", analysis=startswith("S7 P1 model + predicted")), "OR"),
    ("S7 reference, no covariate", one(s7, set="conditional", analysis=startswith("S7 reference")),
     one(s7, set="primary", analysis=startswith("S7 reference")), "OR"),
]
# the primary P1 row must be the one the brief names
r0 = ROWS[0][1]
assert (round(r0.OR, 3), round(r0.ci_lo, 3), round(r0.ci_hi, 3), round(r0.p, 3)) == (1.247, 0.962, 1.618, 0.094)


def est(r):
    return (float(r.OR), float(r.ci_lo), float(r.ci_hi)) if "OR" in r.index else \
        (float(r.estimate), float(r.ci_lo), float(r.ci_hi))


def n_of(r):
    if "n_control" in r.index and "n_eutopic" in r.index:
        return f"{int(r.n_control)} v {int(r.n_eutopic)}"
    return ""


def render(w_in):
    H = 8.6
    fig = plt.figure(figsize=(w_in, H))
    AX = {}
    AX["A"] = add_axes_in(fig, 0.035, 3.15, 0.95, 5.1, H)
    AX["B"] = add_axes_in(fig, 0.035, 0.35, 0.95, 1.85, H)
    for k in ("A", "B"):
        for s in AX[k].spines.values():
            s.set_visible(False)
        AX[k].set_xticks([]); AX[k].set_yticks([]); AX[k].set_xlim(0, 1); AX[k].set_ylim(0, 1)

    # ---------------- A ----------------
    a = AX["A"]
    fa = a.inset_axes([0.40, 0.0, 0.30, 0.94])
    ny = len(ROWS)
    fa.set_ylim(ny - 0.45, -0.75)
    fa.set_xscale("log"); fa.set_xlim(0.3, 5.0)
    fa.set_xticks([0.5, 1, 2, 4]); fa.set_xticklabels(["0.5", "1", "2", "4"])
    fa.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    fa.axvline(1, color=NOTE, lw=0.8, zorder=1)
    for s in ("left", "right", "top"):
        fa.spines[s].set_visible(False)
    fa.set_yticks([])
    tr = a.transAxes.inverted()
    a.text(0.0, 0.985, "Analysis", transform=a.transAxes, ha="left", va="center", fontsize=TIER[2], color=NOTE)
    a.text(0.315, 0.985, "Donors", transform=a.transAxes, ha="left", va="center", fontsize=TIER[2], color=NOTE)
    a.text(0.72, 0.985, "Estimate (95% CI)", transform=a.transAxes, ha="left", va="center", fontsize=TIER[2],
           color=NOTE)
    a.text(0.905, 0.985, "P", transform=a.transAxes, ha="left", va="center", fontsize=TIER[2], color=NOTE)
    for i, (lab, rp, rs, kind) in enumerate(ROWS):
        yf = tr.transform(fa.transData.transform((1, i)))[1]
        a.text(0.0, yf, lab, transform=a.transAxes, ha="left", va="center", fontsize=TIER[2], color=INK)
        for j, (r, filled) in enumerate(((rp, True), (rs, False))):
            if r is None:
                continue
            y = i - 0.2 if filled else i + 0.2
            if rs is None:
                y = i
            yfj = tr.transform(fa.transData.transform((1, y)))[1]
            a.text(0.315, yfj, n_of(r), transform=a.transAxes, ha="left", va="center", fontsize=TIER[2], color=NOTE)
            if kind in ("OR", "ratio"):
                e, lo, hi = est(r)
                fa.plot([lo, hi], [y, y], color=COL["donor"], lw=1.2, zorder=2)
                fa.plot([e], [y], marker="s", ms=4.4, color=COL["donor"], mfc=COL["donor"] if filled else "white",
                        mew=1.0, zorder=3, ls="")
                txt = f"{e:.2f} ({lo:.2f}–{hi:.2f})"
                ptxt = fmt_p(float(r.p))
            elif kind == "z":
                txt = f"z = {float(r.estimate):.2f}".replace("-", "−")
                ptxt = fmt_p(float(r.p))
            else:
                txt = "not estimable"
                ptxt = "–"
            a.text(0.72, yfj, txt, transform=a.transAxes, ha="left", va="center", fontsize=TIER[2], color=INK)
            a.text(0.905, yfj, ptxt, transform=a.transAxes, ha="left", va="center", fontsize=TIER[2], color=INK)
    fa.set_xlabel("Odds ratio or ratio, eutopic vs control (S5e: severe vs mild)")
    hs = [plt.Line2D([], [], marker="s", ms=4.4, color=COL["donor"], lw=1.2),
          plt.Line2D([], [], marker="s", ms=4.4, color=COL["donor"], mfc="white", mew=1.0, lw=1.2)]
    a.legend(hs, ["Primary (N5–N7 included)", "Sensitivity (N5–N7 excluded)"], loc="upper left",
             bbox_to_anchor=(0.0, -0.085), ncol=2, fontsize=TIER[2], handlelength=1.6, handletextpad=0.3,
             columnspacing=1.5, borderaxespad=0)
    a.text(0.0, -0.125, "One marker: the estimate does not depend on N5–N7 (S5e uses GSE266265 only) or exists "
           "only in the\nprimary set (sample73). Archived code's rule: 0 cells labelled Treg, so P1 cannot be "
           "estimated.\nS5a: z > 0 means higher in eutopic endometrium.", transform=a.transAxes, ha="left", va="top",
           fontsize=TIER[2], color=NOTE)
    a.set_title("Every P1-type estimate of the Treg difference")

    # ---------------- B ----------------
    b = AX["B"]
    fb = b.inset_axes([0.40, 0.0, 0.30, 0.86])
    mrows = []
    for coh in ["GSE179640", "GSE214411", "GSE266265"]:
        mrows.append((f"{coh}: quasi-binomial GLM", one(mast, cohort=coh), "OR"))
    s1m = one(s1, set="conditional", state="Mast")
    mrows.append(("All cohorts: S1 GLM (BH q)", s1m, "S1"))
    mrows.append(("All cohorts: van Elteren rank test", one(mast, analysis=startswith("van Elteren stratified rank test, Mast")), "z"))
    mrows.append(("Treg, van Elteren (reference)", one(mast, analysis=startswith("van Elteren stratified rank test, Treg")), "z"))
    nb = len(mrows)
    fb.set_ylim(nb - 0.45, -0.75)
    fb.set_xscale("log"); fb.set_xlim(0.3, 32)
    fb.set_xticks([0.5, 1, 2, 4, 8, 16]); fb.set_xticklabels(["0.5", "1", "2", "4", "8", "16"])
    fb.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    fb.axvline(1, color=NOTE, lw=0.8, zorder=1)
    for s in ("left", "right", "top"):
        fb.spines[s].set_visible(False)
    fb.set_yticks([])
    tb = b.transAxes.inverted()
    for i, (lab, r, kind) in enumerate(mrows):
        yf = tb.transform(fb.transData.transform((1, i)))[1]
        b.text(0.0, yf, lab, transform=b.transAxes, ha="left", va="center", fontsize=TIER[2], color=INK)
        b.text(0.315, yf, f"{int(r.n_control)} v {int(r.n_eutopic)}", transform=b.transAxes, ha="left",
               va="center", fontsize=TIER[2], color=NOTE)
        if kind in ("OR", "S1"):
            e, lo, hi = (float(r.OR), float(r.ci_lo), float(r.ci_hi)) if kind == "S1" else \
                (float(r.estimate), float(r.ci_lo), float(r.ci_hi))
            fb.plot([lo, min(hi, 32)], [i, i], color=COL["donor"], lw=1.2, zorder=2)
            fb.plot([e], [i], marker="s", ms=4.4, color=COL["donor"], zorder=3, ls="")
            txt = f"{e:.2f} ({lo:.2f}–{hi:.2f})"
            ptxt = f"q = {fmt_p(float(r.p_BH))}" if kind == "S1" else fmt_p(float(r.p))
        else:
            txt = f"z = {float(r.estimate):.2f}".replace("-", "−")
            ptxt = fmt_p(float(r.p))
        b.text(0.72, yf, txt, transform=b.transAxes, ha="left", va="center", fontsize=TIER[2], color=INK)
        b.text(0.905, yf, ptxt, transform=b.transAxes, ha="left", va="center", fontsize=TIER[2], color=INK)
    fb.set_xlabel("Mast-cell odds ratio, eutopic vs control")
    b.set_title("Mast cells (examined after the analyses were reported; primary set)")

    layout(fig, AX, "AB", rows=[["A"], ["B"]], gap_mm=6.0)
    return fig, AX


PANELS = {
    "A": dict(sources=["results/tables/revision/P1_treg_eutopic_vs_control.csv",
                       "results/tables/revision/addendumB_P1_S1_sample73.csv",
                       "results/tables/revision/S4_sample_level_glmm.csv", "results/tables/revision/S5_robustness.csv",
                       "results/tables/revision/S7_cycle_phase_sensitivity.csv"],
              columns=["set", "analysis", "state", "OR/estimate", "ci_lo", "ci_hi", "p", "n_control", "n_eutopic"],
              filters="primary = rows with set 'conditional' (N5-N7 included), sensitivity = rows with set 'primary' "
                      "(N5-N7 excluded); P1 rows = 'P1 donor-level quasi-binomial GLM (cohort fixed effect)', cohort "
                      "'all'; sample73 row = set 'primary without sample73', state Treg (primary set only); S5a shown "
                      "as z (no interval); archived code rule not estimable"),
    "B": dict(sources=["results/tables/revision/addendumB_mast_sensitivity.csv",
                       "results/tables/revision/S1_all_states_P1_design.csv"],
              columns=["analysis", "cohort", "estimate", "ci_lo", "ci_hi", "p", "n_control", "n_eutopic", "OR", "p_BH"],
              filters="all five rows of addendumB_mast_sensitivity.csv (30 v 41 donors = primary set) plus the S1 "
                      "row set = 'conditional', state = Mast; x axis 0.3-32 (log); every interval, including GSE214411 (upper limit 29.47), is drawn in full"),
}

if __name__ == "__main__":
    run(render, NAME, PANELS)
