"""Figure 3 - immune composition with the donor as the unit.

Primary P1 set = the immune track's 'conditional' set (GSE214411 N5-N7 counted as controls;
30 control vs 41 eutopic donors), per Addendum B.

A  per-donor Treg % of immune cells, control vs eutopic endometrium, by cohort.
B  Treg odds ratio per cohort and combined: pooled-cell binomial vs donor-level quasi-binomial.
C  ten immune states, donor-level OR (95% CI) with BH q; cDC outside the BH family, shown apart.
D  power on the proportional scale (S6), minimum detectable ratios, observed OR.
E  within-woman paired lesion vs eutopic (S2), per-woman logit differences, HL estimate, BH q.

Run from the repository root:  python scripts/revision/figures/build_Figure3.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (COL, INK, NOTE, SET_FIG, STATELAB, STATES10, TIER, add_axes_in,  # noqa: E402
                     align_row_frames, fmt_p, layout, plt, read, run, swarm)
import matplotlib as mpl  # noqa: E402
import numpy as np  # noqa: E402

NAME = "Figure3"
P1C = ["GSE179640", "GSE214411", "GSE266265"]

pdc = read("per_donor_composition.csv")
dts = read("donor_tissue_state_counts.csv")
p1t = read("P1_treg_eutopic_vs_control.csv")
s1 = read("S1_all_states_P1_design.csv")
pw = read("S6_power_curve.csv")
mdr = read("S6_minimum_detectable_ratio.csv")
s2d = read("S2_per_donor_differences.csv")
s2p = read("S2_paired_lesion_vs_eutopic.csv")

# ---- the primary P1 rows (Addendum B: 'conditional' = primary, N5-N7 included) ----
pt = p1t[p1t.set == "conditional"].copy()
comb_d = pt[pt.analysis.str.startswith("P1 donor-level")].iloc[0]
comb_p = pt[pt.analysis.str.startswith("P1 pooled-cell binomial GLM on the same donors")].iloc[0]
assert (round(comb_d.OR, 3), round(comb_d.ci_lo, 3), round(comb_d.ci_hi, 3), round(comb_d.p, 3)) == (1.247, 0.962, 1.618, 0.094)
assert f"{comb_p.p:.2e}" == "4.87e-05" and (comb_d.n_control, comb_d.n_eutopic) == (30, 41)
s1c = s1[s1.set == "conditional"].set_index("state")
pwc = pw[pw.set == "conditional"].sort_values("ratio")
mdrc = mdr.set_index("set").loc["conditional"]

m = pdc.merge(dts[["dataset", "donor_id", "tissue_class", "set_P1_conditional"]],
              on=["dataset", "donor_id", "tissue_class"], how="left", validate="one_to_one")
p1 = m[m.set_P1_conditional.fillna(False).astype(bool)].copy()
assert len(p1) == 71
p1["grp"] = np.where(p1.tissue_class == "eutopic", "eutopic", "control")
assert (p1.grp == "control").sum() == 30 and (p1.grp == "eutopic").sum() == 41


def forest_rows(ax, ys, est, lo, hi, color, marker="o", ms=5.0, mfc=None):
    for y, e, l, h in zip(ys, est, lo, hi):
        ax.plot([l, h], [y, y], color=color, lw=1.3, solid_capstyle="butt", zorder=2)
        ax.plot([e], [y], marker=marker, ms=ms, color=color, mfc=mfc or color, mec=color, zorder=3, ls="")


def render(w_in):
    H = 9.2
    fig = plt.figure(figsize=(w_in, H))
    AX = {}
    # ================= row 1 =================
    y1, h1 = 6.75, 1.85
    AX["A"] = add_axes_in(fig, 0.10, y1, 0.39, h1, H)
    AX["B"] = add_axes_in(fig, 0.545, y1, 0.44, h1, H)
    a = AX["A"]
    a.set_xlim(-0.6, 2 * 2.6 + 1.6)
    a.set_ylim(-0.25, 8.4); a.set_yticks([0, 2, 4, 6, 8])
    for i, coh in enumerate(P1C):
        for j, g in enumerate(["control", "eutopic"]):
            xc = i * 2.6 + j * 1.0
            sub = p1[(p1.dataset == coh) & (p1.grp == g)]
            jx = swarm(a, sub.Treg_pct.values, marker_pt=4.6, max_halfwidth=0.42)
            n57 = (sub.tissue_class == "control_endometrium_unconfirmed").values
            col = COL[g]
            a.scatter(xc + jx[~n57], sub.Treg_pct.values[~n57], s=16, color=col, ec="white", lw=0.4, zorder=3)
            if n57.any():
                a.scatter(xc + jx[n57], sub.Treg_pct.values[n57], s=16, facecolor="white", ec=col, lw=1.0, zorder=3)
            med = float(np.median(sub.Treg_pct.values))
            a.plot([xc - 0.36, xc + 0.36], [med, med], color=INK, lw=1.4, zorder=4)
    ncount = p1.groupby(["dataset", "grp"]).size()
    a.set_xticks([i * 2.6 + 0.5 for i in range(3)])
    a.set_xticklabels([f"{c}\n{ncount[(c, 'control')]} v {ncount[(c, 'eutopic')]}" for c in P1C])
    a.tick_params(axis="x", length=0)
    a.set_ylabel("Treg (% of immune cells)")
    a.set_title("Treg per donor and cohort")
    hs = [plt.Line2D([], [], marker="o", ls="", ms=4.5, mfc=COL["control"], mec="white"),
          plt.Line2D([], [], marker="o", ls="", ms=4.5, mfc="white", mec=COL["control"], mew=1.0),
          plt.Line2D([], [], marker="o", ls="", ms=4.5, mfc=COL["eutopic"], mec="white"),
          plt.Line2D([], [], color=INK, lw=1.4)]
    a.legend(hs, ["Control", "Control (N5–N7)", "Eutopic", "Median"], loc="upper left",
             bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=TIER[2], handletextpad=0.2, labelspacing=0.2,
             columnspacing=1.0, borderaxespad=0.1)
    a.text(0.0, -0.27, f"{SET_FIG['conditional']}; control v eutopic donors under each cohort",
           transform=a.transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE)

    # ---- B: forest, frameless container with the row labels ----
    b = AX["B"]
    for s in b.spines.values():
        s.set_visible(False)
    b.set_xticks([]); b.set_yticks([]); b.set_xlim(0, 1); b.set_ylim(0, 1)
    bf = b.inset_axes([0.355, 0.0, 0.40, 1.0])
    rows = []
    for coh in P1C:
        d_ = pt[(pt.cohort == coh) & pt.analysis.str.contains("quasi-binomial")].iloc[0]
        p_ = pt[(pt.cohort == coh) & pt.analysis.str.contains("pooled-cell")].iloc[0]
        rows.append((coh, p_, d_))
    rows.append(("All (adjusted)", comb_p, comb_d))
    ny = len(rows)
    bf.set_ylim(ny - 0.45, -1.35)
    bf.set_xscale("log"); bf.set_xlim(0.25, 6.0)
    bf.set_xticks([0.25, 0.5, 1, 2, 4]); bf.set_xticklabels(["0.25", "0.5", "1", "2", "4"])
    bf.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    bf.axvline(1.0, color=NOTE, lw=0.8, zorder=1)
    for s in ("left", "top", "right"):
        bf.spines[s].set_visible(False)
    bf.set_yticks([])
    for i, (lab, rp, rd) in enumerate(rows):
        yp, yd = i - 0.17, i + 0.17
        forest_rows(bf, [yp], [rp.OR], [rp.ci_lo], [rp.ci_hi], COL["pooled"])
        forest_rows(bf, [yd], [rd.OR], [rd.ci_lo], [rd.ci_hi], COL["donor"], marker="s", ms=4.6)
        yfig = b.transAxes.inverted().transform(bf.transData.transform((1, i)))[1]
        b.annotate(lab, xy=(0.0, yfig), xycoords=b.transAxes, xytext=(0, 4.5), textcoords="offset points",
                   ha="left", va="center", fontsize=TIER[2], color=INK)
        b.annotate(f"{int(rd.n_control)} v {int(rd.n_eutopic)} donors", xy=(0.0, yfig), xycoords=b.transAxes,
                   xytext=(0, -5.5), textcoords="offset points", ha="left", va="center", fontsize=TIER[2],
                   color=NOTE)
        for yy, rr, cc in ((yp, rp, COL["pooled"]), (yd, rd, COL["donor"])):
            yf = b.transAxes.inverted().transform(bf.transData.transform((1, yy)))[1]
            b.text(0.77, yf, f"P = {fmt_p(rr.p)}", transform=b.transAxes, ha="left", va="center",
                   fontsize=TIER[2], color=cc)
    bf.set_xlabel("Treg odds ratio, eutopic vs control")
    bf.plot([], [], marker="o", color=COL["pooled"], ms=5, label="Pooled-cell binomial")
    bf.plot([], [], marker="s", color=COL["donor"], ms=4.6, label="Donor-level quasi-binomial")
    bf.legend(loc="upper left", bbox_to_anchor=(-0.8875, 1.0), ncol=2, fontsize=TIER[2], handlelength=1.4,
              handletextpad=0.3, columnspacing=1.0, borderaxespad=0.1)
    b.set_title("Pooled cells: significant both ways")

    # ================= row 2 =================
    y2, h2 = 3.6, 1.95
    AX["C"] = add_axes_in(fig, 0.10, y2, 0.385, h2, H)
    AX["D"] = add_axes_in(fig, 0.585, y2, 0.40, h2, H)
    c = AX["C"]
    for s in c.spines.values():
        s.set_visible(False)
    c.set_xticks([]); c.set_yticks([]); c.set_xlim(0, 1); c.set_ylim(0, 1)
    cf = c.inset_axes([0.29, 0.0, 0.46, 1.0])
    states = STATES10 + ["cDC"]
    ny = len(states)
    ypos = list(range(10)) + [10.9]
    cf.set_ylim(11.5, -0.6)
    cf.set_xscale("log"); cf.set_xlim(0.3, 10.0)
    cf.set_xticks([0.5, 1, 2, 4, 8]); cf.set_xticklabels(["0.5", "1", "2", "4", "8"])
    cf.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    cf.axvline(1.0, color=NOTE, lw=0.8, zorder=1)
    for s in ("left", "top", "right"):
        cf.spines[s].set_visible(False)
    cf.set_yticks([])
    cf.axhline(10.45, color="#BFC5CA", lw=0.6)
    for st, y in zip(states, ypos):
        r = s1c.loc[st]
        inb = bool(r.in_BH_family)
        forest_rows(cf, [y], [r.OR], [r.ci_lo], [r.ci_hi], COL["donor"], marker="s", ms=4.4,
                    mfc=COL["donor"] if inb else "white")
        yf = c.transAxes.inverted().transform(cf.transData.transform((1, y)))[1]
        c.text(0.0, yf, STATELAB[st] + ("" if inb else "*"), transform=c.transAxes, ha="left", va="center",
               fontsize=TIER[2], color=INK if inb else NOTE)
        txt = f"q = {fmt_p(r.p_BH)}" if inb else f"P = {fmt_p(r.p)}*"
        c.text(0.77, yf, txt, transform=c.transAxes, ha="left", va="center", fontsize=TIER[2],
               color=INK if inb else NOTE)
    cf.set_xlabel("Odds ratio, eutopic vs control")
    c.text(0.0, -0.20, "* cDC: not a pre-specified state;\n  outside the BH family",
           transform=c.transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE)
    c.set_title("Ten immune states, donor-level (BH q)")

    d = AX["D"]
    nul = pwc[np.isclose(pwc.ratio, 1.0)].iloc[0]
    d.plot(pwc.ratio, pwc.power, color=COL["donor"], lw=1.5, zorder=3)
    d.set_xscale("log"); d.set_xlim(0.25, 4.0)
    d.set_xticks([0.25, 0.5, 1, 2, 4]); d.set_xticklabels(["0.25", "0.5", "1", "2", "4"])
    d.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    d.set_ylim(0, 1.04); d.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    d.axhline(0.8, color=NOTE, ls=(0, (4, 2.5)), lw=0.8)
    for r_, ha in ((mdrc.MDR_reduction_80pct, "right"), (mdrc.MDR_enrichment_80pct, "left")):
        d.plot([r_, r_], [0, 0.8], color=COL["donor"], lw=0.9, ls=(0, (1.2, 1.6)))
        d.text(r_ * (0.95 if ha == "right" else 1.05), 0.10, f"{r_:.2f}", ha=ha, va="center",
               fontsize=TIER[2], color=COL["donor"])
    d.errorbar([comb_d.OR], [0.92], xerr=[[comb_d.OR - comb_d.ci_lo], [comb_d.ci_hi - comb_d.OR]],
               fmt="s", ms=4.4, color=INK, mfc=INK, lw=1.2, capsize=0, zorder=4)
    d.plot([1.0], [nul.power], "o", ms=4.5, color=COL["donor"], mec="white", mew=0.6, zorder=4)
    d.set_xlabel("True ratio of Treg proportions, eutopic / control")
    d.set_ylabel("Power (P < 0.05)")
    d.set_title("Power with these donors")
    hs = [plt.Line2D([], [], marker="s", ms=4.4, color=INK, lw=1.2),
          plt.Line2D([], [], marker="o", ls="", ms=4.5, color=COL["donor"]),
          plt.Line2D([], [], color=COL["donor"], lw=0.9, ls=(0, (1.2, 1.6))),
          plt.Line2D([], [], color=NOTE, lw=0.8, ls=(0, (4, 2.5)))]
    d.legend(hs, [f"Observed OR {comb_d.OR:.2f} ({comb_d.ci_lo:.2f}–{comb_d.ci_hi:.2f})",
                  f"Rejection rate at ratio 1 (null): {nul.power:.3f}",
                  "Minimum detectable ratio", "80% power"],
             loc="upper left", bbox_to_anchor=(0.0, -0.25), ncol=1, fontsize=TIER[2], handlelength=1.6,
             handletextpad=0.3, columnspacing=0.8, labelspacing=0.25, borderaxespad=0)

    # ================= row 3: E =================
    y3, h3 = 0.6, 1.85
    AX["E"] = add_axes_in(fig, 0.10, y3, 0.885, h3, H)
    e = AX["E"]
    sp = s2p.set_index("state")
    e.set_xlim(-0.6, 9.75); e.set_ylim(-4.0, 4.75)
    for i, st in enumerate(STATES10):
        v = s2d[s2d.state == st].sort_values("d_logit")
        assert len(v) == 15
        jx = swarm(e, v.d_logit.values, marker_pt=4.2, max_halfwidth=0.26)
        cols = np.where(v.d_logit.values > 0, COL["lesion"], COL["eutopic"])
        e.scatter(i - 0.08 + jx, v.d_logit.values, s=13, c=cols, ec="white", lw=0.3, zorder=3)
        r = sp.loc[st]
        e.plot([i + 0.36, i + 0.36], [r.HL_ci_lo, r.HL_ci_hi], color=INK, lw=1.3, zorder=4)
        e.plot([i + 0.36], [r.HL_estimate], marker="D", ms=4.2, color=INK, zorder=5)
        e.text(i + 0.1, 4.1, f"q = {fmt_p(r.p_wilcoxon_BH)}", ha="center", va="bottom", fontsize=TIER[2], color=INK)
    e.axhline(0, color=NOTE, lw=0.8, zorder=1)
    e.set_xticks(range(10))
    e.set_xticklabels([f"{STATELAB[s]}\n{int(sp.loc[s].n_lesion_higher)}/{int(sp.loc[s].n_donors)}"
                       for s in STATES10])
    e.set_yticks([-4, -2, 0, 2, 4])
    e.set_ylabel("Lesion − eutopic\n(logit difference)")
    e.set_title("Within-woman pairs: lesion vs eutopic endometrium (15 women)")
    hs = [plt.Line2D([], [], marker="o", ls="", ms=4.2, mfc=COL["lesion"], mec="white"),
          plt.Line2D([], [], marker="o", ls="", ms=4.2, mfc=COL["eutopic"], mec="white"),
          plt.Line2D([], [], marker="D", ls="-", ms=4.0, color=INK, lw=1.2)]
    e.legend(hs, ["Woman, higher in lesion", "Woman, higher in eutopic", "Hodges–Lehmann estimate, 95% CI"],
             loc="upper left", bbox_to_anchor=(0.0, -0.33), ncol=3, fontsize=TIER[2], handletextpad=0.2,
             columnspacing=1.4, borderaxespad=0)
    e.set_xlabel("Immune state; women with the higher value in the lesion / women")

    align_row_frames(fig, [AX["A"], AX["B"]])
    align_row_frames(fig, [AX["C"], AX["D"]])
    layout(fig, AX, "ABCDE", rows=[["A", "B"], ["C", "D"], ["E"]], gap_mm=5.0)
    return fig, AX


PANELS = {
    "A": dict(sources=["results/tables/revision/per_donor_composition.csv",
                       "results/tables/revision/donor_tissue_state_counts.csv"],
              columns=["dataset", "donor_id", "tissue_class", "Treg_pct", "set_P1_conditional"],
              filters="units with set_P1_conditional = True (primary set, N5-N7 included): 30 control "
                      "(control_endometrium + control_endometrium_unconfirmed) and 41 eutopic; joined on "
                      "dataset, donor_id, tissue_class; bars = group medians of Treg_pct; open circles = "
                      "GSE214411 N5-N7; horizontal spread = deterministic beeswarm (no random jitter)"),
    "B": dict(sources=["results/tables/revision/P1_treg_eutopic_vs_control.csv"],
              columns=["set", "analysis", "cohort", "n_control", "n_eutopic", "OR", "ci_lo", "ci_hi", "p"],
              filters="rows with set = 'conditional' (primary, N5-N7 included); per cohort: 'P1 per-cohort "
                      "pooled-cell binomial GLM' and 'P1 per-cohort quasi-binomial GLM'; combined: 'P1 pooled-cell "
                      "binomial GLM on the same donors' and 'P1 donor-level quasi-binomial GLM (cohort fixed effect)' "
                      "(row label 'All (adjusted)' = cohort fixed effect)"),
    "C": dict(sources=["results/tables/revision/S1_all_states_P1_design.csv"],
              columns=["state", "in_BH_family", "OR", "ci_lo", "ci_hi", "p", "p_BH", "set"],
              filters="rows with set = 'conditional'; the ten BH-family states plus cDC (in_BH_family = False, "
                      "shown below a rule with its unadjusted P, open marker); CD4T_coderule row not shown"),
    "D": dict(sources=["results/tables/revision/S6_power_curve.csv",
                       "results/tables/revision/S6_minimum_detectable_ratio.csv",
                       "results/tables/revision/P1_treg_eutopic_vs_control.csv"],
              columns=["set", "ratio", "power", "MDR_enrichment_80pct", "MDR_reduction_80pct", "OR", "ci_lo",
                       "ci_hi"],
              filters="set = 'conditional' (125 ratios, 5,000 draws each, seed 20261204); 'power' column; "
                      "observed OR = combined donor-level row of P1 (conditional) with its 95% CI; null point = "
                      "ratio 1"),
    "E": dict(sources=["results/tables/revision/S2_per_donor_differences.csv",
                       "results/tables/revision/S2_paired_lesion_vs_eutopic.csv"],
              columns=["state", "donor_id", "d_logit", "n_donors", "n_lesion_higher", "HL_estimate", "HL_ci_lo",
                       "HL_ci_hi", "p_wilcoxon_BH"],
              filters="the ten BH-family states (cDC and CD4T_coderule not shown); 15 women per state; colour = "
                      "sign of d_logit; horizontal spread = deterministic beeswarm (no random jitter)"),
}

if __name__ == "__main__":
    run(render, NAME, PANELS)
