"""Supplementary Figure S6 - cross-disease benchmark: details (B4, B5).

A  tie-aware vs submitted donor-level significance calls (benchmark_B4_ties.csv).
B  per-comparison vs per-setting vs per-dataset weighting (benchmark_B4_weighting.csv).
C  donor and cell reuse across the 523 settings (benchmark_B4_donor_reuse.csv).
D  the dementia exception split by single-type settings (benchmark_B5_dementia_split.csv).

Run from the repository root:  python scripts/revision/figures/build_FigureS6.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import COL, INK, NOTE, TIER, add_axes_in, layout, plt, read, run, thousands  # noqa: E402
import matplotlib.colors as mcolors  # noqa: E402
import numpy as np  # noqa: E402

NAME = "FigureS6"
ties = read("benchmark_B4_ties.csv").set_index("mwu_path")
wt = read("benchmark_B4_weighting.csv").set_index("weighting")
reuse = read("benchmark_B4_donor_reuse.csv").set_index("metric").value
dem = read("benchmark_B5_dementia_split.csv").set_index("group")


def tint(hexc, a):
    r, g, b = mcolors.to_rgb(hexc)
    return (1 - a * (1 - r), 1 - a * (1 - g), 1 - a * (1 - b))


def frameless(ax):
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_xlim(0, 1); ax.set_ylim(0, 1)


def render(w_in):
    H = 8.4
    fig = plt.figure(figsize=(w_in, H))
    AX = {}
    AX["A"] = add_axes_in(fig, 0.125, 5.85, 0.315, 1.85, H)
    AX["B"] = add_axes_in(fig, 0.53, 5.85, 0.45, 1.85, H)
    AX["C"] = add_axes_in(fig, 0.035, 2.95, 0.945, 1.95, H)
    AX["D"] = add_axes_in(fig, 0.035, 0.55, 0.945, 1.35, H)

    # ---- A: ties ----
    a = AX["A"]
    paths = ["exact", "normal", "all"]
    plab = {"exact": "Exact\npath", "normal": "Normal\npath", "all": "All"}
    x = np.arange(3)
    for i, pth in enumerate(paths):
        r = ties.loc[pth]
        a.bar(i - 0.19, r.n_sig_donor_submitted, width=0.36, color=COL["donor"], lw=0)
        a.bar(i + 0.19, r.n_sig_donor_tieaware, width=0.36, color=tint(COL["donor"], 0.35), ec=COL["donor"], lw=0.7)
        top = max(r.n_sig_donor_submitted, r.n_sig_donor_tieaware)
        a.text(i, top + 60, f"{int(r.n_significance_calls_changed)} calls\nchanged", ha="center", va="bottom",
               fontsize=TIER[2], color=INK, linespacing=1.0)
    a.set_xticks(x); a.set_xticklabels([plab[p] for p in paths])
    a.set_ylim(0, 2400); a.set_yticks([0, 500, 1000, 1500, 2000])
    a.set_yticklabels(["0", "500", "1,000", "1,500", "2,000"])
    a.set_ylabel("Donor-level significant\ncomparisons")
    hs = [plt.Rectangle((0, 0), 1, 1, fc=COL["donor"], lw=0),
          plt.Rectangle((0, 0), 1, 1, fc=tint(COL["donor"], 0.35), ec=COL["donor"], lw=0.7)]
    a.legend(hs, ["As submitted (no tie correction)", "Tie-aware"], loc="upper left", fontsize=TIER[2],
             handlelength=1.0, handletextpad=0.4, borderaxespad=0.1, labelspacing=0.25)
    ra = ties.loc["all"]
    a.text(-0.30, -0.36, "Exact path: both arms ≤ 12 donors;\nnormal path: an arm > 12 donors.\n"
           f"Donor FPR median {ra.fpr_donor_median_submitted:.3f} → {ra.fpr_donor_median_tieaware:.3f};\n"
           f"not upheld (restricted) {ra.share_not_upheld_restricted_submitted * 100:.1f}% → "
           f"{ra.share_not_upheld_restricted_tieaware * 100:.1f}%",
           transform=a.transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE)
    a.set_title("Ties: tie-aware vs submitted calls")

    # ---- B: weighting ----
    b = AX["B"]
    frameless(b)
    bf = b.inset_axes([0.33, 0.0, 0.36, 0.82])
    bu = b.inset_axes([0.75, 0.0, 0.25, 0.82])
    rows = [("per comparison", "Per comparison"), ("per setting", "Per setting"), ("per dataset", "Per dataset")]
    for ax_ in (bf, bu):
        ax_.set_ylim(len(rows) - 0.5, -0.5); ax_.set_yticks([])
        ax_.spines["left"].set_visible(False)
    tr = b.transAxes.inverted()
    for i, (k, lab) in enumerate(rows):
        r = wt.loc[k]
        yf = tr.transform(bf.transData.transform((0, i)))[1]
        b.annotate(lab, xy=(0, yf), xycoords=b.transAxes, xytext=(0, 5), textcoords="offset points",
                   va="center", fontsize=TIER[2], color=INK)
        b.annotate(f"{thousands(r.n_units)} units", xy=(0, yf), xycoords=b.transAxes, xytext=(0, -6),
                   textcoords="offset points", va="center", fontsize=TIER[2], color=NOTE)
        for col, c in (("fpr_pooled_median", COL["pooled"]), ("fpr_donor_median", COL["donor"]),
                       ("fpr_qb_wald_median", COL["qb"])):
            bf.scatter([r[col]], [i], s=26, color=c, lw=0, zorder=3, clip_on=False)
        bf.annotate(f"{r.fpr_pooled_median:.3f}", (r.fpr_pooled_median, i), xytext=(-5, 0), textcoords="offset points",
                    ha="right", va="center", fontsize=TIER[2], color=COL["pooled"])
        pct = r.share_not_upheld_restricted * 100
        bu.barh(i, pct, height=0.5, color=COL["pooled"], lw=0)
        bu.text(pct + 3, i, f"{pct:.1f}%", ha="left", va="center", fontsize=TIER[2], color=INK)
    bf.set_xlim(0, 1); bf.set_xticks([0, 0.5, 1]); bf.set_xticklabels(["0", "0.5", "1"])
    bf.axvline(0.05, color=NOTE, ls=(0, (4, 2.5)), lw=0.8, zorder=0)
    bf.set_xlabel("Median FPR")
    bu.set_xlim(0, 140); bu.set_xticks([0, 50, 100]); bu.spines["bottom"].set_bounds(0, 100)
    bu.set_xlabel("Not upheld (%)")
    hs = [plt.Line2D([], [], marker="o", ls="", ms=5, color=COL[k]) for k in ("pooled", "donor", "qb")]
    b.legend(hs, ["Pooled-cell χ²", "Donor-level Mann–Whitney", "Quasi-binomial (Wald)"], loc="upper left",
             bbox_to_anchor=(0.0, -0.30), ncol=2, fontsize=TIER[2], handletextpad=0.1, columnspacing=0.8,
             borderaxespad=0, labelspacing=0.25)
    b.set_title("Weighting: comparisons, settings, datasets")

    # ---- C: reuse ----
    c = AX["C"]
    frameless(c)
    cb = c.inset_axes([0.40, 0.0, 0.36, 0.86])
    R = reuse
    items = [
        ("Settings sharing their whole control arm",
         R["settings_sharing_their_control_arm_with_another_setting"], R["analysed_settings"], "settings"),
        ("Settings with one donor in both arms",
         R["settings_with_a_donor_in_both_arms"], R["analysed_settings"], "settings"),
        ("Settings of duplicated cells only",
         R["settings_with_no_primary_cells"], R["analysed_settings"], "settings"),
        ("Settings of primary cells only", R["settings_all_cells_primary"], R["analysed_settings"], "settings"),
        ("Donors in more than one setting",
         R["donors_in_more_than_one_setting"], R["distinct_donors_dataset_level"], "donors"),
        ("Persons in more than one dataset*",
         R["persons_in_more_than_one_dataset"], R["distinct_persons_collection_level"], "persons"),
    ]
    cb.set_ylim(len(items) - 0.5, -0.5); cb.set_yticks([])
    cb.spines["left"].set_visible(False)
    tc = c.transAxes.inverted()
    for i, (lab, k, n, unit) in enumerate(items):
        yf = tc.transform(cb.transData.transform((0, i)))[1]
        c.text(0.0, yf, lab, transform=c.transAxes, ha="left", va="center", fontsize=TIER[2], color=INK)
        pct = k / n * 100
        cb.barh(i, pct, height=0.55, color="#B9A27A", lw=0)
        cb.text(pct + 1.5, i, f"{thousands(k)}/{thousands(n)} {unit} ({pct:.1f}%)", ha="left", va="center",
                fontsize=TIER[2], color=INK)
    cb.set_xlim(0, 100); cb.set_xticks([0, 25, 50]); cb.spines["bottom"].set_bounds(0, 60)
    cb.set_xlabel("% of settings, donors or persons")
    c.text(0.0, -0.22, f"Donors in both arms: {thousands(R['donors_in_both_arms_total'])}. Comparisons in settings "
           f"that share a control arm: {thousands(R['comparisons_in_settings_sharing_control_arm'])} of 6,111;\n"
           f"up to {int(R['max_settings_sharing_one_control_arm'])} settings share one control arm. * Assumes one "
           "donor label within a Census collection is one person.",
           transform=c.transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE)
    c.set_title("Donor and cell reuse across the 523 analysed settings")

    # ---- D: dementia ----
    d = AX["D"]
    frameless(d)
    df_ = d.inset_axes([0.50, 0.0, 0.48, 0.80])
    grp = [("dementia: single-type settings", "Dementia, single-type settings"),
           ("dementia: multi-type settings", "Dementia, multi-type settings"),
           ("the other 11 diseases with >= 100 comparisons", "Other 11 diseases with ≥ 100 comparisons")]
    df_.set_ylim(len(grp) - 0.5, -0.5); df_.set_yticks([]); df_.spines["left"].set_visible(False)
    td = d.transAxes.inverted()
    for i, (k, lab) in enumerate(grp):
        r = dem.loc[k]
        yf = td.transform(df_.transData.transform((0, i)))[1]
        d.annotate(lab, xy=(0, yf), xycoords=d.transAxes, xytext=(0, 5), textcoords="offset points", va="center",
                   fontsize=TIER[2], color=INK)
        d.annotate(f"{int(r.n_settings)} settings, {thousands(r.n_comparisons)} comparisons; "
                   f"{r.types_tested_per_setting_median:.0f} type(s)/setting",
                   xy=(0, yf), xycoords=d.transAxes, xytext=(0, -6), textcoords="offset points", va="center",
                   fontsize=TIER[2], color=NOTE)
        df_.plot([r.fpr_pooled_q1, r.fpr_pooled_q3], [i, i], color=COL["pooled"], lw=1.4, zorder=2)
        for col, c_ in (("fpr_pooled_median", COL["pooled"]), ("fpr_donor_median", COL["donor"]),
                        ("fpr_qb_wald_median", COL["qb"])):
            df_.scatter([r[col]], [i], s=26, color=c_, lw=0, zorder=3, clip_on=False)
        if r.fpr_pooled_median == 0 and r.fpr_donor_median == 0:
            df_.text(0.07, i, "all three tests: 0.000", ha="left", va="center", fontsize=TIER[2], color=INK)
        else:
            df_.text(r.fpr_pooled_q1 - 0.03, i, f"{r.fpr_pooled_median:.3f}", ha="right", va="center",
                     fontsize=TIER[2], color=COL["pooled"])
            df_.text(max(r.fpr_donor_median, r.fpr_qb_wald_median) + 0.03, i, f"donor {r.fpr_donor_median:.3f}",
                     ha="left", va="center", fontsize=TIER[2], color=COL["donor"])
    df_.set_xlim(0, 1); df_.set_xticks([0, 0.25, 0.5, 0.75, 1]); df_.set_xticklabels(["0", "0.25", "0.50", "0.75", "1"])
    df_.axvline(0.05, color=NOTE, ls=(0, (4, 2.5)), lw=0.8, zorder=0)
    df_.set_xlabel("Median FPR (pooled: line = IQR)")
    d.set_title("The dementia exception is carried by single-type settings")

    layout(fig, AX, "ABCD", rows=[["A", "B"], ["C"], ["D"]], gap_mm=6.0)
    return fig, AX


PANELS = {
    "A": dict(sources=["results/tables/revision/benchmark_B4_ties.csv"],
              columns=["mwu_path", "n_sig_donor_submitted", "n_sig_donor_tieaware", "n_significance_calls_changed",
                       "fpr_donor_median_submitted", "fpr_donor_median_tieaware",
                       "share_not_upheld_restricted_submitted", "share_not_upheld_restricted_tieaware"],
              filters="all three rows (exact, normal, all)"),
    "B": dict(sources=["results/tables/revision/benchmark_B4_weighting.csv"],
              columns=["weighting", "n_units", "fpr_pooled_median", "fpr_donor_median", "fpr_qb_wald_median",
                       "share_not_upheld_restricted"],
              filters="all three rows"),
    "C": dict(sources=["results/tables/revision/benchmark_B4_donor_reuse.csv"],
              columns=["metric", "value"],
              filters="metrics settings_sharing_their_control_arm_with_another_setting, settings_with_a_donor_in_both_"
                      "arms, settings_with_no_primary_cells, settings_all_cells_primary (each / analysed_settings); "
                      "donors_in_more_than_one_setting / distinct_donors_dataset_level; persons_in_more_than_one_"
                      "dataset / distinct_persons_collection_level; percentages = trivial ratios of stored counts"),
    "D": dict(sources=["results/tables/revision/benchmark_B5_dementia_split.csv"],
              columns=["group", "n_settings", "n_comparisons", "types_tested_per_setting_median", "fpr_pooled_median",
                       "fpr_pooled_q1", "fpr_pooled_q3", "fpr_donor_median", "fpr_qb_wald_median"],
              filters="all three rows"),
}

if __name__ == "__main__":
    run(render, NAME, PANELS)
