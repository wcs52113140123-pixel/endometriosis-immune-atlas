#!/usr/bin/env python
"""R5_benchmark_figure.py - draft of the revised supplementary calibration figure (plan section 6).

Reads only the figure-data tables written by scripts/revision/R5_benchmark_revision.py:
  results/tables/revision/benchmark_figdata_fpr_long.csv     panels a, b
  results/tables/revision/benchmark_figdata_not_upheld.csv   panel c
  results/tables/revision/benchmark_figdata_by_disease.csv   panel d
and writes results/figures/revision/FigS_benchmark_calibration_revised.{pdf,png,tif}.

  a  permutation false-positive rate (FPR) of the three tests by the size of the smaller arm
  b  the same for the donor-level Mann-Whitney and the quasi-binomial GLM, y axis 0-0.30
  c  share of pooled-significant results not upheld at donor level, all settings versus only
     settings in which the two-sided exact Mann-Whitney test can reach P <= 0.05
  d  median pooled FPR of the 12 diseases with >= 100 comparisons, with and without the
     comparisons from settings that contain a single testable cell type

Run from the repository root:  python scripts/revision/R5_benchmark_figure.py
"""
import os
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

TAB = "results/tables/revision"
OUT = "results/figures/revision"
STRATA = ["3", "4", "5-9", ">=10"]
SLAB = {"3": "3", "4": "4", "5-9": "5\u20139", ">=10": "\u226510"}
COL = {"pooled": "#D55E00", "donor": "#0072B2", "qb_wald": "#009E73"}
NAME = {"pooled": "pooled-cell chi-square", "donor": "donor-level Mann\u2013Whitney",
        "qb_wald": "quasi-binomial GLM (Wald)"}
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
                     "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
                     "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "pdf.fonttype": 42, "ps.fonttype": 42})


def letter(ax, s):
    ax.text(-0.14, 1.06, s, transform=ax.transAxes, fontsize=10, fontweight="bold",
            va="bottom", ha="left")


def boxes(ax, fl, tests, ylim):
    width = 0.8 / len(tests)
    for j, t in enumerate(tests):
        data = [fl[(fl.stratum == s) & (fl.test == t)].fpr.values for s in STRATA]
        pos = np.arange(len(STRATA)) + (j - (len(tests) - 1) / 2) * width
        bp = ax.boxplot(data, positions=pos, widths=width * 0.85, patch_artist=True,
                        showfliers=False, whis=(5, 95), medianprops={"color": "black", "lw": 0.9},
                        whiskerprops={"lw": 0.6}, capprops={"lw": 0.6}, boxprops={"lw": 0.6})
        for b in bp["boxes"]:
            b.set_facecolor(COL[t])
            b.set_alpha(0.85)
    ax.axhline(0.05, ls="--", lw=0.7, color="0.3", zorder=0)
    ax.set_xticks(range(len(STRATA)))
    n = [int(((fl.stratum == s) & (fl.test == tests[0])).sum()) for s in STRATA]
    ax.set_xticklabels([f"{SLAB[s]}\nn={k:,}" for s, k in zip(STRATA, n)])
    ax.set_xlabel("Donors in the smaller arm")
    ax.set_ylim(*ylim)
    ax.set_xlim(-0.5, len(STRATA) - 0.5)


def main():
    os.makedirs(OUT, exist_ok=True)
    fl = pd.read_csv(f"{TAB}/benchmark_figdata_fpr_long.csv")
    nu = pd.read_csv(f"{TAB}/benchmark_figdata_not_upheld.csv")
    bd = pd.read_csv(f"{TAB}/benchmark_figdata_by_disease.csv")

    fig = plt.figure(figsize=(7.1, 5.9))
    top = fig.add_gridspec(1, 2, left=0.09, right=0.985, top=0.87, bottom=0.57, wspace=0.30)
    bot = fig.add_gridspec(1, 2, left=0.09, right=0.985, top=0.44, bottom=0.10, wspace=0.72,
                           width_ratios=[1.0, 0.95])
    ax_a, ax_b = fig.add_subplot(top[0, 0]), fig.add_subplot(top[0, 1])
    ax_c, ax_d = fig.add_subplot(bot[0, 0]), fig.add_subplot(bot[0, 1])

    # figure-level key for the three tests and the nominal level (panels a, b)
    handles = [plt.Rectangle((0, 0), 1, 1, fc=COL[t], alpha=0.85) for t in COL]
    handles.append(plt.Line2D([], [], ls="--", lw=0.7, color="0.3"))
    fig.legend(handles, [NAME[t] for t in COL] + ["nominal 0.05"], frameon=False,
               loc="upper center", bbox_to_anchor=(0.53, 0.995), ncol=4, handlelength=1.4,
               columnspacing=1.4)

    # a: all three tests, full range
    boxes(ax_a, fl, ["pooled", "donor", "qb_wald"], (-0.02, 1.02))
    ax_a.set_ylabel("False-positive rate\n(1,000 permutations per setting)")
    ax_a.set_title("Pooled-cell test fails at every cohort size", loc="left")
    letter(ax_a, "a")

    # b: the two donor-unit tests, zoomed
    boxes(ax_b, fl, ["donor", "qb_wald"], (-0.005, 0.30))
    ax_b.set_ylabel("False-positive rate")
    ax_b.set_title("Donor-level test near 0.05; quasi-binomial above", loc="left")
    letter(ax_b, "b")

    # c: share not upheld, all settings vs settings where the donor test can reach 0.05
    rows = STRATA + ["all"]
    sub = nu.set_index("stratum").loc[rows]
    x = np.arange(len(rows))
    ax_c.plot(x, 100 * sub.share_not_upheld_donor_unrestricted, "o", mfc="white",
              mec="0.25", ms=5, mew=0.8, label="all settings", zorder=3)
    ax_c.plot(x, 100 * sub.share_not_upheld_donor_restricted, "o", color=COL["donor"],
              ms=4, label="settings where the donor-level test\ncan reach P \u2264 0.05", zorder=4)
    for xi, (r, v) in enumerate(zip(rows, 100 * sub.share_not_upheld_donor_restricted)):
        last = xi == len(rows) - 1
        ax_c.text(xi + (-0.18 if last else 0.16), v, f"{v:.0f}%", fontsize=6, va="center",
                  ha="right" if last else "left", color=COL["donor"])
    ax_c.set_xticks(x)
    ax_c.set_xticklabels([f"{SLAB.get(r, 'all')}\nn={int(k):,}" for r, k in
                          zip(rows, sub.n_pooled_sig)])
    ax_c.set_xlabel("Donors in the smaller arm")
    ax_c.set_ylabel("Not upheld at donor level (%)\nof n pooled-significant results")
    ax_c.set_ylim(50, 100)
    ax_c.set_xlim(-0.5, len(rows) - 0.5)
    ax_c.axvline(len(STRATA) - 0.5, color="0.8", lw=0.6)
    ax_c.set_title("Most pooled-cell findings fail at donor level", loc="left")
    ax_c.legend(frameon=False, loc="upper right", handletextpad=0.3, borderaxespad=0.1)
    letter(ax_c, "c")

    # d: by disease, with and without single-type comparisons
    b = bd[bd.n_comparisons >= 100].sort_values("fpr_pooled_median_excl_single_type")
    y = np.arange(len(b))
    for yi, (_, r) in enumerate(b.iterrows()):
        ax_d.plot([r.fpr_pooled_median, r.fpr_pooled_median_excl_single_type], [yi, yi],
                  color="0.75", lw=0.8, zorder=1)
    ax_d.plot(b.fpr_pooled_median, y, "o", mfc="white", mec=COL["pooled"], ms=4.5, mew=0.8,
              label="all comparisons", zorder=3)
    ax_d.plot(b.fpr_pooled_median_excl_single_type, y, "o", color=COL["pooled"], ms=3.5,
              label="single-cell-type\nsettings removed", zorder=4)
    ax_d.axvline(0.05, ls="--", lw=0.7, color="0.3", zorder=0)
    labels = [textwrap.fill(f"{d} ({int(n)})", 30) for d, n in zip(b.disease, b.n_comparisons)]
    ax_d.set_yticks(y)
    ax_d.set_yticklabels(labels)
    ax_d.set_xlim(-0.02, 1.0)
    ax_d.set_ylim(-0.7, len(b) - 0.3)
    ax_d.set_xlabel("Median false-positive rate,\npooled-cell test")
    ax_d.set_title("Dementia exception: one-cell-type subsets", loc="left")
    ax_d.legend(frameon=False, loc="center left", bbox_to_anchor=(0.08, 0.42),
                handletextpad=0.3, borderaxespad=0.1)
    # panel letter d sits above the left edge of its (long) disease labels
    rend = fig.canvas.get_renderer()
    x0 = min(t.get_window_extent(rend).x0 for t in ax_d.get_yticklabels())
    x0_fig = fig.transFigure.inverted().transform((x0, 0))[0]
    y_c = fig.transFigure.inverted().transform(
        ax_c.transAxes.transform((0, 1.06)))[1]
    fig.text(x0_fig, y_c, "d", fontsize=10, fontweight="bold", va="bottom", ha="left")

    base = f"{OUT}/FigS_benchmark_calibration_revised"
    fig.savefig(base + ".pdf")
    fig.savefig(base + ".png", dpi=300)
    fig.savefig(base + ".tif", dpi=300, pil_kwargs={"compression": "tiff_lzw"})
    return fig


if __name__ == "__main__":
    main()
