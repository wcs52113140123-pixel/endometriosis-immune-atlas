"""Figure 1 - calibration benchmark (CZ CELLxGENE Census 2025-11-08).

A  permutation false-positive rate per comparison by the smaller arm's donor count, three
   tests (pooled-cell chi-square, donor-level Mann-Whitney, donor-level quasi-binomial GLM,
   Wald); all 6,111 pre-specified comparisons, including the 161 single-type comparisons
   whose FPR is 0 by construction. Boxes: quartiles; whiskers: 5th-95th percentiles.
B  share of pooled-significant results not upheld at donor level, restricted to settings
   where the donor-level test can reach 0.05 (benchmark_figdata_not_upheld.csv).
C  the five subsets of benchmark_B4_reuse_sensitivity.csv.
D  median pooled-cell vs donor-level FPR per disease with >= 20 comparisons, sorted;
   dementia with and without its single-type settings.

Run from the repository root:  python scripts/revision/figures/build_Figure1.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (COL, INK, NOTE, TIER, add_axes_in, align_row_frames, layout,  # noqa: E402
                     nominal_line, plt, read, run, thousands)
import numpy as np  # noqa: E402

NAME = "Figure1"
STRATA = ["3", "4", "5-9", ">=10"]
STRLAB = {"3": "3", "4": "4", "5-9": "5–9", ">=10": "≥10", "all": "All"}
TESTS = [("pooled", COL["pooled"], "Pooled-cell χ²"),
         ("donor", COL["donor"], "Donor-level Mann–Whitney"),
         ("qb_wald", COL["qb"], "Donor-level quasi-binomial GLM (Wald)")]

fl = read("benchmark_figdata_fpr_long.csv")
nu = read("benchmark_figdata_not_upheld.csv")
rs = read("benchmark_B4_reuse_sensitivity.csv")
bd = read("benchmark_figdata_by_disease.csv")
dsplit = read("benchmark_B5_dementia_split.csv")

# ---- checks on the rows used (fail loudly if a table changed) ----
assert len(fl) == 4 * 6111 and fl.groupby("test").size().eq(6111).all()
n_single = int(fl[(fl.test == "pooled") & fl.degenerate_single_type].shape[0])
assert n_single == 161
nu = nu.set_index("stratum")
ov = nu.loc["all"]
assert (int(ov.n_pooled_sig_not_upheld_donor_restricted), int(ov.n_pooled_sig_restricted)) == (3425, 5034)
assert round(ov.share_not_upheld_donor_restricted * 100, 1) == 68.0
g10 = nu.loc[">=10"]
assert (int(g10.n_pooled_sig_not_upheld_donor_restricted), int(g10.n_pooled_sig_restricted)) == (1363, 2218)
assert round(g10.share_not_upheld_donor_restricted * 100, 2) == 61.45
assert len(rs) == 5
d20 = bd[bd.n_comparisons >= 20].copy()
dem_multi = dsplit.set_index("group").loc["dementia: multi-type settings"]
dem_all = bd.set_index("disease").loc["dementia"]


def _box(ax, data, pos, color, width):
    bp = ax.boxplot(data, positions=pos, widths=width, whis=(5, 95), showfliers=False,
                    patch_artist=True, manage_ticks=False,
                    medianprops=dict(color="white", lw=1.3),
                    boxprops=dict(facecolor=color, edgecolor=color, lw=0.8),
                    whiskerprops=dict(color=color, lw=0.9), capprops=dict(color=color, lw=0.9))
    return bp


def render(w_in):
    H = 9.0
    fig = plt.figure(figsize=(w_in, H))
    AX = {}
    # ---------------- row 1: A (box plots, square-root axis) + B ----------------
    y1, h1 = 6.2, 1.95
    AX["A"] = add_axes_in(fig, 0.085, y1, 0.47, h1, H)
    AX["B"] = add_axes_in(fig, 0.69, y1, 0.295, h1, H)
    a = AX["A"]
    a.set_yscale("function", functions=(np.sqrt, np.square))
    xs = np.arange(len(STRATA)) * 1.0
    off = {"pooled": -0.25, "donor": 0.0, "qb_wald": 0.25}
    for t, c, _ in TESTS:
        data = [fl[(fl.stratum == s) & (fl.test == t)].fpr.values for s in STRATA]
        _box(a, data, xs + off[t], c, 0.2)
    for i, s in enumerate(STRATA):
        med = float(np.median(fl[(fl.stratum == s) & (fl.test == "pooled")].fpr.values))
        a.text(xs[i] - 0.25, 1.045, f"{med:.2f}", ha="center", va="bottom", fontsize=TIER[2], color=COL["pooled"])
    nn = fl[fl.test == "pooled"].groupby("stratum").size()
    a.set_xticks(xs); a.set_xticklabels([f"{STRLAB[s]}\nn = {thousands(nn[s])}" for s in STRATA])
    a.set_xlim(-0.55, len(STRATA) - 0.45)
    a.set_xlabel("Donors in the smaller arm (n = comparisons)")
    a.set_ylim(0, 1.16)
    yt = [0, 0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 1.0]
    a.set_yticks(yt); a.set_yticklabels(["0", "0.01", "0.05", "0.10", "0.25", "0.50", "0.75", "1.00"])
    a.set_ylabel("False-positive rate (√ scale)")
    nominal_line(a, 0.05)
    a.set_title("Permuted-label false-positive rate by cohort size")
    handles = [plt.Rectangle((0, 0), 1, 1, fc=c, ec=c) for _, c, _ in TESTS]
    handles.append(plt.Line2D([], [], color=NOTE, ls=(0, (4, 2.5)), lw=0.8))
    a.legend(handles, [l for *_, l in TESTS] + ["Nominal 0.05"], loc="upper left",
             bbox_to_anchor=(0.0, -0.40), ncol=2, fontsize=TIER[1], handlelength=1.1, handletextpad=0.4,
             columnspacing=1.2, labelspacing=0.3, borderaxespad=0)
    a.text(0.0, -0.62, f"Includes {n_single} single-type comparisons (FPR = 0 by construction).\n"
           "Box: quartiles and median; whiskers: 5th–95th percentiles.",
           transform=a.transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE)

    b = AX["B"]
    cats = STRATA + ["all"]
    yb = np.array([0, 1, 2, 3, 4.4])
    for i, s in enumerate(cats):
        r = nu.loc[s]
        k, n = int(r.n_pooled_sig_not_upheld_donor_restricted), int(r.n_pooled_sig_restricted)
        pct = r.share_not_upheld_donor_restricted * 100
        b.barh(yb[i], pct, height=0.62, color=COL["pooled"], ec=INK if s == "all" else COL["pooled"],
               lw=0.9 if s == "all" else 0.6, zorder=2)
        ptxt = f"{pct:.1f}%"          # one decimal throughout, as in the text (61.5%, not 61.45%)
        b.text(pct + 3, yb[i], f"{ptxt}\n{thousands(k)}/{thousands(n)}", ha="left", va="center",
               fontsize=TIER[2], color=INK, linespacing=1.0)
    b.set_yticks(yb); b.set_yticklabels([STRLAB[s] for s in cats])
    b.set_ylim(4.95, -0.55)
    b.set_xlim(0, 140); b.set_xticks([0, 25, 50, 75, 100])
    b.spines["bottom"].set_bounds(0, 100)
    b.set_xlabel("Not upheld at donor level (%)")
    b.set_ylabel("Donors in the smaller arm")
    b.set_title("Pooled-cell hits not upheld")
    b.text(-0.30, -0.22, "Settings where the donor-level test can\nreach P ≤ 0.05 (excludes 3 v 3, 3 v 4)",
           transform=b.transAxes, ha="left", va="top", fontsize=TIER[2], color=NOTE)

    # ---------------- row 2: C (frameless container: row labels + two child axes) ----------------
    y2, h2 = 3.0, 1.9
    AX["C"] = add_axes_in(fig, 0.085, y2, 0.90, h2, H)
    c = AX["C"]
    c.set_xlim(0, 1); c.set_ylim(0, 1)
    for s in c.spines.values():
        s.set_visible(False)
    c.set_xticks([]); c.set_yticks([])
    c.set_title("Robust to the benchmark's construction defects")
    cf = c.inset_axes([0.355, 0.0, 0.345, 0.86])
    cu = c.inset_axes([0.765, 0.0, 0.235, 0.86])
    rows = [("reference: all 523 analysed settings", "All analysed settings (reference)", "pre-specified"),
            ("excluding single-type settings", "Excluding single-type settings", "post hoc"),
            ("only settings whose cells are all primary (no cell duplicated in another Census dataset)",
             "Primary cells only (no duplicated cells)", "post hoc"),
            ("only settings with no donor in both arms", "No donor in both arms", "post hoc"),
            ("all three restrictions", "All three restrictions", "post hoc")]
    R = rs.set_index("subset")
    ny = len(rows)
    yy = np.arange(ny)[::-1].astype(float)
    for ax_ in (cf, cu):
        ax_.set_ylim(-0.55, ny - 0.45); ax_.set_yticks([])
        ax_.spines["left"].set_visible(False)
    for i, (key, lab1, tag) in enumerate(rows):
        r = R.loc[key]
        y = yy[i]
        yf = c.transAxes.inverted().transform(cf.transData.transform((0, y)))[1]
        c.annotate(lab1, xy=(0.0, yf), xycoords=c.transAxes, xytext=(0, 5.5), textcoords="offset points",
                   ha="left", va="center", fontsize=TIER[2], color=INK)
        c.annotate(f"{thousands(r.n_settings)} settings · {tag}", xy=(0.0, yf), xycoords=c.transAxes,
                   xytext=(0, -5.5), textcoords="offset points", ha="left", va="center", fontsize=TIER[2],
                   color=NOTE, style="italic" if tag == "post hoc" else "normal")
        cf.scatter([r.fpr_pooled_median], [y], s=28, color=COL["pooled"], zorder=3, lw=0)
        cf.scatter([r.fpr_donor_median], [y], s=28, color=COL["donor"], zorder=3, lw=0)
        cf.text(r.fpr_pooled_median - 0.035, y, f"{r.fpr_pooled_median:.3f}", ha="right", va="center",
                fontsize=TIER[2], color=COL["pooled"])
        cf.text(r.fpr_donor_median + 0.035, y, f"{r.fpr_donor_median:.3f}", ha="left", va="center",
                fontsize=TIER[2], color=COL["donor"])
        pct = r.share_not_upheld_donor_restricted * 100
        k, n = int(r.n_pooled_sig_not_upheld_donor_restricted), int(r.n_pooled_sig_restricted)
        cu.barh(y, pct, height=0.55, color=COL["pooled"], lw=0)
        cu.text(pct - 2, y, f"{pct:.1f}%", ha="right", va="center", fontsize=TIER[2], color=INK)
        cu.text(pct + 2, y, f"{thousands(k)}/{thousands(n)}", ha="left", va="center", fontsize=TIER[2],
                color=INK)
    cf.set_xlim(0, 1); cf.set_xticks([0, 0.05, 0.25, 0.5, 0.75, 1.0])
    cf.set_xticklabels(["0", "", "0.25", "0.50", "0.75", "1.00"])
    cf.axvline(0.05, color=NOTE, ls=(0, (4, 2.5)), lw=0.8, zorder=0)
    cf.set_xlabel("Median false-positive rate")
    cf.scatter([], [], s=28, color=COL["pooled"], label="Pooled-cell χ²")
    cf.scatter([], [], s=28, color=COL["donor"], label="Donor-level Mann–Whitney")
    cf.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=TIER[1], handletextpad=0.1,
              columnspacing=1.0, borderaxespad=0.1)
    cu.set_xlim(0, 160); cu.set_xticks([0, 50, 100]); cu.spines["bottom"].set_bounds(0, 100)
    cu.set_xlabel("Not upheld (%)")

    # ---------------- row 3: D ----------------
    y3, h3 = 0.55, 1.6
    AX["D"] = add_axes_in(fig, 0.085, y3, 0.90, h3, H)
    d = AX["D"]
    rows_d = [(r.disease, r.fpr_pooled_median, r.fpr_donor_median, "all") for r in d20.itertuples()]
    rows_d.append(("dementia", float(dem_multi.fpr_pooled_median), float(dem_multi.fpr_donor_median), "multi"))
    rows_d.sort(key=lambda t: t[1])
    xd = np.arange(1, len(rows_d) + 1)
    for x, (dis, pp, dd, kind) in zip(xd, rows_d):
        hi = dis == "dementia"
        mk = "D" if kind == "multi" else "o"
        d.scatter([x], [pp], s=30 if hi else 11, marker=mk, color=COL["pooled"],
                  ec=INK if hi else "none", lw=0.8 if hi else 0, zorder=3)
        d.scatter([x], [dd], s=30 if hi else 11, marker=mk, color=COL["donor"],
                  ec=INK if hi else "none", lw=0.8 if hi else 0, zorder=3)
    nominal_line(d, 0.05)
    d.set_xlim(0, len(rows_d) + 1); d.set_ylim(0, 1.13)
    d.set_yticks([0, 0.25, 0.5, 0.75, 1.0]); d.set_yticklabels(["0", "0.25", "0.50", "0.75", "1.00"])
    d.set_xticks([1, 20, 40, 60, 80])
    d.set_ylabel("Median FPR")
    d.set_xlabel(f"{len(d20)} diseases with ≥ 20 comparisons, ranked by median pooled-cell FPR")
    d.set_title("Inflation in every disease; the dementia exception is a single-type artefact")
    xa = [x for x, r in zip(xd, rows_d) if r[0] == "dementia" and r[3] == "all"][0]
    xm = [x for x, r in zip(xd, rows_d) if r[0] == "dementia" and r[3] == "multi"][0]
    d.annotate(f"dementia, all {int(dem_all.n_comparisons)} comparisons ({int(dem_all.n_single_type_comparisons)} "
               f"single-type):\npooled {dem_all.fpr_pooled_median:.3f}, donor {dem_all.fpr_donor_median:.3f}",
               xy=(xa, dem_all.fpr_pooled_median), xytext=(xa + 3, 0.30), fontsize=TIER[2], color=INK,
               ha="left", va="center", arrowprops=dict(arrowstyle="-", lw=0.6, color=NOTE, shrinkA=1, shrinkB=3))
    d.annotate(f"dementia, multi-type settings only ({int(dem_multi.n_comparisons)} comparisons):\n"
               f"pooled {dem_multi.fpr_pooled_median:.3f}, donor {dem_multi.fpr_donor_median:.3f}",
               xy=(xm, dem_multi.fpr_pooled_median), xytext=(xm + 6, 1.12), fontsize=TIER[2], color=INK,
               ha="left", va="top", arrowprops=dict(arrowstyle="-", lw=0.6, color=NOTE, shrinkA=1, shrinkB=3))
    d.scatter([], [], s=11, color=COL["pooled"], label="Pooled-cell χ²")
    d.scatter([], [], s=11, color=COL["donor"], label="Donor-level Mann–Whitney")
    d.scatter([], [], s=30, marker="D", color="white", ec=INK, lw=0.8, label="dementia, multi-type only")
    d.legend(loc="lower right", bbox_to_anchor=(1.0, 0.13), ncol=1, fontsize=TIER[1], handletextpad=0.2,
             labelspacing=0.25, borderaxespad=0)

    align_row_frames(fig, [AX["A"], AX["B"]])
    layout(fig, AX, "ABCD", rows=[["A", "B"], ["C"], ["D"]], gap_mm=5.0)
    return fig, AX


PANELS = {
    "A": dict(sources=["results/tables/revision/benchmark_figdata_fpr_long.csv"],
              columns=["stratum", "test", "fpr", "degenerate_single_type"],
              filters="all 6,111 comparisons per test; tests pooled, donor, qb_wald (qb_F not shown); "
                      "box = quartiles and median, whiskers = 5th-95th percentiles, no outlier points; "
                      "one y axis on a square-root scale, 0-1.16 (all three tests on the same axis); labels above the pooled-cell boxes = their medians"),
    "B": dict(sources=["results/tables/revision/benchmark_figdata_not_upheld.csv"],
              columns=["stratum", "n_pooled_sig_restricted", "n_pooled_sig_not_upheld_donor_restricted",
                       "share_not_upheld_donor_restricted"],
              filters="rows stratum in {3, 4, 5-9, >=10, all}; restricted columns only (settings where the "
                      "donor-level test can reach 0.05); the >=10 bar is printed to two decimals (61.45%) as "
                      "specified, the others to one decimal"),
    "C": dict(sources=["results/tables/revision/benchmark_B4_reuse_sensitivity.csv"],
              columns=["subset", "n_settings", "fpr_pooled_median", "fpr_donor_median",
                       "share_not_upheld_donor_restricted"],
              filters="all five rows; the reference row reproduces the pre-specified B1 values and is labelled "
                      "'reference' / 'pre-specified'; the other four are labelled post hoc (the CSV flags every row "
                      "post_hoc = True because the table itself was added after B4)"),
    "D": dict(sources=["results/tables/revision/benchmark_figdata_by_disease.csv",
                       "results/tables/revision/benchmark_B5_dementia_split.csv"],
              columns=["disease", "n_comparisons", "n_single_type_comparisons", "fpr_pooled_median",
                       "fpr_donor_median"],
              filters="diseases with n_comparisons >= 20 (85, all comparisons each); plus the row "
                      "'dementia: multi-type settings' of benchmark_B5_dementia_split.csv as a second dementia "
                      "entry (diamond); entries sorted by median pooled-cell FPR"),
}

if __name__ == "__main__":
    run(render, NAME, PANELS)
