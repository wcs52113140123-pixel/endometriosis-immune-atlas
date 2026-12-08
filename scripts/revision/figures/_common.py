"""Shared style, palette, input, layout and export helpers for the revision figures.

Every build_<name>.py in this folder imports this module. Run any of them from the
repository root, e.g.  python scripts/revision/figures/build_Figure1.py

Rules enforced here (journal rules, measured on the rendered output, never eyeballed):
  * final width <= 180 mm, height <= 247 mm, smallest text >= 8 pt, no real text
    overlaps -- measured with scripts/fit_width.py (fit_width, measure, check,
    real_overlaps); the canvas is shrunk until the tight-cropped width fits, the
    output is never scaled;
  * each panel's bold letter and its title sit on one left-aligned line
    (scripts/figure_layout.py title_block) and rows are spaced from rendered ink
    (figure_layout.space_rows);
  * PDF with embedded TrueType fonts, TIFF 600 dpi RGB (no alpha, LZW) and PNG 300 dpi.

apply_figure_style() mirrors the rcParams of the `figure-style` skill's
apply_figure_style(frame="open", sizes=TIER) so the scripts run without the skill;
the type ladder TIER = (11, 10, 9) is the one of scripts/build_fig*_print.py.

Inputs are read only from the repository (results/tables/revision, data/interim,
docs/revision). No statistic is computed here; the build scripts only take trivial
summaries (medians, quartiles for box plots, counts) of the stored tables.
"""

import hashlib
import io
import json
import math
import re
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib as mpl  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPO = Path(__file__).resolve().parents[3]
TAB = REPO / "results" / "tables" / "revision"
OUT = REPO / "results" / "figures" / "revision" / "final"
META = OUT / "meta"
sys.path.insert(0, str(REPO / "scripts"))
from fit_width import (MIN_PT, PAGE_H_MM, WIDTH_MM, check, fit_width,  # noqa: E402,F401
                       measure, real_overlaps)
from figure_layout import space_rows, title_block  # noqa: E402,F401

TIER = (11.0, 10.0, 9.0)          # titles/axis labels, legend/annotation, ticks
LETTER_PT = 11.0
FONT = "Liberation Sans"           # metric-compatible with Arial (the submitted figures' font)
TARGET_MM = 179.5                  # fit_width accepts target + 0.5 mm, so the cap is 180.0 mm

# ---- colour = meaning, identical in every figure -------------------------------
COL = {
    "control": "#7BA7C7",          # endometrium of women without endometriosis
    "eutopic": "#C0392B",          # eutopic endometrium / endometriosis
    "lesion": "#7D3C98",           # lesion (peritoneal/deep, endometrioma, ovarian surface)
    "pooled": "#E67E22",           # pooled-cell test
    "donor": "#1F4E79",            # donor-level test
    "qb": "#7F8C8D",               # quasi-binomial GLM
}
INK = "#1A1A1A"                    # neutral ink for lines/markers that carry no category
NOTE = "#4A4A4A"                   # annotation text
LIGHT = "#D5D8DC"                  # neutral fill (backgrounds, null distributions)
# eight lineages and six cohorts: chosen so that every colour is >= 13 CIEDE2000
# units from the six reserved colours above and the members of its own palette
LIN = {"Stromal_Fib": "#E0CFA0", "Epithelial": "#3C9A5F", "T_NK": "#17706B",
       "Myeloid": "#C9A227", "Endothelial": "#B07A93", "SmoothMuscle": "#8F8A4E",
       "B_Plasma": "#7B5413", "Mast": "#222222"}
LINLAB = {"Stromal_Fib": "Stromal / fibroblast", "Epithelial": "Epithelial", "T_NK": "T / NK",
          "Myeloid": "Myeloid", "Endothelial": "Endothelial", "SmoothMuscle": "Smooth muscle",
          "B_Plasma": "B / plasma", "Mast": "Mast"}
COH = {"GSE179640": "#A8C545", "GSE203191": "#E0609E", "GSE213216": "#2DB6C8",
       "GSE214411": "#F2C94C", "GSE247695": "#3B3B3B", "GSE266265": "#9C6B4E"}
COHORTS = list(COH)
STATES10 = ["B", "CD4T", "CD8T", "Macrophage", "Mast", "Mono", "NK", "Plasma", "Treg", "pDC"]
STATELAB = {"B": "B", "CD4T": "CD4 T", "CD8T": "CD8 T", "Macrophage": "Macrophage", "Mast": "Mast",
            "Mono": "Monocyte", "NK": "NK", "Plasma": "Plasma", "Treg": "Treg", "pDC": "pDC",
            "cDC": "cDC"}

# Addendum B wording: the immune track's 'conditional' set is the primary analysis
SET_PRIMARY = "primary (N5-N7 included)"
SET_SENS = "sensitivity (N5-N7 excluded)"
SET_LABEL = {"conditional": SET_PRIMARY, "primary": SET_SENS}
SET_FIG = {"conditional": "Primary (N5–N7 included)", "primary": "Sensitivity (N5–N7 excluded)"}


def apply_figure_style(sizes=TIER, font=FONT):
    """rcParams of the figure-style skill (frame='open'), with this figure set's font."""
    base, secondary, tick = sizes
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": [font, "DejaVu Sans"],
        "font.size": base, "axes.labelsize": base, "axes.titlesize": base,
        "legend.fontsize": secondary, "xtick.labelsize": tick, "ytick.labelsize": tick,
        "axes.linewidth": 0.6, "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 3, "ytick.major.size": 3, "xtick.minor.size": 1.8,
        "ytick.minor.size": 1.8, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.spines.left": True, "axes.spines.bottom": True, "axes.grid": False,
        "legend.frameon": False, "figure.dpi": 100, "savefig.dpi": 300,
        "savefig.bbox": "tight", "axes.titleweight": "normal", "axes.titlelocation": "left",
        "axes.labelweight": "normal", "lines.linewidth": 1.2, "patch.linewidth": 0.6,
        "pdf.fonttype": 42, "ps.fonttype": 42, "axes.unicode_minus": True,
        "mathtext.fontset": "custom", "mathtext.rm": font, "mathtext.it": font + ":italic",
        "mathtext.bf": font + ":bold", "axes.labelcolor": INK, "text.color": INK,
        "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": INK,
        "svg.fonttype": "none", "image.interpolation": "nearest",
    })


# ---- inputs ----------------------------------------------------------------------
_READ = []


def read(name, base=TAB, **kw):
    """Read a repository table; every file read is recorded for the provenance."""
    p = (base / name).resolve()
    assert REPO in p.parents, f"{p} is outside the repository"
    _READ.append(str(p.relative_to(REPO)))
    if p.suffix == ".json":
        return json.loads(p.read_text())
    return pd.read_csv(p, **kw)


def files_read():
    return sorted(set(_READ))


# ---- number formatting -------------------------------------------------------------
def fmt_p(p, exact=False):
    """P values as decimals (no superscripts, so no glyph falls below 8 pt).

    exact=True prints an exact Wilcoxon P in full (0.0625, 0.4375); otherwise two
    significant digits (0.094, 0.0052, 0.000049); P >= 0.1 to two decimals."""
    if p is None or (isinstance(p, float) and math.isnan(p)):
        return "NA"
    if exact:
        return f"{p:.4f}".rstrip("0").rstrip(".") if p < 1 else "1"
    if p >= 0.995:
        return "1.0"
    if p >= 0.1:
        return f"{p:.2f}"
    d = -int(math.floor(math.log10(p))) + 1
    return f"{p:.{d}f}"


def fmt_or(x, nd=2):
    return f"{x:.{nd}f}"


def thousands(n):
    return f"{int(round(n)):,}"


def minus(s):
    """Typographic minus for a formatted number string."""
    return s.replace("-", "−")


# ---- geometry helpers --------------------------------------------------------------
def add_axes_in(fig, x0, y0_in, w, h_in, fig_h_in, **kw):
    """Axes with x in figure fraction and y/height in inches from the canvas bottom."""
    return fig.add_axes([x0, y0_in / fig_h_in, w, h_in / fig_h_in], **kw)


def align_row_frames(fig, axes_list):
    """Give a row of axes one common bottom and top (frames level)."""
    fig.canvas.draw()
    y0 = max(a.get_position().y0 for a in axes_list)
    y1 = min(a.get_position().y1 for a in axes_list)
    for a in axes_list:
        p = a.get_position()
        a.set_position([p.x0, y0, p.width, y1 - y0])
    fig.canvas.draw()


def letter_baselines(fig, AX, letters):
    """Put each bold panel letter on its title's text baseline.

    title_block() anchors the letter (va='baseline') at the bottom of the title's
    window extent, which matplotlib pads by the descent of 'lp' even when the title
    has no descender, so the letter sat about 2.5 pt below the title's baseline.
    The letter keeps title_block's x position; only y moves up by that descent."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    for k in letters:
        t = AX[k]._left_title
        if not t.get_text().strip():
            continue
        bb = t.get_window_extent(r)
        prop = t.get_fontproperties()
        d_lp = r.get_text_width_height_descent("lp", prop, ismath=False)[2]
        d_tx = r.get_text_width_height_descent(t.get_text(), prop, ismath=False)[2]
        base = bb.y0 + max(d_lp, d_tx)
        for ft in fig.texts:
            if ft.get_text() == k and ft.get_fontweight() in ("bold", 700):
                ft.set_y(inv.transform((0, base))[1])
    fig.canvas.draw()


def layout(fig, AX, letters, rows, pads=None, gap_mm=4.0):
    """The house layout pass: letter+title line, ink-based row spacing, letter+title again."""
    title_block(fig, AX, letters, pads=pads)
    gaps = space_rows(fig, AX, rows, gap_mm=gap_mm) if len(rows) > 1 else []
    title_block(fig, AX, letters, pads=pads)
    letter_baselines(fig, AX, letters)
    return gaps


def swarm(ax, y, marker_pt, max_halfwidth):
    """Deterministic beeswarm x-offsets (data units) for values y on an axes whose limits are set.

    Points are placed in order of value at the smallest offset (0, +d, -d, +2d, ...) that keeps
    them one marker diameter from every placed point; the band is capped at +-max_halfwidth."""
    fig = ax.figure
    bb = ax.get_position()
    w_in = bb.width * fig.get_size_inches()[0]
    h_in = bb.height * fig.get_size_inches()[1]
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    d_in = marker_pt / 72.0
    dx = d_in / w_in * abs(x1 - x0)
    dy = d_in / h_in * abs(y1 - y0)
    y = np.asarray(y, float)
    order = np.argsort(y, kind="stable")
    placed = []
    off = np.zeros(len(y))
    cands = [0.0] + [s * k * dx * 0.55 for k in range(1, 60) for s in (1, -1)]
    for i in order:
        for c in cands:
            if abs(c) > max_halfwidth:
                continue
            if all(((c - px) / dx) ** 2 + ((y[i] - py) / dy) ** 2 >= 1.0 for px, py in placed):
                off[i] = c
                break
        else:
            off[i] = 0.0
        placed.append((off[i], y[i]))
    return off


def nominal_line(ax, y=0.05, label=None, x=None, ha="left", va="bottom", color=NOTE, **kw):
    ax.axhline(y, color=color, ls=(0, (4, 2.5)), lw=0.8, zorder=1)
    if label:
        ax.text(x if x is not None else ax.get_xlim()[0], y, label, ha=ha, va=va,
                fontsize=TIER[2], color=color, **kw)


def strip_spines(ax):
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks([]); ax.set_yticks([])


# ---- audit -------------------------------------------------------------------------
def _offview_ticklabels(fig):
    """ids of tick labels whose tick lies outside the view limits (kept live, never drawn).

    Tick label Text objects carry no .axes in this matplotlib, so they are found through
    each axis' Tick objects rather than through the text."""
    ids = set()
    for ax in fig.axes:
        for axis, lim in ((ax.xaxis, ax.get_xlim()), (ax.yaxis, ax.get_ylim())):
            for tick in list(axis.majorTicks) + list(axis.minorTicks):
                loc = tick.get_loc()
                if loc is None or not (min(lim) - 1e-9 <= loc <= max(lim) + 1e-9):
                    ids.add(id(tick.label1)); ids.add(id(tick.label2))
    return ids


def drawn_texts(fig):
    off = _offview_ticklabels(fig)
    return [t for t in fig.findobj(mpl.text.Text)
            if t.get_text().strip() and t.get_visible() and id(t) not in off]


def rotated_overlaps(fig, tol=2):
    """Rotated text against every other text (real_overlaps skips rotated text).

    Only 90-degree rotations are checked: their axis-aligned box is the glyph box."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    allt = drawn_texts(fig)
    rot = [t for t in allt if abs(abs(t.get_rotation()) % 180 - 90) < 1e-6]
    out = []
    for a in rot:
        ba = a.get_window_extent(r)
        for b in allt:
            if b is a:
                continue
            bb = b.get_window_extent(r)
            if min(ba.x1, bb.x1) - max(ba.x0, bb.x0) > tol and min(ba.y1, bb.y1) - max(ba.y0, bb.y0) > tol:
                out.append((a.get_text()[:24], b.get_text()[:24]))
    seen = set(); uniq = []
    for p in out:
        k = tuple(sorted(p))
        if k not in seen:
            seen.add(k); uniq.append(p)
    return uniq


def outside_canvas(fig):
    """Drawn texts whose box leaves the tight-cropped output (would be clipped)."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    bb = fig.get_tightbbox(r)
    out = []
    for t in drawn_texts(fig):
        e = t.get_window_extent(r).transformed(fig.dpi_scale_trans.inverted())
        if e.x0 < bb.x0 - 1e-3 or e.x1 > bb.x1 + 1e-3 or e.y0 < bb.y0 - 1e-3 or e.y1 > bb.y1 + 1e-3:
            out.append(t.get_text()[:30])
    return out


def spread(ys, min_gap):
    """1-D label repel: keep order, push labels apart to at least min_gap, preserve the mean."""
    ys = np.asarray(ys, float)
    order = np.argsort(ys, kind="stable")
    v = ys[order].copy()
    for _ in range(200):
        moved = False
        for i in range(1, len(v)):
            if v[i] - v[i - 1] < min_gap - 1e-12:
                c = (v[i] + v[i - 1]) / 2
                v[i - 1], v[i] = c - min_gap / 2, c + min_gap / 2
                moved = True
        if not moved:
            break
    v += ys.mean() - v.mean()
    out = np.empty_like(v)
    out[order] = v
    return out


def min_font(fig):
    return min(t.get_fontsize() for t in drawn_texts(fig))


# ---- provenance capture --------------------------------------------------------------
def _txt(t):
    s = t.get_text().strip()
    return s if (s and t.get_visible()) else None


def panel_strings(fig, AX):
    """Every string drawn in each panel: title, labels, texts, legends, tick labels."""
    fig.canvas.draw()
    out = {}
    for key, ax in AX.items():
        if not hasattr(ax, "get_xticklabels"):
            continue
        L = key[0]
        d = out.setdefault(L, {"title": [], "labels": [], "texts": [], "legend": [], "xticks": [], "yticks": []})
        for slot in ("title", "_left_title", "_right_title"):
            t = getattr(ax, slot, None)
            if t is not None and _txt(t):
                d["title"].append(_txt(t))
        axes = [ax] + list(ax.child_axes)
        for a in axes:
            for lab in (a.xaxis.label, a.yaxis.label):
                if _txt(lab):
                    d["labels"].append(_txt(lab))
            for t in a.texts:
                if _txt(t):
                    d["texts"].append(_txt(t))
            lg = a.get_legend()
            if lg is not None:
                d["legend"] += [_txt(t) for t in lg.get_texts() if _txt(t)]
                if lg.get_title() is not None and _txt(lg.get_title()):
                    d["legend"].append(_txt(lg.get_title()))
            for axis, lim, k in ((a.xaxis, a.get_xlim(), "xticks"), (a.yaxis, a.get_ylim(), "yticks")):
                for loc, t in zip(axis.get_ticklocs(), axis.get_ticklabels()):
                    if min(lim) - 1e-9 <= loc <= max(lim) + 1e-9 and _txt(t):
                        d[k].append(_txt(t))
    for t in fig.texts:
        s = _txt(t)
        if s and len(s) > 1:
            out.setdefault("_figure", {"texts": []})["texts"].append(s)
    return out


def has_digit(s):
    return bool(re.search(r"\d", s))


# ---- export --------------------------------------------------------------------------
def sha12(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()[:12]


def export(fig, name):
    """PDF (embedded TrueType, raster parts at 600 dpi), TIFF 600 dpi RGB LZW, PNG 300 dpi RGB."""
    from PIL import Image
    OUT.mkdir(parents=True, exist_ok=True)
    pdf, tif, png = OUT / f"{name}.pdf", OUT / f"{name}.tif", OUT / f"{name}.png"
    fig.savefig(pdf, dpi=600, bbox_inches="tight",
                metadata={"CreationDate": None, "ModDate": None, "Creator": None, "Producer": None})
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=600, bbox_inches="tight")
    buf.seek(0)
    im = Image.open(buf)
    bg = Image.new("RGB", im.size, (255, 255, 255))
    bg.paste(im, mask=im.split()[3] if im.mode == "RGBA" else None)
    bg.save(tif, compression="tiff_lzw", dpi=(600, 600))
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=300, bbox_inches="tight")
    buf.seek(0)
    im = Image.open(buf)
    bg = Image.new("RGB", im.size, (255, 255, 255))
    bg.paste(im, mask=im.split()[3] if im.mode == "RGBA" else None)
    bg.save(png, dpi=(300, 300), optimize=False)
    return {"pdf": pdf, "tif": tif, "png": png}


def pdf_info(p):
    """Page size (mm) and font embedding of a PDF, via poppler."""
    info = subprocess.run(["pdfinfo", str(p)], capture_output=True, text=True).stdout
    m = re.search(r"Page size:\s+([\d.]+) x ([\d.]+) pts", info)
    w_mm, h_mm = (float(m.group(1)) / 72 * 25.4, float(m.group(2)) / 72 * 25.4) if m else (None, None)
    fonts = subprocess.run(["pdffonts", str(p)], capture_output=True, text=True).stdout.splitlines()[2:]
    emb = [ln.split()[-5] for ln in fonts if ln.strip()]
    names = [ln.split()[0] for ln in fonts if ln.strip()]
    return w_mm, h_mm, names, all(e == "yes" for e in emb) and len(emb) > 0


def finish(fig, AX, name, panels, w_in, notes=None):
    """Audit, export and write the machine-readable provenance for one figure."""
    chk = check(fig, name)
    ov = real_overlaps(fig)
    rov = rotated_overlaps(fig)
    clip = outside_canvas(fig)
    strings = panel_strings(fig, AX)
    paths = export(fig, name)
    w_mm, h_mm, fonts, embedded = pdf_info(paths["pdf"])
    meta = {"name": name, "canvas_width_in": round(w_in, 4), "check": chk,
            "real_overlaps": [list(x) for x in ov], "rotated_overlaps": [list(x) for x in rov],
            "outside_canvas": clip, "min_font_pt": min_font(fig),
            "pdf_mm": [w_mm, h_mm], "pdf_fonts": fonts, "pdf_fonts_embedded": embedded,
            "files": {k: str(v.relative_to(REPO)) for k, v in paths.items()},
            "panels": panels, "strings": strings, "inputs": files_read(), "notes": notes or []}
    META.mkdir(parents=True, exist_ok=True)
    (META / f"{name}.json").write_text(json.dumps(meta, indent=1, default=str))
    print(json.dumps({"name": name, **chk, "real_overlaps": len(ov), "rotated_overlaps": len(rov),
                      "outside_canvas": len(clip), "pdf_mm": [round(w_mm, 1), round(h_mm, 1)],
                      "fonts_embedded": embedded}))
    if ov:
        print("REAL OVERLAPS:", ov)
    if rov:
        print("ROTATED OVERLAPS:", rov)
    if clip:
        print("OUTSIDE CANVAS:", clip)
    return meta


def run(render, name, panels, start_in=7.087, notes=None):
    """fit_width loop (canvas shrunk until the cropped width is <= 180 mm), then finish."""
    apply_figure_style()
    fig, AX, w, h, pt, w_in = fit_width(render, start_in, target_mm=TARGET_MM, iters=10)
    if w > WIDTH_MM:
        raise SystemExit(f"{name}: width {w:.1f} mm after fit_width")
    return finish(fig, AX, name, panels, w_in, notes)
