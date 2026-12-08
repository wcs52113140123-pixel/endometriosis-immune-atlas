#!/usr/bin/env python
"""Fit a finished figure to the journal's two-column width, and audit its text.

Frontiers caps a two-column figure at 180 mm and requires the smallest visible
text to be at least 8 pt at that size. The `_print` builders already set a
7.09 in canvas, which is 180 mm - but `bbox_inches="tight"` keeps artists drawn
OUTSIDE the axes (legends anchored below, annotations placed beyond the frame),
so the saved figure came out 195 to 207 mm wide. Scaling such a file down to
180 mm at production would drop 9 pt labels to about 8 pt or below.

Shrinking the canvas instead is the right operation: font sizes are absolute
points, so they survive unchanged while the axes get smaller. The overflow is
itself fixed-size text, so it stays roughly constant in mm and two or three
iterations converge.
"""

import matplotlib as mpl

WIDTH_MM = 180.0
MIN_PT = 8.0
PAGE_H_MM = 247.0


def measure(fig, png_path="/tmp/_fit.png", dpi=300):
    """Saved size in mm and the smallest visible font size, in points."""
    from PIL import Image
    fig.savefig(png_path, dpi=dpi, bbox_inches="tight")
    im = Image.open(png_path)
    sizes = [t.get_fontsize() for t in fig.findobj(mpl.text.Text)
             if t.get_text().strip() and t.get_visible()]
    return im.size[0] / dpi * 25.4, im.size[1] / dpi * 25.4, min(sizes)


def fit_width(render, start_in, target_mm=WIDTH_MM, iters=4, damp=0.95):
    """Shrink the canvas until the tight-cropped width meets the cap.

    `render(width_in)` must rebuild the figure at that canvas width and return
    (fig, axes). Returns (fig, axes, width_mm, height_mm, min_pt, width_in).
    """
    w_in = start_in
    for _ in range(iters):
        fig, ax = render(w_in)
        w, h, pt = measure(fig)
        if w <= target_mm + 0.5:
            return fig, ax, w, h, pt, w_in
        w_in -= (w - target_mm) / 25.4 * damp
    return fig, ax, w, h, pt, w_in


def real_overlaps(fig, tol=2):
    """Upright text pairs whose glyph boxes genuinely intersect.

    Text is collected per Axes rather than by scanning every Text object, so an
    out-of-view tick label can be excluded: matplotlib keeps it as a live object
    that is never drawn, and scanning by object reports it as a collision.
    Rotated text and arrowed annotations are skipped - their axis-aligned boxes
    are wider than the glyphs they contain.
    """
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    items = []

    def add(t):
        if not (t.get_text().strip() and t.get_visible()) or t.get_rotation():
            return
        if isinstance(t, mpl.text.Annotation) and t.arrow_patch is not None:
            return
        try:
            items.append((t, t.get_window_extent(r)))
        except Exception:
            pass

    for ax in fig.axes:
        for axis, lim in ((ax.xaxis, ax.get_xlim()), (ax.yaxis, ax.get_ylim())):
            for loc, t in zip(axis.get_ticklocs(), axis.get_ticklabels()):
                if min(lim) - 1e-9 <= loc <= max(lim) + 1e-9:
                    add(t)
        # an Axes carries THREE independent title objects; the layout pass sets
        # titles with loc="left", so collecting only ax.title (the centre slot)
        # misses every title in the figure
        for slot in ("title", "_left_title", "_right_title"):
            t = getattr(ax, slot, None)
            if t is not None:
                add(t)
        add(ax.xaxis.label)
        add(ax.yaxis.label)
        for t in ax.texts:
            add(t)
        lg = ax.get_legend()
        if lg:
            for t in lg.get_texts():
                add(t)
    for t in fig.texts:
        add(t)

    out = []
    for i, (a, ba) in enumerate(items):
        for b, bb in items[i + 1:]:
            ox = min(ba.x1, bb.x1) - max(ba.x0, bb.x0)
            oy = min(ba.y1, bb.y1) - max(ba.y0, bb.y0)
            if ox > tol and oy > tol:
                out.append((a.get_text()[:24], b.get_text()[:24]))
    return out


def check(fig, name=""):
    """Report the three rules the journal states for a two-column figure."""
    w, h, pt = measure(fig)
    ov = real_overlaps(fig)
    return {"figure": name, "width_mm": round(w, 1), "height_mm": round(h, 1),
            "min_pt": round(pt, 1), "width_ok": w <= WIDTH_MM + 0.5,
            "type_ok": pt >= MIN_PT, "one_page": h <= PAGE_H_MM,
            "overlaps": len(ov)}
