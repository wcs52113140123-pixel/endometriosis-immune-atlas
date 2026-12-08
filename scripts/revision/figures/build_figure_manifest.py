#!/usr/bin/env python
"""Figure manifest and panel provenance for the revision figures.

Run from the repository root, after the build_Figure*.py scripts:
    python scripts/revision/figures/build_figure_manifest.py

Writes
  results/figures/revision/final/figure_manifest.csv  - one row per exported file (PDF, TIFF, PNG), every
      size measured from the file itself (PDF page box via pdfinfo; TIFF/PNG pixels / stored dpi), colour
      mode, resolution, font embedding (pdffonts), embedded raster resolution (pdfimages), checksum; the
      layout audit (minimum font size, text overlaps) is read from the figure's meta JSON, which the
      build script wrote from the rendered figure.
  docs/revision/figure_panel_provenance.md - per panel: drawn title, source tables, columns, row filters and
      every string drawn that contains a number, copied from the meta JSON.
"""

import csv
import hashlib
import json
import re
import subprocess
from pathlib import Path

from PIL import Image

REPO = Path(__file__).resolve().parents[3]
FINAL = REPO / "results" / "figures" / "revision" / "final"
META = FINAL / "meta"
MANIFEST = FINAL / "figure_manifest.csv"
PROV = REPO / "docs" / "revision" / "figure_panel_provenance.md"
FIGS = ["Figure1", "Figure2", "Figure3", "Figure4"] + [f"FigureS{i}" for i in range(1, 9)]
Image.MAX_IMAGE_PIXELS = None


def sha12(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()[:12]


def run(*args):
    return subprocess.run(list(args), capture_output=True, text=True, check=True).stdout


def pdf_facts(p):
    info = run("pdfinfo", str(p))
    w, h = map(float, re.search(r"Page size:\s+([\d.]+) x ([\d.]+) pts", info).groups())
    pages = int(re.search(r"Pages:\s+(\d+)", info).group(1))
    fonts = [ln.split() for ln in run("pdffonts", str(p)).splitlines()[2:] if ln.strip()]
    names = [f[0] for f in fonts]
    embedded = bool(fonts) and all(f[-5] == "yes" for f in fonts)
    types = sorted({" ".join(f[1:-5]) for f in fonts})
    imgs = [ln.split() for ln in run("pdfimages", "-list", str(p)).splitlines()[2:] if ln.strip()]
    imgs = [r for r in imgs if r[2] == "image"]
    ppi = sorted({int(r[12]) for r in imgs} | {int(r[13]) for r in imgs})
    return dict(width_mm=w / 72 * 25.4, height_mm=h / 72 * 25.4, pages=pages, fonts=";".join(names),
                font_types=";".join(types), fonts_embedded=embedded, n_rasters=len(imgs),
                raster_colour=";".join(sorted({r[5] for r in imgs})), raster_ppi=";".join(map(str, ppi)))


def raster_facts(p):
    im = Image.open(p)
    # PNG stores pixels per metre (300 dpi -> 11811 px/m -> 299.9994 dpi); report the nominal integer dpi
    dx, dy = (round(float(v)) for v in im.info["dpi"])
    return dict(width_px=im.size[0], height_px=im.size[1], dpi=f"{dx:g}" if dx == dy else f"{dx:g}x{dy:g}",
                width_mm=im.size[0] / dx * 25.4, height_mm=im.size[1] / dy * 25.4, mode=im.mode,
                compression=im.info.get("compression", "deflate (PNG)" if p.suffix == ".png" else ""))


def manifest():
    rows = []
    for name in FIGS:
        m = json.loads((META / f"{name}.json").read_text())
        audit = dict(min_font_pt=m["min_font_pt"], real_overlaps=len(m["real_overlaps"]),
                     rotated_overlaps=len(m["rotated_overlaps"]), outside_canvas=len(m["outside_canvas"]))
        for fmt, ext in (("PDF", "pdf"), ("TIFF", "tif"), ("PNG", "png")):
            p = FINAL / f"{name}.{ext}"
            row = dict(figure=name, format=fmt, file=str(p.relative_to(REPO)))
            if fmt == "PDF":
                f = pdf_facts(p)
                row.update(width_mm=f"{f['width_mm']:.1f}", height_mm=f"{f['height_mm']:.1f}",
                           resolution="vector" + (f"; {f['n_rasters']} embedded raster image(s) at "
                                                  f"{f['raster_ppi']} ppi" if f["n_rasters"] else ""),
                           colour_mode="RGB (DeviceRGB)" + (f"; rasters {f['raster_colour']}"
                                                            if f["n_rasters"] else ""),
                           dpi=f["raster_ppi"] if f["n_rasters"] else "vector",
                           compression="Flate", pages=f["pages"], fonts=f["fonts"], font_type=f["font_types"],
                           fonts_embedded=f["fonts_embedded"])
            else:
                f = raster_facts(p)
                row.update(width_mm=f"{f['width_mm']:.1f}", height_mm=f"{f['height_mm']:.1f}",
                           resolution=f"{f['dpi']} dpi ({f['width_px']} x {f['height_px']} px)",
                           colour_mode=f["mode"], dpi=f["dpi"], compression=f["compression"], pages=1, fonts="",
                           font_type="", fonts_embedded="")
            row.update(audit)
            row.update(bytes=p.stat().st_size, sha256_12=sha12(p))
            rows.append(row)
    cols = ["figure", "format", "file", "width_mm", "height_mm", "dpi", "resolution", "colour_mode", "compression",
            "pages", "fonts", "font_type", "fonts_embedded", "min_font_pt", "real_overlaps", "rotated_overlaps",
            "outside_canvas", "bytes", "sha256_12"]
    with MANIFEST.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    return rows


def show(s):
    """A drawn string on one markdown line; a line break inside it is shown as ' // '."""
    return s.replace("\n", " // ")


def numeric_strings(st):
    out = []
    for key in ("texts", "labels", "legend"):
        for s in st.get(key, []):
            if re.search(r"\d", s) and s not in out:
                out.append(s)
    return out


def provenance(rows):
    size = {(r["figure"], r["format"]): r for r in rows}
    L = ["# Figure panel provenance (revision figures)", "",
         "Generated by `scripts/revision/figures/build_figure_manifest.py` from the machine-readable records "
         "(`results/figures/revision/final/meta/<figure>.json`) that each `build_<figure>.py` script writes "
         "from the rendered figure. For every panel: the title as drawn, the source tables (paths relative "
         "to the repository root), the columns read, the row filters, and every drawn string that contains "
         "a number (in-axes text, axis labels and legend entries, as drawn, including Unicode minus signs). "
         "Tick labels are listed separately; a line break inside a drawn string is shown as ' // '. Sizes are measured from the exported files "
         "(see `results/figures/revision/final/figure_manifest.csv`).", ""]
    for name in FIGS:
        m = json.loads((META / f"{name}.json").read_text())
        pdf, tif = size[(name, "PDF")], size[(name, "TIFF")]
        L += [f"## {name}", "",
              f"Files: `{pdf['file']}` ({pdf['width_mm']} x {pdf['height_mm']} mm), "
              f"`{tif['file']}` ({tif['resolution']}), `{size[(name, 'PNG')]['file']}` "
              f"({size[(name, 'PNG')]['resolution']}). Smallest font {m['min_font_pt']} pt; "
              f"text overlaps {len(m['real_overlaps'])}; fonts embedded: {pdf['fonts_embedded']}.", "",
              "Inputs read by the build script: " + ", ".join(f"`{i}`" for i in m["inputs"]) + ".", ""]
        for letter, pan in m["panels"].items():
            st = m["strings"].get(letter, {})
            title = show(" ".join(st.get("title", []))) or "(no title)"
            L += [f"### {name} {letter}: {title}", "",
                  "- Sources: " + ", ".join(f"`{s}`" for s in pan["sources"]),
                  "- Columns: " + ", ".join(f"`{c}`" for c in pan["columns"]),
                  f"- Filters: {pan['filters']}"]
            nums = numeric_strings(st)
            L.append("- Numbers drawn: " + ("; ".join(f"\"{show(s)}\"" for s in nums) if nums else "none"))
            for ax in ("xticks", "yticks"):
                t = [s for s in st.get(ax, []) if s]
                if t:
                    L.append(f"- {'x' if ax == 'xticks' else 'y'}-tick labels: " + ", ".join(f"\"{show(s)}\"" for s in t))
            L.append("")
    PROV.write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    rows = manifest()
    provenance(rows)
    print(MANIFEST.relative_to(REPO), len(rows), "rows")
    print(PROV.relative_to(REPO))
