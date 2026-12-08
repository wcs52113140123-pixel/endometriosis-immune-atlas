#!/usr/bin/env python
"""Renumber the supplementary tables and figures in order of first citation, for upload.

    python scripts/revision/renumber_supp_R1.py

The figures and the workbook are built with the numbers fixed before the text was written; the
manuscript cites them in a different order. docs/revision/supp_renumbering_R1.json maps built
numbers to published ones (derived from the manuscript's first citations). This script applies it:

  supplementary/revision/Supplementary_Tables_revision.xlsx -> submission/R1/Supplementary_Tables_S1_S10.xlsx
      sheet T<n> becomes T<map[n]>, and the title in A1 is renumbered; no other cell changes
  results/figures/revision/final/Figure<n>.*, FigureS<n>.* -> submission/R1/figures/Figure<n>.*,
      SupplementaryFigureS<map[n]>.*   (byte copies, recorded in submission/R1/figure_file_mapping.csv)
"""
import hashlib
import json
import re
import shutil
from pathlib import Path

import pandas as pd
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[2]
MAP = json.load(open(ROOT / "docs" / "revision" / "supp_renumbering_R1.json"))
WB_IN = ROOT / "supplementary" / "revision" / "Supplementary_Tables_revision.xlsx"
SUB = ROOT / "submission" / "R1"
WB_OUT = SUB / "Supplementary_Tables_S1_S10.xlsx"
FIG_IN = ROOT / "results" / "figures" / "revision" / "final"
FIG_OUT = SUB / "figures"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()[:12]


def workbook():
    tab = MAP["table"]
    wb = load_workbook(WB_IN)
    for ws in wb.worksheets:
        a1 = ws["A1"].value or ""
        m = re.match(r"Supplementary Table S(\d+)\. ", a1)
        assert m, (ws.title, a1[:60])
        new = tab[m.group(1)]
        ws["A1"].value = a1.replace(f"Supplementary Table S{m.group(1)}. ", f"Supplementary Table S{new}. ", 1)
        ws.title = f"T{new}_"            # temporary name: avoids clashes while renaming
    for ws in wb.worksheets:
        ws.title = ws.title.rstrip("_")
    wb._sheets.sort(key=lambda s: int(s.title[1:]))
    wb.active = 0
    WB_OUT.parent.mkdir(parents=True, exist_ok=True)
    wb.save(WB_OUT)
    print(f"{WB_OUT.relative_to(ROOT)}: {len(wb.worksheets)} sheets")


def figures():
    fig = MAP["figure"]
    FIG_OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for ext in ("tif", "pdf", "png"):
        pairs = [(f"Figure{n}.{ext}", f"Figure{n}.{ext}") for n in range(1, 5)]
        pairs += [(f"FigureS{old}.{ext}", f"SupplementaryFigureS{new}.{ext}") for old, new in fig.items()]
        for a, b in pairs:
            shutil.copy2(FIG_IN / a, FIG_OUT / b)
            rows.append((a, b, sha(FIG_IN / a), sha(FIG_OUT / b)))
    fm = pd.DataFrame(rows, columns=["source_file", "submission_file", "sha256_source", "sha256_copy"])
    assert (fm.sha256_source == fm.sha256_copy).all()
    fm.to_csv(SUB / "figure_file_mapping.csv", index=False)
    print(f"{len(fm)} figure files copied, all byte-identical")


if __name__ == "__main__":
    workbook()
    figures()
