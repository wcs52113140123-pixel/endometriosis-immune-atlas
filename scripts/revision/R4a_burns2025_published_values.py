"""R4a_burns2025_published_values.py - what the original GeoMx study (GSE263897) published about
segment QC, segment size and macrophage content, extracted into tables for the spatial re-analysis
(ANALYSIS_PLAN_revision.md section 5, SP2/SP3).

Source study: Burns GW, Fu Z, Vegter EL, et al. Spatial transcriptomic analysis identifies
epithelium-macrophage crosstalk in endometriotic lesions. iScience 2025;28:111790,
doi:10.1016/j.isci.2025.111790 (PMC11810701, CC BY 4.0).

Run from the repository root (conda env 'endo'):
    python scripts/revision/R4a_burns2025_published_values.py

Inputs
  * Supplementary files of the paper, downloaded from the Europe PMC REST endpoint
    https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11810701/supplementaryFiles
    into SUPPL_DIR (scratch, outside the repository).  The endpoint returned truncated zip
    streams twice; the members used here (mmc1.pdf = Document S1, Figures S1-S6, and
    mmc4.xlsx = Table S3, macrophage differential expression) were recovered complete
    (deflate end-of-stream reached; the PDF opens with 8 pages).  The PMC copy itself is behind
    a JavaScript proof-of-work page and could not be fetched programmatically.
  * GEO family SOFT file of GSE263897 (sample titles carry slide and ROI numbers); downloaded
    to SUPPL_DIR/.. if missing.

What the paper reports (main text, STAR Methods "Spatial data analysis" and Results):
  QC parameters minSegmentReads 1000, percentTrimmed 80, percentStitched 80, percentAligned 75,
  percentSaturation 40, minNegativeCount 1, maxNTCCount 9000, minNuclei 20, minArea 1000; zero
  counts shifted to one; outlier probes removed; probes collapsed to genes by geometric mean;
  LOQ = geometric mean x geometric SD^2 of the negative probes, minimum 2; segments with gene
  detection rate < 10% removed (10 segments removed, 50 kept); genes detected in < 10% of
  segments removed (7,945 genes kept); Q3 normalisation; limma with patient as covariate, BH.
  Per-AOI nuclei counts and AOI areas are NOT published as numbers: areas appear only as box
  plots by segment type x tissue (Figure S2), and the number of macrophages per macrophage
  segment appears as dots per patient (Figure S5A).  Both figures are vector graphics, so the
  plotted values are recovered here from the PDF drawing objects (digitised values; the
  per-AOI dots cannot be linked to individual GSM accessions, only to patient x tissue).

Outputs (results/tables/revision/)
  geomx_burns2025_qc_parameters.csv          parameters and reported QC outcomes, with location
  geomx_burns2025_figS5A_macrophage_counts.csv  digitised macrophages per segment (per AOI dot
                                              and per-patient mean), Figure S5A
  geomx_burns2025_figS2_area_boxplots.csv     digitised box-plot statistics of log(segment area)
  geomx_burns2025_tableS3_universe.csv        the 7,946 features of their Table S3 (their gene
                                              universe after QC) with their macrophage DE stats
  geomx_segment_titles.csv                    GEO sample titles -> slide and ROI per segment
"""
import gzip
import os
import re
import urllib.request

import numpy as np
import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
_SCRATCH_ROOT = os.environ.get("EAOC_SCRATCH_ROOT", os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "scratch"))  # large intermediates; see scripts/revision/README.md
SCRATCH = os.path.join(_SCRATCH_ROOT, "spatial_R4")
SUPPL_DIR = os.path.join(SCRATCH, "burns_suppl")
SOFT = os.path.join(SCRATCH, "GSE263897_family.soft.gz")
SOFT_URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE263nnn/GSE263897/soft/"
            "GSE263897_family.soft.gz")
OUT = os.path.join(REPO, "results", "tables", "revision")
os.makedirs(OUT, exist_ok=True)

PATIENT_ORDER = ["2756", "5322", "12529", "4909", "9997"]  # x-axis order of Figure S5A


# ----------------------------------------------------------------------------------------
def qc_parameters():
    loc_m = "STAR Methods, Quantification and statistical analysis, 'Spatial data analysis'"
    loc_r = "Results, paragraph after Table 1 / Figure 2"
    rows = [
        ("minSegmentReads", "1000", loc_m), ("percentTrimmed", "80", loc_m),
        ("percentStitched", "80", loc_m), ("percentAligned", "75", loc_m),
        ("percentSaturation", "40", loc_m), ("minNegativeCount", "1", loc_m),
        ("maxNTCCount", "9000", loc_m), ("minNuclei", "20", loc_m), ("minArea", "1000", loc_m),
        ("zero counts", "shifted to one before QC and transformations", loc_m),
        ("probe QC", "outlier probes excluded, then probes collapsed to genes by geometric mean"
                     " (18,677 genes)", loc_m),
        ("LOQ", "geometric mean x geometric SD^2 of negative probes per segment, minimum 2", loc_m),
        ("segment filter", "gene detection rate < 10% removed", loc_m),
        ("gene filter", "genes detected in < 10% of segments removed", loc_m),
        ("normalisation", "Q3 (GeomxTools), log2 for DE", loc_m),
        ("DE model", "limma lmFit + eBayes with patient as covariate; BH (decideTests); FDR<0.05",
         loc_m),
        ("software", "GeoMx NGS Pipeline v2.3.3.10; GeomxTools v3.2.0; limma v3.54.2", loc_m),
        ("segments removed (reported)", "10 (gene detection rate < 10%); 50 kept", loc_r),
        ("detection-rate bins (Figure 2A)", "1-5%: 6; 5-10%: 4; 10-15%: 19; >15%: 31", "Figure 2A"),
        ("genes kept (reported)", "7,945 (detected in >=10% of segments)", loc_r + "; Figure 2C"),
        ("genes detected in >= x% of segments (Figure 2C)",
         "1%: 15,090; 5%: 9,945; 10%: 7,945; 20%: 5,616; 30%: 4,183; 50%: 2,485", "Figure 2C"),
        ("macrophage DE (lesion vs eutopic)", "148 DEG (35 up, 113 down), FDR < 0.05",
         "Results 'Macrophages are altered in peritoneal lesions'; Table S3"),
        ("macrophage number per segment", "not increased in lesions (ratio paired t, p = 0.98)",
         "Figure S5A; Results"),
        ("macrophage distance to epithelium", "not different (paired t, p = 0.59)", "Figure S5B"),
        ("segment areas", "shown only as box plots by segment type x tissue; order stroma > "
                          "epithelium > macrophage", "Figure S2; Results"),
        ("per-AOI nuclei counts", "not published", "main text, Figures S1-S6, Tables S1-S6"),
        ("identity of removed segments", "not published (only the bar chart of Figure 2A)",
         "Figure 2A"),
    ]
    return pd.DataFrame(rows, columns=["item", "value", "location_in_Burns2025"])


# ----------------------------------------------------------------------------------------
def _page_objects(pdf, page_no):
    import pypdfium2.raw as pdfium_c
    page = pdf[page_no - 1]
    tp = page.get_textpage()
    recs = []
    for o in page.get_objects(max_depth=5):
        left, bottom, right, top = o.get_bounds()
        rec = dict(type=o.type, l=left, b=bottom, r=right, t=top)
        if o.type == pdfium_c.FPDF_PAGEOBJ_TEXT:
            rec["text"] = tp.get_text_bounded(left - .5, bottom - .5, right + .5, top + .5).strip()
        recs.append(rec)
    d = pd.DataFrame(recs)
    d["w"], d["h"] = d.r - d.l, d.t - d.b
    d["cx"], d["cy"] = (d.l + d.r) / 2, (d.b + d.t) / 2
    return d


def _axis_map(ticks_y, values):
    """Linear map from PDF y coordinate to data value using tick-mark centres."""
    a, b = np.polyfit(np.asarray(ticks_y), np.asarray(values, float), 1)
    resid = np.asarray(values) - (a * np.asarray(ticks_y) + b)
    assert np.abs(resid).max() < 1e-3 * max(abs(v) for v in values) + 1e-6, resid
    return lambda y: a * np.asarray(y) + b


def digitise_fig_s5a(pdf):
    """Figure S5A (page 7 of Document S1): macrophages per segment.
    Right panel: two dots per patient x tissue (filled = eutopic, open = lesion).
    Left panel: per-patient means (used as a consistency check)."""
    d = _page_objects(pdf, 7)
    paths = d[d.type == 2]
    # right panel: tick marks are short horizontal segments left of the y axis at x ~ 255
    ticks = paths[(paths.cx.between(252, 258)) & (paths.w.between(4.5, 5.5)) & (paths.cy > 598)
                  & (paths.cy < 700)].sort_values("cy")
    assert len(ticks) == 5, ticks
    ymap = _axis_map(ticks.cy.values, [0, 50, 100, 150, 200])
    labs = d[(d.type == 1) & d.text.isin(PATIENT_ORDER) & d.cy.between(590, 600)]
    labs = labs.drop_duplicates("text").set_index("text").cx
    filled = paths[(paths.w.between(3.7, 4.0)) & (paths.h.between(3.7, 4.0)) & (paths.cx > 255)
                   & (paths.cx < 395) & (paths.cy > 600) & (paths.cy < 700)]
    hollow = paths[(paths.w.between(5.5, 5.9)) & (paths.h.between(6.2, 6.6)) & (paths.cx > 255)
                   & (paths.cx < 395) & (paths.cy > 600) & (paths.cy < 700)]
    rows = []
    for kind, tab, tissue in [("filled", filled, "eutopic"), ("open", hollow, "lesion")]:
        for _, r in tab.iterrows():
            pid = (labs - r.cx).abs().idxmin()
            rows.append(dict(patient_id=pid, tissue=tissue, marker=kind,
                             macrophages_per_segment=float(ymap(r.cy))))
    dots = pd.DataFrame(rows)
    assert dots.groupby(["patient_id", "tissue"]).size().eq(2).all(), dots
    # left panel (patient means): ticks at x ~ 152.7
    ticksL = paths[(paths.cx.between(150, 156)) & (paths.w.between(4.5, 5.5))
                   & (paths.cy > 598) & (paths.cy < 700)].sort_values("cy")
    assert len(ticksL) == 4, ticksL
    ymapL = _axis_map(ticksL.cy.values, [0, 50, 100, 150])
    fL = paths[(paths.w.between(3.7, 4.0)) & (paths.h.between(3.7, 4.0)) & (paths.cx > 160)
               & (paths.cx < 185) & (paths.cy > 600) & (paths.cy < 700)]
    oL = paths[(paths.w.between(5.5, 5.9)) & (paths.h.between(6.2, 6.6)) & (paths.cx > 190)
               & (paths.cx < 215) & (paths.cy > 600) & (paths.cy < 700)]
    left_means = {"eutopic": sorted(np.round(ymapL(fL.cy.values), 1)),
                  "lesion": sorted(np.round(ymapL(oL.cy.values), 1))}
    per_pt = dots.groupby(["patient_id", "tissue"]).macrophages_per_segment.agg(
        ["mean", "min", "max"]).reset_index()
    for tis in ["eutopic", "lesion"]:
        ours = sorted(np.round(per_pt[per_pt.tissue == tis]["mean"].values, 1))
        assert np.allclose(ours, left_means[tis], atol=1.0), (tis, ours, left_means[tis])
    dots["value_rounded"] = dots.macrophages_per_segment.round(0)
    dots["source"] = ("Burns 2025 Document S1, Figure S5A right panel; digitised from the PDF "
                      "vector drawing objects (y-axis tick marks 0-200)")
    per_pt = per_pt.rename(columns={"mean": "mean_of_2_segments", "min": "min_segment",
                                    "max": "max_segment"})
    per_pt["left_panel_check"] = "per-patient means agree with Figure S5A left panel (<=1 cell)"
    return dots, per_pt


def digitise_fig_s2(pdf):
    """Figure S2 (page 4): box plots of log(segment area) by segment type x tissue."""
    d = _page_objects(pdf, 4)
    paths = d[d.type == 2]
    ticks = paths[(paths.cx.between(185, 191)) & (paths.w.between(4, 5)) & (paths.h < 3)
                  ].sort_values("cy")
    assert len(ticks) == 5, ticks
    ymap = _axis_map(ticks.cy.values, [8, 9, 10, 11, 12])
    groups = [("Epithelium", "eutopic"), ("Epithelium", "lesion"), ("Stroma", "eutopic"),
              ("Stroma", "lesion"), ("Macrophages", "eutopic"), ("Macrophages", "lesion")]
    boxes = paths[(paths.w.between(34.3, 34.4))].sort_values("cx")
    meds = paths[(paths.w.between(34.1, 34.25)) & (paths.h < 3)].sort_values("cx")
    assert len(boxes) == 6 and len(meds) == 6
    rows = []
    for (seg, tis), (_, bx), (_, md) in zip(groups, boxes.iterrows(), meds.iterrows()):
        # whisker segments: thin vertical lines on the box centre line, above the x axis
        # (x-axis tick marks sit below the axis line at y ~ 579 and are excluded)
        wh = paths[(paths.w.between(2.5, 2.8)) & ((paths.cx - bx.cx).abs() < 0.5)
                   & (paths.h > 3) & (paths.h < 60) & (paths.b > ticks.cy.min() - 10)
                   & (paths.b > 581)]
        lo = wh[wh.cy < md.cy]
        hi = wh[wh.cy > md.cy]
        # no whisker segment drawn = the extreme lies at the box edge (zero-length whisker);
        # the whisker end is then the box edge, flagged in *_whisker_drawn
        rows.append(dict(segment=seg, tissue=tis,
                         median_log_area=float(ymap(md.cy)),
                         q1_log_area_approx=float(ymap(bx.b)), q3_log_area_approx=float(ymap(bx.t)),
                         whisker_low_log_area_approx=float(ymap(lo.b.min() if len(lo) else bx.b)),
                         whisker_high_log_area_approx=float(ymap(hi.t.max() if len(hi) else bx.t)),
                         lower_whisker_drawn=bool(len(lo)), upper_whisker_drawn=bool(len(hi))))
    out = pd.DataFrame(rows)
    for c in [c for c in out.columns if c.endswith(("_log_area", "_approx"))]:
        out[c.replace("log_area", "area_um2")] = np.exp(out[c])
    out["note"] = ("digitised from vector box plots (Burns 2025 Figure S2); where no whisker "
                   "segment is drawn (lower/upper_whisker_drawn = False) the whisker end is the box edge; "
                   "axis label "
                   "'log(Segment Area)' read as natural log of um^2; box edges and whisker ends "
                   "include the stroke width (about +/-0.06 log units); group summaries only, "
                   "no per-AOI values are published")
    return out


def table_s3():
    t = pd.read_excel(os.path.join(SUPPL_DIR, "mmc4.xlsx"))
    t = t.rename(columns={"Gene_name": "gene"})
    t["source"] = "Burns 2025 Table S3 (macrophages, lesion vs eutopic, limma)"
    return t


def segment_titles():
    if not os.path.exists(SOFT):
        urllib.request.urlretrieve(SOFT_URL, SOFT)
    rows, cur = [], None
    with gzip.open(SOFT, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("^SAMPLE"):
                cur = {"gsm": line.split("=", 1)[1].strip()}
                rows.append(cur)
            elif cur is not None and line.startswith("!Sample_title"):
                cur["title"] = line.split("=", 1)[1].strip()
    t = pd.DataFrame(rows)
    ext = t.title.str.extract(r"^(\w+)-Slide_(\d+)-ROI_(\d+)$")
    t["slide"], t["roi"] = ext[1].astype(int), ext[2].astype(int)
    t["roi_id"] = "S" + t.slide.astype(str) + "_ROI" + t.roi.astype(str).str.zfill(3)
    return t


def main():
    import pypdfium2 as pdfium
    qc_parameters().to_csv(os.path.join(OUT, "geomx_burns2025_qc_parameters.csv"), index=False)
    pdf = pdfium.PdfDocument(os.path.join(SUPPL_DIR, "mmc1.pdf"))
    assert len(pdf) == 8
    dots, per_pt = digitise_fig_s5a(pdf)
    dots = dots.sort_values(["patient_id", "tissue", "macrophages_per_segment"])
    per_pt["level"] = "patient x tissue (mean of the two segments)"
    s5 = pd.concat([dots.assign(level="segment (AOI) dot"), per_pt], ignore_index=True)
    s5.to_csv(os.path.join(OUT, "geomx_burns2025_figS5A_macrophage_counts.csv"), index=False)
    digitise_fig_s2(pdf).to_csv(os.path.join(OUT, "geomx_burns2025_figS2_area_boxplots.csv"),
                                index=False)
    table_s3().to_csv(os.path.join(OUT, "geomx_burns2025_tableS3_universe.csv"), index=False)
    segment_titles().to_csv(os.path.join(OUT, "geomx_segment_titles.csv"), index=False)
    print("written:", sorted(f for f in os.listdir(OUT) if f.startswith(("geomx_burns2025",
                                                                          "geomx_segment_titles"))))


if __name__ == "__main__":
    main()
