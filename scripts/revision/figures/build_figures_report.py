#!/usr/bin/env python
"""docs/revision/figures_report.md - what each revision figure and panel shows, what could not be plotted.

Run from the repository root after the figure builds, build_figure_manifest.py and
scripts/revision/build_supp_tables_revision.py:
    python scripts/revision/figures/build_figures_report.py

Panel titles and sizes are read from the figures' meta JSON and figure_manifest.csv. Every value quoted
in a panel description below is asserted to appear among the strings drawn on that panel.
"""

import csv
import importlib.util
import json
from pathlib import Path

from openpyxl import load_workbook

REPO = Path(__file__).resolve().parents[3]
FINAL = REPO / "results" / "figures" / "revision" / "final"
OUT = REPO / "docs" / "revision" / "figures_report.md"
XLSX = REPO / "supplementary" / "revision" / "Supplementary_Tables_revision.xlsx"
FIGS = ["Figure1", "Figure2", "Figure3", "Figure4"] + [f"FigureS{i}" for i in range(1, 9)]

HEAD = {
    "Figure1": "Calibration benchmark (CZ CELLxGENE Census, release 2025-11-08).",
    "Figure2": "Benign atlas and donor-level design.",
    "Figure3": "Immune composition with the donor as the unit (primary P1 set: N5-N7 included, 30 control v 41 eutopic donors).",
    "Figure4": "GeoMx macrophage signal re-examined (5 paired patients).",
    "FigureS1": "Structured literature survey (provisional counts).",
    "FigureS2": "Atlas quality control.",
    "FigureS3": "Treg annotation.",
    "FigureS4": "Robustness of the Treg result.",
    "FigureS5": "Cycle-phase classifier.",
    "FigureS6": "Benchmark details.",
    "FigureS7": "Spatial quality control and secondary tests.",
    "FigureS8": "Descriptive analyses (S3) and the M2 programme (not pre-specified).",
}

# (description, values that must appear among the strings drawn on the panel)
DESC = {
    "Figure1": {
        "A": ("Permuted-label false-positive rate of every comparison (all 6,111, including the 161 single-type "
              "comparisons whose FPR is 0 by construction, noted on the panel) by the smaller arm's donor count "
              "(3, 4, 5-9, >=10 donors), for the pooled-cell chi-square test, the donor-level Mann-Whitney test and "
              "the donor-level quasi-binomial GLM (Wald). Boxes: quartiles and median; whiskers: 5th-95th "
              "percentiles; square-root y axis; dashed line at the nominal 0.05; medians of the pooled-cell boxes "
              "printed above them.", ["n = 666", "n = 2,599", "0.84", "161 single-type"]),
        "B": ("Share of pooled-cell-significant comparisons not upheld at donor level, per stratum and overall, "
              "restricted to settings where the donor-level test can reach P <= 0.05, with n/N.",
              ["61.45%", "1,363/2,218", "68.0%", "3,425/5,034"]),
        "C": ("The five subsets of the construction-defect sensitivity table: median pooled-cell FPR, median "
              "donor-level FPR and % not upheld (restricted), with the number of settings; the reference row is "
              "marked pre-specified, the four restricted subsets post hoc.",
              ["523 settings", "pre-specified", "post hoc", "0.836", "0.042"]),
        "D": ("Median pooled-cell and donor-level FPR for the 85 diseases with >= 20 comparisons, ranked by the "
              "pooled-cell median; dementia appears twice: all comparisons (including its single-type settings) "
              "and multi-type settings only.",
              ["all 192 comparisons", "pooled 0.102, donor 0.001", "pooled 0.745, donor 0.050", "85 diseases"]),
    },
    "Figure2": {
        "A": ("UMAP of a random 100,000-cell subsample of the rebuilt benign atlas, coloured by the eight lineages.",
              ["1,119,371 cells from 169 GEO samples", "100,000 cells"]),
        "B": ("The same cells coloured by cohort; legend gives each cohort's cells after QC.",
              ["GSE266265 (441k)", "GSE203191 (73k)"]),
        "C": ("Design matrix: donors per cohort by tissue class and by analysis set (P1 control and eutopic in the "
              "primary set, S2 paired women, S3 women, atlas only). GSE213216 patients 6 and 12 (women without "
              "endometriosis) form their own non-eligible endometrium row and enter no test; the "
              "Ovary row is footnoted because it includes patients 6 and 15.",
              ["P1 control, primary (N5–N7 included)*", "Endometrium, no endometriosis (not eligible)†",
               "Ovary‡", "Atlas only (in no test)"]),
        "D": ("Marker dot plot of the 11 immune states (plan-rule annotation) over 39 marker genes: dot size = "
              "fraction of cells detecting the gene, grey level = mean expression scaled per gene; boxes mark each "
              "state's marker set, the Treg box in bold.", ["FOXP3", "TNFRSF18", "100%"]),
    },
    "Figure3": {
        "A": ("Per-donor Treg % of immune cells, control v eutopic endometrium, per cohort, with group medians; "
              "GSE214411 N5-N7 as open circles.", ["3 v 9", "7 v 6", "20 v 26", "Control (N5–N7)"]),
        "B": ("Treg odds ratio per cohort and combined: pooled-cell binomial GLM against donor-level quasi-binomial "
              "GLM on the same donors, with P values. Pooled-cell tests are significant in opposite directions "
              "(GSE179640 and GSE214411 up, GSE266265 down); no donor-level test is.",
              ["P = 0.000023", "P = 0.0052", "P = 0.000049", "P = 0.094", "30 v 41 donors"]),
        "C": ("Ten immune states, donor-level OR (95% CI) with BH q; cDC, outside the BH family, below a rule with "
              "its unadjusted P.", ["q = 0.00020", "P = 0.0057*"]),
        "D": ("Power of the donor-level test against the true ratio of Treg proportions (S6 simulation), with the "
              "80% line, the minimum detectable ratios, the rejection rate under the null and the observed OR.",
              ["0.68", "1.47", "Observed OR 1.25 (0.96–1.62)", "0.084"]),
        "E": ("Within-woman lesion minus eutopic logit differences for the ten states (15 women), Hodges-Lehmann "
              "estimate with 95% CI, BH q per state, and the number of women with the higher value in the lesion.",
              ["q = 0.034", "3/15"]),
    },
    "Figure4": {
        "A": ("Nine-gene composite in macrophage segments (ROIs averaged; all 60 segments as submitted), eutopic v "
              "lesion per patient, paired lines; patients 2756 and 9997, whose eutopic macrophage segments fail the "
              "authors' QC, drawn dashed with open markers; exact two-sided Wilcoxon P for 5 pairs and for the 3 "
              "QC-passing pairs.", ["5 pairs: P = 0.0625", "3 QC-passing pairs*: P = 0.25"]),
        "B": ("The same composite in stroma and epithelium segments (compartment check).",
              ["P = 0.8125", "P = 0.125"]),
        "C": ("Composite minus the pan-myeloid score per patient (purity adjustment).", ["5 pairs: P = 0.4375"]),
        "D": ("Competitive null: paired mean difference of 10,000 expression-matched random nine-gene sets with the "
              "observed value, on all 60 segments and on the QC-passing segments.",
              ["observed +0.785", "P < 0.0001", "observed +0.258", "P = 0.22"]),
        "E": ("Gene-detection rate of each of the 20 macrophage segments with the authors' 10% threshold.",
              ["5/10 fail", "1/10 fail", "P = 0.0625"]),
        "F": ("POST HOC (labelled so): per-patient composite difference against the log2 change in the authors' "
              "published macrophage counts, digitised from Burns et al. 2025 Figure S5A, with Spearman rho.",
              ["Spearman ρ = 1.00 (n = 5)", "exact P = 0.017", "Burns et al. 2025 Figure S5A"]),
    },
    "FigureS1": {
        "A": ("Survey flow: records identified, screened, sought, assessed and included, with exclusions.",
              ["n = 250", "n = 48", "n = 20", "n = 28"]),
        "B": ("Statistical unit of the composition comparisons in the 48 included studies (new data + public data "
              "only); provisional, one reviewer.", ["3  (2 + 1)", "5  (3 + 2)"]),
        "C": ("Statistical unit of the expression-state comparisons; provisional.", ["24  (11 + 13)"]),
    },
    "FigureS2": {
        "A": ("Cells per sample after QC by cohort (log scale, medians); the three GSE213216 samples without a "
              "processed matrix are listed.", ["GSM6634272", "169 samples"]),
        "B": ("Lineage composition per cohort (% of cells) with cohort totals.", ["347k"]),
        "C": ("Rebuilt v submitted lineage for the cells present in both atlases (row-normalised %).",
              ["94.7%", "315,787 cells"]),
    },
    "FigureS3": {
        "A": ("Five-gene Treg score of every immune subcluster under the plan-text rule.",
              ["0.368", "0.165 (subcluster 23)"]),
        "B": ("Fraction of cells detecting each Treg marker in the Treg subcluster and the other 27 subclusters.",
              ["0.47", "0.23"]),
        "C": ("Per-sample Treg % in the rebuilt v the submitted annotation, by cohort.",
              ["ρ = 0.46", "GSE213216 (n = 40, ρ = 0.60)"]),
    },
    "FigureS4": {
        "A": ("Every P1-type estimate of the Treg difference in the primary (filled) and sensitivity (open) sets: "
              "P1 quasi-binomial GLM, without sample73 (Addendum B), S4 GLMM, S5a-e and S7 with and without the "
              "predicted cycle phase; the archived code's Treg rule labels no cells, so P1 is not estimable.",
              ["1.25 (0.96–1.62)", "1.24 (0.93–1.64)", "not estimable", "1.32 (1.02–1.71)"]),
        "B": ("Mast cells per cohort, the S1 GLM (BH q) and the van Elteren test, primary set (added after the "
              "analyses were reported).", ["6.68 (1.51–29.47)", "q = 0.00020", "z = 1.76"]),
    },
    "FigureS5": {
        "A": ("Classifier validation: reported v predicted secretory/non-secretory phase, with accuracy and 95% CI "
              "(GSE266265 authors' phase set added, not pre-specified).",
              ["9/10 correct, 90%", "13/15 correct, 87%", "42/42 correct, 100%"]),
        "B": ("Predicted phase by cohort and group in the primary P1 set.", ["4 + 22", "1 + 2"]),
    },
    "FigureS6": {
        "A": ("Tie-aware v submitted donor-level significance calls by Mann-Whitney path (exact: both arms <= 12 "
              "donors; normal approximation otherwise).", ["6 calls", "95 calls", "68.0% → 66.3%"]),
        "B": ("Medians weighted per comparison, per setting and per dataset.", ["0.836", "70.4%", "6,111 units"]),
        "C": ("Donor and cell reuse across the 523 analysed settings.",
              ["224/523 settings (42.8%)", "1,684/5,721 persons (29.4%)"]),
        "D": ("Dementia split: single-type v multi-type settings, against the other 11 diseases with >= 100 "
              "comparisons.", ["all three tests: 0.000", "donor 0.050", "0.745"]),
    },
    "FigureS7": {
        "A": ("Gene-detection rate of all 60 segments by segment type and tissue, with the 10% threshold.",
              ["10 of 60 segments", "5 fail"]),
        "B": ("SP5: single-cell M2 programme score in macrophage segments, paired.", ["P = 0.1875", "4/5 up"]),
        "C": ("SP7: contamination scores (stromal, mesothelial, epithelial), lesion minus eutopic per patient.",
              ["P = 0.625", "P = 0.4375"]),
        "D": ("SP6: paired differential expression of macrophage segments (volcano), composite genes labelled.",
              ["7,405 genes, 5 pairs", "BH q < 0.05: 0 genes", "lowest q = 0.893"]),
    },
    "FigureS8": {
        "A": ("S3: endometrioma minus eutopic logit differences within 3 women for 11 states, medians; "
              "pre-specified as descriptive, so no test.", ["2/3", "0/3", "GSE213216 pt11"]),
        "B": ("M2 programme, NOT PRE-SPECIFIED: difference in mean M2 score in the P1 design (primary and "
              "sensitivity sets) and the S2 design.", ["+0.071, P = 0.37", "−0.026, P = 0.97"]),
        "C": ("M2 programme per woman, eutopic v lesion (12 women), NOT PRE-SPECIFIED.", ["NOT PRE-SPECIFIED"]),
    },
}

VALUES_NOT_PLOTTED = [
    "Figure 1A: the quasi-binomial F-test column (qb_F) of benchmark_figdata_fpr_long.csv is not drawn; the brief names three tests and the Wald version is shown.",
    "Figure 1A/1C/S6: the donor-level Mann-Whitney test is labelled 'Donor-level Mann-Whitney', not 'exact': the benchmark used the exact distribution only when both arms have <= 12 donors and the normal approximation otherwise (benchmark_B4_ties.csv).",
    "Figure 1C: benchmark_B4_reuse_sensitivity.csv flags all five rows post_hoc = True (the table was added after B4); the reference row ('all analysed settings') reproduces the pre-specified B1 values and is labelled pre-specified as the brief asks.",
    "Figure 3C/3E: the CD4T_coderule rows of S1_all_states_P1_design.csv and S2_paired_lesion_vs_eutopic.csv are not drawn (they are in Supplementary Tables S4 and S5); cDC (outside the BH family) is drawn in 3C below a rule with its unadjusted P and omitted from 3E.",
    "Figure 4A: the P for the 3 QC-passing pairs (0.25) comes from the QC-passing data renormalised (geomx_paired_tests.csv, data_version qc_pass); the per-patient composite values of that data version are not drawn - the lines are the all-60-segment values.",
    "Figure 4D: the observed paired mean difference exceeds all 10,000 null sets; the table's empirical P is 0 and is printed as 'P < 0.0001' (the add-one value 9.999e-05 is not printed).",
    "Figure S4A: the archived code's Treg rule labels 0 cells, so no P1 estimate exists in the tables; the row reads 'not estimable'. S5a (van Elteren) has a z statistic and no interval.",
    "Figure S5: periovulatory samples were not scored by the classifier and do not appear.",
    "Figure S7D: IL10 fails the limit-of-quantification filter and is not in the paired DE table, so 8 of the 9 composite genes are labelled.",
    "Figure S2A: GSM6634272, GSM6634273 and GSM6634274 (GSE213216) have no processed matrix in GEO, were not loaded and are listed on the panel instead of plotted.",
    "Figure 2C: GSE213216 patient 3 (a woman without endometriosis) has no cells in the atlas (her sample GSM6634274 is one of the three not loaded), so she appears in no row.",
    "Figure S1: the survey counts are provisional (one reviewer; 42 records without accessible full text not counted) and are labelled so.",
]

DATA_NOTES = [
    "data/interim/donor_clinical_revision.csv: column donor_status_in_donor_metadata_revision still reads 'endometriosis' for GSE213216 patients 3, 6, 12 and 15, whom commit 904166c relabelled as women without endometriosis (donor_status_publication = 'no endometriosis'; status_flag = DISAGREES). No figure uses this column; Supplementary Table S2 reproduces the file as stored.",
    "data/interim/donor_metadata_revision.csv: eligible_P1 = False for GSE214411 N5-N7 (GSM7277296-GSM7277298), the plan-time eligibility. Under Addendum B they are controls in the primary set; the added analysis_set column of Supplementary Table S1 shows this.",
    "results/tables/revision/benchmark_B4_reuse_sensitivity.csv: post_hoc = True on the reference row (see Figure 1C above).",
    "Literal 'NA' strings in benchmark_B3_R_crosscheck_summary.csv (Supplementary Table S9) and in donor_clinical_status_discrepancies.csv (not in the workbook) are kept as text.",
]


def strings_of(m, letter):
    st = m["strings"][letter]
    out = []
    for k in ("title", "labels", "texts", "legend", "xticks", "yticks"):
        out += st.get(k, [])
    return " || ".join(out)


def main():
    man = list(csv.DictReader((FINAL / "figure_manifest.csv").open()))
    spec = importlib.util.spec_from_file_location("supp", REPO / "scripts" / "revision" / "build_supp_tables_revision.py")
    supp = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(supp)
    wb = load_workbook(XLSX, read_only=True)

    L = ["# Revision figures and supplementary tables: build report", "",
         "Manuscript: Frontiers in Immunology 2020897 (major revision). Generated by "
         "`scripts/revision/figures/build_figures_report.py`.", "",
         "Every plotted number comes from the existing tables in `results/tables/revision/` (and "
         "`atlas_umap_subsample_100k.csv.gz`, `atlas_rebuild_summary.json`, `immune_treg_vs_submitted_summary.json`). "
         "The only quantities computed in the figure scripts are descriptive summaries of those tables: medians, "
         "quartiles and 5th-95th percentiles (box plots), counts of donors, and percentages formed from stored "
         "counts (Figure 2C, S2B, S2C, S6C). P1 is labelled with the Addendum B wording throughout: the immune "
         "track's 'conditional' set is the primary analysis, \"primary (N5-N7 included)\" (30 control v 41 eutopic "
         "donors), its 'primary'-labelled set is the sensitivity analysis, \"sensitivity (N5-N7 excluded)\" (27 v 41). "
         "Checks asserted in the build scripts: primary P1 donor-level OR 1.247 (95% CI 0.962-1.618), P = 0.094; "
         "pooled-cell P on the same donors 4.87e-05; not upheld 68.0% (3,425/5,034) overall and 61.45% "
         "(1,363/2,218) at >= 10 donors; every GeoMx P printed equals geomx_paired_tests.csv.", "",
         "## Rebuild", "", "```",
         "python scripts/revision/figures/build_Figure1.py   # ... build_Figure4.py, build_FigureS1.py ... build_FigureS8.py",
         "python scripts/revision/figures/build_figure_manifest.py",
         "python scripts/revision/build_supp_tables_revision.py",
         "python scripts/revision/figures/build_figures_report.py", "```", "",
         "Outputs: `results/figures/revision/final/<figure>.{pdf,tif,png}` (PDF with embedded fonts; TIFF 600 dpi "
         "RGB, LZW, no alpha; PNG 300 dpi), `meta/<figure>.json` (machine-readable audit and provenance), "
         "`figure_manifest.csv`, `docs/revision/figure_panel_provenance.md` (per panel: sources, columns, filters "
         "and every number drawn), `supplementary/revision/Supplementary_Tables_revision.xlsx`.", "",
         "## Format checks (measured on the exported files)", "",
         "| Figure | PDF size (mm) | TIFF size (mm) | Smallest font (pt) | Text overlaps | Fonts embedded |",
         "|---|---|---|---|---|---|"]
    by = {(r["figure"], r["format"]): r for r in man}
    for n in FIGS:
        p, t = by[(n, "PDF")], by[(n, "TIFF")]
        L.append(f"| {n} | {p['width_mm']} x {p['height_mm']} | {t['width_mm']} x {t['height_mm']} | "
                 f"{p['min_font_pt']} | {p['real_overlaps']} | {p['fonts_embedded']} |")
    L += ["", "Limits: width <= 180 mm, height <= 247 mm, smallest text >= 8 pt, no text overlaps (fit_width.check "
          "and real_overlaps on the rendered figure; rotated-text and off-canvas checks also 0). Each figure was "
          "also viewed at full size after its last change; the automated check does not test text against lines "
          "or markers, so those collisions were found and fixed by eye (final pass: Figure 2C footnote and height, "
          "4F labels, S1 box spacing, S3C axis label, S4A legend spacing, S6B/D labels and clipped markers, S7D "
          "leader lines and P = 0.05 line, S8B/C text against the interval line and the axis).", "",
          "## Figures and panels", ""]
    for n in FIGS:
        m = json.loads((FINAL / "meta" / f"{n}.json").read_text())
        L += [f"### {n}. {HEAD[n]}", ""]
        assert set(m["panels"]) == set(DESC[n]), n
        for letter in m["panels"]:
            title = " ".join(m["strings"][letter]["title"])
            desc, must = DESC[n][letter]
            drawn = strings_of(m, letter)
            for v in must:
                assert v in drawn, (n, letter, v)
            L.append(f"- **{letter}: {title}.** {desc}")
        L.append("")
    L += ["## Values not plotted from the existing tables", ""] + [f"- {v}" for v in VALUES_NOT_PLOTTED] + [""]
    L += ["## Data issues seen in existing files (left unchanged)", ""] + [f"- {v}" for v in DATA_NOTES] + [""]
    L += ["## Supplementary tables workbook", "",
          "`supplementary/revision/Supplementary_Tables_revision.xlsx`, built by "
          "`scripts/revision/build_supp_tables_revision.py`. Each sheet: A1 = title, row 2 blank, header in row 3, "
          "data from row 4, panes frozen under the header, no index column. Values are written as stored (text "
          "converted to numbers only when it is a plain decimal number; no rounding; 'NA' kept as text); no column "
          "is renamed. Added columns: `analysis_set` (T1, T3, T4; Addendum B wording) and, on sheets that stack "
          "several files, a first column `source_table` naming the file of each row (T4, T5, T7-T10).", "",
          "| Sheet | Title | Data rows | Columns | Source files |", "|---|---|---|---|---|"]
    for k, title in supp.TITLES.items():
        ws = wb[k]
        L.append(f"| {k} | {title} | {ws.max_row - 3:,} | {ws.max_column} | "
                 + ", ".join(f"`{Path(s).name}`" for s in supp.SOURCES[k]) + " |")
    L += ["", "Not in the workbook (outside the ten specified tables): the M2-programme tables "
          "(`M2_programme_descriptive.csv`, `M2_programme_S2_per_donor.csv`; drawn in Figure S8, not pre-specified), "
          "the S6 power curve (`S6_power_curve.csv`, drawn in Figure 3D), the S7 classifier validation and phase "
          "tables (`S7_validation.csv`, `S7_phase_by_group_conditional.csv`; Figure S5), the competitive-null "
          "draws (`geomx_competitive_null*.csv`; Figure 4D) and the figure-data tables (`benchmark_figdata_*.csv`, "
          "`atlas_*`, `immune_*`). They remain in `results/tables/revision/`.", ""]
    OUT.write_text("\n".join(L) + "\n")
    return VALUES_NOT_PLOTTED


if __name__ == "__main__":
    v = main()
    print(OUT.relative_to(REPO), len(v), "values-not-plotted notes")
