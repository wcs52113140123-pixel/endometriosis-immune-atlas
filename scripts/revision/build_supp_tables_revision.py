#!/usr/bin/env python
"""Build supplementary/revision/Supplementary_Tables_revision.xlsx (Supplementary Tables S1-S10).

Run from the repository root:  python scripts/revision/build_supp_tables_revision.py

Layout of every sheet (journal/production rule): cell A1 = the table title, row 2 blank or a one-line note (NOTES), header in
row 3, data from row 4, panes frozen under the header, no index column.

Values are written as stored in the source CSV files: every field is read as text and converted
to a number only when the text is a plain decimal number (no leading zeros), so nothing is
rounded and identifiers keep their exact form; 'True'/'False' become Excel booleans; empty fields
stay empty; any other text (including 'NA') is written verbatim. Column names are not changed.
Two columns are added where needed:
  * analysis_set  - the Addendum B wording for the P1 sets (T1, T3, T4): the immune track's
                    'conditional' set is the PRIMARY analysis, "primary (N5-N7 included)"; its
                    'primary'-labelled set is the SENSITIVITY analysis, "sensitivity (N5-N7 excluded)".
  * source_table  - first column of every sheet that stacks several source files (T4, T5, T7-T10),
                    naming the file each row comes from; columns of all sources are united in order
                    of first appearance, cells a source does not have are left empty.
"""

import re
from pathlib import Path

import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter

REPO = Path(__file__).resolve().parents[2]
TAB = REPO / "results" / "tables" / "revision"
OUT = REPO / "supplementary" / "revision" / "Supplementary_Tables_revision.xlsx"

P_PRIMARY = "primary (N5-N7 included)"
P_SENS = "sensitivity (N5-N7 excluded)"
SET_MAP = {"conditional": P_PRIMARY, "primary": P_SENS,
           "primary (N5-N7 in)": P_PRIMARY,
           "primary without sample73": P_PRIMARY + ", without GSE266265 sample73 (Addendum B.4a)"}

TITLES = {
    "T1": "Supplementary Table S1. GEO samples, donors, tissue classes and analysis eligibility.",
    "T2": "Supplementary Table S2. Donor clinical information extracted from the source publications.",
    "T3": "Supplementary Table S3. Immune-cell counts per donor, tissue class and immune state.",
    "T4": "Supplementary Table S4. Donor-level case-control tests in eutopic versus control endometrium (P1, S1, S4-S7).",
    "T5": "Supplementary Table S5. Within-woman paired comparisons of lesion and eutopic endometrium (S2, S3).",
    "T6": "Supplementary Table S6. Patient-level GeoMx values for every segment type and score.",
    "T7": "Supplementary Table S7. GeoMx quality control and tests (SP1-SP7).",
    "T8": "Supplementary Table S8. Cross-disease benchmark: settings and per-comparison results.",
    "T9": "Supplementary Table S9. Cross-disease benchmark: strata, sensitivity analyses and construction defects.",
    "T10": "Supplementary Table S10. Structured literature survey: included studies and statistical unit.",
}

SOURCES = {
    "T1": ["data/interim/donor_metadata_revision.csv"],
    "T2": ["data/interim/donor_clinical_revision.csv"],
    "T3": ["results/tables/revision/donor_tissue_state_counts.csv"],
    "T4": ["results/tables/revision/P1_treg_eutopic_vs_control.csv",
           "results/tables/revision/S1_all_states_P1_design.csv",
           "results/tables/revision/addendumB_P1_S1_sample73.csv",
           "results/tables/revision/addendumB_mast_sensitivity.csv",
           "results/tables/revision/S4_sample_level_glmm.csv",
           "results/tables/revision/S5_robustness.csv",
           "results/tables/revision/S6_minimum_detectable_ratio.csv",
           "results/tables/revision/S7_cycle_phase_sensitivity.csv"],
    "T5": ["results/tables/revision/S2_paired_lesion_vs_eutopic.csv",
           "results/tables/revision/S2_per_donor_differences.csv",
           "results/tables/revision/S3_endometrioma_vs_eutopic_summary.csv",
           "results/tables/revision/S3_endometrioma_vs_eutopic_per_donor.csv"],
    "T6": ["results/tables/revision/geomx_patient_level_values.csv"],
    "T7": ["results/tables/revision/geomx_burns2025_qc_parameters.csv",
           "results/tables/revision/geomx_reproduction_check.csv",
           "results/tables/revision/geomx_segment_qc.csv",
           "results/tables/revision/geomx_qc_summary.csv",
           "results/tables/revision/geomx_negprobe_qc.csv",
           "results/tables/revision/geomx_gene_loq_filter.csv",
           "results/tables/revision/geomx_paired_tests.csv",
           "results/tables/revision/geomx_competitive_null_summary.csv",
           "results/tables/revision/geomx_macrophage_paired_DE_summary.csv",
           "results/tables/revision/geomx_macrophage_paired_DE.csv",
           "results/tables/revision/geomx_macrophage_paired_DE_qcdata.csv",
           "results/tables/revision/geomx_DE_limma_crosscheck.csv",
           "results/tables/revision/geomx_decision_rule.csv",
           "results/tables/revision/geomx_posthoc_composite_vs_published_macrophage_counts.csv"],
    "T8": ["results/tables/revision/benchmark_settings_revision.csv",
           "results/tables/revision/benchmark_tests_revision.csv"],
    "T9": ["results/tables/revision/benchmark_B1_strata.csv",
           "results/tables/revision/benchmark_B2_sidedness.csv",
           "results/tables/revision/benchmark_B3_agreement.csv",
           "results/tables/revision/benchmark_B3_R_crosscheck_summary.csv",
           "results/tables/revision/benchmark_B4_reconciliation.csv",
           "results/tables/revision/benchmark_B4_donor_reuse.csv",
           "results/tables/revision/benchmark_B4_weighting.csv",
           "results/tables/revision/benchmark_B4_ties.csv",
           "results/tables/revision/benchmark_B4_implementation_notes.csv",
           "results/tables/revision/benchmark_B4_reuse_sensitivity.csv",
           "results/tables/revision/benchmark_B5_by_disease.csv",
           "results/tables/revision/benchmark_B5_dementia_split.csv",
           "results/tables/revision/benchmark_B5_dementia_settings.csv"],
    "T10": ["docs/revision/survey_statistical_unit.csv",
            "results/tables/revision/survey_flow.csv",
            "results/tables/revision/survey_counts_by_category.csv",
            "results/tables/revision/survey_fulltext_exclusions.csv"],
}

INT_RE = re.compile(r"-?(?:0|[1-9]\d*)")
FLOAT_RE = re.compile(r"-?(?:0|[1-9]\d*)(?:\.\d+)?(?:[eE][-+]?\d+)?|-?\.\d+(?:[eE][-+]?\d+)?")
ILLEGAL = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f]")


def cell(v):
    """Stored text -> Excel value without rounding."""
    if v is None or v == "":
        return None
    if v in ("True", "False"):
        return v == "True"
    if INT_RE.fullmatch(v):
        n = int(v)
        return n if abs(n) < 2 ** 53 else v
    if FLOAT_RE.fullmatch(v):
        f = float(v)
        assert repr(f) == v or float(repr(f)) == float(v)
        return f
    assert not ILLEGAL.search(v), f"illegal character in {v[:40]!r}"
    return v


def load(rel):
    return pd.read_csv(REPO / rel, dtype=str, keep_default_na=False, na_values=[])


def p1_membership(row):
    parts = []
    if row["set_P1_conditional"] == "True":
        parts.append("P1 " + P_PRIMARY)
    if row["set_P1_primary"] == "True":
        parts.append("P1 " + P_SENS)
    if row["set_S2"] == "True":
        parts.append("S2")
    if row["set_S3"] == "True":
        parts.append("S3")
    return "; ".join(parts) if parts else "none (atlas only)"


def sheet_T1():
    d = load(SOURCES["T1"][0])
    u = load(SOURCES["T3"][0])
    u["analysis_set"] = u.apply(p1_membership, axis=1)
    g2set = {}
    for r in u.itertuples():
        for g in r.gsms.split(";"):
            g2set.setdefault(g.strip(), []).append(r.analysis_set)
    def f(r):
        if r["gsm"] in g2set:
            return " | ".join(dict.fromkeys(g2set[r["gsm"]]))
        return "none (not in the atlas)" if r["in_atlas_rebuild"] == "False" else "none (no unit: no processed matrix)"
    d["analysis_set"] = d.apply(f, axis=1)
    return d


def sheet_T3():
    d = load(SOURCES["T3"][0])
    d["analysis_set"] = d.apply(p1_membership, axis=1)
    return d


def sheet_T4():
    frames = []
    for rel in SOURCES["T4"]:
        d = load(rel)
        name = Path(rel).name
        if "set" in d.columns:
            assert set(d["set"]) <= set(SET_MAP), (name, set(d["set"]))
            d["analysis_set"] = d["set"].map(SET_MAP)
        else:   # addendumB_mast_sensitivity.csv: computed on the N5-N7-included donors (30 v 41)
            assert set(d.n_control) == {"30", "3", "7", "20"} and name == "addendumB_mast_sensitivity.csv"
            assert d.loc[d.cohort == "GSE214411", "n_control"].iloc[0] == "7"
            d["analysis_set"] = P_PRIMARY
        d.insert(0, "source_table", name)
        frames.append(d)
    return stack(frames)


def stack(frames):
    cols = []
    for d in frames:
        for c in d.columns:
            if c not in cols:
                cols.append(c)
    out = pd.concat([d.reindex(columns=cols) for d in frames], ignore_index=True)
    return out.fillna("")


def sheet_multi(key):
    frames = []
    for rel in SOURCES[key]:
        d = load(rel)
        d.insert(0, "source_table", Path(rel).name)
        frames.append(d)
    return stack(frames)


# A one-line note in row 2 where a column would otherwise read as a contradiction.
NOTES = {
    "T1": ("eligible_P1 and eligible_S2 give eligibility under the analysis plan as registered; analysis_set gives "
           "the sets of the reported analyses after Addendum B, in which GSE214411 N5-N7 are controls in the "
           "primary set."),
}


def write(wb, key, df):
    ws = wb.create_sheet(key)
    ws["A1"] = TITLES[key]
    ws["A1"].font = Font(bold=True)
    if key in NOTES:
        ws["A2"] = NOTES[key]
        ws["A2"].font = Font(italic=True)
    for j, c in enumerate(df.columns, start=1):
        ws.cell(row=3, column=j, value=c).font = Font(bold=True)
    for i, row in enumerate(df.itertuples(index=False, name=None), start=4):
        for j, v in enumerate(row, start=1):
            x = cell(v)
            if x is not None:
                ws.cell(row=i, column=j, value=x)
    ws.freeze_panes = "A4"
    for j, c in enumerate(df.columns, start=1):
        w = max([len(str(c))] + [len(str(v)) for v in df.iloc[:200, j - 1]])
        ws.column_dimensions[get_column_letter(j)].width = min(max(8, w + 2), 45)
    return ws


def main():
    sheets = {
        "T1": sheet_T1(), "T2": load(SOURCES["T2"][0]), "T3": sheet_T3(), "T4": sheet_T4(),
        "T5": sheet_multi("T5"), "T6": load(SOURCES["T6"][0]), "T7": sheet_multi("T7"),
        "T8": sheet_multi("T8"), "T9": sheet_multi("T9"), "T10": sheet_multi("T10"),
    }
    # every source row is present exactly once
    for k, df in sheets.items():
        n = sum(len(load(r)) for r in SOURCES[k])
        assert len(df) == n, (k, len(df), n)
    # Addendum B check on T4: the primary P1 row
    t4 = sheets["T4"]
    r = t4[(t4.source_table == "P1_treg_eutopic_vs_control.csv") & (t4.analysis_set == P_PRIMARY)
           & t4.analysis.str.startswith("P1 donor-level") & (t4.cohort == "all")].iloc[0]
    assert (round(float(r.OR), 3), round(float(r.ci_lo), 3), round(float(r.ci_hi), 3), round(float(r.p), 3)) == \
        (1.247, 0.962, 1.618, 0.094)
    wb = Workbook()
    wb.remove(wb.active)
    for k in TITLES:
        write(wb, k, sheets[k])
    OUT.parent.mkdir(parents=True, exist_ok=True)
    wb.save(OUT)
    for k, df in sheets.items():
        print(k, df.shape[0], "rows x", df.shape[1], "columns")
    print(OUT.relative_to(REPO))


if __name__ == "__main__":
    main()
