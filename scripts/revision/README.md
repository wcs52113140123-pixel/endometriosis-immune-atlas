# Current analysis: run order

Every command runs from the repository root. The analysis plan, its two addenda and the list of
deviations are in `docs/ANALYSIS_PLAN_revision.md` and `docs/revision/deviations_R1.md`.

Large intermediate files (downloaded matrices, AnnData objects, Census extracts, full texts) are
written under `$EAOC_SCRATCH_ROOT`, which defaults to `./scratch` (ignored by git). Set it to a disk
with space before starting; `EAOC_SCRATCH` (immune track) and `EAOC_LIT_SCRATCH` (literature track)
override single tracks. Result tables are written to `results/tables/revision/`, figures to
`results/figures/revision/final/` and the analysis reports to `docs/revision/`.

## 1. Single-cell data, atlas and annotation

```bash
python  scripts/00_download_data.py                           # cohorts already used in the first submission
python  scripts/revision/R0_fetch_raw_data.py                  # GSE247695, missing GSE213216 samples, GSE266265 object
Rscript scripts/revision/R1a_extract_GSE266265.R \
        $EAOC_SCRATCH_ROOT/immune/GSE266265/GSE266265_EndoAtlas.rds \
        $EAOC_SCRATCH_ROOT/immune/GSE266265                    # counts from the deposited object
python  scripts/revision/R1_build_benign_atlas.py load        # per-cohort QC'd count matrices
python  scripts/revision/R1_build_benign_atlas.py integrate   # concatenation, Harmony, lineages
python  scripts/revision/R1_build_benign_atlas.py report      # QC and concordance tables
python  scripts/revision/R2_immune_annotation.py              # immune states, Treg rule of the plan
Rscript scripts/revision/R2a_cycle_reference_pseudobulk.R     # cycle-phase reference (GSE111976)
python  scripts/revision/R2b_cycle_phase_classifier.py        # phase prediction and validation
```

## 2. Donor-level tests (P1, S1-S7) and Addendum B

```bash
python  scripts/revision/R3_composition_tests.py              # counts and tests; fits models with R3_models.R
                                                              # (set R3_RSCRIPT to an Rscript with lme4)
python  scripts/revision/R3_write_immune_report.py            # docs/revision/immune_composition_report.md
Rscript scripts/revision/R6_addendumB_sensitivity.R           # Addendum B sensitivity analyses
python  scripts/revision/R7_apply_addendumB_labels.py         # Addendum B labels in the donor tables
```

## 3. GeoMx re-analysis (GSE263897)

```bash
python  scripts/revision/R4a_burns2025_published_values.py    # once: values published by the original authors
python  scripts/revision/R4_geomx_reanalysis.py               # QC from the raw DCC files, SP1-SP7
Rscript scripts/revision/R4c_limma_crosscheck.R               # cross-check of the paired moderated t-test
python  scripts/revision/R4b_spatial_report.py                # docs/revision/spatial_report.md
```

## 4. Calibration benchmark (CZ CELLxGENE Census, release 2025-11-08)

```bash
python  scripts/revision/R5_census_pull.py                    # cell metadata from the pinned release
python  scripts/revision/R5_benchmark_revision.py             # permutations, strata, reuse, ties
Rscript scripts/revision/R5_qb_crosscheck.R                   # cross-check of the quasi-binomial model
python  scripts/revision/R5_benchmark_figure.py
python  scripts/revision/R5_benchmark_report.py               # docs/revision/benchmark_report.md
```

## 5. Literature: references, survey and clinical information

`lit_01` to `lit_14` run in numeric order; `litlib.py` holds their shared functions. Screening
(`lit_05_survey_screen.py`) and extraction (`lit_07_survey_extract.py`) were assisted by a language
model and need a Python environment that provides the `host.llm` interface; their decisions, with the
supporting quotations, are saved in `results/tables/revision/survey_screening.csv` and
`survey_extraction_raw.csv`, and every included study was checked by an analyst
(`docs/revision/literature_report.md`). The other steps query PubMed, Crossref and GEO.

## 6. Figures and supplementary tables

```bash
for f in scripts/revision/figures/build_Figure*.py; do python "$f"; done
python  scripts/revision/figures/build_figure_manifest.py     # measured size, type and overlap per figure
python  scripts/revision/figures/build_figures_report.py      # docs/revision/figures_report.md
python  scripts/revision/build_supp_tables_revision.py        # supplementary tables, in the order built
```

The supplementary figures and tables were renumbered in order of first citation in the manuscript;
`docs/revision/supp_renumbering_R1.json` maps the built numbers to the published ones, and
`python scripts/revision/renumber_supp_R1.py` applies it to the workbook and the figure files. Each panel's
source table, filters and every number drawn are listed in `docs/revision/figure_panel_provenance.md`
(built numbering).
