# The unit of replication in single-cell studies of the endometriotic immune microenvironment

[Chinese version](README.zh-CN.md)

Analysis code and derived results for a donor-level re-analysis of public single-cell and spatial
data of endometriosis, together with a cross-disease calibration study of the same statistical
question.

Authors: X. Wang, D. Yang, K. Liang, B. Xiong, J. Liao, Z. Wang —
Department of Obstetrics and Gynecology, Affiliated Hospital of Zunyi Medical University, Zunyi,
Guizhou, China.

---

## The question

Cells from one donor are not independent observations, yet case–control single-cell comparisons
are often made with cells rather than donors as the unit, and in endometriosis the unit is often not
reported. This work measures how far pooling cells inflates significance for cell-type composition
across public case–control data, and re-analyses the immune compartment of endometriosis with the
donor as the unit, under an analysis plan fixed in advance (`docs/ANALYSIS_PLAN_revision.md`; its
two addenda and the deviations from it are in `docs/`).

From the abstract of the current manuscript:

> **Results:** Under permuted labels the median false-positive rate was 84% for the pooled-cell test and 4% for the donor-level test. Where the donor-level test could reach significance, 68% of pooled-significant results (3,425 of 5,034) were not upheld at donor level, and 61.5% with at least ten donors per arm. In endometriosis, pooling cells gave a significant Treg difference in each of three case–control cohorts, but in opposite directions (odds ratios 1.84, 1.27 and 0.63). With the donor as the unit no cohort differed, and the combined odds ratio was 1.25 (95% CI 0.96–1.62; P = 0.094); the data had 80% power only for ratios of at least 1.47 or at most 0.68. Among ten immune states only mast cells passed correction, a result resting on one cohort. Within women, lesions held proportionally fewer NK cells than eutopic endometrium (12 of 15 women; q = 0.034). A higher M2-like macrophage score in lesions did not survive the original authors' segment quality control (three pairs; P = 0.25) or adjustment for macrophage content (P = 0.44).
>
> **Conclusion:** Pooled-cell tests are systematically miscalibrated in case–control single-cell data. With the donor as the unit, current public data cannot demonstrate a Treg or macrophage alteration in endometriosis; establishing one requires donor-level tests and more control donors.

The analysis as first submitted tested samples rather than donors and reported a lesion-macrophage
finding that the current version withdraws. Its scripts remain in `scripts/` for comparison; the
current analysis is in `scripts/revision/`.

---

## Layout

```
.
├── scripts/
│   ├── revision/                current analysis; run order in scripts/revision/README.md
│   └── ...                      the analysis as first submitted (superseded)
├── results/
│   ├── tables/revision/         every table behind the numbers in the current manuscript
│   ├── figures/revision/final/  current figures
│   └── tables/, figures/        outputs of the first submission
├── docs/                        analysis plan, deviations and the analysis reports
├── data/
│   ├── README.md                dataset manifest: accessions, role, retrieval
│   ├── interim/                 derived intermediates, including the donor tables
│   └── bulk/                    bulk expression and survival matrices
├── UNIT_OF_REPLICATION.md       documentation for the reusable diagnostic
├── environment.yml              conda environment (python 3.11)
└── requirements.txt             pip equivalent
```

## Running it

```bash
conda env create -f environment.yml && conda activate endo
export EAOC_SCRATCH_ROOT=/path/with/space   # large intermediates; default ./scratch
```

The current analysis runs from the repository root in the order given in
`scripts/revision/README.md`: data retrieval, atlas, annotation, donor-level tests, the GeoMx
re-analysis, the calibration benchmark, the literature survey, and the figures and supplementary
tables.

The analysis as first submitted (superseded) ran as follows; `scripts/run_all.py --list` prints its
steps.

```bash
python scripts/00_download_data.py           # retrieve the public matrices into data/raw
python scripts/01_load_qc_integrate.py       # QC, Harmony integration, lineage annotation
python scripts/05_statistics.py --part all   # sample-level tests, power, method comparison
```

## The diagnostic

`scripts/unit_of_replication.py` applies the same test to any dataset. Give it a donor x cell-type
table and a group label; it runs the pooled-cell and donor-level tests, calibrates both by permuting
the group label across donors, and reports which pooled-significant results survive:

```python
from unit_of_replication import diagnose, risk_note
res = diagnose(df, donor="donor_id", group="group", cell_type="cell_type", case="case")
print(risk_note(res))
```

`UNIT_OF_REPLICATION.md` documents the arguments and the exact Mann-Whitney null used for small
arms.

## Data

All primary data are public. `data/README.md` lists every accession with its role in the analysis
and the retrieval command; `scripts/00_download_data.py` fetches them from the original
repositories.

## Licence and citation

Code is released under the MIT licence (`LICENSE`). The third-party datasets remain under the terms
set by their original depositors. If you use this code, please cite `CITATION.cff`. The snapshot that accompanies the revised
manuscript is archived at Zenodo: https://doi.org/10.5281/zenodo.24976407.

## Fonts

Figures are typeset in Arial at an 11/10/9 pt ladder. Arial is licensed separately and is not
included here; place `ARIAL.TTF`, `ARIALBD.TTF`, `ARIALI.TTF` and `ARIALBI.TTF` in `assets/fonts/`
to reproduce the typography exactly.
