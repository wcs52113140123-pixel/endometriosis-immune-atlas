"""Step 4c of the literature track: recover donor-level labels for GSE203191 (menstrual effluent,
Shih et al. 2022 BMC Med 20:315).

The 11 GEO samples of GSE203191 are 10x lanes, not donors: the publication states that five subjects
were pooled per lane "with at least one of each phenotype per run" and demultiplexed with Demuxlet.
The authors' GEO deposit includes a series-level per-cell table (GSE203191_Shih_endo_meta_frame.tsv.gz)
with columns subjectID, pheno (Control / Endometriosis / Symptomatic), prep (whole ME / ME-tissue),
run (= GEO sample title) and barcode. This script downloads that file and summarises it per subject
and per lane. No label is inferred: every label comes from the authors' table.

Run from the repository root:
    python scripts/revision/lit_08_gse203191_subject_labels.py
Writes:
    results/tables/revision/gse203191_subject_labels.csv  (one row per subjectID)
    results/tables/revision/gse203191_lane_by_phenotype.csv (cells and subjects per GEO lane x phenotype)
    <SCRATCH>/geo/GSE203191_suppl/ (raw downloads)
"""
import os
import sys
import urllib.request

import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import litlib as L  # noqa: E402

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE203nnn/GSE203191/suppl/"
FILES = ["GSE203191_Shih_endo_meta_frame.tsv.gz", "GSE203191_metadata.xlsx"]
OUT = os.path.join(L.SCRATCH, "geo", "GSE203191_suppl")


def main():
    os.makedirs(OUT, exist_ok=True)
    for f in FILES:
        p = os.path.join(OUT, f)
        if not os.path.exists(p):
            urllib.request.urlretrieve(BASE + f, p)
    m = pd.read_csv(os.path.join(OUT, FILES[0]), sep="\t")
    # GEO sample accession for each lane title
    ch = pd.read_csv("results/tables/revision/lit_geo_sample_characteristics.csv")
    lane2gsm = (ch[ch.series == "GSE203191"][["gsm", "title"]].drop_duplicates()
                .assign(key=lambda d: d.title.str.lower()).set_index("key").gsm.to_dict())
    m["gsm"] = m.run.str.lower().map(lane2gsm)
    subj = (m.groupby("subjectID")
            .agg(pheno=("pheno", lambda s: ";".join(sorted(s.unique()))),
                 n_pheno_values=("pheno", "nunique"),
                 preps=("prep", lambda s: ";".join(sorted(s.unique()))),
                 lanes=("run", lambda s: ";".join(sorted(s.unique()))),
                 gsms=("gsm", lambda s: ";".join(sorted(s.dropna().unique()))),
                 n_cells=("barcode", "size"))
            .reset_index())
    subj.to_csv("results/tables/revision/gse203191_subject_labels.csv", index=False)
    lane = (m.groupby(["run", "gsm", "pheno"])
            .agg(n_cells=("barcode", "size"), n_subjects=("subjectID", "nunique"))
            .reset_index())
    lane.to_csv("results/tables/revision/gse203191_lane_by_phenotype.csv", index=False)
    print("cells", len(m), "subjects", m.subjectID.nunique())
    print(subj.groupby("pheno").agg(subjects=("subjectID", "size"), cells=("n_cells", "sum")).to_string())
    print("subjects in >1 lane:", (subj.lanes.str.count(";") > 0).sum(),
          "| subjects with >1 phenotype value:", (subj.n_pheno_values > 1).sum(),
          "| lanes without GSM match:", m.gsm.isna().sum())


if __name__ == "__main__":
    main()
