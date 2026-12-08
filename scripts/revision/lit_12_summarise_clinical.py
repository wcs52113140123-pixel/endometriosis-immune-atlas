"""Step 4e of the literature track: per-cohort summary of donor clinical metadata, and cross-checks
against the fixed sample list.

Reads data/interim/donor_clinical_revision.csv and data/interim/donor_metadata_revision.csv and writes
  results/tables/revision/donor_clinical_summary_by_cohort.csv   counts per cohort x donor status x field value
  results/tables/revision/donor_clinical_crosschecks.csv          sample-level consequences of status corrections
so that every number quoted in docs/revision/literature_report.md comes from a file.

Run from the repository root:
    python scripts/revision/lit_12_summarise_clinical.py
"""
import pandas as pd


def main():
    c = pd.read_csv("data/interim/donor_clinical_revision.csv", dtype=str).fillna("")
    rev = pd.read_csv("data/interim/donor_metadata_revision.csv", dtype=str).fillna("")
    rows = []
    fields = ["donor_status_publication", "rasrm_stage", "severity_group_as_reported", "cycle_phase_as_reported",
              "hormonal_treatment_as_reported", "gynecologic_comorbidity_as_reported", "minor_exclusion_flag"]
    for ds, g in c.groupby("dataset"):
        rows.append({"dataset": ds, "donor_status_publication": "(all)", "field": "n_donors", "value": "", "n": len(g)})
        for st, gg in g.groupby("donor_status_publication"):
            rows.append({"dataset": ds, "donor_status_publication": st, "field": "n_donors", "value": "", "n": len(gg)})
            for f in fields[1:]:
                vals = gg[f].replace("", "(blank)")
                if f == "hormonal_treatment_as_reported":
                    vals = vals.str.split(";").str[0]
                for v, n in vals.value_counts().items():
                    rows.append({"dataset": ds, "donor_status_publication": st, "field": f, "value": v, "n": n})
            ages = pd.to_numeric(gg.age, errors="coerce").dropna()
            if len(ages):
                rows.append({"dataset": ds, "donor_status_publication": st, "field": "age_median_min_max",
                             "value": f"{ages.median():g} ({ages.min():g}-{ages.max():g})", "n": len(ages)})
    pd.DataFrame(rows).to_csv("results/tables/revision/donor_clinical_summary_by_cohort.csv", index=False)

    # sample-level consequences of the GSE213216 status corrections
    bad = c[c.status_flag == "DISAGREES"].donor_id.tolist()
    x = rev[rev.donor_id.isin(bad)][["dataset", "gsm", "title", "donor_id", "donor_status", "tissue_class",
                                       "anatomic_site", "in_submitted_S1", "eligible_P1", "eligible_S2", "in_atlas_rebuild"]].copy()
    x = x.merge(c[["donor_id", "donor_status_publication", "age", "hormonal_treatment_as_reported",
                   "gynecologic_comorbidity_as_reported"]], on="donor_id", how="left")
    x["check"] = "donor_status in sample list disagrees with the primary publication"
    # GSE203191: lanes listed as donors
    lanes = rev[rev.dataset == "GSE203191"][["dataset", "gsm", "title", "donor_id", "donor_status", "tissue_class",
                                             "anatomic_site", "in_submitted_S1", "eligible_P1", "eligible_S2", "in_atlas_rebuild"]].copy()
    lab = pd.read_csv("results/tables/revision/gse203191_lane_by_phenotype.csv", dtype=str)
    piv = lab.pivot_table(index="gsm", columns="pheno", values="n_subjects", aggfunc="first").fillna("0")
    lanes["subjects_in_lane_by_phenotype"] = lanes.gsm.map(
        lambda g: "; ".join(f"{k}={v}" for k, v in piv.loc[g].items()) if g in piv.index else "")
    lanes["check"] = "GEO sample is a multiplexed lane, not a donor (Shih et al. 2022 Methods; authors' per-cell table)"
    # GSE266265 controls with a lesion flag in the source
    inc = c[c.notes.str.contains("SOURCE INCONSISTENCY")]
    y = rev[rev.donor_id.isin(inc.donor_id)][["dataset", "gsm", "title", "donor_id", "donor_status", "tissue_class",
                                               "anatomic_site", "in_submitted_S1", "eligible_P1", "eligible_S2", "in_atlas_rebuild"]].copy()
    y["check"] = "non-ENDO donor with Endometrioma = True in Duempelmann et al. Supplementary Data 1"
    # GSE214411 N5-N7
    z = rev[(rev.dataset == "GSE214411") & rev.title.isin(["N5", "N6", "N7"])][["dataset", "gsm", "title", "donor_id", "donor_status",
                                                                               "tissue_class", "anatomic_site", "in_submitted_S1",
                                                                               "eligible_P1", "eligible_S2", "in_atlas_rebuild"]].copy()
    z["check"] = "control status depends on the primary publication (Addendum A.2); see report question (a)"
    out = pd.concat([x, lanes, y, z], ignore_index=True)

    # clinical profile of the donors that the locked plan puts into P1 and S2
    elig = rev.groupby("donor_id").agg(P1=("eligible_P1", lambda v: (v == "True").any()),
                                         S2=("eligible_S2", lambda v: (v == "True").any()),
                                         status=("donor_status", "first")).reset_index()
    m = elig.merge(c, on="donor_id", how="left")
    def horm(v):
        v = str(v)
        if v.startswith("oral contraceptive: none") or v.startswith("none") or v == "no":
            return "no hormonal treatment reported"
        if v.startswith("oral contraceptive:") or v.startswith("yes"):
            return "hormonal treatment"
        return "not reported" if not v else v
    m["hormone_group"] = m.hormonal_treatment_as_reported.map(horm)
    rows2 = []
    for analysis in ("P1", "S2"):
        g = m[m[analysis]]
        for (ds, st), gg in g.groupby(["dataset", "status"]):
            for f in ("hormone_group", "cycle_phase_as_reported", "rasrm_stage", "severity_group_as_reported"):
                for v, n in gg[f].replace("", "(blank)").value_counts().items():
                    rows2.append({"analysis": analysis, "dataset": ds, "donor_status_in_sample_list": st, "field": f,
                                  "value": v, "n_donors": n, "of": len(gg)})
    pd.DataFrame(rows2).to_csv("results/tables/revision/donor_clinical_P1_S2_profile.csv", index=False)
    out.to_csv("results/tables/revision/donor_clinical_crosschecks.csv", index=False)
    print(out[["dataset", "gsm", "title", "donor_id", "tissue_class", "in_submitted_S1", "eligible_P1", "eligible_S2", "check"]].to_string(index=False))


if __name__ == "__main__":
    main()
