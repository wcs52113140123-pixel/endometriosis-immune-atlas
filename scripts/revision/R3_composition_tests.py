"""
R3_composition_tests.py -- donor-level immune-composition tests of the revision
(docs/ANALYSIS_PLAN_revision.md sections 1, 3, 4; Addendum A; implementation choices in
docs/revision/immune_track_implementation_decisions.md).

Run from the repository root after R2_immune_annotation.py (and R2b_cycle_phase_classifier.py for S7):
    python scripts/revision/R3_composition_tests.py
Models are fitted by scripts/revision/R3_models.R (R with lme4; env 'vegan-r' here:
set R3_RSCRIPT to another Rscript if needed).

Builds
  results/tables/revision/donor_tissue_state_counts.csv  donor x tissue class x immune state counts
      (all atlas samples, incl. units under 100 immune cells, with eligibility flags)
  results/tables/revision/per_donor_composition.csv       figure data: state % per donor unit
  results/tables/revision/GSE203191_per_sample_composition.csv   (no test, plan section 1)
  results/tables/revision/analysis_sets_units.csv          which units enter which analysis, and why not
and passes the analysis sets to R3_models.R, which writes P1_*, S1_*, S2_*, S4_*, S5_*, S6_*, S7_*
and M2_* tables into results/tables/revision/. S3 (descriptive) is written here.
"""
import os, sys, json, subprocess
import numpy as np, pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
_SCRATCH_ROOT = os.environ.get("EAOC_SCRATCH_ROOT", os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "scratch"))  # large intermediates; see scripts/revision/README.md
SCR = os.environ.get("EAOC_SCRATCH", os.path.join(_SCRATCH_ROOT, "immune"))
TAB = os.environ.get("EAOC_TABLES", os.path.join(REPO, "results", "tables", "revision")); os.makedirs(TAB, exist_ok=True)
WORK = os.path.join(SCR, "tests"); os.makedirs(WORK, exist_ok=True)
RSCRIPT = os.environ.get("R3_RSCRIPT", "Rscript")
MIN_IMMUNE = 100
MIN_MACRO_M2 = 20
TEN = ["B", "CD4T", "CD8T", "Macrophage", "Mast", "Mono", "NK", "Plasma", "Treg", "pDC"]


def main():
    meta = pd.read_csv(os.path.join(REPO, "data", "interim", "donor_metadata_revision.csv"))
    cells = pd.read_parquet(os.path.join(SCR, "immune_states", "immune_cells.parquet"))
    # operative annotation = plan-text Treg rule (decisions doc, addendum H); the archived code rule
    # labels no subcluster Treg in this atlas, so its CD4T/Treg are carried as extra columns
    cells["state"] = cells.immune_state_planrule
    states_present = sorted(cells.state.unique())
    extra = [s for s in states_present if s not in TEN]
    qc = pd.read_csv(os.path.join(SCR, "atlas", "qc_per_sample.csv"))

    # ---------------- per-sample counts ------------------------------------------------------
    cs = cells.groupby(["gsm", "state"]).size().unstack(fill_value=0)
    for s in TEN + extra:
        if s not in cs: cs[s] = 0
    cs = cs[TEN + extra]
    cs["n_immune"] = cs.sum(1)
    cs["CD4T_coderule"] = cells.assign(t=cells.immune_state == "CD4T").groupby("gsm").t.sum()
    cs["Treg_coderule"] = cells.assign(t=cells.immune_state == "Treg").groupby("gsm").t.sum()
    cs["Treg_foxp3"] = cells.groupby("gsm").Treg_foxp3.sum()
    cs["T_cd3pos"] = cells.groupby("gsm").T_cd3pos.sum()
    mac = cells[cells.state == "Macrophage"]
    cs["n_macrophage_M2"] = mac.groupby("gsm").size()
    cs["M2_sum"] = mac.groupby("gsm").M2_macrophage.sum()
    cs = cs.fillna(0)
    samp = meta.merge(qc[["gsm", "status", "n_cells_raw", "n_cells_qc"]], on="gsm", how="left").merge(
        cs, left_on="gsm", right_index=True, how="left")
    num = TEN + extra + ["n_immune", "CD4T_coderule", "Treg_coderule", "Treg_foxp3", "T_cd3pos", "n_macrophage_M2", "M2_sum"]
    samp[num] = samp[num].fillna(0)
    samp.loc[~samp.in_atlas_rebuild, "status"] = "not in atlas (" + samp.loc[~samp.in_atlas_rebuild, "exclusion"].fillna("") + ")"

    # publication check for GSE213216 (Fonseca et al. 2023, Supplementary Table 2)
    pub = pd.read_csv(os.path.join(TAB, "GSE213216_publication_patient_table.csv"))
    pub = pub[["donor_id", "confirmed_endometriosis", "cycle_phase", "current_hormone_use", "days_since_LMP"]].rename(
        columns={"confirmed_endometriosis": "publication_endometriosis", "cycle_phase": "publication_cycle_phase",
                 "current_hormone_use": "publication_hormone_use", "days_since_LMP": "publication_days_since_LMP"})
    samp = samp.merge(pub, on="donor_id", how="left")

    # ---------------- donor x tissue class units --------------------------------------------
    s_in = samp[samp.in_atlas_rebuild & (samp.status == "loaded")].copy()
    g = s_in.groupby(["dataset", "donor_id", "tissue_class"])
    units = g[num].sum()
    units["n_samples"] = g.size()
    units["gsms"] = g.gsm.apply(lambda v: ";".join(sorted(v)))
    for c in ["donor_status", "grade", "cycle_phase_reported", "publication_endometriosis", "publication_cycle_phase",
              "publication_hormone_use"]:
        units[c] = g[c].first()
    units["eligible_P1_samples"] = g.eligible_P1.sum()
    units["eligible_S2_samples"] = g.eligible_S2.sum()
    units = units.reset_index()
    units["meets_min_100_immune"] = units.n_immune >= MIN_IMMUNE
    units["M2_mean_macrophage"] = np.where(units.n_macrophage_M2 >= MIN_MACRO_M2,
                                           units.M2_sum / units.n_macrophage_M2.replace(0, np.nan), np.nan)
    units["publication_status_conflict"] = (units.publication_endometriosis.astype(str).str.strip() == "No") & (
        units.donor_status == "endometriosis")

    # analysis-set flags
    is_p1 = (units.eligible_P1_samples > 0) & units.tissue_class.isin(["control_endometrium", "eutopic"])
    is_cond = (units.dataset == "GSE214411") & (units.tissue_class == "control_endometrium_unconfirmed")
    units["set_P1_primary"] = is_p1 & units.meets_min_100_immune
    units["set_P1_conditional"] = (is_p1 | is_cond) & units.meets_min_100_immune
    s2u = units[(units.eligible_S2_samples > 0) & units.tissue_class.isin(["peritoneal_or_deep_lesion", "eutopic"])]
    ok2 = s2u[s2u.meets_min_100_immune].groupby("donor_id").tissue_class.nunique()
    s2_donors = set(ok2[ok2 == 2].index)
    units["set_S2"] = units.donor_id.isin(s2_donors) & units.tissue_class.isin(["peritoneal_or_deep_lesion", "eutopic"]) & (units.eligible_S2_samples > 0)
    s3u = units[units.tissue_class.isin(["endometrioma", "eutopic"]) & units.meets_min_100_immune]
    ok3 = s3u.groupby("donor_id").tissue_class.nunique()
    s3_donors = set(ok3[ok3 == 2].index)
    units["set_S3"] = units.donor_id.isin(s3_donors) & units.tissue_class.isin(["endometrioma", "eutopic"])
    pct = units[TEN + extra].div(units.n_immune.replace(0, np.nan), axis=0) * 100
    units.to_csv(os.path.join(TAB, "donor_tissue_state_counts.csv"), index=False)
    comp = pd.concat([units[["dataset", "donor_id", "tissue_class", "donor_status", "n_immune", "meets_min_100_immune",
                             "set_P1_primary", "set_S2"]], pct.add_suffix("_pct")], axis=1)
    comp.to_csv(os.path.join(TAB, "per_donor_composition.csv"), index=False)

    # reasons for units that would be in a set but fail the 100-cell rule
    aud = []
    for _, r in units.iterrows():
        cand = []
        if (r.eligible_P1_samples > 0 and r.tissue_class in ("control_endometrium", "eutopic")) or (
                r.dataset == "GSE214411" and r.tissue_class == "control_endometrium_unconfirmed"): cand.append("P1")
        if r.eligible_S2_samples > 0 and r.tissue_class in ("peritoneal_or_deep_lesion", "eutopic"): cand.append("S2")
        if r.tissue_class in ("endometrioma", "eutopic"): cand.append("S3-candidate")
        if not cand: continue
        aud.append(dict(dataset=r.dataset, donor_id=r.donor_id, tissue_class=r.tissue_class, n_immune=int(r.n_immune),
                        candidate_for=";".join(cand), in_P1_primary=bool(r.set_P1_primary), in_P1_conditional=bool(r.set_P1_conditional),
                        in_S2=bool(r.set_S2), in_S3=bool(r.set_S3),
                        reason_out="" if r.meets_min_100_immune else f"< {MIN_IMMUNE} immune cells"))
    # samples listed in the donor table as P1/S2-eligible but absent from the atlas
    for _, r in samp[(samp.eligible_P1 | samp.eligible_S2) & (samp.status != "loaded")].iterrows():
        aud.append(dict(dataset=r.dataset, donor_id=r.donor_id, tissue_class=r.tissue_class, n_immune=0,
                        candidate_for="P1" if r.eligible_P1 else "S2", in_P1_primary=False, in_P1_conditional=False,
                        in_S2=False, in_S3=False, reason_out=f"sample {r.gsm} not loaded: {r.status}"))
    pd.DataFrame(aud).to_csv(os.path.join(TAB, "analysis_sets_units.csv"), index=False)

    # ---------------- GSE203191 per-sample composition (no test) ------------------------------
    m = samp[samp.dataset == "GSE203191"].copy()
    m203 = pd.concat([m[["gsm", "title", "anatomic_site", "n_cells_qc", "n_immune"]],
                      (m[TEN + extra].div(m.n_immune.replace(0, np.nan), axis=0) * 100).add_suffix("_pct"),
                      m[TEN + extra]], axis=1)
    m203.to_csv(os.path.join(TAB, "GSE203191_per_sample_composition.csv"), index=False)

    # ---------------- S7 predicted phase (from R2b_cycle_phase_classifier.py) ------------------------------
    ph_f = os.path.join(TAB, "S7_cycle_phase_predictions.csv")
    phase = None
    if os.path.exists(ph_f):
        ph = pd.read_csv(ph_f)
        phase = ph.groupby("donor_id").phase_pred.first()   # one eutopic/control sample per P1 donor

    # ---------------- analysis sets for R --------------------------------------------------------
    def p1_set(flag):
        d = units[units[flag]].copy()
        d["group"] = np.where(d.tissue_class == "eutopic", "eutopic", "control")
        if phase is not None: d["phase_pred"] = d.donor_id.map(phase).fillna("none")
        return d
    # descriptive companion to P1/S1 (no test): pooled composition per cohort and arm, P1 donors
    pc = []
    for tag, flag in [("primary", "set_P1_primary"), ("conditional", "set_P1_conditional")]:
        d = p1_set(flag)
        for (coh, grp), g in d.groupby(["dataset", "group"]):
            r = {"set": tag, "dataset": coh, "group": grp, "n_donors": len(g), "n_immune": int(g.n_immune.sum())}
            for s_ in TEN + extra + ["CD4T_coderule", "Treg_foxp3"]:
                r[f"{s_}_pooled_pct"] = 100 * g[s_].sum() / g.n_immune.sum()
                r[f"{s_}_median_donor_pct"] = float((100 * g[s_] / g.n_immune).median())
            pc.append(r)
    pd.DataFrame(pc).to_csv(os.path.join(TAB, "P1_per_cohort_composition_descriptive.csv"), index=False)
    for tag, flag in [("primary", "set_P1_primary"), ("conditional", "set_P1_conditional")]:
        d = p1_set(flag)
        d.to_csv(os.path.join(WORK, f"p1_{tag}.csv"), index=False)
        # S4: one row per GEO sample of the same units
        sm = s_in[s_in.donor_id.isin(d.donor_id) & s_in.tissue_class.isin(d.tissue_class.unique())].copy()
        sm = sm.merge(d[["donor_id", "tissue_class", "group"]], on=["donor_id", "tissue_class"])
        assert sm.groupby("donor_id").size().max() == 1, "a P1 donor has more than one sample"
        sm[["dataset", "gsm", "donor_id", "group", "n_immune", "Treg"]].to_csv(os.path.join(WORK, f"s4_{tag}.csv"), index=False)
        mm = d[d.M2_mean_macrophage.notna()][["dataset", "donor_id", "group", "M2_mean_macrophage"]].rename(columns={"M2_mean_macrophage": "M2_mean"})
        mm["set"] = tag
        mm.to_csv(os.path.join(WORK, f"m2_p1_{tag}.csv"), index=False)
    pd.concat([pd.read_csv(os.path.join(WORK, f"m2_p1_{t}.csv")) for t in ("primary", "conditional")]).to_csv(
        os.path.join(WORK, "m2_p1.csv"), index=False)
    s2 = units[units.set_S2].copy()
    s2["tissue"] = np.where(s2.tissue_class == "eutopic", "eutopic", "lesion")
    s2.to_csv(os.path.join(WORK, "s2_units.csv"), index=False)
    s2m = s2[s2.M2_mean_macrophage.notna()][["dataset", "donor_id", "tissue", "M2_mean_macrophage"]].rename(columns={"M2_mean_macrophage": "M2_mean"})
    s2m.to_csv(os.path.join(WORK, "m2_s2.csv"), index=False)
    json.dump({"ten": TEN, "extra": extra + ["CD4T_coderule"]}, open(os.path.join(WORK, "states.json"), "w"))

    # ---------------- S3 descriptive -------------------------------------------------------------
    s3 = units[units.set_S3]
    rows = []
    for dn, gg in s3.groupby("donor_id"):
        e = gg[gg.tissue_class == "eutopic"].iloc[0]; o = gg[gg.tissue_class == "endometrioma"].iloc[0]
        for s in TEN + extra:
            le = np.log((e[s] + 0.5) / (e.n_immune - e[s] + 0.5)); lo = np.log((o[s] + 0.5) / (o.n_immune - o[s] + 0.5))
            rows.append(dict(donor_id=dn, dataset=e.dataset, state=s, n_eutopic=int(e.n_immune), x_eutopic=int(e[s]),
                             pct_eutopic=100 * e[s] / e.n_immune, n_endometrioma=int(o.n_immune), x_endometrioma=int(o[s]),
                             pct_endometrioma=100 * o[s] / o.n_immune, d_logit_endometrioma_minus_eutopic=lo - le))
    s3t = pd.DataFrame(rows)
    s3t.to_csv(os.path.join(TAB, "S3_endometrioma_vs_eutopic_per_donor.csv"), index=False)
    if len(s3t):
        s3s = s3t.groupby("state").agg(n_donors=("donor_id", "nunique"),
                                       n_endometrioma_higher=("d_logit_endometrioma_minus_eutopic", lambda v: int((v > 0).sum())),
                                       median_d_logit=("d_logit_endometrioma_minus_eutopic", "median")).reset_index()
        s3s.to_csv(os.path.join(TAB, "S3_endometrioma_vs_eutopic_summary.csv"), index=False)

    # ---------------- models in R ----------------------------------------------------------------
    r = subprocess.run([RSCRIPT, os.path.join(REPO, "scripts", "revision", "R3_models.R"), WORK, TAB],
                       capture_output=True, text=True)
    open(os.path.join(WORK, "R3_models.log"), "w").write(r.stdout + "\n" + r.stderr)
    print(r.stdout[-3000:]); print(r.stderr[-3000:])
    if r.returncode != 0: raise SystemExit("R3_models.R failed")


if __name__ == "__main__":
    main()
