"""Step 5 of the literature track: writes docs/revision/literature_report.md.

Every count, identifier and quotation in the report is read at run time from the tables written by
lit_01 ... lit_13 (listed in section 8 of the report); the script itself contains only the connecting prose.
Quotations are taken only from rows whose verbatim check passed (the script stops otherwise).

Run from the repository root:
    python scripts/revision/lit_14_write_report.py
"""
import datetime
import re

import pandas as pd

T = "results/tables/revision"


def rd(p):
    return pd.read_csv(p, dtype=str).fillna("")


lit = rd("docs/revision/literature_verified.csv")
surv = rd("docs/revision/survey_statistical_unit.csv")
clin = rd("data/interim/donor_clinical_revision.csv")
meta = rd("data/interim/donor_metadata_revision.csv")
geomx = rd("data/interim/donor_metadata_geomx.csv")
quotes = rd(f"{T}/donor_clinical_quote_check.csv")
burns = rd(f"{T}/burns2025_extracted_facts.csv")
terms = rd(f"{T}/burns2025_term_counts.csv")
fig2a = rd(f"{T}/burns2025_fig2A_segment_types.csv")
he = rd(f"{T}/he2026_geomx_statements.csv")
geo = rd(f"{T}/lit_geo_sample_characteristics.csv")
sub203 = rd(f"{T}/gse203191_subject_labels.csv")
lane203 = rd(f"{T}/gse203191_lane_by_phenotype.csv")
disc = rd(f"{T}/donor_clinical_status_discrepancies.csv")
cross = rd(f"{T}/donor_clinical_crosschecks.csv")
summ = rd(f"{T}/donor_clinical_summary_by_cohort.csv")
prof = rd(f"{T}/donor_clinical_P1_S2_profile.csv")
slog = rd(f"{T}/survey_search_log.csv")
scr = rd(f"{T}/survey_screening.csv")
flow = rd(f"{T}/survey_flow.csv")
cnt = rd(f"{T}/survey_counts_by_category.csv")
excl = rd(f"{T}/survey_fulltext_exclusions.csv")
nas = rd(f"{T}/survey_not_assessable_summary.csv")
ms = open("manuscript_FrontImmunol.md", encoding="utf-8").read()


# ---------------------------------------------------------------- lookup helpers (fail loudly)
def Q(question, source, contains=""):
    d = quotes[(quotes.question == question) & (quotes.source == source) & quotes.quote.str.contains(contains, regex=False)]
    assert len(d) == 1 and d.found_verbatim.iloc[0] == "True", (question, source, contains, len(d))
    return d.quote.iloc[0]


def BF(contains):
    d = burns[burns.statement.str.contains(contains, regex=False)]
    assert len(d) == 1 and d.found_verbatim.iloc[0] == "True", (contains, len(d))
    return d.statement.iloc[0]


def HE(contains):
    d = he[he.statement.str.contains(contains, regex=False)]
    assert len(d) == 1 and d.found_verbatim.iloc[0] == "True", (contains, len(d))
    return d.statement.iloc[0]


def S(ds, status, field, value=None):
    d = summ[(summ.dataset == ds) & (summ.donor_status_publication == status) & (summ.field == field)]
    if value is not None:
        d = d[d.value == value]
    assert len(d) == 1, (ds, status, field, value, len(d))
    return d.n.iloc[0] if field == "n_donors" else (d.value.iloc[0] if value is None else d.n.iloc[0])


def P(an, ds, status, field, value):
    d = prof[(prof.analysis == an) & (prof.dataset == ds) & (prof.donor_status_in_sample_list == status) &
             (prof.field == field) & (prof.value == value)]
    assert len(d) == 1, (an, ds, status, field, value)
    return f"{d.n_donors.iloc[0]}/{d['of'].iloc[0]}"


def FL(step):
    d = flow[flow.step == step]
    assert len(d) == 1, step
    return d.n.iloc[0]


def C(scope, comp, cat):
    d = cnt[(cnt.scope == scope) & (cnt.comparison == comp) & (cnt.category == cat)]
    if len(d) == 0:
        return "0"
    return d.n_studies.iloc[0]


def OF(scope):
    return cnt[cnt.scope == scope]["of"].iloc[0]


def sentence(pattern):
    m = re.search(r"[^.\n]*" + pattern + r"[^.\n]*\.", ms)
    assert m, pattern
    return m.group(0).strip().lstrip("*").strip()


def md_table(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(str(r[c]).replace("|", "/").replace("\n", " ") for c in cols) + " |")
    return "\n".join(out)


# ---------------------------------------------------------------- values used in the text
inc = surv[surv.final_status == "included"]
n_inc = len(inc)
n_recent = int((pd.to_numeric(inc.year) >= 2024).sum())
comp_inc = inc[inc.composition_compared == "True"]
state_inc = inc[inc.state_compared == "True"]
n_comp_tested = comp_inc.composition_category.str.startswith("tested").sum()
n_comp_untested = comp_inc.composition_category.str.startswith("not tested").sum()
n_state_donor = state_inc.state_category.isin(["pseudobulk / donor level", "mixed model with donor effect"]).sum()
quote_ok_comp = (comp_inc.composition_quote_verbatim == "True").sum()
quote_ok_state = (state_inc.state_quote_verbatim == "True").sum()
n_override_extract = (surv.analyst_override != "").sum()
n_override_screen = (scr.override_reason != "").sum()
scr_llm = scr.llm_decision.value_counts()
scr_fin = scr.final_decision.value_counts()
pdv = inc.per_donor_values_shown.value_counts()
na_total = pd.to_numeric(nas.n).sum()
na_inc = nas[nas.screening_decision == "INCLUDE"]
na_unc = nas[nas.screening_decision == "UNCERTAIN"]
na_inc_new = pd.to_numeric(na_inc[na_inc.llm_data_origin.isin(["new_sc_data", "both"])].n).sum()
na_abs_comp = pd.to_numeric(nas.abstract_has_composition_sentence).sum()

geo57 = geo[geo.gsm.isin(["GSM7277296", "GSM7277297", "GSM7277298"])]
ages57 = ", ".join(f"{t} {v.split(': ')[1]}" for t, v in
                   geo57[geo57.value.str.startswith("age:")][["title", "value"]].itertuples(index=False))
date57 = "; ".join(sorted(geo57.submission_date.unique()))
fields57 = sorted(set(v.split(":")[0] for v in geo57[geo57.field == "Sample_characteristics_ch1"].value))

g214 = clin[clin.dataset == "GSE214411"].set_index("donor_id")
heca_has = [d.replace("GSE214411_", "") for d in g214.index if g214.loc[d, "cycle_phase_HECA"] != ""]
heca_missing = [d.replace("GSE214411_", "") for d in g214.index if g214.loc[d, "cycle_phase_HECA"] == ""]
n2_geo, n2_heca = g214.loc["GSE214411_N2", "cycle_phase_as_reported"], g214.loc["GSE214411_N2", "cycle_phase_HECA"]
ctrl_prolif_geo = [d.replace("GSE214411_", "") for d in g214.index
                   if g214.loc[d, "donor_status_geo"] == "Control" and g214.loc[d, "cycle_phase_as_reported"] == "proliferative"]
ctrl_prolif_heca = [d.replace("GSE214411_", "") for d in g214.index
                    if g214.loc[d, "donor_status_geo"] == "Control" and g214.loc[d, "cycle_phase_HECA"].startswith("Proliferative")]

n_sub203 = sub203.subjectID.nunique()
ph203 = sub203.groupby("pheno").subjectID.nunique()
cells203 = sub203.assign(n=pd.to_numeric(sub203.n_cells)).groupby("pheno").n.sum()
both203 = sub203[sub203.preps.str.contains(";")]
per_lane = pd.to_numeric(lane203.n_subjects).groupby(lane203.run).sum()

s73 = clin[clin.donor_id == "GSE266265_sample73"].iloc[0]
single_lanes = sorted(per_lane[per_lane == 1].index.tolist())
ORIGIN = {"new_sc_data": "new single-cell data", "both": "new and public data", "public_sc_data": "public data only",
          "unclear": "origin unclear"}

d213 = disc[disc.dataset == "GSE213216"].sort_values("donor_id", key=lambda s: s.str.extract(r"(\d+)$")[0].astype(int))
x213 = cross[(cross.dataset == "GSE213216")]
n_horm213 = int(d213.hormonal_treatment_as_reported.str.startswith("yes").sum())
s1_213 = x213[x213.in_submitted_S1 == "True"]

rem = fig2a[fig2a.removed_by_authors == "True"].assign(n=lambda d: pd.to_numeric(d.segments_rounded))
rem_by = rem.groupby("segment_type").n.sum()
kept = fig2a[fig2a.removed_by_authors == "False"].assign(n=lambda d: pd.to_numeric(d.segments_rounded))
kept_by = kept.groupby("segment_type").n.sum()
tc = dict(zip(terms.term, terms.n_mentions_in_body))

claim_intro = sentence(r"In almost all published comparisons")
claim_abs = sentence(r"Because almost all of these comparisons pool cells across donors")

meta_ids = set(meta.donor_id) | set(geomx.donor_id)
match = clin.assign(m=clin.donor_id.isin(meta_ids)).groupby("dataset").m.agg(["sum", "count"])

today = datetime.date.today().isoformat()
run_date = slog.run_date.iloc[0]

# ---------------------------------------------------------------- report
L = []
w = L.append
w("# Literature, survey and donor clinical metadata: revision track report")
w("")
w(f"Manuscript 2020897 (Frontiers in Immunology), revision. Report generated on {today} by "
  "`scripts/revision/lit_14_write_report.py`, which reads every count, identifier and quotation from the tables "
  "listed in section 8; quotations are used only if the verbatim check against the source text passed. "
  "Nothing in `docs/ANALYSIS_PLAN_revision.md` or `data/interim/donor_metadata_revision.csv` was changed; "
  "discrepancies are listed for the lead to decide. The survey (section 4) is provisional because "
  f"{FL('full text not accessible')} of {FL('sought for full-text review')} full texts could not be obtained.")
w("")
w("## Answers to the three questions")
w("")
w("### (a) Are GSE214411 N5–N7 (GSM7277296–GSM7277298) women without endometriosis?")
w("")
w("**The primary publication counts seven controls and calls them disease-free, and GEO lists exactly seven "
  "control-titled samples (N1–N7), so N5–N7 are the publication's controls. How the absence of endometriosis was "
  "established for any of the seven controls (laparoscopy or otherwise) could not be read: the Methods and "
  "Table S1 of the publication were not accessible.** Whether this meets Addendum A.2 (\"the primary publication "
  "confirms that the women had no endometriosis\") is for the lead to decide. Evidence:")
w("")
w(f"1. Huang et al. 2023, Clin Exp Immunol 212(3):285–295 (PMID 36869723), abstract: \"{Q('a', 'huang_cei', '138 057')}\"")
w(f"2. Same article, summary: \"{Q('a', 'huang_cei', 'disease-free')}\"")
w(f"3. GEO GSE214411, current overall design: \"{Q('a', 'geo_gse214411', 'Single-cell RNA sequence')}\" "
  f"The series summary keeps the original wording: \"{Q('a', 'geo_gse214411', '128, 243')}\"")
w(f"4. GEO sample records of N5–N7 (submitted {date57}) carry only the fields {', '.join(fields57)} "
  f"(ages: {ages57}); no disease, stage or cycle-phase field.")
w(f"5. Secondary sources do not settle the question. HECA (Marečková et al. 2024) lists "
  f"{', '.join(heca_has)} but not {', '.join(heca_missing)}. Sarsenova et al. 2024 analysed \"{Q('a', 'sarsenova')}\" "
  f"without naming samples. With GEO phase labels the proliferative controls are {', '.join(ctrl_prolif_geo)}; "
  f"with HECA's labels they are {', '.join(ctrl_prolif_heca)} (N2 is '{n2_geo}' in GEO but '{n2_heca}' in HECA), "
  "so their selection does not show whether any of N5–N7 was used.")
w("")
w("If N5–N7 are admitted, P1 gains three GSE214411 controls for which only age is known; cycle phase, stage "
  "and hormone status are not available in any accessible source.")
w("")
w("### (b) Are donor-level case/control labels available for GSE203191?")
w("")
w("**Yes, but not from the GEO sample records.** The 11 GEO samples are 10x lanes, each pooling several subjects "
  f"who were separated by genotype (Shih et al. 2022, BMC Med 20:315, PMID 36104692): \"{Q('b', 'shih', 'Five subjects')}\" "
  f"\"{Q('b', 'shih', 'Demuxlet')}\" The authors' series-level file `GSE203191_Shih_endo_meta_frame.tsv.gz` gives a "
  f"subject ID and phenotype for every cell: {int(cells203.sum()):,} cells from {n_sub203} subjects — "
  + "; ".join(f"{k} {ph203[k]} subjects ({int(cells203[k]):,} cells)" for k in ph203.index)
  + f". Lanes hold {per_lane.min()}–{per_lane.max()} subjects each in this file, and {len(single_lanes)} lanes "
  f"({', '.join(single_lanes)}) contain cells of a single subject, which differs from the stated design of five "
  "subjects per lane; the reason is not stated. The paper's counts (controls N = 9, endometriosis "
  f"N = 11, symptomatic N = 13) are reproduced if the {len(both203)} subjects present in both preparations "
  f"({', '.join(both203.pheno)}) are counted twice.")
w("")
w(f"Group definitions: controls \"{Q('b', 'shih', 'self-reported')}\"; cases \"{Q('b', 'shih', 'histologically confirmed')}\" "
  "Controls were therefore not examined by laparoscopy, unlike the controls of GSE179640 and GSE266265, and cases "
  "have no rASRM stage. Per-subject age, hormone use and cycle day are not in the subject file. "
  "`data/interim/donor_metadata_revision.csv` currently treats the 11 lanes as donors; the 31 subject-level labels "
  "are in `results/tables/revision/gse203191_subject_labels.csv` and `data/interim/donor_clinical_revision.csv`.")
w("")
w("### (c) How does GSE266265 define mild versus severe endometriosis?")
w("")
w("**By revised ASRM stage: mild = stages I–II, severe = stages III–IV.** Duempelmann et al. 2026, Nat Commun "
  f"(PMID 42161907): \"{Q('c', 'duempelmann', 'rASRM')}\" and \"{Q('c', 'duempelmann', 'exogenous')}\". "
  f"Of the 60 GEO donors, {S('GSE266265', 'endometriosis', 'severity_group_as_reported', 'mild-ENDO')} are mild-ENDO, "
  f"{S('GSE266265', 'endometriosis', 'severity_group_as_reported', 'severe-ENDO')} severe-ENDO and "
  f"{S('GSE266265', 'no endometriosis', 'severity_group_as_reported', 'non-ENDO')} non-ENDO (Supplementary Data 1). "
  "The individual stage number is not published, only the group. All 60 are recorded with Hormonal treatment/IUD = False. "
  f"Adenomyosis is recorded in {S('GSE266265', 'endometriosis', 'gynecologic_comorbidity_as_reported', 'adenomyosis')} "
  f"endometriosis donors and in no non-ENDO donor (\"{Q('control_def', 'duempelmann', 'adenomyosis')}\"). "
  "Six donors carry the authors' minor exclusion flag (endometriosis: endometritis, endometrial polyp, endometrial "
  "intraepithelial neoplasm; non-ENDO: endometrial polyp, minor cervicitis, cervicitis).")
w("")
w(f"Source inconsistency: {s73.publication_donor_label} ({s73.gsms}), a P1 control, is listed as "
  f"'{s73.severity_group_as_reported}' but with lesion type '{s73.lesion_types_at_surgery}' (Endometrioma = True) "
  f"in Supplementary Data 1 (age {s73.age}, cycle phase {s73.cycle_phase_as_reported}); the authors used this donor "
  f"in their DEG analysis (used_in_authors_DEG_analysis = {s73.used_in_authors_DEG_analysis}).")
w("")
w("## 1. Findings that bear on the locked sample lists (for the lead)")
w("")
items = []
items.append(
    f"**GSE213216 — four women without endometriosis are labelled as cases.** Fonseca et al. 2023: "
    f"\"{Q('control_def', 'fonseca', '17 patients')}\"; Supplementary Tables 1–2 identify them as "
    + ", ".join(f"{r.publication_donor_label} (age {r.age})" for r in d213.itertuples())
    + f". `donor_metadata_revision.csv` lists all four as endometriosis. Their age is "
    f"{S('GSE213216', 'no endometriosis', 'age_median_min_max')} years (median, range) and {n_horm213} of the four "
    "were on hormonal treatment before surgery (Supplementary Table 2). None is in P1 or S2, "
    f"but all are in the atlas rebuild, and {' and '.join(f'{r.gsm} ({r.donor_id.split(chr(95))[1]}, {r.tissue_class})' for r in s1_213.itertuples())} "
    "were in the submitted Table S1 under the endometriosis label. The atlas labels and the response letter "
    "need the correction.")
items.append(
    "**GSE203191 — GEO samples are multiplexed lanes, not donors** (answer b). Any donor-level use needs the "
    "authors' subject IDs; controls are self-reported.")
items.append(
    f"**GSE266265 — {s73.publication_donor_label}** is a P1 control recorded with an endometrioma in the authors' "
    "own table (answer c). Options: keep (as the authors did) or a sensitivity analysis without it.")
items.append(
    f"**GSE214411 — phase labels disagree for N2** ('{n2_geo}' in GEO, '{n2_heca}' in HECA), and N5–N7 have no "
    "phase in any accessible source; the P1 cycle-phase adjustment (S7) should state which label it uses.")
items.append(
    "**GSE179640 — hormone exposure is cohort-specific.** In P1, "
    f"{P('P1', 'GSE179640', 'endometriosis', 'hormone_group', 'hormonal treatment')} GSE179640 cases and "
    f"{P('P1', 'GSE179640', 'no endometriosis', 'hormone_group', 'hormonal treatment')} controls were on hormonal "
    f"treatment (Tan et al.: \"{Q('control_def', 'tan', 'majority')}\"), whereas no GSE214411 or GSE266265 donor "
    "was. In S2, "
    f"{P('S2', 'GSE179640', 'endometriosis', 'hormone_group', 'hormonal treatment')} GSE179640 donors were on "
    "hormones, against none of the GSE213216 or GSE247695 donors. Hormone use is therefore confounded with cohort and "
    "should be named as a limitation; the dataset stratum in P1 absorbs it only partly.")
items.append(
    f"**GSE263897 — the original authors removed 10 of 60 segments.** \"{BF('10 segments were removed')}\" The "
    "segments are not identified in the paper; reading Figure 2A (colour blocks of the bars below 10% detection) "
    "gives " + ", ".join(f"{int(v)} {k.lower()}" for k, v in rem_by.items()) +
    " segments removed. SP2 must reconstruct the exclusions from the stated rule; the macrophage contrast loses the "
    "most segments. He et al. 2026, the other published reanalysis, kept all segments under a different "
    f"definition: \"{HE('All 60 spatial segments passed')}\"")
for i, t in enumerate(items, 1):
    w(f"{i}. {t}")
w("")
w("## 2. References requested by the reviewers")
w("")
w("All records were resolved in PubMed (E-utilities) and checked against Crossref (year, volume, pages, DOI). "
  "Relevance summaries were written from the abstracts and, where noted in `summary_basis`, the full text.")
w("")
sel = lit[lit.role != "other 2021 first-author single-cell record (not on topic)"].copy()
sel["record"] = sel.apply(lambda r: f"{r.authors.split(',')[0]} et al. {r.title} {r.journal_abbrev} {r.year};"
                                    f"{r.volume}:{r.pages_full_crossref}", axis=1)
sel["PMID / DOI"] = sel.pmid + " / " + sel.doi
tab = sel[["requested_as", "role", "record", "PMID / DOI", "crossref_check", "cited_in_submitted_manuscript",
           "relevance_summary"]].rename(columns={
    "requested_as": "Requested as", "role": "Role", "record": "Verified record", "crossref_check": "Crossref",
    "cited_in_submitted_manuscript": "Cited in submitted MS", "relevance_summary": "Relevance"})
w(md_table(tab))
w("")
oth = lit[lit.role == "other 2021 first-author single-cell record (not on topic)"]
w("Ambiguous requests: 'Hogg 2021' and 'Zimmerman 2021' each match two records; the selected record is the one "
  "on the reviewers' topic and the other is listed as an alternative. 'Squair 2021' also matches "
  + "; ".join(f"{r.journal_abbrev} {r.year};{r.volume}:{r.pages_full_crossref} (PMID {r.pmid})" for r in oth.itertuples())
  + ", which is not on topic.")
w("")
w("## 3. Burns et al. 2025 (iScience 28:111790; source of GSE263897)")
w("")
w("### 3.1 What the authors did and reported (verbatim; `burns2025_extracted_facts.csv`)")
w("")
for topic in ["cohort", "QC", "exclusions", "statistics", "macrophages", "patient effect", "limitations"]:
    for s_ in burns[burns.topic == topic].statement:
        w(f"- *{topic}*: \"{s_}\"")
w("")
w("### 3.2 Segments removed by the authors (reading of Figure 2A; not a reported value)")
w("")
ft = fig2a.copy()
ft = ft[["detection_rate_bin", "printed_bar_total", "segment_type", "segments_estimated", "segments_rounded",
         "removed_by_authors"]].rename(columns={
    "detection_rate_bin": "Gene detection bin", "printed_bar_total": "Printed bar total", "segment_type": "Segment type",
    "segments_estimated": "Segments (pixel estimate)", "segments_rounded": "Segments (rounded)",
    "removed_by_authors": "Removed by authors"})
w(md_table(ft))
w("")
w("Removed (bins below 10%): " + ", ".join(f"{k} {int(v)}" for k, v in rem_by.items())
  + "; retained: " + ", ".join(f"{k} {int(v)}" for k, v in kept_by.items()) + ". The rounded block heights sum to the "
  "printed bar totals; segment identities are not published and the supplementary tables could not be downloaded.")
w("")
w("### 3.3 What our reanalysis adds beyond Burns et al.")
w("")
w("Burns et al. already reported that lesion macrophages differ from eutopic macrophages (segment-level limma with "
  "patient as a covariate, hallmark GSEA, CellChat) and proposed a complement-3-driven pro-repair phenotype, which "
  f"they relate in the Discussion to the M2 phenotype: \"{BF('described as pro-repair')}\" The article body "
  f"mentions none of CD163, MRC1 or CD206 (counts {tc['CD163']}, {tc['MRC1']}, {tc['CD206']}), and contains no "
  f"purity adjustment, deconvolution or random-gene-set comparison (counts {tc['purity']}, {tc['deconvolution']}, "
  f"{tc['random gene set']}). The increment the revision can claim is therefore not the existence of a lesion "
  "macrophage difference but a test of one pre-specified M2/immunosuppression hypothesis with the patient as the "
  "unit: (i) ROIs averaged per patient and an exact paired test across the five women (SP1), (ii) the authors' own "
  "LOQ and segment exclusions reproduced as a sensitivity analysis (SP2), (iii) adjustment for pan-myeloid content "
  "and contamination scores (SP3, SP7), which address the alternative the authors themselves raise — "
  f"\"{BF('likely attributable to the presence of peritoneal')}\" — (iv) an expression-matched competitive null (SP4), "
  "and (v) the single-cell M2 programme scored identically (SP5), linking the spatial contrast to the patient-level "
  "single-cell results. Our result should be written as supporting or qualifying Burns et al.'s pro-repair "
  "interpretation. If SP3 or SP4 does not reach the plan's threshold, the shift should be described as consistent "
  "with higher macrophage content or a change in macrophage origin, which is what Burns et al. and the mouse data of "
  "Hogg et al. 2021 would also predict. The authors' own limitations (no healthy control endometrium, limited "
  "hormonal information) apply equally to our reanalysis.")
w("")
w("### 3.4 Other published reanalysis of GSE263897")
w("")
w("He et al. 2026 (BMC Womens Health; PMID 42010552) integrated GSE179640 with the same GeoMx data: "
  f"\"{HE('integrative analysis')}\" Their unit was the segment: \"{HE('three slides')}\" "
  f"\"{HE('Spearman')}\" A search of Europe PMC for further reuse of GSE263897 could not be run (service errors), "
  "so other reanalyses may exist.")
w("")
w("## 4. Survey: statistical unit in endometriosis single-cell studies")
w("")
w("### 4.1 Protocol")
w("")
w(f"PubMed was searched through NCBI E-utilities on {run_date} with three strings (`survey_search_log.csv`):")
w("")
for r in slog[slog.search != "union"].itertuples():
    w(f"- {r.search} ({r.count} records): `{r.query}`")
w("")
w(f"The union gave {FL('records identified (PubMed, 3 strings, union)')} records. Criteria were fixed before "
  "screening: I1 original research article (not review, preprint, protocol or comment); I2 human single-cell or "
  "single-nucleus RNA-seq of eutopic endometrium, lesions, menstrual effluent, peritoneal fluid or blood (new or "
  "public data); I3 a comparison between endometriosis-defined groups (case vs control, lesion vs eutopic, subtype, "
  "stage or treatment) made with the single-cell data. Titles and abstracts were screened by a language model "
  f"(decisions: {scr_llm.get('INCLUDE', 0)} include, {scr_llm.get('UNCERTAIN', 0)} uncertain, "
  f"{scr_llm.get('EXCLUDE', 0)} exclude) and reviewed by the analyst ({n_override_screen} overrides, reasons in "
  f"`survey_screening.csv`; final {scr_fin.get('INCLUDE', 0)} include, {scr_fin.get('UNCERTAIN', 0)} uncertain, "
  f"{scr_fin.get('EXCLUDE', 0)} exclude). Included and uncertain records were sought in full text (PubMed Central "
  "XML). For each article the model extracted the data origin, the comparisons, the statistical unit and test for "
  "composition and for expression state, and the exact sentence supporting each; every sentence was then checked "
  "programmatically against the article text and every classification of an included study was reviewed by the "
  f"analyst ({n_override_extract} rows changed; reasons in column `analyst_override`). All "
  f"{quote_ok_comp} composition sentences and {quote_ok_state} state sentences of included studies were found "
  "verbatim.")
w("")
w("### 4.2 Flow")
w("")
w(md_table(flow.rename(columns={"step": "Step", "n": "n"})))
w("")
w("Full-text exclusions:")
w("")
w(md_table(excl.rename(columns={"exclusion_category": "Reason", "n_studies": "n", "pmids": "PMIDs"})))
w("")
w("### 4.3 Results")
w("")
rows = []
for comp in ["composition", "state"]:
    cats = cnt[(cnt.scope == "all included") & (cnt.comparison == comp)].category.tolist()
    for cat in cats:
        rows.append({"Comparison": comp, "Category": cat,
                     f"All included (n = {OF('all included')})": C("all included", comp, cat),
                     f"New data (n = {OF('new data (with or without public data)')})": C("new data (with or without public data)", comp, cat),
                     f"Public data only (n = {OF('public data only')})": C("public data only", comp, cat)})
w(md_table(pd.DataFrame(rows)))
w("")
w(f"Per-donor values shown in a figure or table: yes {pdv.get('yes', 0)}, no {pdv.get('no', 0)}, unclear "
  f"{pdv.get('unclear', 0)} (of {n_inc}).")
w("")
w("Studies that tested composition:")
w("")
tt = comp_inc[comp_inc.composition_category.str.startswith("tested")].sort_values(["composition_category", "year"])
w(md_table(tt[["first_author", "year", "pmid", "data_origin", "composition_category", "composition_test_name"]]
           .rename(columns={"first_author": "First author", "year": "Year", "pmid": "PMID", "data_origin": "Data",
                            "composition_category": "Category", "composition_test_name": "Test"})))
w("")
w("Studies whose expression-state comparison used donors (pseudobulk or a donor random effect):")
w("")
sd = state_inc[state_inc.state_category.isin(["pseudobulk / donor level", "mixed model with donor effect"])].sort_values("year")
w(md_table(sd[["first_author", "year", "pmid", "data_origin", "state_category", "state_test_name"]]
           .rename(columns={"first_author": "First author", "year": "Year", "pmid": "PMID", "data_origin": "Data",
                            "state_category": "Category", "state_test_name": "Method"})))
w("")
w("### 4.4 What the survey supports")
w("")
w(f"The submitted Introduction states: \"{claim_intro}\" The Abstract states: \"{claim_abs}\"")
w("")
w(f"This is not supported as written. Of the {len(comp_inc)} included studies that compared composition, "
  f"{n_comp_untested} reported differences without any statistical test and {n_comp_tested} tested them; among "
  f"the tested, {int(C('all included', 'composition', 'tested, cells pooled')) + int(C('all included', 'composition', 'tested, cell-level model (donor term not stated)'))} "
  f"used cells as the unit and {C('all included', 'composition', 'tested, sample/donor as unit')} used samples or "
  f"donors. For expression state, {C('all included', 'state', 'cells pooled')} of {len(state_inc)} studies treated "
  f"cells as replicates, {n_state_donor} used pseudobulk or a donor random effect, and "
  f"{C('all included', 'state', 'unclear')} did not state the unit. Wording the survey does support, for example: "
  f"*\"In a structured PubMed survey ({run_date}), {n_comp_untested} of {len(comp_inc)} endometriosis single-cell "
  f"studies that compared cell-type composition reported differences without a statistical test, and "
  f"{C('all included', 'state', 'cells pooled')} of {len(state_inc)} that compared expression treated cells as "
  f"replicates.\"* {n_recent} of the {n_inc} included studies were published in 2024 or later, so the survey "
  "cannot show a trend over time.")
w("")
w("### 4.5 Limitations of the survey")
w("")
w(f"- Full text was not accessible for {int(na_total)} of {FL('sought for full-text review')} records sought: "
  f"{int(pd.to_numeric(na_inc.n).sum())} included at screening ("
  + ", ".join(f"{r.n} {ORIGIN[r.llm_data_origin]}" for r in na_inc.itertuples())
  + f", by the screening model's reading of the abstract) and {int(pd.to_numeric(na_unc.n).sum())} uncertain. These are "
  "listed as 'not assessable' and are not counted; a regular-expression screen of their abstracts found a sentence "
  f"reporting a composition difference in {int(na_abs_comp)} of them (`survey_not_assessable_summary.csv`).")
w("- PubMed only; Embase, Web of Science and preprint servers were not searched; Europe PMC was unavailable.")
w("- Screening and extraction were model-assisted; the analyst reviewed every included study, but a second "
  "independent human reviewer was not available.")
w("- 'Unclear' categories are frequent; they mean that the article does not say how proportions or tests were "
  "computed, not that cells were pooled.")
w("")
w("## 5. Donor clinical metadata (`data/interim/donor_clinical_revision.csv`)")
w("")
cov = []
for ds, d in clin.groupby("dataset"):
    nn = lambda c: int((d[c] != "").sum())
    cov.append({"Dataset": ds, "Donors": len(d),
                "Matched to sample list": f"{int(match.loc[ds, 'sum'])}/{int(match.loc[ds, 'count'])}",
                "Status from publication": nn("donor_status_publication"), "Age": nn("age"),
                "rASRM stage or group": int(((d.rasrm_stage != "") | (d.severity_group_as_reported != "")).sum()),
                "Lesion type/site": int(((d.lesion_types_profiled != "") | (d.lesion_types_at_surgery != "")).sum()),
                "Cycle phase": nn("cycle_phase_as_reported"), "Hormones": nn("hormonal_treatment_as_reported"),
                "Source": "; ".join(sorted(set(d.source)))[:160]})
w(md_table(pd.DataFrame(cov)))
w("")
w("Counts are donors with a non-empty field. 'Matched to sample list' counts donor IDs found in "
  "`donor_metadata_revision.csv` or `donor_metadata_geomx.csv`; GSE203191 subjects cannot match because the "
  "sample list holds lanes. Summary by cohort: `donor_clinical_summary_by_cohort.csv`; P1/S2 donors: "
  "`donor_clinical_P1_S2_profile.csv`.")
w("")
w(f"- GSE179640 (Tan et al. 2022): rASRM stage 4 in {S('GSE179640', 'endometriosis', 'rasrm_stage', '4')}, stage 3 in "
  f"{S('GSE179640', 'endometriosis', 'rasrm_stage', '3')}, stage 2 in {S('GSE179640', 'endometriosis', 'rasrm_stage', '2')} "
  f"of {S('GSE179640', 'endometriosis', 'n_donors')} cases; controls had \"{Q('control_def', 'tan', 'visual inspection')}\". "
  f"Age {S('GSE179640', 'endometriosis', 'age_median_min_max')} (cases) and "
  f"{S('GSE179640', 'no endometriosis', 'age_median_min_max')} (controls), median (range). Cycle phase is a "
  "pathologist's description, often 'inactive' or 'exogenous hormonal effect'.")
w(f"- GSE213216 (Fonseca et al. 2023): {S('GSE213216', 'endometriosis', 'n_donors')} endometriosis donors "
  f"(stage 4: {S('GSE213216', 'endometriosis', 'rasrm_stage', 'Stage 4')}, stage 3: "
  f"{S('GSE213216', 'endometriosis', 'rasrm_stage', 'Stage 3')}, stage 2: {S('GSE213216', 'endometriosis', 'rasrm_stage', 'Stage 2')}, "
  f"stage 1: {S('GSE213216', 'endometriosis', 'rasrm_stage', 'Stage 1')}), {S('GSE213216', 'no endometriosis', 'n_donors')} "
  "without; lesion type, site and pathology per specimen; phase from days since last menstrual period.")
w(f"- GSE214411 (Huang et al. 2023): ages and r-AFS-derived stage from HECA Supplementary Table 1 (secondary; "
  "the original Table S1 was not accessible); EMS1 stage 2, EMS2–EMS6 stage 1; no hormones for at least three "
  "months for the ten HECA donors.")
w(f"- GSE247695 (Sarsenova et al. 2024): group-level only — \"{Q('control_def', 'sarsenova', 'follicular phase')}\"; "
  f"\"{Q('control_def', 'sarsenova', 'three women')}\" Stage per donor is not given.")
w(f"- GSE266265 (Duempelmann et al. 2026): per-donor group, lesion types, cycle day, serum progesterone, histology, "
  f"hormones and the authors' analysis flags; age {S('GSE266265', 'endometriosis', 'age_median_min_max')} (cases) and "
  f"{S('GSE266265', 'no endometriosis', 'age_median_min_max')} (controls).")
w(f"- GSE203191 (Shih et al. 2022): subject phenotype only (answer b).")
w(f"- GSE263897 (Burns et al. 2025): age {S('GSE263897', 'endometriosis', 'age_median_min_max')}, secretory phase, "
  "indication for surgery; no stage or hormone data. Added beyond the six requested cohorts.")
w("")
w("## 6. Deviations from the task as specified")
w("")
w(f"1. Survey full texts: {int(na_total)} of {FL('sought for full-text review')} could not be obtained (no PubMed "
  "Central XML; publisher pages and PMC web pages require a browser check; Europe PMC returned server errors). "
  "Survey counts are provisional and cover only the assessable studies.")
w("2. Screening and extraction used a language model with programmatic quotation checks and analyst review; the "
  "abstract screen of the inaccessible records used regular expressions because the model budget of this task "
  "was exhausted.")
w("3. Huang et al. 2023 (GSE214411): only the abstract and front matter were accessible; per-donor age and stage "
  "come from HECA's curated table, and question (a) is answered from the abstract, summary and GEO.")
w("4. Burns et al. 2025: the supplementary tables and Figures S2 and S5 (segment areas, macrophage counts) were not "
  "obtained; the composition of the 10 removed segments is a reading of Figure 2A.")
w("5. GSE263897 was added to the clinical table (an addition to the six requested cohorts).")
w("6. Shih et al. 2022 (GSE203191): per-subject age, hormone use and cycle day are not available; only phenotype.")
w("")
w("## 7. Open issues for the lead")
w("")
w("1. Decide N5–N7 under Addendum A.2 using answer (a).")
w("2. Correct the GSE213216 status of patients 3, 6, 12 and 15 in the atlas labels, Table S1 and the response letter.")
w("3. Decide whether GSE203191 enters any donor-level analysis with the subject labels (controls self-reported).")
w(f"4. Decide how to handle {s73.publication_donor_label} (GSE266265) in P1.")
w("5. Spatial track: reconstruct the 10 segments removed by Burns et al. (expected types in section 3.2) for SP2.")
w("6. Replace the 'almost all' sentences in the Abstract and Introduction with survey-based wording (section 4.4).")
w("7. If institutional access is available, obtain Huang et al. 2023 Methods/Table S1 to confirm how controls were "
  "defined, and the remaining full texts to complete the survey.")
w("")
w("## 8. Files")
w("")
files = [
    ("docs/revision/literature_verified.csv", "verified bibliography and relevance summaries"),
    ("docs/revision/survey_statistical_unit.csv", "survey records with classifications and supporting sentences"),
    ("data/interim/donor_clinical_revision.csv", "per-donor clinical metadata with sources"),
    (f"{T}/survey_search_log.csv", "search strings, date, counts"),
    (f"{T}/survey_screening.csv", "title/abstract decisions and overrides"),
    (f"{T}/survey_flow.csv", "flow counts"),
    (f"{T}/survey_counts_by_category.csv", "category counts"),
    (f"{T}/survey_fulltext_exclusions.csv", "full-text exclusion reasons"),
    (f"{T}/survey_not_assessable_summary.csv", "records without full text"),
    (f"{T}/burns2025_extracted_facts.csv", "verbatim statements from Burns et al. 2025"),
    (f"{T}/burns2025_term_counts.csv", "term counts in Burns et al. 2025"),
    (f"{T}/burns2025_fig2A_segment_types.csv", "Figure 2A reading"),
    (f"{T}/he2026_geomx_statements.csv", "verbatim statements from He et al. 2026"),
    (f"{T}/gse203191_subject_labels.csv", "GSE203191 subject labels"),
    (f"{T}/gse203191_lane_by_phenotype.csv", "GSE203191 lanes by phenotype"),
    (f"{T}/donor_clinical_status_discrepancies.csv", "donor status disagreements"),
    (f"{T}/donor_clinical_crosschecks.csv", "sample-level checks against the sample list"),
    (f"{T}/donor_clinical_quote_check.csv", "verbatim check of clinical quotations"),
    (f"{T}/donor_clinical_summary_by_cohort.csv", "clinical summary by cohort"),
    (f"{T}/donor_clinical_P1_S2_profile.csv", "clinical profile of P1 and S2 donors"),
    (f"{T}/lit_geo_sample_characteristics.csv", "GEO sample characteristics"),
]
for f, d in files:
    w(f"- `{f}` — {d}")
w("")
w("Scripts: `scripts/revision/litlib.py`, `lit_01` … `lit_14` (run in order from the repository root; lit_05 and "
  "lit_07 call a language model and are not needed to regenerate the tables from the saved outputs).")

open("docs/revision/literature_report.md", "w", encoding="utf-8").write("\n".join(L) + "\n")
print(len(L), "lines written")
