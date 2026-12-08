"""Step 3b of the literature track: title/abstract screening of the survey records.

Eligibility criteria (fixed before screening; reported in docs/revision/literature_report.md):
  I1  original research article (not a review, editorial, comment, erratum, protocol or preprint-only
      record);
  I2  analyses single-cell or single-nucleus RNA-seq data (newly generated or public) from human
      endometriosis-related material: eutopic endometrium of women with endometriosis, endometriotic
      lesions (peritoneal, deep, ovarian), menstrual effluent, peritoneal fluid or blood of women with
      endometriosis;
  I3  compares groups defined by endometriosis (cases vs controls, lesion vs eutopic endometrium, or
      between endometriosis subtypes/stages) on cell-type composition or on cell states (expression
      within a cell type).
  Exclusions: non-human only; no sc/snRNA-seq data analysed (bulk, deconvolution, spatial only,
  cytometry, scATAC only); cancer-focused comparisons not involving the groups in I3.
At title/abstract level the decision is INCLUDE, UNCERTAIN (I3 cannot be judged from the abstract;
goes to full text) or EXCLUDE with the criterion that fails. Screening is done by a language model
with a fixed prompt (below) and the decisions are then reviewed by the analyst; overrides are listed
in OVERRIDES with a reason.

This script must be run inside a Python kernel that provides the analysis environment's language-model interface (it uses host.llm); the decisions are
written to results/tables/revision/survey_screening.csv.
"""
import json
import os

import pandas as pd

PROMPT = """You are screening PubMed records for a systematic survey of single-cell RNA-seq studies of endometriosis.
Decide eligibility from the title, publication type and abstract only.

Inclusion criteria (all must plausibly hold):
I1 Original research article (NOT a review, systematic review, editorial, comment, erratum, protocol, or a preprint record).
I2 Analyses single-cell or single-nucleus RNA-seq data (newly generated or public datasets) from HUMAN endometriosis-related material: eutopic endometrium of women with endometriosis, endometriotic lesions (peritoneal, deep, ovarian endometrioma), menstrual effluent, peritoneal fluid or blood of women with endometriosis.
I3 Compares groups defined by endometriosis (endometriosis cases vs controls; lesion vs eutopic endometrium; or between endometriosis subtypes/stages) on cell-type composition (proportions/abundance) or on cell states (gene expression, signatures, differential expression within a cell type).

Exclude if: non-human only; no single-cell/single-nucleus RNA-seq data are analysed (bulk RNA-seq only, deconvolution only, spatial transcriptomics only, flow/mass cytometry, scATAC only); the topic is not endometriosis (e.g. adenomyosis only, endometrial or ovarian cancer only, normal endometrium only) or the only comparison is endometriosis vs cancer.

Decision:
- INCLUDE: I1 and I2 clearly hold and the abstract indicates a group comparison (I3).
- UNCERTAIN: I1 and I2 hold (or probably hold) but whether a group comparison of composition or states was made cannot be judged from the abstract (e.g. single-cell data used to localise candidate genes). These go to full-text review.
- EXCLUDE: any of I1 or I2 clearly fails, or an exclusion applies.

Record: PMID {pmid}
Publication types: {ptypes}
Title: {title}
Abstract: {abstract}
"""

TOOL = {
    "name": "record_screening",
    "description": "Record the screening decision for one PubMed record.",
    "input_schema": {
        "type": "object",
        "properties": {
            "decision": {"type": "string", "enum": ["INCLUDE", "UNCERTAIN", "EXCLUDE"]},
            "failed_criterion": {"type": "string",
                                 "enum": ["none", "I1_not_original_article", "I2_no_human_sc_rnaseq",
                                          "I2_not_endometriosis", "I3_no_group_comparison", "non_human_only",
                                          "cancer_focused"]},
            "data_origin": {"type": "string", "enum": ["new_sc_data", "public_sc_data", "both", "unclear", "not_applicable"]},
            "reason": {"type": "string", "description": "one sentence"},
        },
        "required": ["decision", "failed_criterion", "data_origin", "reason"],
    },
}

# Analyst overrides after reviewing every EXCLUDE decision and every INCLUDE/UNCERTAIN title:
# pmid -> (decision, failed_criterion, reason)
_TO_FULLTEXT = ("abstract-level rule: if human endometriosis sc/snRNA-seq data are analysed at all, whether a "
                "group comparison was made is judged from the full text, not the abstract")
OVERRIDES = {
    **{p: ("UNCERTAIN", "none", _TO_FULLTEXT) for p in [
        "36547083", "40705269", "42498900", "42992652",  # model excluded on I3 at abstract level
        "37860112", "39149122", "42143138", "42196513", "42385372", "43072262", "41150713",  # sc data used 'incidentally'
        "39587559", "42745853", "41483261",  # retrieved via keywords; abstract silent on sc data
        "42164281", "42067629", "40764744",  # cancer comparator present; check for a benign group comparison
    ]},
    "40777241": ("EXCLUDE", "I1_not_original_article", "bioRxiv preprint; no peer-reviewed version found in PubMed on the search date"),
    "41278719": ("EXCLUDE", "I1_not_original_article", "bioRxiv preprint; no peer-reviewed version found in PubMed on the search date"),
}


def build_requests(df, model):
    reqs = []
    for _, r in df.iterrows():
        reqs.append({
            "prompt": PROMPT.format(pmid=r.pmid, ptypes=r.publication_types, title=r.title,
                                    abstract=(r.abstract if isinstance(r.abstract, str) else "(no abstract)")),
            "tools": [TOOL], "tool_choice": {"type": "tool", "name": "record_screening"},
            "model": model, "max_tokens": 600, "thinking": {"type": "disabled"},
        })
    return reqs


def run(host, out="results/tables/revision/survey_screening.csv"):
    df = pd.read_csv("results/tables/revision/survey_search_records.csv", dtype=str)
    model = host.reasoning_model()
    res = host.llm(build_requests(df, model), max_concurrency=8)
    rows = []
    for (_, r), x in zip(df.iterrows(), res):
        tu = (x.get("tool_use") or {}) if isinstance(x, dict) else {}
        inp = tu.get("input", {}) if isinstance(tu, dict) else {}
        rows.append({"pmid": r.pmid, "year": r.year, "journal_iso": r.journal_iso, "first_author": r.first_author,
                     "title": r.title, "pmcid": r.pmcid, "doi": r.doi, "publication_types": r.publication_types,
                     "llm_decision": inp.get("decision", "ERROR"), "llm_failed_criterion": inp.get("failed_criterion", ""),
                     "llm_data_origin": inp.get("data_origin", ""), "llm_reason": inp.get("reason", x.get("error", "") if isinstance(x, dict) else ""),
                     "screen_model": model})
    s = pd.DataFrame(rows)
    s.to_csv(out, index=False)
    return finalize(out)


def finalize(out="results/tables/revision/survey_screening.csv"):
    """Apply OVERRIDES to the stored model decisions (no new model calls)."""
    s = pd.read_csv(out, dtype=str)
    s = s[[c for c in s.columns if not c.startswith("final_") and c != "override_reason"]]
    s["final_decision"] = s.llm_decision
    s["final_failed_criterion"] = s.llm_failed_criterion
    s["override_reason"] = ""
    for pmid, (dec, crit, why) in OVERRIDES.items():
        m = s.pmid == pmid
        s.loc[m, ["final_decision", "final_failed_criterion", "override_reason"]] = [dec, crit, why]
    s.to_csv(out, index=False)
    return s
