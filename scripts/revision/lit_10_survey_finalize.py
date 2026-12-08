"""Step 3e of the literature track: apply the analyst's review to the model extraction and write the survey table.

Inputs:  results/tables/revision/survey_screening.csv, survey_fulltext_status.csv, survey_extraction_raw.csv
Outputs: docs/revision/survey_statistical_unit.csv        one row per record that reached full-text review
         results/tables/revision/survey_counts_by_category.csv
         results/tables/revision/survey_flow.csv
         results/tables/revision/survey_abstract_only_raw.csv (records without accessible full text)

ANALYST_OVERRIDES records every change the analyst made to the model's extraction after reading the
verified quotation (and, where needed, the article text), with the reason. Records whose full text
could not be retrieved are not classified for the statistical unit ('not assessable'); a separate
abstract-only pass records whether their abstract reports a between-group difference (quote verified
verbatim against the abstract).

Run from the repository root: python scripts/revision/lit_10_survey_finalize.py (runs abstract_pass() then main()).
"""
import os
import re

import pandas as pd

OV_ = "analyst override: "
ANALYST_OVERRIDES = {
    "35864314": ({"composition_unit": "per_sample_or_donor", "composition_tested": "descriptive_only",
                  "composition_test_name": "none for scRNA-seq proportions (per-patient values plotted)",
                  "state_unit": "unclear",
                  "state_test_name": "edgeR glmQLFTest, each tissue type versus control; aggregation per sample not stated"},
                 "per-patient values are plotted; the only named composition test (Welch's t-test, Fig. 2b) is on H&E "
                 "image-classified epithelial proportions, not on scRNA-seq data. State: the article does not say that "
                 "counts were summed per sample before edgeR (pseudobulk is described only for the bulk comparison)"),
    "39198675": ({"state_unit": "unclear",
                  "state_test_name": "limma v3.54.2 (Supplementary Tables 5-6); aggregation per donor not stated in the text read"},
                 "the accessible text names limma but does not say whether cells or donor aggregates were compared "
                 "(Supplementary Note 7 not read)"),
    "37860112": ({"include_final": "False", "exclusion_reason": "no comparison between endometriosis-defined groups with single-cell data"},
                 "model set include_final=True but marked neither a composition nor a state comparison"),
    "38370978": ({"include_final": "False", "exclusion_reason": "single-cell data used only to describe abundance and expression across all cells; no between-group comparison"},
                 "quoted sentences describe abundance across all cells, not between groups"),
    "38974001": ({"composition_unit": "unclear"}, "model returned a test category in the unit field"),
    "39036049": ({"composition_unit": "unclear"}, "model returned a test category in the unit field"),
    "39788102": ({"composition_unit": "per_sample_or_donor"}, "bar plots with standard deviations across samples (Fig. 1 legend); no test"),
    "39968688": ({"composition_unit": "unclear"}, "proportions compared with an arbitrary >20% change threshold; unit not stated"),
    "40097519": ({"composition_unit": "unclear"}, "model returned a test category in the unit field"),
    "40140093": ({"composition_unit": "pooled_cells"}, "compares numbers of cells per group (quoted sentence)"),
    "40171018": ({"composition_unit": "unclear"}, "'average proportion ... in different groups' without a test; unit not stated"),
    "40193647": ({"composition_unit": "unclear"}, "model returned a test category in the unit field"),
    "40693455": ({"include_final": "False", "exclusion_reason": "material (follicular fluid / oocytes) outside the pre-specified list (I2)"},
                 "same criterion as the oocyte studies excluded at screening"),
    "41150713": ({"state_unit": "cells_pooled"}, "human HECA comparison by Seurat FindMarkers (Wilcoxon on cells)"),
    "41159025": ({"composition_unit": "pooled_cells"}, "percentages of all cells per lesion type (quoted sentence)"),
    "41301684": ({"composition_unit": "per_sample_or_donor"}, "proportions computed for each sample (quoted Methods sentence); no test"),
    "41438033": ({"state_unit": "cells_pooled"}, "FindAllMarkers on cells; model's own note says donor structure not accounted for"),
    "41640571": ({"composition_unit": "unclear"}, "model returned a test category in the unit field"),
    "42010552": ({"composition_unit": "pooled_cells", "state_unit": "pseudobulk_or_donor_level",
                  "notes_add": "composition: proportion test on pooled cell counts; state: patient-level pseudobulk DESeq2 plus cell-level Welch/Wilcoxon screening"},
                 "no patient-level composition test found in the text; pseudobulk used for expression only"),
    "42064072": ({"include_final": "False", "exclusion_reason": "no comparison between endometriosis-defined groups with single-cell data"},
                 "model marked neither a composition nor a state comparison"),
    "42067629": ({"composition_unit": "unclear", "state_compared": "False", "state_unit": "not_applicable"},
                 "quoted DE is between stromal subpopulations, not between groups"),
    "42139232": ({"composition_unit": "unclear"}, "model returned a test category in the unit field"),
    "42143138": ({"composition_unit": "unclear"}, "model returned a test category in the unit field"),
    "42149287": ({"composition_unit": "pooled_cells"}, "percentages of cells pooled per tissue group (stacked bars)"),
    "42151966": ({"composition_unit": "per_sample_or_donor"}, "accumulation bar plots per sample; no test"),
    "42161907": ({"state_unit": "mixed_model_with_donor",
                  "notes_add": "muscat cell-level models (mixed models with a sample random effect in muscat) with capture batch as covariate"},
                 "quoted Methods: muscat 'fitting cell-level models'"),
    "42164281": ({"composition_unit": "unclear"}, "model returned a test category in the unit field"),
    "42381032": ({"composition_unit": "per_sample_or_donor",
                  "notes_add": "edgeR on per-sample cell counts, propeller, Milo; MASC with donor random effect also run"},
                 "all four composition methods use samples/donors as replicates"),
    "42782802": ({"composition_unit": "pooled_cells"}, "cross-tabulated cell counts by condition (quoted sentence)"),
    "42920128": ({"composition_unit": "unclear"}, "model returned a test category in the unit field"),
    "43016249": ({"composition_unit": "per_sample_or_donor"}, "per-patient stacked bar charts; no test"),
    "43061089": ({"composition_unit": "both",
                  "composition_test_name": "test not named; P values reported for specimen-level fractions (Fig. 1H)"},
                 "pooled proportions shown (Fig. 1F) and specimen-level fractions tested (Fig. 1H, P values); "
                 "the model's guess at the test name was removed"),
    "43129204": ({"composition_unit": "unclear"}, "model returned a test category in the unit field"),
    "39739380": ({"state_quote": "Additionally, the violin and sierra figure functions in Seurat were used to plot and compare differences in seven key m6A regulators between the normal fertile group and the EMS infertile group, as well as variations across cell populations."},
                 "model's quotation contained a duplicated word; replaced with the sentence as printed"),
}
# records without full text that are excluded from their abstract on the pre-specified material criterion
ABSTRACT_EXCLUSIONS = {"42411754": "material (follicular fluid) outside the pre-specified list (I2)"}

def norm(t):
    t = (t or "")
    for a, b in (("\u2009", " "), ("\xa0", " "), ("\u2212", "-"), ("\u2013", "-"), ("\u2014", "-"), ("\u2019", "'"),
                 ("\u2018", "'"), ("\u201c", '"'), ("\u201d", '"')):
        t = t.replace(a, b)
    return " ".join(t.split()).lower().strip().strip('"').rstrip(".")


COMP_WORDS = re.compile(r"(?i)\b(proportions?|percentages?|abundan\w*|frequenc\w*|fractions?|enrich\w*|expan\w*|deplet\w*|"
                        r"accumulat\w*|infiltrat\w*|increased (number|proportion)|decreased (number|proportion)|more|fewer)\b")
CELL_WORDS = re.compile(r"(?i)\b(cells?|macrophages?|monocytes?|lymphocytes?|T cells?|NK|Tregs?|fibroblasts?|neutrophils?|"
                        r"B cells?|epithelial|stromal|endothelial|immune|subpopulations?|subclusters?|clusters?|population)\b")
DONORS = re.compile(r"(?i)(n ?= ?\d+|\b\d+ (patients|women|individuals|donors|subjects|samples|participants|controls|cases)\b)")


def abstract_pass(host=None, out="results/tables/revision/survey_abstract_only_raw.csv"):
    """Deterministic abstract screen for records without accessible full text.

    A model-based pass was planned but the session's model-token ceiling had been reached, so this uses fixed
    regular expressions: a sentence is a candidate composition-difference sentence if it contains a
    composition word (COMP_WORDS) and a cell word (CELL_WORDS). Sentences are copied verbatim from PubMed.
    """
    st = pd.read_csv("results/tables/revision/survey_fulltext_status.csv", dtype=str)
    rec = pd.read_csv("results/tables/revision/survey_search_records.csv", dtype=str).set_index("pmid")
    rows = []
    for p in st[st.fulltext_source == "no_fulltext"].pmid:
        ab = rec.loc[p, "abstract"] if isinstance(rec.loc[p, "abstract"], str) else ""
        sents = re.split(r"(?<=[.!?])\s+(?=[A-Z(])", ab)
        comp = [x for x in sents if COMP_WORDS.search(x) and CELL_WORDS.search(x)]
        rows.append({"pmid": p, "abstract_method": "regex (model token ceiling reached)",
                     "reports_composition_difference": bool(comp),
                     "composition_quote": " | ".join(comp[:2]) if comp else "none found",
                     "composition_quote_verbatim": True if comp else None,
                     "reports_state_difference": "",
                     "donors_stated": "; ".join(sorted({m.group(0) for m in DONORS.finditer(ab)})) or "not stated"})
    pd.DataFrame(rows).to_csv(out, index=False)
    return pd.DataFrame(rows)


def comp_category(r):
    if r.get("final_status") != "included":
        return ""
    if str(r.composition_compared) != "True":
        return "no composition comparison (state only)"
    u, t = r.composition_unit, r.composition_tested
    if t == "statistical_test":
        if u == "pooled_cells":
            return "tested, cells pooled"
        if u == "cell_level_model_donor_effect_unstated":
            return "tested, cell-level model (donor term not stated)"
        if u in ("per_sample_or_donor", "cell_level_model_donor_random_effect", "both"):
            return "tested, sample/donor as unit"
        return "tested, unit unclear"
    if t == "descriptive_only":
        if u == "pooled_cells":
            return "not tested, pooled-cell proportions described"
        if u == "per_sample_or_donor":
            return "not tested, per-sample values shown"
        return "not tested, unit unclear"
    return "unclear"


def state_category(r):
    if r.get("final_status") != "included":
        return ""
    if str(r.state_compared) != "True":
        return "no state comparison"
    return {"cells_pooled": "cells pooled", "pseudobulk_or_donor_level": "pseudobulk / donor level",
            "mixed_model_with_donor": "mixed model with donor effect"}.get(r.state_unit, "unclear")


I3_TXT = "I3: single-cell data not used for any comparison between endometriosis-defined groups"
EXCLUSION_CATEGORY = {
    **{p: I3_TXT for p in ["35069565", "36547083", "37860112", "38115253", "38370978", "38850428", "39587559",
                           "41127572", "42040898", "42064072", "42141251", "42196513", "42713565", "42978900"]},
    "40764744": "I3: endometrioma used only as a comparator along an ovarian clear-cell carcinoma series",
    "40693455": "I2: material outside the pre-specified list (follicular fluid / oocytes)",
    "42411754": "I2: material outside the pre-specified list (follicular fluid / oocytes)",
    "41462508": "I2: single-cell data not from endometriosis-related material (Asherman syndrome organoids)",
    "42745853": "I2: no single-cell or single-nucleus RNA-seq data analysed",
}


def main():
    sc = pd.read_csv("results/tables/revision/survey_screening.csv", dtype=str)
    st = pd.read_csv("results/tables/revision/survey_fulltext_status.csv", dtype=str)
    ex = pd.read_csv("results/tables/revision/survey_extraction_raw.csv", dtype=str).fillna("")
    ab = pd.read_csv("results/tables/revision/survey_abstract_only_raw.csv", dtype=str).fillna("") \
        if os.path.exists("results/tables/revision/survey_abstract_only_raw.csv") else pd.DataFrame(columns=["pmid"])
    ex["analyst_override"] = ""
    for pmid, (chg, why) in ANALYST_OVERRIDES.items():
        m = ex.pmid == pmid
        assert m.sum() == 1, pmid
        for k, v in chg.items():
            if k == "notes_add":
                ex.loc[m, "notes"] = v + " | " + ex.loc[m, "notes"]
            else:
                ex.loc[m, k] = v
        ex.loc[m, "analyst_override"] = OV_ + why + " [" + ", ".join(k for k in chg if k != "notes_add") + "]"
    # re-verify every quotation against the article text (after overrides), without any model call
    import json as _json
    import sys as _sys
    _sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from lit_07_survey_extract import quote_found, SCR
    for i, r in ex.iterrows():
        fp = os.path.join(SCR, f"{r.pmid}.json")
        if os.path.exists(fp):
            units = _json.load(open(fp))
            ex.at[i, "composition_quote_verbatim"] = str(quote_found(r.composition_quote, units))
            ex.at[i, "state_quote_verbatim"] = str(quote_found(r.state_quote, units))
    # rule: a study with neither comparison is not eligible (I3)
    none_cmp = (ex.composition_compared != "True") & (ex.state_compared != "True") & (ex.include_final == "True")
    ex.loc[none_cmp, ["include_final", "exclusion_reason"]] = ["False", "no between-group comparison with single-cell data (I3)"]
    ex["final_status"] = ex.include_final.map({"True": "included", "False": "excluded at full text"})
    base = st.merge(sc[["pmid", "first_author", "year", "journal_iso", "title", "pmcid"]], on="pmid", how="left",
                    suffixes=("", "_sc"))
    df = base.merge(ex.drop(columns=["fulltext_source"]), on="pmid", how="left")
    nf = df.fulltext_source == "no_fulltext"
    df.loc[nf, "final_status"] = "not assessable: full text not accessible"
    for p, why in ABSTRACT_EXCLUSIONS.items():
        df.loc[df.pmid == p, ["final_status", "exclusion_reason"]] = ["excluded at full-text stage (from abstract)", why]
    df = df.merge(ab.add_prefix("abs_").rename(columns={"abs_pmid": "pmid"}), on="pmid", how="left")
    # standardised reason for every study excluded at the full-text stage (analyst-assigned from the
    # model's free-text reason and the article; included studies carry no exclusion reason)
    df.loc[df.final_status == "included", "exclusion_reason"] = ""
    df["exclusion_category"] = df.pmid.map(EXCLUSION_CATEGORY).fillna("")
    exc = df.final_status.str.startswith("excluded")
    missing = df.loc[exc & (df.exclusion_category == ""), "pmid"].tolist()
    assert not missing, f"excluded studies without a standardised category: {missing}"
    assert not (df.loc[~exc, "exclusion_category"] != "").any(), "category assigned to a non-excluded study"
    df["composition_category"] = df.apply(comp_category, axis=1)
    df["state_category"] = df.apply(state_category, axis=1)
    keep = ["pmid", "first_author", "year", "journal_iso", "title", "doi", "pmcid", "final_decision", "fulltext_source",
            "final_status", "exclusion_category", "exclusion_reason", "data_origin", "public_datasets_used", "material", "comparisons",
            "donors_per_arm", "composition_compared", "composition_unit", "composition_tested", "composition_test_name",
            "composition_category", "composition_quote", "composition_quote_location", "composition_quote_verbatim",
            "per_donor_values_shown", "state_compared", "state_unit", "state_test_name", "state_category", "state_quote",
            "state_quote_verbatim", "notes", "analyst_override", "extract_model",
            "abs_reports_composition_difference", "abs_composition_quote", "abs_composition_quote_verbatim",
            "abs_reports_state_difference", "abs_donors_stated"]
    df = df.rename(columns={"final_decision": "final_decision"})
    out = df[[c for c in keep if c in df.columns]].rename(columns={"final_decision": "screening_decision"})
    out.to_csv("docs/revision/survey_statistical_unit.csv", index=False)
    # counts
    inc = out[out.final_status == "included"].copy()
    inc["origin"] = inc.data_origin.replace({"both": "new data (with or without public data)",
                                              "new_sc_data": "new data (with or without public data)",
                                              "public_sc_data": "public data only", "unclear": "unclear"})
    rows = []
    for scope, d in [("all included", inc)] + [(o, g) for o, g in inc.groupby("origin")]:
        for kind, col in (("composition", "composition_category"), ("state", "state_category")):
            for cat, n in d[col].value_counts().items():
                rows.append({"scope": scope, "comparison": kind, "category": cat, "n_studies": n, "of": len(d)})
    pd.DataFrame(rows).to_csv("results/tables/revision/survey_counts_by_category.csv", index=False)
    exs = out[out.final_status.str.startswith("excluded")]
    (exs.groupby("exclusion_category").pmid.agg(n_studies="count", pmids=lambda x: ";".join(sorted(x)))
        .reset_index().sort_values("n_studies", ascending=False)
        .to_csv("results/tables/revision/survey_fulltext_exclusions.csv", index=False))
    flow = [
        ("records identified (PubMed, 3 strings, union)", len(sc)),
        ("excluded at title/abstract", (sc.final_decision == "EXCLUDE").sum()),
        ("sought for full-text review", len(st)),
        ("full text not accessible", (out.final_status == "not assessable: full text not accessible").sum()),
        ("excluded from abstract at full-text stage (material)", (out.final_status == "excluded at full-text stage (from abstract)").sum()),
        ("full text assessed", (st.fulltext_source != "no_fulltext").sum()),
        ("excluded at full text", (out.final_status == "excluded at full text").sum()),
        ("included", len(inc)),
        ("included, new single-cell data", (inc.data_origin.isin(["new_sc_data", "both"])).sum()),
        ("included, public data only", (inc.data_origin == "public_sc_data").sum()),
    ]
    pd.DataFrame(flow, columns=["step", "n"]).to_csv("results/tables/revision/survey_flow.csv", index=False)
    # records whose full text could not be read: what the screening and the abstracts say about them
    na = out[out.final_status == "not assessable: full text not accessible"].merge(
        sc[["pmid", "llm_data_origin"]], on="pmid", how="left")
    summ = (na.groupby(["screening_decision", "llm_data_origin"])
            .agg(n=("pmid", "size"),
                 abstract_has_composition_sentence=("abs_reports_composition_difference", lambda v: (v.astype(str) == "True").sum()),
                 pmids=("pmid", lambda v: ";".join(v)))
            .reset_index())
    summ.to_csv("results/tables/revision/survey_not_assessable_summary.csv", index=False)
    print(summ.drop(columns="pmids").to_string(index=False))
    print(pd.DataFrame(flow, columns=["step", "n"]).to_string(index=False))
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    abstract_pass()
    main()
