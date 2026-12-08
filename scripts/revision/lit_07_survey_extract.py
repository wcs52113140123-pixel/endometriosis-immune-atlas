"""Step 3d of the literature track: full-text extraction of the statistical unit used for group comparisons.

For every record that passed title/abstract screening and whose full text was retrieved
(lit_06_survey_fulltext.py), a language model reads the article text (abstract, body paragraphs,
figure/table/supplement captions; references and acknowledgements removed) with the fixed prompt
below and returns structured fields through a forced tool call. Every quotation it returns is then
checked programmatically to occur verbatim (after whitespace normalisation) in the article text;
fields whose quotation is not found are flagged for the analyst. The analyst then reviews the
classification of every included study against its verified quotation (overrides recorded in
ANALYST_OVERRIDES in lit_10_survey_finalize.py).

Categories (fixed before extraction):
  composition_unit: pooled_cells | cell_level_model_donor_random_effect | cell_level_model_donor_effect_unstated |
                    per_sample_or_donor | both | not_applicable | unclear
  composition_tested: statistical_test | descriptive_only | not_applicable | unclear
  state_unit: cells_pooled | pseudobulk_or_donor_level | mixed_model_with_donor | not_applicable | unclear

Must be run in a Python kernel that provides the analysis environment's language-model interface (uses host.llm). Writes
results/tables/revision/survey_extraction_raw.csv (one row per record, model output + quote checks).
"""
import json
import os
import re

import pandas as pd

_SCRATCH_ROOT = os.environ.get("EAOC_SCRATCH_ROOT", os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "scratch"))  # large intermediates; see scripts/revision/README.md
SCR = os.path.join(_SCRATCH_ROOT, "literature", "survey_fulltext")
MAX_WORDS = 14000

PROMPT = """You are extracting data for a structured survey of single-cell / single-nucleus RNA-seq studies of human endometriosis.
The survey records, for each study, the STATISTICAL UNIT used when groups are compared:
- groups = endometriosis vs control (e.g. eutopic endometrium of cases vs endometrium of women without endometriosis), lesion vs eutopic endometrium, or between endometriosis subtypes/stages/treatments.
- composition comparison = comparing cell-type (or cluster/subcluster) proportions, abundance, frequency or numbers between groups.
- state comparison = comparing gene expression, signatures, scores or pathways within a cell type between groups (e.g. differential expression).

Definitions of the statistical unit:
- pooled_cells: cells from all donors of a group are pooled and the test (or the displayed group proportion) is computed on cells, e.g. chi-square/Fisher test on summed cell counts, cell-level logistic regression, proportions computed from all cells of a group, Seurat FindMarkers/Wilcoxon on cells between groups.
- per_sample_or_donor: one value per sample or donor (e.g. per-sample proportions compared by Wilcoxon/t-test across samples), or a method with samples as replicates (scCODA, propeller, Milo/miloR, sccomp, pseudobulk DESeq2/edgeR/limma, muscat pseudobulk).
- mixed_model_with_donor (states) / cell_level_model_donor_random_effect (composition): a cell-level model (e.g. GLMM, MASC) that explicitly includes a donor/sample random effect.
- cell_level_model_donor_effect_unstated: a cell-level regression/mixed model (e.g. MASC) where the text does not say whether donor/sample was a random effect.
- descriptive_only: proportions shown or described as higher/lower without any statistical test.
Classify only comparisons made with the single-cell / single-nucleus RNA-seq data, not imaging, IHC, flow cytometry or bulk deconvolution.

Rules:
1. Base every answer ONLY on the text below. Do not guess.
2. Quotations must be copied EXACTLY, character for character, from the text (one or two consecutive sentences, or a figure/table legend fragment), without adding quotation marks. If no sentence supports a field, write "none found". Prefer the sentence that names the test or shows how proportions were computed.
3. If the study does not analyse human sc/snRNA-seq data from endometriosis-related material, or makes no comparison between endometriosis-defined groups, set include_final=false and explain.
4. donors_per_arm: give the numbers of donors (women) per compared arm for the main composition comparison if stated (e.g. "eutopic 4 donors vs control 3 donors; 1 sample each"); if samples per arm are given but donors are not, say so; if not reported write "not reported".
5. If several composition comparisons use different units, report the main one in composition_unit and mention the others in notes; use 'both' only if the same comparison is reported both ways.

ARTICLE (PMID {pmid}; {title}):
{text}
"""

TOOL = {
    "name": "record_extraction",
    "description": "Record the survey extraction for one article.",
    "input_schema": {
        "type": "object",
        "properties": {
            "include_final": {"type": "boolean"},
            "exclusion_reason": {"type": "string"},
            "data_origin": {"type": "string", "enum": ["new_sc_data", "public_sc_data", "both", "unclear"]},
            "public_datasets_used": {"type": "string"},
            "material": {"type": "string", "description": "tissues/samples profiled or reanalysed"},
            "comparisons": {"type": "string", "description": "group comparisons made with the single-cell data"},
            "donors_per_arm": {"type": "string", "description": "concise, at most 200 characters"},
            "composition_compared": {"type": "boolean"},
            "composition_unit": {"type": "string", "enum": ["pooled_cells", "cell_level_model_donor_random_effect", "cell_level_model_donor_effect_unstated", "per_sample_or_donor", "both", "not_applicable", "unclear"]},
            "composition_tested": {"type": "string", "enum": ["statistical_test", "descriptive_only", "not_applicable", "unclear"]},
            "composition_test_name": {"type": "string"},
            "composition_quote": {"type": "string"},
            "composition_quote_location": {"type": "string"},
            "per_donor_values_shown": {"type": "string", "enum": ["yes", "no", "unclear"]},
            "state_compared": {"type": "boolean"},
            "state_unit": {"type": "string", "enum": ["cells_pooled", "pseudobulk_or_donor_level", "mixed_model_with_donor", "not_applicable", "unclear"]},
            "state_test_name": {"type": "string"},
            "state_quote": {"type": "string"},
            "notes": {"type": "string"},
        },
        "required": ["include_final", "exclusion_reason", "data_origin", "public_datasets_used", "material", "comparisons",
                     "donors_per_arm", "composition_compared", "composition_unit", "composition_tested",
                     "composition_test_name", "composition_quote", "composition_quote_location",
                     "per_donor_values_shown", "state_compared", "state_unit", "state_test_name", "state_quote", "notes"],
    },
}

KEY = re.compile(r"(?i)proportion|percent|fraction|abundan|frequen|composition|ratio|enrich|increas|decreas|higher|lower|"
                 r"wilcox|t-test|t test|fisher|chi|mann|kruskal|anova|statistic|p value|p-value|p <|p<|significan|"
                 r"differential|DEG|FindMarkers|pseudobulk|pseudo-bulk|DESeq|edgeR|limma|muscat|milo|sccoda|propeller|"
                 r"patient|donor|sample|control|lesion|eutopic|ectopic")


def article_text(pmid):
    units = json.load(open(os.path.join(SCR, f"{pmid}.json")))
    keep = [u for u in units if u["kind"] not in ("back", "table")]
    def fmt(u):
        tag = {"abstract": "ABSTRACT", "para": "SECTION " + (u["section"] or "?"), "figure_caption": "LEGEND " + u["section"],
               "table_caption": "TABLE " + u["section"], "supplement_caption": "SUPPLEMENT"}.get(u["kind"], u["kind"])
        return f"[{tag}] {u['text']}"
    words = sum(len(u["text"].split()) for u in keep)
    if words > MAX_WORDS:  # drop methods paragraphs without analysis keywords, longest first
        meth = [u for u in keep if u["kind"] == "para" and re.search(r"(?i)method|material|procedure|protocol|preparation", u["section"])
                and not KEY.search(u["text"])]
        for u in sorted(meth, key=lambda u: -len(u["text"].split())):
            keep.remove(u)
            words -= len(u["text"].split())
            if words <= MAX_WORDS:
                break
    return "\n".join(fmt(u) for u in keep), units


def norm(t):
    t = (t or "")
    for a, b in (("\u2009", " "), ("\xa0", " "), ("\u202f", " "), ("\u2212", "-"), ("\u2013", "-"), ("\u2014", "-"),
                 ("\u2019", "'"), ("\u2018", "'"), ("\u201c", '"'), ("\u201d", '"'), ("\u2032", "'"), ("\u00b5", "\u03bc")):
        t = t.replace(a, b)
    t = " ".join(t.split()).lower()
    t = re.sub(r"\(\s+", "(", re.sub(r"\s+\)", ")", t))
    return t.strip().strip('"').strip("'").strip().rstrip(".").strip()


def quote_found(quote, units):
    q = norm(quote)
    if not q or q.startswith("none found"):
        return None
    full = norm(" ".join(u["text"] for u in units))
    if q in full:
        return True
    # allow quotes made of several fragments joined by '...'
    parts = [p.strip() for p in re.split(r"\.\.\.|…", q) if len(p.strip()) > 15]
    return bool(parts) and all(p in full for p in parts)


def run(host, out="results/tables/revision/survey_extraction_raw.csv", pmids=None):
    st = pd.read_csv("results/tables/revision/survey_fulltext_status.csv", dtype=str)
    sc = pd.read_csv("results/tables/revision/survey_screening.csv", dtype=str).set_index("pmid")
    todo = st[st.fulltext_source != "no_fulltext"]
    if pmids:
        todo = todo[todo.pmid.isin(pmids)]
    model = host.reasoning_model()
    reqs, meta = [], []
    for _, r in todo.iterrows():
        text, units = article_text(r.pmid)
        reqs.append({"prompt": PROMPT.format(pmid=r.pmid, title=sc.loc[r.pmid, "title"], text=text),
                     "tools": [TOOL], "tool_choice": {"type": "tool", "name": "record_extraction"},
                     "model": model, "max_tokens": 2500, "thinking": {"type": "disabled"}})
        meta.append((r, units))
    res = host.llm(reqs, max_concurrency=8)
    rows = []
    for (r, units), x in zip(meta, res):
        inp = ((x.get("tool_use") or {}).get("input") or {}) if isinstance(x, dict) else {}
        row = {"pmid": r.pmid, "fulltext_source": r.fulltext_source, "extract_model": model,
               "error": x.get("error", "") if isinstance(x, dict) else "stop_reason=" + str(x.get("stop_reason"))}
        row.update({k: inp.get(k, "") for k in TOOL["input_schema"]["properties"]})
        row["composition_quote_verbatim"] = quote_found(inp.get("composition_quote", ""), units)
        row["state_quote_verbatim"] = quote_found(inp.get("state_quote", ""), units)
        rows.append(row)
    df = pd.DataFrame(rows)
    if pmids and os.path.exists(out):
        old = pd.read_csv(out, dtype=str)
        old = old[~old.pmid.isin(df.pmid)]
        df = pd.concat([old, df.astype(str)], ignore_index=True)
    df.to_csv(out, index=False)
    return df
