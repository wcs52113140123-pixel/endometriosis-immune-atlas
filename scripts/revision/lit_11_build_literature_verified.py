"""Step 1b of the literature track: build docs/revision/literature_verified.csv.

Bibliographic fields are copied from PubMed (efetch XML) and cross-checked against Crossref, using the
records cached by lit_01_fetch_reference_candidates.py (plus the Burns 2025 records). The resolution of
each author-year and the 1-2 sentence relevance summaries are the analyst's, written after reading the
abstract (and, where stated in `summary_basis`, the full text); they are stored in SELECTION below.
Numbers in the summaries are those printed in the abstract or full text named in `summary_basis`.

Run from the repository root:
    python scripts/revision/lit_11_build_literature_verified.py
"""
import csv
import difflib
import json
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
import litlib as L  # noqa: E402

# requested key -> list of (pmid, role, resolution, summary_basis, relevance_category, summary)
SELECTION = {
    "Berbic 2010": [("20150173", "selected", "unique: the only PubMed record with first author Berbic M in 2010", "abstract",
        "per-patient Treg (tissue IHC)",
        "Immunohistochemistry of Foxp3+ cells in 127 eutopic endometrial samples and 59 peritoneal lesions: Foxp3+ cells stayed high in "
        "secretory-phase eutopic endometrium of women with endometriosis but fell in women without endometriosis (P < 0.001), and were "
        "found in the stroma of 18 of 59 lesions but not in surrounding or control peritoneum. Tissue-level (per-sample) evidence that the "
        "eutopic Treg difference is cycle-phase dependent and, if anything, an increase in cases.")],
    "Olkowska-Truchanowicz 2013": [("23019301", "selected", "unique", "abstract", "per-patient Treg (flow cytometry)",
        "Flow cytometry in 17 women with laparoscopically and histologically confirmed ovarian endometriosis and 15 laparoscopic controls: "
        "CD25high FOXP3+ Treg cells were decreased in peripheral blood and increased in peritoneal fluid of cases. Per-woman evidence of a "
        "compartment-specific (peritoneal, not systemic) Treg increase; endometrium was not studied.")],
    "Hanada 2018": [("29391020", "selected", "unique", "abstract", "per-patient Treg and macrophage (flow cytometry)",
        "Flow cytometry of peripheral blood and peritoneal fluid from 28 women with endometriosis and 20 disease-free women: resting and "
        "effector (suppressive) Treg proportions were higher in peritoneal fluid of cases (P = 0.02 and P < 0.01) but not in blood, and "
        "CD11b+LAP+ macrophages were lower in peritoneal fluid (P < 0.01). Per-woman evidence that Treg and macrophage changes are local "
        "to the peritoneal cavity.")],
    "Bacci 2009": [("19574425", "selected", "unique for endometriosis (3 PubMed records with first author Bacci M in 2009; the other two are unrelated)",
        "abstract", "per-patient macrophage phenotype (human) + mouse mechanism",
        "Peritoneal and lesion macrophages from women with endometriosis, but not from women operated for leiomyomas, expressed "
        "alternative-activation markers (scavenger receptors CD163 and CD206), and macrophages in peritoneal fluid and lesions were equally "
        "polarised; in mice, macrophage depletion prevented lesion organisation and vascularisation and transferred alternatively activated "
        "macrophages enhanced lesion growth. Prior patient-level and mechanistic support for M2-like lesion macrophages.")],
    "Hogg 2021": [
        ("33536334", "selected", "unique first-author Hogg C record in 2021 on endometriosis (the other 2021 first-author record is on ciliary dyskinesia)",
         "abstract", "macrophage origin (mouse)",
         "In a mouse model, lesion-resident macrophages derived from eutopic endometrium, large peritoneal macrophages and recruited "
         "monocytes; endometrial macrophages were 'pro-endometriosis' and monocyte-derived macrophages 'anti-endometriosis'. Implies that "
         "lesion-versus-eutopic macrophage expression differences can reflect a change in macrophage origin/composition, the purity caveat "
         "relevant to our GeoMx contrast; no per-patient human data."),
        ("32038499", "alternative candidate", "same first author, review dated 2020 (not 2021); listed in case the reviewer meant the review",
         "abstract", "macrophage review",
         "Review of the origin, phenotype and function of endometriosis-associated macrophages (tissue-resident versus recruited), arguing "
         "that macrophages of different origins play different roles in lesion growth, vascularisation, innervation and pain.")],
    "Mareckova 2024": [("39198675", "selected", "unique", "full text (Europe PMC/PMC XML)", "endometrial atlas; donor-level composition testing",
        "Human Endometrial Cell Atlas (HECA): 313,527 cells from 63 women with and without endometriosis plus a 312,246-nucleus "
        "single-nucleus dataset from 63 donors; after accounting for cycle phase and excluding donors on exogenous hormones, Milo "
        "differential abundance on the nuclei found lower decidualised stromal (dStromal mid) and higher uM1 macrophage abundance in cases. "
        "Larger than our integration in donors, the natural reference for cycle-phase assignment (S7), and an example of donor-aware "
        "composition testing in endometriosis.")],
    "Wang 2020": [("32929266", "selected", "unique (first author Wang W, 2020, Nat Med, endometrium, menstrual cycle)", "abstract",
        "endometrial cycle reference",
        "Single-cell transcriptomic atlas of the human endometrium across the menstrual cycle (seven cell types, including a previously "
        "uncharacterised ciliated type, over four major phases), showing that the window of implantation opens with an abrupt epithelial "
        "transcriptomic activation. A cycle-phase reference for eutopic and control endometrium (S7); Duempelmann et al. 2026 used its phase "
        "markers.")],
    "Garcia-Alonso 2021": [("34857954", "selected", "unique for endometrium (the other 2021 first-author record is a corrigendum on TF activity)",
        "abstract", "endometrial cycle reference",
        "Dense single-cell and spatial reference maps of the human uterus and of endometrial organoids, resolving epithelial lineage "
        "signalling (WNT, NOTCH) across the cycle and used to deconvolute bulk endometriotic-lesion data. A second cycle/cell-state reference "
        "for S7 and part of the atlas literature against which our integration size must be stated.")],
    "Squair 2021": [
        ("34584091", "selected", "resolved by topic: the only 2021 first-author Squair JW paper on differential expression and false discoveries",
         "abstract", "unit of replication (DE methods)",
         "Shows that the relative performance of single-cell differential-expression methods depends on accounting for variation between "
         "biological replicates; methods that ignore it are biased and the most widely used ones can report hundreds of differentially "
         "expressed genes in the absence of biological differences (already cited as ref. 19)."),
        ("34172974", "other 2021 first-author single-cell record (not on topic)", "Augur cell-type prioritisation protocol; not about the unit of replication",
         "title", "not relevant", "")],
    "Zimmerman 2021": [
        ("33531494", "selected", "two 2021 first-author Zimmerman KD single-cell papers; this one is titled on pseudoreplication and is already cited (ref. 18)",
         "abstract", "unit of replication (pseudoreplication)",
         "Cells from the same individual are pseudoreplicates; ignoring the hierarchical structure (including treating individual as a batch "
         "covariate) inflates type 1 error; proposes a GLMM with a random effect for individual and reports pseudobulk as conservative and "
         "underpowered relative to mixed models."),
        ("33932993", "alternative candidate", "same first author and year, also on hierarchical single-cell data; cannot be excluded from the author-year alone",
         "abstract", "unit of replication (power)",
         "Hierarchicell: power for single-cell differential expression must be computed on the number of independent experimental units "
         "(individuals), not cells; without modelling within-sample correlation, power estimates are falsely inflated. Directly relevant to "
         "the donor-scale power analysis (S6).")],
    "Crowell 2020": [("33257685", "selected", "resolved by the reviewer's label 'muscat' (the other 2020 first-author record is a CyTOF pipeline)",
        "abstract", "unit of replication (differential state)",
        "Defines sample-level 'differential state' analysis for multi-sample, multi-condition scRNA-seq, compares cell-level mixed models "
        "with pseudobulk aggregation in a simulation that mimics multi-sample data, and provides the muscat package for sample-level "
        "inference (used by Duempelmann et al. 2026).")],
    "Junttila 2022": [("35880426", "selected", "unique first-author Junttila S 2022 single-cell paper (the other 2022 record is on dog cognition)",
        "abstract", "unit of replication (benchmark)",
        "Benchmark of 18 differential-state methods on multi-subject scRNA-seq: pseudobulk methods performed best; pseudobulk and mixed "
        "models with subject as a random effect beat naive single-cell methods, which had higher sensitivity but many false positives, and "
        "adding subject as a latent variable did not fix the naive methods.")],
    "Murphy & Skene 2022": [("36550119", "selected", "unique (Matters Arising replying to Zimmerman et al. 2021)", "full text (PMC XML)",
        "unit of replication (benchmark)",
        "Matters Arising re-running Zimmerman et al.'s simulation with a balanced metric (Matthews correlation coefficient) and ROC at fixed "
        "type 1 error: pseudobulk (especially mean aggregation) outperformed mixed models, and pseudoreplication models performed worse as "
        "the number of cells per individual grew.")],
    "Burns 2025": [("39935459", "source of GSE263897 (read in full; see report section 3)", "GEO GSE263897 lists PMIDs 38798560 (bioRxiv preprint) and 39935459",
        "full text (PMC XML + Figure 2)", "lesion macrophages (GeoMx source paper)",
        "Patient-matched GeoMx profiling of superficial peritoneal lesions and secretory-phase eutopic endometrium from five women: 10 of 60 "
        "segments removed at a 10% gene-detection threshold, limma with patient as covariate found 148 DEGs in lesion macrophages "
        "(35 up, 113 down) with inflammatory hallmark sets increased, no change in macrophage number or distance to epithelium, and a "
        "3.70-fold increase in CellChat epithelium-to-macrophage signalling, from which the authors propose a C3-driven pro-repair phenotype.")],
}


def first_author_family(name):
    return (name or "").split(" ")[0].lower().replace("č", "c").replace("ä", "a")


def main():
    raw = json.load(open(os.path.join(L.SCRATCH, "refs", "candidates_raw.json")))
    recs = {}
    for k, v in raw.items():
        for r in v["records"]:
            recs[r["pmid"]] = (k, v, r)
    # Burns records are not in the candidate file: fetch them here
    for a in L.efetch_pubmed_xml(["39935459", "38798560"]):
        r = L.parse_pubmed_article(a)
        recs[r["pmid"]] = ("Burns 2025", {"broad": "", "broad_result": {"count": ""}, "topic": "GEO GSE263897 Series_pubmed_id",
                                         "topic_result": {"count": 2}}, r)
    # where (if at all) each DOI is cited in the submitted manuscript's reference list
    ms = open("manuscript_FrontImmunol.md", encoding="utf-8").read().splitlines()
    def cited(doi):
        for line in ms:
            if doi and doi.lower() in line.lower():
                m = __import__("re").match(r"^(\d+)\.", line.strip())
                return f"yes (ref. {m.group(1)})" if m else "yes"
        return "no"
    rows = []
    for key, picks in SELECTION.items():
        for pmid, role, resolution, basis, cat, summary in picks:
            k, v, r = recs[pmid]
            cr = r.get("crossref") or {}
            if not cr:
                c = L.crossref(r["doi"]) if r["doi"] else {}
                cr = {"title": (c.get("title") or [""])[0], "container": (c.get("container-title") or [""])[0],
                      "volume": c.get("volume", ""), "page": c.get("page", ""), "article_number": c.get("article-number", ""),
                      "issued": "-".join(str(x) for x in (c.get("issued", {}).get("date-parts") or [[""]])[0]),
                      "authors": [f"{a.get('family','')} {a.get('given','')}".strip() for a in c.get("author", [])]}
            pages = r["pages"] or r["elocation_pii"] or ""
            cr_pages = cr.get("page") or cr.get("article_number") or ""
            checks = []
            if str(cr.get("volume", "")) != str(r["volume"]):
                checks.append(f"volume PubMed {r['volume']} vs Crossref {cr.get('volume','')}")
            pn = pages.replace("–", "-")
            if cr_pages and pn and not (cr_pages.replace("–", "-") == pn or cr_pages.split("-")[0] == pn.split("-")[0]):
                checks.append(f"pages PubMed {pages} vs Crossref {cr_pages}")
            ratio = difflib.SequenceMatcher(None, r["title"].lower().rstrip("."), (cr.get("title") or "").lower().rstrip(".")).ratio()
            if ratio < 0.9:
                checks.append(f"title similarity {ratio:.2f}")
            cr_first = first_author_family((cr.get("authors") or [""])[0])
            if cr_first and cr_first != first_author_family(r["authors"][0] if r["authors"] else ""):
                checks.append(f"first author PubMed {r['authors'][0] if r['authors'] else ''} vs Crossref {(cr.get('authors') or [''])[0]}")
            cr_year = (cr.get("issued") or "")[:4]
            if cr_year and cr_year != r["year"]:
                checks.append(f"year PubMed {r['year']} vs Crossref issued {cr.get('issued')} (online-first date)")
            rows.append({
                "requested_as": key, "role": role, "resolution": resolution,
                "pubmed_hits_first_author_year": v["broad_result"].get("count", ""),
                "pubmed_hits_topic_query": v["topic_result"].get("count", ""),
                "pmid": pmid, "pmcid": r["pmcid"], "doi": r["doi"],
                "authors": ", ".join(r["authors"]), "n_authors": len(r["authors"]),
                "title": r["title"], "journal": r["journal"], "journal_abbrev": r["journal_iso"],
                "year": r["year"], "volume": r["volume"], "issue": r["issue"], "pages_or_article_number": pages,
                "pages_full_crossref": cr_pages,
                "publication_types": "; ".join(r["publication_types"]),
                "crossref_check": "consistent" if not checks else "; ".join(checks),
                "cited_in_submitted_manuscript": cited(r["doi"]),
                "relevance_category": cat, "summary_basis": basis, "relevance_summary": summary,
            })
    os.makedirs("docs/revision", exist_ok=True)
    with open("docs/revision/literature_verified.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(len(rows), "rows")
    for x in rows:
        print(x["requested_as"], x["pmid"], x["role"][:12], "|", x["crossref_check"])


if __name__ == "__main__":
    main()
