"""Step 1a of the literature track: resolve each author-year that the reviewers asked us to cite.

For every author-year we run two PubMed queries:
  * a broad one (first author + publication year only) to show how many PubMed records share the
    author-year, and
  * a topic-restricted one (author + year + the topic the reviewer referred to), whose hits are the
    candidates.
Every candidate is fetched from PubMed (efetch XML) and its DOI from Crossref, so the bibliographic
fields can be cross-checked between the two sources.

Run from the repository root:
    python scripts/revision/lit_01_fetch_reference_candidates.py
Writes:
    results/tables/revision/lit_reference_candidates.csv   (one row per candidate record)
    <SCRATCH>/refs/candidates_raw.json                     (full parsed records incl. abstracts)
"""
import csv
import datetime
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
import litlib as L  # noqa: E402

# (key, broad author-year query, topic-restricted query)
QUERIES = [
    ("Berbic 2010", "Berbic M[au] AND 2010[dp]",
     "Berbic M[au] AND 2010[dp] AND (endometriosis OR endometrium)"),
    ("Olkowska-Truchanowicz 2013", "Olkowska-Truchanowicz J[au] AND 2013[dp]",
     "Olkowska-Truchanowicz J[au] AND 2013[dp] AND endometriosis"),
    ("Hanada 2018", "Hanada T[1au] AND 2018[dp]",
     "Hanada T[au] AND 2018[dp] AND endometriosis"),
    ("Bacci 2009", "Bacci M[1au] AND 2009[dp]",
     "Bacci M[au] AND 2009[dp] AND endometriosis"),
    ("Hogg 2021", "Hogg C[1au] AND 2021[dp]",
     "Hogg C[au] AND (2020[dp] OR 2021[dp]) AND (endometriosis OR macrophage*)"),
    ("Mareckova 2024", "Mareckova M[1au] AND 2024[dp]",
     "Mareckova M[au] AND 2024[dp] AND (endometrium OR endometrial)"),
    ("Wang 2020", "Wang W[1au] AND 2020[dp] AND \"Nat Med\"[ta]",
     "Wang W[1au] AND 2020[dp] AND (endometrium[tiab] OR endometrial[tiab]) AND (menstrual cycle[tiab]) AND single-cell[tiab]"),
    ("Garcia-Alonso 2021", "Garcia-Alonso L[1au] AND 2021[dp]",
     "Garcia-Alonso L[au] AND 2021[dp] AND (endometrium OR endometrial)"),
    ("Squair 2021", "Squair JW[1au] AND 2021[dp]",
     "Squair JW[au] AND 2021[dp] AND single-cell"),
    ("Zimmerman 2021", "Zimmerman KD[1au] AND 2021[dp]",
     "Zimmerman KD[au] AND 2021[dp] AND (pseudoreplication OR single-cell)"),
    ("Crowell 2020", "Crowell HL[1au] AND 2020[dp]",
     "Crowell HL[au] AND 2020[dp] AND single-cell"),
    ("Junttila 2022", "Junttila S[1au] AND 2022[dp]",
     "Junttila S[au] AND 2022[dp] AND single-cell"),
    ("Murphy & Skene 2022", "Murphy AE[1au] AND Skene NG[au] AND 2022[dp]",
     "Murphy AE[au] AND Skene NG[au] AND 2022[dp] AND single-cell"),
]


def main():
    run_date = datetime.date.today().isoformat()
    rows, raw = [], {}
    for key, broad, topic in QUERIES:
        b = L.esearch(broad)
        t = L.esearch(topic)
        arts = [L.parse_pubmed_article(a) for a in L.efetch_pubmed_xml(t["ids"])] if t["ids"] else []
        for r in arts:
            cr = L.crossref(r["doi"]) if r["doi"] else {"_error": "no DOI in PubMed"}
            r["crossref"] = {
                "title": (cr.get("title") or [""])[0],
                "container": (cr.get("container-title") or [""])[0],
                "volume": cr.get("volume", ""), "issue": cr.get("issue", ""),
                "page": cr.get("page", ""), "article_number": cr.get("article-number", ""),
                "issued": "-".join(str(x) for x in (cr.get("issued", {}).get("date-parts") or [[""]])[0]),
                "authors": [f"{a.get('family','')} {a.get('given','')}".strip() for a in cr.get("author", [])],
                "error": cr.get("_error", ""),
            }
            rows.append({
                "key": key, "run_date": run_date,
                "broad_query": broad, "broad_count": b["count"],
                "topic_query": topic, "topic_count": t["count"],
                "pmid": r["pmid"], "pmcid": r["pmcid"], "doi": r["doi"],
                "first_author": r["authors"][0] if r["authors"] else "",
                "n_authors": len(r["authors"]),
                "year": r["year"], "journal_iso": r["journal_iso"], "volume": r["volume"],
                "issue": r["issue"], "pages": r["pages"], "title": r["title"],
                "publication_types": "; ".join(r["publication_types"]),
                "crossref_title": r["crossref"]["title"], "crossref_container": r["crossref"]["container"],
                "crossref_volume": r["crossref"]["volume"], "crossref_page": r["crossref"]["page"],
                "crossref_article_number": r["crossref"]["article_number"],
                "crossref_issued": r["crossref"]["issued"], "crossref_error": r["crossref"]["error"],
            })
        raw[key] = {"broad": broad, "broad_result": b, "topic": topic, "topic_result": t, "records": arts}
    L.save_json(raw, os.path.join(L.SCRATCH, "refs", "candidates_raw.json"))
    out = "results/tables/revision/lit_reference_candidates.csv"
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} candidate rows -> {out}")


if __name__ == "__main__":
    main()
