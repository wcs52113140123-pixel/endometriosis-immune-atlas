"""Step 3a of the literature track: systematic PubMed search for single-cell / single-nucleus RNA-seq
studies of endometriosis (structured survey of the statistical unit used for group comparisons).

The search strings are fixed here and recorded, with the date they were run and the hit counts, in
results/tables/revision/survey_search_log.csv. All records retrieved by the union of the searches
are written, with title, abstract, publication types and identifiers, to
results/tables/revision/survey_search_records.csv for screening (lit_05_survey_screen.py).

Run from the repository root:
    python scripts/revision/lit_04_survey_search.py
"""
import csv
import datetime
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
import litlib as L  # noqa: E402

DISEASE = ("(endometriosis[tiab] OR endometrioma[tiab] OR endometriomas[tiab] OR endometriotic[tiab] "
           "OR endometriosis[mh])")
SC_TIAB = ('("single-cell"[tiab] OR "single cell"[tiab] OR "single-nucleus"[tiab] OR "single nucleus"[tiab] '
           'OR "single-nuclei"[tiab] OR "single nuclei"[tiab] OR scRNA-seq[tiab] OR snRNA-seq[tiab] '
           'OR scRNAseq[tiab] OR snRNAseq[tiab] OR scRNA[tiab] OR snRNA[tiab])')
SC_MESH = '("Single-Cell Analysis"[mh] OR "Single-Cell Gene Expression Analysis"[mh])'

SC_ALL = ('("single-cell" OR "single cell" OR "single-nucleus" OR "single nucleus" OR "single-nuclei" '
          'OR "single nuclei" OR scRNA OR snRNA OR scRNA-seq OR snRNA-seq OR scRNAseq OR snRNAseq)')
DISEASE_ALL = "(endometriosis OR endometrioma OR endometriomas OR endometriotic)"

SEARCHES = [
    ("S1_tiab", f"{DISEASE} AND {SC_TIAB}"),
    ("S2_mesh", f"{DISEASE} AND {SC_MESH}"),
    # all fields (adds author keywords, MeSH, substance names; more sensitive, less specific)
    ("S3_allfields", f"{DISEASE_ALL} AND {SC_ALL}"),
]
# Search date cap: records entered up to the run date (no lower bound).


def main():
    run_date = datetime.date.today().isoformat()
    union, log = {}, []
    for name, q in SEARCHES:
        r = L.esearch(q, retmax=10000)
        log.append({"search": name, "query": q, "run_date": run_date, "database": "PubMed (E-utilities esearch)",
                    "count": r["count"], "querytranslation": r["querytranslation"]})
        for pmid in r["ids"]:
            union.setdefault(pmid, set()).add(name)
        print(name, r["count"])
    log.append({"search": "union", "query": " OR ".join(n for n, _ in SEARCHES), "run_date": run_date,
                "database": "PubMed", "count": len(union), "querytranslation": ""})
    arts = [L.parse_pubmed_article(a) for a in L.efetch_pubmed_xml(sorted(union))]
    rows = []
    for a in arts:
        rows.append({
            "pmid": a["pmid"], "found_by": "+".join(sorted(union.get(a["pmid"], []))),
            "year": a["year"], "epub_date": a["epub_date"], "journal_iso": a["journal_iso"],
            "first_author": a["authors"][0] if a["authors"] else "", "n_authors": len(a["authors"]),
            "title": a["title"], "doi": a["doi"], "pmcid": a["pmcid"],
            "publication_types": "; ".join(a["publication_types"]),
            "abstract": a["abstract"].replace("\n", " "),
        })
    rows.sort(key=lambda r: r["pmid"])
    os.makedirs("results/tables/revision", exist_ok=True)
    with open("results/tables/revision/survey_search_log.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(log[0].keys()))
        w.writeheader()
        w.writerows(log)
    with open("results/tables/revision/survey_search_records.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("union", len(union), "records written", len(rows))


if __name__ == "__main__":
    main()
