"""Step 4a of the literature track: pull the GEO series and sample records of the six benign single-cell
cohorts and of the GeoMx cohort (GSE263897), i.e. the seven accessions in SERIES.

For each series the SOFT text of the series record and of every sample record (characteristics,
descriptions, submission dates, linked PubMed IDs) is downloaded and parsed, so the primary
publication of each series can be identified from GEO itself and every per-sample field that GEO
carries (age, stage, cycle phase, treatment, ...) is available verbatim.

Run from the repository root:
    python scripts/revision/lit_02_fetch_geo_records.py
Writes:
    results/tables/revision/lit_geo_series_records.csv    (one row per series: title, PubMed IDs, dates)
    results/tables/revision/lit_geo_sample_characteristics.csv  (one row per GSM x characteristic)
    <SCRATCH>/geo/<GSE>_series.soft, <GSE>_samples.soft   (raw text)
"""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
import litlib as L  # noqa: E402

SERIES = ["GSE179640", "GSE213216", "GSE214411", "GSE247695", "GSE266265", "GSE203191", "GSE263897"]
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ={targ}&form=text&view={view}"


def parse_soft(text):
    """Split SOFT text into records: list of (kind, accession, list of (key, value))."""
    recs, cur = [], None
    for line in text.splitlines():
        line = line.rstrip("\r")
        if line.startswith("^"):
            kind, _, acc = line[1:].partition(" = ")
            cur = (kind.strip(), acc.strip(), [])
            recs.append(cur)
        elif line.startswith("!") and cur is not None:
            k, _, v = line[1:].partition(" = ")
            cur[2].append((k.strip(), v.strip()))
    return recs


def main():
    outdir = os.path.join(L.SCRATCH, "geo")
    os.makedirs(outdir, exist_ok=True)
    srows, crows = [], []
    for gse in SERIES:
        st = L._get(GEO.format(acc=gse, targ="self", view="quick"), min_interval=0.5)
        sm = L._get(GEO.format(acc=gse, targ="gsm", view="quick"), min_interval=0.5)
        open(os.path.join(outdir, f"{gse}_series.soft"), "w").write(st)
        open(os.path.join(outdir, f"{gse}_samples.soft"), "w").write(sm)
        rec = parse_soft(st)[0][2]
        get = lambda k: [v for kk, v in rec if kk == k]  # noqa: E731
        srows.append({
            "series": gse, "title": "; ".join(get("Series_title")),
            "pubmed_ids": "; ".join(get("Series_pubmed_id")),
            "submission_date": "; ".join(get("Series_submission_date")),
            "last_update": "; ".join(get("Series_last_update_date")),
            "n_samples": len(get("Series_sample_id")),
            "web_link": "; ".join(get("Series_web_link")),
            "overall_design": " ".join(get("Series_overall_design")),
            "summary": " ".join(get("Series_summary")),
        })
        for kind, acc, fields in parse_soft(sm):
            if kind != "SAMPLE":
                continue
            title = next((v for k, v in fields if k == "Sample_title"), "")
            sub = next((v for k, v in fields if k == "Sample_submission_date"), "")
            for k, v in fields:
                if k.startswith("Sample_characteristics") or k in (
                        "Sample_source_name_ch1", "Sample_description", "Sample_treatment_protocol_ch1",
                        "Sample_growth_protocol_ch1"):
                    crows.append({"series": gse, "gsm": acc, "title": title, "submission_date": sub,
                                  "field": k, "value": v})
    with open("results/tables/revision/lit_geo_series_records.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(srows[0].keys()))
        w.writeheader()
        w.writerows(srows)
    with open("results/tables/revision/lit_geo_sample_characteristics.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(crows[0].keys()))
        w.writeheader()
        w.writerows(crows)
    print(len(srows), "series;", len(crows), "sample-field rows")


if __name__ == "__main__":
    main()
