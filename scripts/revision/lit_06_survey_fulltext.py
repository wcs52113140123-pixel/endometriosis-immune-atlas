"""Step 3c of the literature track: retrieve full texts of the records that passed title/abstract
screening (final_decision INCLUDE or UNCERTAIN in results/tables/revision/survey_screening.csv).

Order of sources for each record:
  1. NCBI E-utilities efetch db=pmc (PMC XML; used when it contains a <body>);
  2. Europe PMC fullTextXML;
  3. a plain-text file placed by hand in <SCRATCH>/survey_fulltext/manual/<pmid>.txt (used for
     articles retrieved with the session's full-text tool, i.e. Unpaywall / Semantic Scholar /
     publisher routes); otherwise the record is marked 'no_fulltext' and is extracted from the
     abstract only, flagged as such.
Each retrieved text is split into labelled units (section title + paragraph, figure and table
captions, table cells) and stored as JSON for extraction (lit_07_survey_extract.py).

Run from the repository root:
    python scripts/revision/lit_06_survey_fulltext.py
Writes:
    results/tables/revision/survey_fulltext_status.csv
    <SCRATCH>/survey_fulltext/<pmid>.json  (list of {"kind","section","text"})
"""
import csv
import json
import os
import re
import sys
import urllib.parse
import xml.etree.ElementTree as ET

import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import litlib as L  # noqa: E402

OUT = os.path.join(L.SCRATCH, "survey_fulltext")
MANUAL = os.path.join(OUT, "manual")


def _t(el):
    return " ".join("".join(el.itertext()).split())


def jats_units(xml_text):
    """Labelled text units from a JATS article. Returns [] if there is no body."""
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError:
        return []
    art = root.find(".//article") if root.tag != "article" else root
    if art is None:
        art = root
    body = art.find(".//body")
    if body is None:
        return []
    units = []
    for ab in art.iter("abstract"):
        for p in ab.iter("p"):
            units.append({"kind": "abstract", "section": "Abstract", "text": _t(p)})

    def walk(sec, path):
        title_el = sec.find("title")
        title = _t(title_el) if title_el is not None else ""
        here = (path + " > " + title) if path and title else (title or path)
        for child in sec:
            if child.tag == "p":
                # inline figures/tables inside p are handled below
                units.append({"kind": "para", "section": here, "text": _t(child)})
            elif child.tag == "sec":
                walk(child, here)
            elif child.tag in ("list",):
                units.append({"kind": "para", "section": here, "text": _t(child)})
    for child in body:
        if child.tag == "sec":
            walk(child, "")
        elif child.tag == "p":
            units.append({"kind": "para", "section": "", "text": _t(child)})
    for fig in art.iter("fig"):
        lab = fig.find("label")
        cap = fig.find("caption")
        if cap is not None:
            units.append({"kind": "figure_caption", "section": _t(lab) if lab is not None else "Figure",
                          "text": _t(cap)})
    for tw in art.iter("table-wrap"):
        lab = tw.find("label")
        cap = tw.find("caption")
        labt = _t(lab) if lab is not None else "Table"
        if cap is not None:
            units.append({"kind": "table_caption", "section": labt, "text": _t(cap)})
        rows = []
        for tr in tw.iter("tr"):
            cells = [_t(c) for c in tr if c.tag in ("td", "th")]
            rows.append(" | ".join(cells))
        if rows:
            units.append({"kind": "table", "section": labt, "text": " // ".join(rows)})
        for fn in tw.iter("table-wrap-foot"):
            units.append({"kind": "table_caption", "section": labt + " footnote", "text": _t(fn)})
    for sm in art.iter("supplementary-material"):
        units.append({"kind": "supplement_caption", "section": "Supplementary", "text": _t(sm)})
    back = art.find(".//back")
    if back is not None:
        for sec in back.iter("sec"):
            title_el = sec.find("title")
            title = _t(title_el) if title_el is not None else "Back matter"
            for p in sec.findall("p"):
                units.append({"kind": "back", "section": title, "text": _t(p)})
    # drop empties and exact duplicates
    seen, out = set(), []
    for u in units:
        key = (u["kind"], u["text"])
        if u["text"] and key not in seen:
            seen.add(key)
            out.append(u)
    return out


def text_units(txt):
    paras = [p.strip() for p in re.split(r"\n\s*\n|\n", txt) if p.strip()]
    return [{"kind": "para", "section": "manual_text", "text": " ".join(p.split())} for p in paras]


def main():
    os.makedirs(MANUAL, exist_ok=True)
    s = pd.read_csv("results/tables/revision/survey_screening.csv", dtype=str)
    todo = s[s.final_decision.isin(["INCLUDE", "UNCERTAIN"])]
    rows = []
    for _, r in todo.iterrows():
        pmid, pmcid = r.pmid, (r.pmcid if isinstance(r.pmcid, str) else "")
        units, source = [], ""
        if pmcid:
            try:
                x = L._get(L.EUTILS + "efetch.fcgi?" + urllib.parse.urlencode({"db": "pmc", "id": pmcid.replace("PMC", "")}),
                           min_interval=0.4)
                units = jats_units(x)
                source = "ncbi_pmc_efetch" if units else ""
            except Exception:
                units = []
            if not units:
                x = L.europepmc_fulltext_xml(pmcid)
                if x:
                    units = jats_units(x)
                    source = "europepmc_fulltextxml" if units else ""
        man = os.path.join(MANUAL, f"{pmid}.txt")
        if not units and os.path.exists(man):
            units = text_units(open(man, encoding="utf-8", errors="replace").read())
            source = "manual_fulltext_tool"
        if units:
            json.dump(units, open(os.path.join(OUT, f"{pmid}.json"), "w"), ensure_ascii=False)
        nwords = sum(len(u["text"].split()) for u in units)
        has_methods = any(re.search(r"(?i)method", u["section"]) for u in units)
        rows.append({"pmid": pmid, "pmcid": pmcid, "doi": r.doi, "final_decision": r.final_decision,
                     "fulltext_source": source or "no_fulltext", "n_units": len(units), "n_words": nwords,
                     "has_methods_section": has_methods})
        print(pmid, source or "no_fulltext", len(units), nwords, flush=True)
    with open("results/tables/revision/survey_fulltext_status.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
