"""Step 4b of the literature track: download the full text and supplementary files of the primary
publications of the six benign single-cell cohorts (and of the GeoMx cohort), from Europe PMC.

Source papers (identified from the GEO series records, see lit_02_fetch_geo_records.py, and for
GSE214411, which has no PubMed link in GEO, from a PubMed author search):
    GSE179640  Tan et al. 2022 Nat Cell Biol            PMC9901845
    GSE213216  Fonseca et al. 2023 Nat Genet            PMC10950360
    GSE214411  Huang et al. 2023 Clin Exp Immunol       PMC10243848  (candidate; see report)
    GSE247695  Sarsenova et al. 2024 Commun Biol        PMC11339455
    GSE266265  Duempelmann et al. 2026 Nat Commun       PMC13385355
    GSE203191  Shih et al. 2022 BMC Med                 PMC9476391
    GSE263897  Burns et al. 2025 iScience               PMC11810701

Run from the repository root:
    python scripts/revision/lit_03_fetch_source_papers.py
Writes (outside the repository):
    <SCRATCH>/source_papers/<PMCID>.xml, <PMCID>.txt, <PMCID>_supp/ (unzipped supplementary files)
    <SCRATCH>/source_papers/fetch_log.json
"""
import io
import json
import os
import sys
import time
import urllib.request
import zipfile

sys.path.insert(0, os.path.dirname(__file__))
import litlib as L  # noqa: E402

PAPERS = {
    "GSE179640": "PMC9901845", "GSE213216": "PMC10950360", "GSE214411": "PMC10243848",
    "GSE247695": "PMC11339455", "GSE266265": "PMC13385355", "GSE203191": "PMC9476391",
    "GSE263897": "PMC11810701",
}
OUT = os.path.join(L.SCRATCH, "source_papers")


def fetch_zip(pmcid, tries=6):
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles"
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": L.UA})
            with urllib.request.urlopen(req, timeout=600) as r:
                data = r.read()
            zipfile.ZipFile(io.BytesIO(data))  # validates
            return data, None
        except Exception as e:  # noqa
            last = repr(e)
            time.sleep(10 + 10 * i)
    return None, last


def main():
    os.makedirs(OUT, exist_ok=True)
    log = {}
    only = sys.argv[1:]
    for gse, pmcid in PAPERS.items():
        if only and gse not in only and pmcid not in only:
            continue
        entry = {"gse": gse, "pmcid": pmcid}
        xml = L.europepmc_fulltext_xml(pmcid)
        if xml and xml.lstrip().startswith("<?xml") or (xml and "<article" in xml[:2000]):
            open(os.path.join(OUT, f"{pmcid}.xml"), "w").write(xml)
            txt, paras = L.jats_to_text(xml)
            open(os.path.join(OUT, f"{pmcid}.txt"), "w").write(txt)
            entry["fulltext_paragraphs"] = len(paras)
        else:
            entry["fulltext_paragraphs"] = 0
        sdir = os.path.join(OUT, f"{pmcid}_supp")
        if os.path.isdir(sdir) and os.listdir(sdir):
            entry["supp_files"] = sorted(os.listdir(sdir))
        else:
            data, err = fetch_zip(pmcid)
            if data:
                os.makedirs(sdir, exist_ok=True)
                zipfile.ZipFile(io.BytesIO(data)).extractall(sdir)
                entry["supp_files"] = sorted(os.listdir(sdir))
            else:
                entry["supp_error"] = err
        log[gse] = entry
        print(gse, pmcid, entry.get("fulltext_paragraphs"), entry.get("supp_files", entry.get("supp_error")))
    prev = {}
    lp = os.path.join(OUT, "fetch_log.json")
    if os.path.exists(lp):
        prev = json.load(open(lp))
    prev.update(log)
    L.save_json(prev, lp)


if __name__ == "__main__":
    main()
