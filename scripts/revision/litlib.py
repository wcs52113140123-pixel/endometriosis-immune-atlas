"""Small stdlib-only helpers shared by the literature-track scripts of the revision.

Wraps NCBI E-utilities (PubMed, PMC, GEO), Crossref and Europe PMC with polite rate limits and an
on-disk cache, so that every script in scripts/revision/lit_*.py can be re-run from the repository
root and reproduces the same files from the cached raw responses.

Raw responses are cached under SCRATCH (outside the repository, which has little free disk).
Nothing in this module writes into the repository.
"""
import json
import hashlib
import os
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

_SCRATCH_ROOT = os.environ.get("EAOC_SCRATCH_ROOT", os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "scratch"))  # large intermediates; see scripts/revision/README.md
SCRATCH = os.environ.get("EAOC_LIT_SCRATCH", os.path.join(_SCRATCH_ROOT, "literature"))
CACHE = os.path.join(SCRATCH, "http_cache")
os.makedirs(CACHE, exist_ok=True)

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
UA = "EAOC-revision-literature-check/1.0 (stdlib urllib)"
_last = [0.0]


def _get(url, min_interval=0.4, use_cache=True, timeout=60, binary=False):
    """GET with a cache keyed on the URL. Returns text (or bytes if binary)."""
    key = hashlib.sha1(url.encode()).hexdigest()
    path = os.path.join(CACHE, key + (".bin" if binary else ".txt"))
    if use_cache and os.path.exists(path):
        with open(path, "rb") as fh:
            data = fh.read()
        return data if binary else data.decode("utf-8", "replace")
    wait = min_interval - (time.time() - _last[0])
    if wait > 0:
        time.sleep(wait)
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    last_err = None
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            _last[0] = time.time()
            break
        except Exception as e:  # transient NCBI 429/5xx
            last_err = e
            time.sleep(2 + 3 * attempt)
    else:
        raise last_err
    with open(path, "wb") as fh:
        fh.write(data)
    with open(path + ".url", "w") as fh:
        fh.write(url)
    return data if binary else data.decode("utf-8", "replace")


def esearch(term, db="pubmed", retmax=10000, **extra):
    params = {"db": db, "term": term, "retmax": retmax, "retmode": "json"}
    params.update(extra)
    url = EUTILS + "esearch.fcgi?" + urllib.parse.urlencode(params)
    res = json.loads(_get(url))["esearchresult"]
    return {"count": int(res["count"]), "ids": res.get("idlist", []),
            "querytranslation": res.get("querytranslation", "")}


def efetch_pubmed_xml(pmids, batch=200):
    """Return list of ET elements <PubmedArticle> for the PMIDs (order not guaranteed)."""
    out = []
    pmids = list(pmids)
    for i in range(0, len(pmids), batch):
        chunk = pmids[i:i + batch]
        url = EUTILS + "efetch.fcgi?" + urllib.parse.urlencode(
            {"db": "pubmed", "id": ",".join(chunk), "retmode": "xml"})
        root = ET.fromstring(_get(url))
        out.extend(root.findall("PubmedArticle"))
        out.extend(root.findall("PubmedBookArticle"))
    return out


def _text(el):
    return "".join(el.itertext()).strip() if el is not None else ""


def parse_pubmed_article(art):
    """Flatten a <PubmedArticle> into a dict of bibliographic fields."""
    mc = art.find("MedlineCitation")
    a = mc.find("Article")
    pmid = _text(mc.find("PMID"))
    title = _text(a.find("ArticleTitle"))
    journal = _text(a.find("Journal/Title"))
    iso = _text(a.find("Journal/ISOAbbreviation"))
    ji = a.find("Journal/JournalIssue")
    vol = _text(ji.find("Volume")) if ji is not None else ""
    issue = _text(ji.find("Issue")) if ji is not None else ""
    year = _text(ji.find("PubDate/Year")) if ji is not None else ""
    if not year and ji is not None:
        year = _text(ji.find("PubDate/MedlineDate"))[:4]
    pages = _text(a.find("Pagination/MedlinePgn"))
    eloc = {e.get("EIdType"): _text(e) for e in a.findall("ELocationID")}
    authors = []
    for au in a.findall("AuthorList/Author"):
        ln, ini = _text(au.find("LastName")), _text(au.find("Initials"))
        coll = _text(au.find("CollectiveName"))
        authors.append(f"{ln} {ini}".strip() if ln else coll)
    abstract_parts = []
    for ab in a.findall("Abstract/AbstractText"):
        lab = ab.get("Label")
        t = _text(ab)
        abstract_parts.append(f"{lab}: {t}" if lab else t)
    ids = {}
    pd_ = art.find("PubmedData")
    if pd_ is not None:
        for aid in pd_.findall("ArticleIdList/ArticleId"):
            ids[aid.get("IdType")] = _text(aid)
    ptypes = [_text(p) for p in a.findall("PublicationTypeList/PublicationType")]
    # electronic publication date
    epub = ""
    for ad in a.findall("ArticleDate"):
        epub = "-".join(_text(ad.find(x)) for x in ("Year", "Month", "Day"))
    return {
        "pmid": pmid, "title": title, "journal": journal, "journal_iso": iso,
        "year": year, "volume": vol, "issue": issue, "pages": pages,
        "elocation_doi": eloc.get("doi", ""), "elocation_pii": eloc.get("pii", ""),
        "doi": ids.get("doi", eloc.get("doi", "")), "pmcid": ids.get("pmc", ""),
        "authors": authors, "abstract": "\n".join(abstract_parts),
        "publication_types": ptypes, "epub_date": epub,
    }


def crossref(doi):
    url = "https://api.crossref.org/works/" + urllib.parse.quote(doi)
    try:
        return json.loads(_get(url, min_interval=0.2))["message"]
    except Exception as e:  # noqa
        return {"_error": repr(e)}


def europepmc_search(query, page_size=1000, result_type="core", cursor="*"):
    params = {"query": query, "format": "json", "pageSize": page_size,
              "resultType": result_type, "cursorMark": cursor}
    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(params)
    return json.loads(_get(url, min_interval=0.2))


def europepmc_fulltext_xml(pmcid):
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
    try:
        return _get(url, min_interval=0.2)
    except Exception:
        return None


def jats_to_text(xml_text):
    """Return (plain_text, list_of_paragraph_strings) from a JATS full-text XML."""
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError:
        return "", []
    paras = []
    for tag in ("abstract", "body", "back"):
        for sec in root.iter(tag):
            for p in sec.iter():
                if p.tag in ("p", "title", "caption", "td", "th", "label"):
                    t = " ".join("".join(p.itertext()).split())
                    if t:
                        paras.append(t)
    # figure / table captions anywhere
    return "\n".join(paras), paras


def save_json(obj, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=1, ensure_ascii=False)
