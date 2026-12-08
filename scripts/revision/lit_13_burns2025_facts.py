"""Step 2 of the literature track: what Burns et al. 2025 (iScience 28:111790; source of GSE263897) reported.

1. Copies the statements we rely on (cohort, QC, exclusions, macrophage results, limitations) verbatim from
   the PMC XML (NCBI efetch, PMC11810701) and verifies each one is present in the text.
2. Reads Figure 2A (stacked bars of the 60 segments by gene-detection rate, coloured by segment type)
   from the PMC figure image and measures the height of each coloured block in pixels, converting to
   segment counts with the y-axis scale implied by the printed bar totals. The paper states that 10
   segments were removed (detection rate < 10%) but does not list them; this pixel reading gives their
   segment types only and is labelled as a figure reading, not a reported value.

Run from the repository root:
    python scripts/revision/lit_13_burns2025_facts.py
Also verifies four statements from He et al. 2026 (second published reanalysis of GSE263897).
Writes:
    results/tables/revision/he2026_geomx_statements.csv
    results/tables/revision/burns2025_extracted_facts.csv
    results/tables/revision/burns2025_term_counts.csv
    results/tables/revision/burns2025_fig2A_segment_types.csv
"""
import os
import re
import sys
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd
from PIL import Image

sys.path.insert(0, os.path.dirname(__file__))
import litlib as L  # noqa: E402
from lit_06_survey_fulltext import jats_units  # noqa: E402

FACTS = [
    ("cohort", "Superficial peritoneal lesions and eutopic uterine tissue were collected from women in the secretory phase of the menstrual cycle."),
    ("cohort", "Matched lesion and eutopic tissues from five women ( n = 10) were selected based on the histological presence of endometrial gland-like structures in lesions confirmed by trichrome staining ( Figure 1 )."),
    ("cohort", "Duplicate ROI were collected for each tissue and stroma, epithelium, and macrophages were segmented from each for a total of 20 ROI and 60 segments."),
    ("QC", "Each AOI, or segment, was assessed for sequencing and tissue quality using the following parameters: minSegmentReads = 1000, percentTrimmed = 80, percentStitched = 80, percentAligned = 75, percentSaturation = 40, minNegativeCount = 1, maxNTCCount = 9000, minNuclei = 20, minArea = 1000."),
    ("QC", "The limit of quantification (LOQ) was determined per segment based on the distribution of negative control probes and set at two geometric standard deviations above the geometric mean with a minimum value of two."),
    ("QC", "Segments with a gene detection rate less than 10% were filtered before removing genes detected in less than 10% of segments."),
    ("exclusions", "Based on the limit of quantification, 10 segments were removed with a gene detection rate of lower than 10% (Figure 2A)."),
    ("exclusions", "Read counts were normalized for the remaining 50 segments using the quartile 3 (Q3) method."),
    ("exclusions", "Next, genes detected in less than 10% of segments were removed leaving 7,945 genes (Figure 2C)."),
    ("size", "The segment areas were similar within cell types, with the order of decreasing area being stroma, epithelium, and macrophage segments ( Figure S2 )."),
    ("statistics", "A linear model was fit for each gene with lmFit before an empirical Bayes test was completed using patient as a covariate."),
    ("macrophages", "Differential expression analysis found 148 DEG with 35 increased and 113 decreased in the lesion macrophages (Figure 5B)."),
    ("macrophages", "The seven increased terms were associated with inflammation and included TNFα signaling via NF-κB, inflammatory response, allograft rejection, and IL2 STAT5 signaling."),
    ("macrophages", "Neither macrophage number nor proximity to the epithelium was altered in lesions compared to eutopic endometrium ( Figure S5 )."),
    ("macrophages", "Particularly striking was a 3.70-fold increase in epithelium-to-macrophage signaling in lesions compared to eutopic endometrium."),
    ("macrophages", "The differences in macrophage gene expression are likely attributable to the presence of peritoneal and monocyte-derived macrophages in lesions, as opposed to the tissue-resident macrophages found in the eutopic endometrium."),
    ("macrophages", "We propose that the superficial endometriotic lesion epithelium orchestrates inflammatory signaling and promotes a pro-repair phenotype in macrophages, providing a new role for complement 3 in lesion pathobiology."),
    ("macrophages", "This provides a mechanism by which C3 activation from the superficial peritoneal endometriotic lesion epithelium promotes the pro-lesion macrophage phenotype described as pro-repair, tumor-associated, or M2 which contributes to tissue remodeling including neovascularization and fibrosis."),
    ("patient effect", "PC analysis further indicated that patient-specific factors, rather than tissue type, primarily drive gene expression differences."),
    ("limitations", "The absence of healthy control endometrium and the unknown duration of symptom onset are notable considerations, particularly for understanding early disease initiation."),
    ("limitations", "Limited clinical information, including hormonal therapy details, may further influence the interpretation of gene expression profiles."),
    ("data", "This paper does not report original code."),
]


def norm(t):
    for a, b in (("\u2009", " "), ("\xa0", " "), ("\u2212", "-"), ("\u2013", "-"), ("\u2019", "'")):
        t = t.replace(a, b)
    t = re.sub(r"\s+([,.;:)\]])", r"\1", " ".join(t.split()))
    return re.sub(r"([(\[])\s+", r"\1", t)


def facts():
    x = L._get(L.EUTILS + "efetch.fcgi?" + urllib.parse.urlencode({"db": "pmc", "id": "11810701"}))
    u = jats_units(x)
    text = norm(" ".join(a["text"] for a in u))
    rows = [{"topic": t, "statement": q, "found_verbatim": norm(q) in text} for t, q in FACTS]
    pd.DataFrame(rows).to_csv("results/tables/revision/burns2025_extracted_facts.csv", index=False)
    # how often analyses relevant to our increment are mentioned anywhere in the article body
    # (sections other than the reference list; case-sensitive whole-word matches)
    body = norm(" ".join(a["text"] for a in u if not a.get("section", "").lower().startswith("ref")))
    terms = {"CD163": r"\bCD163\b", "MRC1": r"\bMRC1\b", "CD206": r"\bCD206\b", "M2": r"\bM2\b",
             "purity": r"\bpurity\b", "deconvolution": r"\bdeconvol", "random gene set": r"\brandom gene",
             "Wilcoxon": r"\bWilcoxon\b", "pseudobulk": r"\bpseudo-?bulk\b"}
    pd.DataFrame([{"term": k, "regex": v, "n_mentions_in_body": len(re.findall(v, body))} for k, v in terms.items()]) \
        .to_csv("results/tables/revision/burns2025_term_counts.csv", index=False)
    return rows


def fig2a():
    path = os.path.join(L.SCRATCH, "fulltext", "burns2025_gr2.jpg")
    if not os.path.exists(path):
        html = L._get("https://pmc.ncbi.nlm.nih.gov/articles/PMC11810701/")
        url = re.search(r"https://cdn\.ncbi\.nlm\.nih\.gov/pmc/blobs/[^\"']+/gr2\.jpg", html).group(0)
        urllib.request.urlretrieve(url, path)
    a = np.array(Image.open(path).convert("RGB")).astype(int)

    def cls(p):
        r, g, b = p
        if abs(r - 70) < 30 and abs(g - 25) < 30 and abs(b - 80) < 30:
            return "Epithelium"
        if abs(r - 31) < 25 and abs(g - 141) < 30 and abs(b - 140) < 30:
            return "Macrophages"
        if r > 180 and g > 160 and b < 80:
            return "Stroma"
        return None
    # x positions of the four bars in panel A and their printed totals (bar labels in the figure)
    bars = [("1-5%", 79, 6), ("5-10%", 119, 4), ("10-15%", 159, 19), (">15%", 233, 31)]
    rows = []
    for label, x, total in bars:
        col = [cls(a[y, x]) for y in range(20, 212)]
        runs = {}
        for c in col:
            if c:
                runs[c] = runs.get(c, 0) + 1
        px = sum(runs.values())
        for seg, n in runs.items():
            rows.append({"detection_rate_bin": label, "printed_bar_total": total, "segment_type": seg, "pixels": n,
                         "segments_estimated": round(n / px * total, 2), "segments_rounded": int(round(n / px * total))})
    df = pd.DataFrame(rows)
    df["removed_by_authors"] = df.detection_rate_bin.isin(["1-5%", "5-10%"])
    df.to_csv("results/tables/revision/burns2025_fig2A_segment_types.csv", index=False)
    return df


HE2026 = [
    ("scope", "We performed an integrative analysis of published single-cell RNA sequencing (n = 81,676 cells) from control endometrium (Ctrl), eutopic endometrium (EuE), peritoneal endometriosis (EcP), and ovarian endometriosis (EcO), and spatial transcriptomic (n = 60 segments) data from Ecp and match EuE."),
    ("QC", "All 60 spatial segments passed the quality control (gene detection rate > 30%)."),
    ("unit", "For spatial transcriptomic analyses, all 60 quality-controlled segments from three slides (Slide_1:24 segments, Slide_3:24 segments, and Slide_4:12 segments) were included, comprising 30 EcP segments and 30 EuE segments."),
    ("unit", "Gene-gene correlations were calculated using Spearman’s method on log-normalized expression values across all spatial segments."),
]


def he2026():
    """He et al. 2026 (BMC Womens Health; PMID 42010552), a second published reanalysis of GSE263897.
    Statements are verified against the article text saved by lit_06 (survey full texts)."""
    import json
    from lit_07_survey_extract import quote_found, SCR
    units = json.load(open(os.path.join(SCR, "42010552.json")))
    rows = [{"topic": t, "statement": q, "found_verbatim": bool(quote_found(q, units))} for t, q in HE2026]
    pd.DataFrame(rows).to_csv("results/tables/revision/he2026_geomx_statements.csv", index=False)
    return rows


if __name__ == "__main__":
    h = he2026()
    print(sum(x["found_verbatim"] for x in h), "/", len(h), "He 2026 statements verified")
    r = facts()
    print(sum(x["found_verbatim"] for x in r), "/", len(r), "statements verified")
    d = fig2a()
    print(d.to_string(index=False))
    print(d.groupby(["removed_by_authors", "segment_type"]).segments_rounded.sum().to_string())
