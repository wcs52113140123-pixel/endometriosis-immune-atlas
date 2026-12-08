"""Step 4d of the literature track: per-donor clinical metadata from the primary publications.

Builds data/interim/donor_clinical_revision.csv: one row per donor, keyed to donor_id in
data/interim/donor_metadata_revision.csv (and, for the GeoMx cohort, data/interim/donor_metadata_geomx.csv).
Every value is copied from a named source table or sentence; fields that the source does not report
are left blank. Group-level statements (e.g. "All women were in their follicular phase") are copied
to each donor of that group and marked as group-level in `notes`. Nothing is inferred.

Sources (downloaded into <SCRATCH>/source_papers/supp if missing):
  GSE179640  Tan et al. 2022 Nat Cell Biol 24:1306, Supplementary Tables 1-2 (MOESM2, static-content.springer.com);
             donor <-> PID map from the GEO sample file names (e.g. GSM6102537_E01_EuE_...h5).
  GSE213216  Fonseca et al. 2023 Nat Genet 55:255, Supplementary Tables 1-2 (MOESM4); GEO 'patient id' = paper
             patient number (anatomic sites agree sample by sample).
  GSE214411  GEO sample characteristics (disease, cycle phase, age) and HECA (Marečková et al. 2024 Nat Genet
             56:1925) Supplementary Table 1, which quotes age and r-AFS score from Huang et al. 2023 Table S1
             (the Huang full text and its Table S1 were not accessible; see report).
  GSE247695  Sarsenova et al. 2024 Commun Biol 7:1026, Methods (group-level statements only).
  GSE266265  Duempelmann et al. 2026 Nat Commun 17, Supplementary Data 1 (MOESM3).
  GSE203191  Shih et al. 2022 BMC Med 20:315, Methods/Table 1 (group level) and the authors' per-cell GEO table
             (results/tables/revision/gse203191_subject_labels.csv, built by lit_08).
  GSE263897  Burns et al. 2025 iScience 28:111790, Table 1 and Methods (GeoMx cohort; added for the spatial track).

Run from the repository root (after lit_02, lit_03/downloads and lit_08):
    python scripts/revision/lit_09_build_donor_clinical.py
Writes:
    data/interim/donor_clinical_revision.csv
    results/tables/revision/donor_clinical_status_discrepancies.csv
    results/tables/revision/donor_clinical_quote_check.csv   (every quoted sentence, verified verbatim in its source)
"""
import json
import os
import re
import sys
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import litlib as L  # noqa: E402

SP = os.path.join(L.SCRATCH, "source_papers")
SUPP = os.path.join(SP, "supp")
SPRINGER = "https://static-content.springer.com/esm/art%3A{doi}/MediaObjects/{name}"
DOWNLOADS = {
    "41556_2022_961_MOESM2_ESM.xlsx": "10.1038%2Fs41556-022-00961-5",
    "41588_2022_1254_MOESM4_ESM.xlsx": "10.1038%2Fs41588-022-01254-1",
    "41467_2026_73020_MOESM3_ESM.xlsx": "10.1038%2Fs41467-026-73020-4",
    "41588_2024_1873_MOESM3_ESM.xlsx": "10.1038%2Fs41588-024-01873-w",
}
REVISION = "data/interim/donor_metadata_revision.csv"
GEOMX = "data/interim/donor_metadata_geomx.csv"


def ensure_downloads():
    os.makedirs(SUPP, exist_ok=True)
    for name, doi in DOWNLOADS.items():
        p = os.path.join(SUPP, name)
        if not os.path.exists(p):
            urllib.request.urlretrieve(SPRINGER.format(doi=doi, name=name), p)


def pmc_units(pmcid):
    """Full-text units of a PMC article (NCBI efetch, cached)."""
    sys.path.insert(0, os.path.dirname(__file__))
    from lit_06_survey_fulltext import jats_units
    x = L._get(L.EUTILS + "efetch.fcgi?" + urllib.parse.urlencode({"db": "pmc", "id": pmcid.replace("PMC", "")}))
    return jats_units(x), x


def s(v):
    if v is None:
        return ""
    if isinstance(v, float) and pd.isna(v):
        return ""
    return str(v).strip()


# --------------------------------------------------------------------------------------------- GSE179640
def tan_rows(rev):
    t1 = pd.read_excel(os.path.join(SUPP, "41556_2022_961_MOESM2_ESM.xlsx"), sheet_name="Supplementary Table 1",
                       header=1, keep_default_na=False)
    t1 = t1[t1.PID.astype(str).str.match(r"^[EC]\d\d$")].set_index("PID")
    t2 = pd.read_excel(os.path.join(SUPP, "41556_2022_961_MOESM2_ESM.xlsx"), sheet_name="Supplementary Table 2",
                       header=1, keep_default_na=False)
    t2.columns = ["experiment", "PID", "oc", "tissues"]
    t2["experiment"] = t2.experiment.replace("", pd.NA).ffill()
    sc = t2[t2.experiment.str.strip() == "sc-RNAseq"].set_index("PID").tissues.to_dict()
    oc_yn = {}
    for _, x in t2.iterrows():  # 'Oral Contraceptive' Y/N as listed in Supp. Table 2 (same for every assay row)
        if s(x.PID) and s(x.oc):
            oc_yn.setdefault(s(x.PID), set()).add(s(x.oc))
    bulk = t2[t2.experiment.str.strip() == "bulkRNA-seq"].set_index("PID").tissues.to_dict()
    # PID from GEO file names
    soft = open(os.path.join(L.SCRATCH, "geo", "GSE179640_samples.soft")).read()
    gsm2pid = {}
    for blk in soft.split("^SAMPLE = ")[1:]:
        gsm = blk.split("\n", 1)[0].strip()
        m = re.search(r"_((?:E|C)\d\d)_", blk)
        if m:
            gsm2pid[gsm] = m.group(1)
    g = rev[rev.dataset == "GSE179640"].copy()
    g["pid"] = g.gsm.map(gsm2pid)
    out = []
    code = {"EuE": "eutopic endometrium", "EcP": "peritoneal lesion", "EcPA": "lesion-adjacent peritoneum",
            "EcO": "ovarian lesion (endometrioma)", "Ctrl": "control endometrium"}
    for donor, gg in g.dropna(subset=["donor_id"]).groupby("donor_id"):
        pids = sorted(gg.pid.dropna().unique())
        assert len(pids) == 1, (donor, pids)
        pid = pids[0]
        # consistency of numbering: Patient N <-> E0N / C0N
        n = int(re.search(r"_P(\d+)$", donor).group(1))
        assert pid[1:] == f"{n:02d}", (donor, pid)
        r = t1.loc[pid]
        tissues_sc = s(sc.get(pid, ""))
        out.append({
            "dataset": "GSE179640", "donor_id": donor, "publication_donor_label": pid,
            "gsms": ";".join(sorted(gg.gsm)),
            "donor_status_publication": "endometriosis" if s(r["Cohort"]) == "endometriosis" else
            ("no endometriosis" if s(r["Cohort"]) == "control" else s(r["Cohort"])),
            "age": s(r["Age"]), "ethnicity_or_race": s(r["Ethnicity"]), "parity_or_pregnancy": "pregnancy: " + s(r["Pregnancy"]),
            "rasrm_stage": s(r["rASRM Stage"]) if s(r["Cohort"]) == "endometriosis" else "0 (control)",
            "severity_group_as_reported": "",
            "lesion_types_profiled": "; ".join(code.get(x.strip().rstrip("*"), x.strip()) + ("*" if x.strip().endswith("*") else "")
                                                for x in tissues_sc.split(",") if x.strip()) if tissues_sc else "",
            "lesion_sites_as_reported": "",
            "cycle_phase_as_reported": s(r["Endometrium histology"]),
            "cycle_phase_source": "Supp. Table 1, 'Endometrium histology'",
            "hormonal_treatment_as_reported": (
                ("oral contraceptive: " + (s(r["Oral contraceptive treatment"]) if s(r["Oral contraceptive treatment"]) not in ("-", "") else "none listed ('-')"))
                + ("; Supp. Table 2 oral contraceptive status: " + "/".join(sorted(oc_yn[pid])) if pid in oc_yn else "")),
            "other_medication_as_reported": s(r["Other drug treatment"]).strip(" -"),
            "gynecologic_comorbidity_as_reported": "",
            "assays_in_source": ("scRNA-seq (" + tissues_sc + ")" if tissues_sc else "") +
                                (("; bulk RNA-seq (" + s(bulk.get(pid)) + ")") if pid in bulk else ""),
            "source": "Tan et al. 2022 Nat Cell Biol, Supplementary Tables 1-2; PID from GEO file names",
            "notes": "Supp. Table 2 codes: EuE eutopic, EcP ectopic peritoneal, EcPA adjacent peritoneum, EcO ectopic ovarian; "
                     "'*' on EcP for E09 is not explained in the table." if pid == "E09" else
                     "Supp. Table 2 codes: EuE eutopic, EcP ectopic peritoneal, EcPA adjacent peritoneum, EcO ectopic ovarian.",
        })
    return out


# --------------------------------------------------------------------------------------------- GSE213216
def fonseca_rows(rev):
    s1 = pd.read_excel(os.path.join(SUPP, "41588_2022_1254_MOESM4_ESM.xlsx"), sheet_name="S1", header=None,
                       keep_default_na=False).iloc[4:]
    s1.columns = ["patient", "endo_patient", "location", "type", "hemorrhage", "fibrosis", "stage", "pathology"]
    s1 = s1[(s1.astype(str).apply(lambda r: "".join(r), axis=1).str.strip() != "")]
    s1["patient"] = pd.to_numeric(s1.patient.replace("", pd.NA)).ffill().astype(int)
    s1["endo_patient"] = s1.endo_patient.replace("", pd.NA)
    s1["endo_patient"] = s1.groupby("patient").endo_patient.transform("first")
    s2 = pd.read_excel(os.path.join(SUPP, "41588_2022_1254_MOESM4_ESM.xlsx"), sheet_name="S2", header=1,
                       keep_default_na=False)
    s2 = s2[s2["Patient No."].astype(str).str.match(r"^\d+$")]
    s2["Patient No."] = s2["Patient No."].astype(int)
    s2 = s2.set_index("Patient No.")
    foot = {"1": "Vivelle dot last administered two days prior to surgery",
            "2": "Climara 0.05 mg/24hr transdermal patch & Prometrium 100mg capsule nightly",
            "3": "Nuvaring - etonogestrel-ethinyl estradiol 0.12-0.015mg/ 24hr",
            "4": "Aygestin (norethindrone acetate), taken before surgery to help control heavy bleeding",
            "5": "Patient on the Wiley protocol, using estrogen and testosterone creams and progesterone on days 14-28",
            "6": "Progesterone and estrogen pellets"}
    g = rev[rev.dataset == "GSE213216"]
    out = []
    for donor, gg in g.groupby("donor_id"):
        m = re.search(r"_pt(\d+)$", donor)
        if not m:  # BEME sorted libraries: GEO only
            out.append({"dataset": "GSE213216", "donor_id": donor, "publication_donor_label": donor.split("_", 1)[1],
                        "gsms": ";".join(sorted(gg.gsm)),
                        "donor_status_publication": "",
                        "cycle_phase_as_reported": s(gg.cycle_phase_reported.dropna().iloc[0]) if gg.cycle_phase_reported.notna().any() else "",
                        "cycle_phase_source": "GEO sample characteristics" if gg.cycle_phase_reported.notna().any() else "",
                        "source": "GEO only (sorted-cell library; not in Supplementary Tables 1-2)",
                        "notes": "Not listed in the paper's patient tables; the Methods describe Visium patients 'BEME346' and "
                                 "'BEME355', but the paper does not state that they are the donors of these GEO libraries."})
            continue
        p = int(m.group(1))
        r = s2.loc[p]
        rows = s1[s1.patient == p]
        stage = [x for x in rows.stage if s(x)]
        hu = s(r["Current Hormone Use†"])
        hu_txt = "no" if hu == "No" else (("yes: " + foot[hu[3:]]) if hu.startswith("Yes") and hu[3:] in foot else hu)
        lesion_rows = rows[~rows.type.isin(["Eutopic endometrium"])]
        out.append({
            "dataset": "GSE213216", "donor_id": donor, "publication_donor_label": f"Patient {p}",
            "gsms": ";".join(sorted(gg.gsm)),
            "donor_status_publication": "endometriosis" if s(r["Confirmed Endometriosis?"]) == "Yes" else "no endometriosis",
            "age": s(r["Age"]), "ethnicity_or_race": s(r["Race"]), "parity_or_pregnancy": s(r["Gravida/ Para"]),
            "rasrm_stage": stage[0] if stage else "",
            "severity_group_as_reported": "",
            "lesion_types_profiled": "; ".join(f"{s(x.type)} [{s(x.location)}; pathology: {s(x.pathology)}]" for _, x in lesion_rows.iterrows()),
            "lesion_sites_as_reported": "; ".join(sorted({s(x) for x in lesion_rows.location})),
            "cycle_phase_as_reported": s(r["Menstrual Cycle Phase%"]),
            "cycle_phase_source": "Supp. Table 2 (phase from days since LMP); days since LMP = " + s(r["Days Since LMP"]),
            "hormonal_treatment_as_reported": hu_txt,
            "other_medication_as_reported": "",
            "gynecologic_comorbidity_as_reported": s(r["Gynecologic Comorbidities"]),
            "prior_endometriosis_surgery": s(r["Prior Endometriosis Surgery?"]),
            "assays_in_source": "scRNA-seq",
            "source": "Fonseca et al. 2023 Nat Genet, Supplementary Tables 1-2",
            "notes": ("Pathology 'NA†' = suspicious at surgery but no endometriosis detected (Results)." if (rows.pathology == "NA†").any() else ""),
        })
    return out


# --------------------------------------------------------------------------------------------- GSE214411
def huang_rows(rev):
    ch = pd.read_csv("results/tables/revision/lit_geo_sample_characteristics.csv")
    ch = ch[ch.series == "GSE214411"]
    heca = pd.read_excel(os.path.join(SUPP, "41588_2024_1873_MOESM3_ESM.xlsx"), sheet_name="Table1_donors", header=2,
                         keep_default_na=False)
    heca = heca.rename(columns={heca.columns[0]: "donor"}).set_index("donor")
    g = rev[rev.dataset == "GSE214411"]
    out = []
    for _, r in g.iterrows():
        c = ch[ch.gsm == r.gsm]
        get = lambda k: next((v.split(":", 1)[1].strip() for v in c.value if v.lower().startswith(k + ":")), "")  # noqa: E731
        h = heca.loc[r.gsm] if r.gsm in heca.index else None
        dis = get("disease")
        out.append({
            "dataset": "GSE214411", "donor_id": r.donor_id, "publication_donor_label": r.title, "gsms": r.gsm,
            "donor_status_publication": "",
            "donor_status_geo": dis,
            "age": s(h["Agec"]) if h is not None else get("age"),
            "age_source": "HECA Supp. Table 1 (age taken from Huang et al. Table S1)" if h is not None else ("GEO" if get("age") else ""),
            "rasrm_stage": s(h["Endometriosis_stageh"]) if h is not None and s(h["Endometriosis_stageh"]) != "0" else
                           ("0 (control)" if h is not None else ""),
            "stage_source": "HECA Supp. Table 1 (stage number assigned by HECA from the r-AFS score in Huang et al. Table S1)" if h is not None else "",
            "cycle_phase_as_reported": get("cycle phase"),
            "cycle_phase_source": "GEO sample characteristics" if get("cycle phase") else "",
            "cycle_phase_HECA": s(h["Stagef"]) if h is not None else "",
            "hormonal_treatment_as_reported": ("none for >=3 months (HECA 'NA')" if h is not None and s(h["Hormonal treatmentg "]) == "NA" else
                                               (s(h["Hormonal treatmentg "]) if h is not None else "")),
            "assays_in_source": "scRNA-seq",
            "source": "GEO GSE214411 sample records; HECA (Marečková et al. 2024) Supplementary Table 1 for GSM6605431-40",
            "notes": ("N5-N7 were added to GEO on May 01 2023 without a disease field; not included in HECA. "
                      "The primary publication reports 'control (n = 7)'; see report question (a)." if r.title in ("N5", "N6", "N7") else
                      ("HECA phase differs from GEO phase." if h is not None and get("cycle phase") and
                       get("cycle phase").lower()[:5] not in s(h["Stagef"]).lower() else "")),
        })
    return out


# --------------------------------------------------------------------------------------------- GSE247695
def sarsenova_rows(rev):
    g = rev[rev.dataset == "GSE247695"]
    out = []
    for donor, gg in g.groupby("donor_id"):
        out.append({
            "dataset": "GSE247695", "donor_id": donor, "publication_donor_label": donor.split("_", 1)[1],
            "gsms": ";".join(sorted(gg.gsm)), "donor_status_publication": "endometriosis",
            "age": "", "rasrm_stage": "",
            "severity_group_as_reported": "",
            "lesion_types_profiled": "peritoneal lesion (paired with eutopic endometrium)",
            "cycle_phase_as_reported": "follicular (cycle days 7-11)",
            "cycle_phase_source": "Methods, group-level statement covering all four women",
            "hormonal_treatment_as_reported": "none for at least 3 months before laparoscopy",
            "assays_in_source": "scRNA-seq",
            "source": "Sarsenova et al. 2024 Commun Biol, Methods 'Patient selection and sample processing'",
            "notes": "Group level only: age 33 +/- 6.4 y, BMI 21 +/- 1.8; rASRM: three minimal-mild and one moderate-severe; "
                     "the paper does not say which donor is which.",
        })
    return out


# --------------------------------------------------------------------------------------------- GSE266265
def duempelmann_rows(rev):
    d = pd.read_excel(os.path.join(SUPP, "41467_2026_73020_MOESM3_ESM.xlsx"), keep_default_na=False)
    d = d.set_index(d["Patient sample ID"].astype(str))
    g = rev[rev.dataset == "GSE266265"]
    out = []
    for _, r in g.iterrows():
        sid = r.title.split("_", 1)[1]
        x = d.loc[sid]
        types = [lab for k, lab in (("Peritoneal", "peritoneal"), ("Endometrioma", "endometrioma"),
                                    ("Deep Infiltrating Endometriosis", "deep infiltrating")) if s(x[k]) == "True"]
        incons = (s(x["endometriosis status"]) == "non-ENDO" and len(types) > 0)
        na = [lab for k, lab in (("Peritoneal", "peritoneal"), ("Endometrioma", "endometrioma"),
                                 ("Deep Infiltrating Endometriosis", "deep infiltrating")) if s(x[k]) == "NA"]
        out.append({
            "dataset": "GSE266265", "donor_id": r.donor_id, "publication_donor_label": sid, "gsms": r.gsm,
            "donor_status_publication": "endometriosis" if s(x["endometriosis status"]) == "ENDO" else "no endometriosis",
            "age": s(x["Patient.age"]),
            "rasrm_stage": "",
            "severity_group_as_reported": s(x["endometriosis grade"]),
            "lesion_types_profiled": "",
            "lesion_types_at_surgery": "; ".join(types) + (("; not recorded: " + ", ".join(na)) if na else ""),
            "cycle_phase_as_reported": s(x["MenstrualCyclePhase"]),
            "cycle_phase_source": "Supp. Data 1 'MenstrualCyclePhase' (serum P4, cycle day, histology, transcriptome)",
            "cycle_day": s(x["Menstrual cycle day (Base 1)"]),
            "serum_progesterone_nmol_L": s(x["Progesterone in serum (nmol/L)"]),
            "pathologist_histology": s(x["pathologist HE evaluation"]),
            "hormonal_treatment_as_reported": "none (Hormonal treatment/IUD = False)" if s(x["Hormonal treatment/IUD"]) == "False" else s(x["Hormonal treatment/IUD"]),
            "gynecologic_comorbidity_as_reported": "adenomyosis" if s(x["Adenomyosis"]) == "True" else "",
            "minor_exclusion_flag": s(x["Minor exclusion criteria logical"]) + ((": " + s(x["Minor exclusion criteria detail"])) if s(x["Minor exclusion criteria detail"]) not in ("", "NA") else ""),
            "used_in_authors_DEG_analysis": s(x["DEG analysis (Figure 3a,b)"]),
            "assays_in_source": "scRNA-seq (endometrial biopsy)",
            "source": "Duempelmann et al. 2026 Nat Commun, Supplementary Data 1",
            "notes": ("SOURCE INCONSISTENCY: listed non-ENDO but with lesion flag(s) = True in Supp. Data 1; not resolved here. " if incons else "")
                     + "mild = rASRM I-II, severe = rASRM III-IV (Results); donors on exogenous hormones within 3 months excluded.",
        })
    return out


# --------------------------------------------------------------------------------------------- GSE203191
def shih_rows(rev):
    sub = pd.read_csv("results/tables/revision/gse203191_subject_labels.csv")
    out = []
    for _, r in sub.iterrows():
        status = {"Control": "control (self-reported, no laparoscopy)", "Diagnosed": "endometriosis (histologically confirmed)",
                  "Symptomatic": "symptomatic, undiagnosed"}.get(r.pheno, r.pheno)
        out.append({
            "dataset": "GSE203191", "donor_id": f"GSE203191_{r.subjectID}",
            "publication_donor_label": r.subjectID, "gsms": r.gsms,
            "donor_status_publication": status,
            "cycle_phase_as_reported": "menstrual (effluent collected on the heaviest-flow day, typically day 1 or 2)",
            "cycle_phase_source": "Methods, applies to all subjects",
            "hormonal_treatment_as_reported": "",
            "assays_in_source": f"scRNA-seq, multiplexed lanes ({r.preps}); {r.n_cells} cells after the authors' QC",
            "source": "Shih et al. 2022 BMC Med (Methods, Table 1); per-cell table GSE203191_Shih_endo_meta_frame.tsv.gz on GEO",
            "notes": "donor_id here is the Demuxlet subjectID; donor_metadata_revision.csv lists GSE203191 lanes (GSMs) as donors. "
                     "Diagnosis 'without rASRM staging'; one diagnosed subject used hormones (not identified in the paper).",
        })
    return out


# --------------------------------------------------------------------------------------------- GSE263897
def burns_rows():
    _, xml = pmc_units("PMC11810701")
    root = ET.fromstring(xml)
    rows = []
    for tw in root.iter("table-wrap"):
        lab = "".join(tw.find("label").itertext()) if tw.find("label") is not None else ""
        if " ".join(lab.replace("\xa0", " ").split()) != "Table 1":
            continue
        for tr in tw.iter("tr"):
            cells = []
            for td in tr:
                parts, buf = [], []
                for node in td.iter():
                    if node.tag == "break":
                        parts.append("".join(buf)); buf = []
                    if node.text and node.tag != "break":
                        buf.append(node.text)
                    if node.tail and node is not td:
                        buf.append(node.tail)
                parts.append("".join(buf))
                cells.append("; ".join(p.strip() for p in parts if p.strip()))
            rows.append(cells)
    hdr, body = rows[0], rows[1:]
    gx = pd.read_csv(GEOMX)
    out = []
    for cells in body:
        rec = dict(zip(hdr, cells))
        pid = rec["Patient"]
        gg = gx[gx.patient_id.astype(str) == pid]
        out.append({
            "dataset": "GSE263897", "donor_id": f"GSE263897_{pid}", "publication_donor_label": pid,
            "gsms": ";".join(sorted(gg.gsm)), "donor_status_publication": "endometriosis",
            "age": rec["Age"], "rasrm_stage": "",
            "lesion_types_profiled": "superficial peritoneal lesion (paired with eutopic endometrium)",
            "lesion_sites_as_reported": "post-operative diagnosis: " + rec["Diagnosis"],
            "cycle_phase_as_reported": "secretory",
            "cycle_phase_source": "Results/Methods: all tissues secretory phase; eutopic phase by Noyes criteria (pathologist)",
            "hormonal_treatment_as_reported": "",
            "gynecologic_comorbidity_as_reported": "indication(s) for surgery: " + rec["Indication(s)"],
            "assays_in_source": "GeoMx DSP WTA (FFPE)",
            "source": "Burns et al. 2025 iScience, Table 1",
            "notes": "Hormonal therapy not reported ('Limited clinical information, including hormonal therapy details').",
        })
    return out


# --------------------------------------------------------------------------------------------- quotes
QUOTES = [
    # (question/topic, source key, exact text)
    ("a", "huang_cei", "We profiled single-cell RNA transcriptomes of 138 057 endometrial cells from endometriosis patients ( n = 6) and control ( n = 7), respectively, using 10x Genomics platform."),
    ("a", "huang_cei", "We systematically revealed the eutopic endometrial single-cell transcriptome immune landscape in minimal/mild endometriosis and compared it with that of disease-free controls."),
    ("a", "geo_gse214411", "Single-cell RNA sequence of 138, 057 endometrial cells from 6 endometriosis patients (3 samples from proliferative phase and 3 samples from secretory phase) and 7 control (3 samples from proliferative phase and 4 samples from secretory phase)."),
    ("a", "geo_gse214411", "We profiled the transcriptomes of 128, 243 endometrial cells from 6 infertile minimal/mild endometriosis patients and 4 controls."),
    ("a", "sarsenova", "including EuE from women with endometriosis (N = 3) and EuE from women without endometriosis (controls, N = 3) in the proliferative phase of menstrual cycle"),
    ("b", "shih", "Five subjects were pooled together into a single 10X lane with at least one of each phenotype per run with a total of 8 runs for ME-tissue and 3 runs of whole ME."),
    ("b", "shih", "Individuals were demultiplexed via Demuxlet [19] using genotypes taken from SNPs on the Illumina GSAv3 genotyping array, run on DNA prepared from neutrophils isolated from ME."),
    ("b", "shih", "Control subjects living in North America who self-reported no gynecologic history suggestive of a diagnosis of endometriosis (and the absence of polycystic ovarian syndrome, and pelvic inflammatory disease) were recruited mainly via social media and enrolled as “controls” (N = 9)."),
    ("b", "shih", "Women with histologically confirmed endometriosis (determined following excision laparoscopic surgery and documented in a pathology report without revised American Society for Reproductive Medicine (rASRM) staging/classification) were enrolled as “endometriosis” subjects (N = 11)."),
    ("c", "duempelmann", "Samples from different menstrual cycle phases were included, as were mild (rASRM stages I-II, mild-ENDO) and severe (rASRM stages III-IV, severe-ENDO) endometriosis cases (Fig. 1b)."),
    ("c", "duempelmann", "Any donors taking exogenous hormones within 3 months before surgery were excluded"),
    ("control_def", "tan", "visual inspection of absence of endometriosis (via laparoscopy with expert surgical evaluation of endometriosis absence)"),
    ("control_def", "tan", "The majority of the patients (in both control and endometriosis cohorts) were treated with similar hormonal treatments at the time of sample collection, and as detailed in Supplementary Table 1."),
    ("control_def", "fonseca", "From a cohort of 17 patients with endometriosis and 4 patients without endometriosis, 54 specimens were collected"),
    ("control_def", "fonseca", "10 eutopic endometrium samples (7 from patients with endometriosis and 3 from patients without endometriosis) and 4 uninvolved ovary tissues (2 from patients with endometriosis and 2 from controls)"),
    ("control_def", "fonseca", "Four of 32 peritoneal specimens were suspicious for endometriosis during surgery but had no endometriosis detected (patient 8: anterior cul-de-sac and rectal serosa; patient 10: bladder and left uterosacral ligament)"),
    ("control_def", "duempelmann", "Donors without endometriosis but with adenomyosis were excluded."),
    ("control_def", "duempelmann", "During laparoscopy, each donor’s pelvic cavity was visually inspected for endometriotic lesions."),
    ("control_def", "sarsenova", "All women were in their follicular phase of the menstrual cycle (days 7–11), 33 ± 6.4 years old (mean ± standard deviation), with normal body mass index of 21 ± 1.8 kg/m2 and had not received any hormonal treatments for at least 3 months prior to the time of laparoscopy."),
    ("control_def", "sarsenova", "According to the revised American Society for Reproductive Medicine classification system71, three women had minimal-mild endometriosis and one woman had moderate-severe endometriosis."),
    ("burns", "burns", "Based on the limit of quantification, 10 segments were removed with a gene detection rate of lower than 10%"),
    ("burns", "burns", "Neither macrophage number nor proximity to the epithelium was altered in lesions compared to eutopic endometrium"),
    ("burns", "burns", "Limited clinical information, including hormonal therapy details, may further influence the interpretation of gene expression profiles."),
]


def norm(t):
    t = t.replace("\u2009", " ").replace("\xa0", " ")
    return " ".join(t.split())


def source_texts():
    txt = {}
    for key, pmc in (("tan", "PMC9901845"), ("fonseca", "PMC10950360"), ("sarsenova", "PMC11339455"),
                     ("duempelmann", "PMC13385355"), ("shih", "PMC9476391"), ("burns", "PMC11810701")):
        u, _ = pmc_units(pmc)
        txt[key] = norm(" ".join(a["text"] for a in u))
    hp = os.path.join(SP, "fulltext_tool", "huang2023_cei.txt")
    txt["huang_cei"] = norm(open(hp).read()) if os.path.exists(hp) else ""
    soft = open(os.path.join(L.SCRATCH, "geo", "GSE214411_series.soft")).read()
    txt["geo_gse214411"] = norm(soft)
    return txt


def main():
    ensure_downloads()
    rev = pd.read_csv(REVISION)
    rows = (tan_rows(rev) + fonseca_rows(rev) + huang_rows(rev) + sarsenova_rows(rev) + duempelmann_rows(rev)
            + shih_rows(rev) + burns_rows())
    df = pd.DataFrame(rows).fillna("")
    # attach the GEO-derived status from the revision table and flag disagreements
    st = rev.dropna(subset=["donor_id"]).groupby("donor_id").donor_status.first()
    df["donor_status_in_donor_metadata_revision"] = df.donor_id.map(st).fillna("(donor_id not in donor_metadata_revision.csv)")
    def flag(r):
        pub, geo = r.donor_status_publication, r.donor_status_in_donor_metadata_revision
        if not pub or geo.startswith("("):
            return ""
        pub_e = pub.startswith("endometriosis")
        geo_e = geo == "endometriosis"
        return "" if pub_e == geo_e else "DISAGREES"
    df["status_flag"] = df.apply(flag, axis=1)
    first = ["dataset", "donor_id", "publication_donor_label", "gsms", "donor_status_in_donor_metadata_revision",
             "donor_status_publication", "donor_status_geo", "status_flag", "age", "age_source", "ethnicity_or_race",
             "parity_or_pregnancy", "rasrm_stage", "stage_source", "severity_group_as_reported", "lesion_types_profiled",
             "lesion_types_at_surgery", "lesion_sites_as_reported", "cycle_phase_as_reported", "cycle_phase_source",
             "cycle_phase_HECA", "cycle_day", "serum_progesterone_nmol_L", "pathologist_histology",
             "hormonal_treatment_as_reported", "other_medication_as_reported", "gynecologic_comorbidity_as_reported",
             "prior_endometriosis_surgery", "minor_exclusion_flag", "used_in_authors_DEG_analysis", "assays_in_source",
             "source", "notes"]
    for c in first:
        if c not in df:
            df[c] = ""
    df = df[first + [c for c in df.columns if c not in first]]
    df.to_csv("data/interim/donor_clinical_revision.csv", index=False)
    df[df.status_flag == "DISAGREES"].to_csv("results/tables/revision/donor_clinical_status_discrepancies.csv", index=False)
    # verify quotes
    txt = source_texts()
    qc = []
    for q, key, text in QUOTES:
        found = norm(text) in txt.get(key, "")
        qc.append({"question": q, "source": key, "quote": text, "found_verbatim": found})
    pd.DataFrame(qc).to_csv("results/tables/revision/donor_clinical_quote_check.csv", index=False)
    print(df.groupby("dataset").size().to_string())
    print("status disagreements:", (df.status_flag == "DISAGREES").sum())
    print("quotes verified:", sum(x["found_verbatim"] for x in qc), "/", len(qc))
    for x in qc:
        if not x["found_verbatim"]:
            print("NOT FOUND:", x["source"], x["quote"][:90])


if __name__ == "__main__":
    main()
