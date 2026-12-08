#!/usr/bin/env python
"""Forum replies, resubmission form fields and the upload plan, generated from the sources.

    python scripts/revision/build_forum_R1.py

The journal takes answers in its review forum, one tab per active reviewer; a closed reviewer's
answers go in the Editor tab. All three texts come from docs/revision/response_letter_R1.md, so the
letter and the replies cannot differ:
  forum_Editor_tab.txt     the letter to the editor and the answers to Reviewer 1
  forum_Reviewer2_tab.txt  the summary of changes, then Reviewer 2's comments and answers
  forum_Reviewer3_tab.txt  the same for Reviewer 3, including the minor comments
The letter answers the figure-file comment only in its opening; both reviewer tabs get that paragraph
in place of the pointer to the editor's letter, because both reviewers raised it.
resubmission_form_fields.txt copies title, running title, keywords, abstract and counts from
manuscript_R1.md; resubmission_upload_plan.csv lists the files in upload order with checksums.
"""
import hashlib
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
LETTER = ROOT / "docs" / "revision" / "response_letter_R1.md"
MS = ROOT / "manuscript_R1.md"
OUT = ROOT / "submission" / "R1"
WORD = re.compile(r"\b[\w'.-]+\b")


def plain(block):
    """Markdown lines of the letter -> plain text for a web form."""
    out, pending = [], False
    for line in block:
        m = re.match(r"^\*\*(R\d\.\d|Minor \d)\*\*\s*(\([^)]*\)\.?)?\s*\*(.+)\*\s*$", line)
        if m:
            out.append(f"{m.group(1)}. Reviewer's comment: \u201c{m.group(3).strip()}\u201d")
            pending = True
            continue
        m2 = re.match(r"^\*\*(Minor \d)\*\*\s*(.*)$", line)
        if m2:
            out.append(f"{m2.group(1)}. {m2.group(2)}")
            continue
        t = line
        if t.startswith("## "):
            t = t[3:].upper()
        elif t.startswith("# "):
            t = t[2:]
        t = re.sub(r"<sup>([^<]+)</sup>", r"^\1", t)
        t = re.sub(r"\*\*([^*]+)\*\*", r"\1", t)
        t = re.sub(r"(?<![\w*])\*([^*\n]+)\*(?![\w*])", r"\1", t)
        t = t.replace("`", "")
        if pending and t.strip():
            t = "Our response: " + t
            pending = False
        out.append(t)
    return re.sub(r"\n{3,}", "\n\n", "\n".join(out)).strip() + "\n"


def forum():
    lines = LETTER.read_text("utf-8").split("\n")
    i1, i2, i3 = (lines.index(f"## Reviewer {k}") for k in (1, 2, 3))
    opening = lines[:i1]
    while opening and opening[-1].strip() in ("", "---"):
        opening.pop()
    title_line = next(l for l in lines if l.startswith("**Revised title:**"))
    c0 = next(k for k, l in enumerate(lines) if l.startswith("1. **"))
    c1 = next(k for k in range(c0, len(lines)) if lines[k].startswith("The revised analyses changed"))
    shared = plain(lines[c0:c1 + 1])
    fig = plain([next(l for l in lines if l.startswith("On the figures:"))]).strip()
    head = f"Manuscript 2020897 \u2014 {plain([title_line]).strip()}\n\n"
    intro = "Summary of the main changes (the full letter to the editor is in the Editor tab):\n\n"
    editor = plain(opening) + "\n\n" + plain(lines[i1:i2])
    rev2 = head + intro + shared + "\n" + plain(lines[i2:i3])
    rev3 = head + intro + shared + "\n" + plain(lines[i3:])
    rev3 = rev3.replace("Minor 1. (figure files). Please see the letter to the editor.",
                        "Minor 1. (figure files). " + fig, 1)
    rev2 = rev2.replace("Please see the letter to the editor.", fig)
    assert "Please see the letter to the editor" not in rev2 + rev3
    tabs = {"forum_Editor_tab.txt": editor, "forum_Reviewer2_tab.txt": rev2, "forum_Reviewer3_tab.txt": rev3}
    lab = lambda s: re.findall(r"^(R\d\.\d|Minor \d)\. ", s, re.M)
    assert lab(editor) == [f"R1.{i}" for i in range(1, 10)], lab(editor)
    assert lab(rev2) == [f"R2.{i}" for i in range(1, 4)], lab(rev2)
    assert lab(rev3) == [f"R3.{i}" for i in range(1, 9)] + [f"Minor {i}" for i in range(1, 5)], lab(rev3)
    for name, txt in tabs.items():
        assert not re.search(r"\*\*|<sup>|`", txt), f"markup left in {name}"
        (OUT / name).write_text(txt, "utf-8")
    pd.DataFrame([
        ("Editor tab", "forum_Editor_tab.txt",
         "Letter to the editor and the answers to Reviewer 1 (Reviewer 1's tab is closed)", len(editor)),
        ("Reviewer 2 tab", "forum_Reviewer2_tab.txt",
         "Summary of changes, then comments 1-3 one by one; paste each answer under its comment", len(rev2)),
        ("Reviewer 3 tab", "forum_Reviewer3_tab.txt", "Summary of changes, then comments 1-8 and minor 1-4", len(rev3)),
    ], columns=["forum_tab", "file", "content", "characters"]).to_csv(OUT / "forum_reply_plan.csv", index=False)
    print("forum texts:", {k: len(v) for k, v in tabs.items()})


def section(md, name):
    a = md.index(f"## {name}")
    b = md.find("\n## ", a + 4)
    s = md[a:b if b > 0 else len(md)]
    return s[s.index("\n") + 1:].strip()


def form_fields():
    md = MS.read_text("utf-8")
    title = md.split("\n", 1)[0].lstrip("# ").strip()
    rt = re.search(r"\*\*Running title:\*\* (.+)", md).group(1).strip()
    ab_md = section(md, "Abstract")
    ab = re.sub(r"\s*\n\s*", " ", re.sub(r"\*\*([^*]+)\*\*", r"\1", ab_md))
    ab = re.sub(r" (Methods:|Results:|Conclusion:)", r"\n\n\1", ab).strip()
    wc = re.search(r"\*\*Word count \(main body\):\*\* ([\d,]+)", md).group(1)
    nfig = len(re.findall(r"^- \*\*Figure \d\.\*\*", md, re.M))
    ntab = len(re.findall(r"^\*\*Table \d\.\*\*", md, re.M))
    ack = re.sub(r"\s+", " ", section(md, "Acknowledgments"))
    ai = [s for s in re.split(r"(?<=\.)\s+(?=[A-Z])", ack) if re.search(r"^(?:A )?[Gg]enerative AI|^No data, result", s)]
    assert ai and not re.search(r"TO BE COMPLETED", " ".join(ai)), "AI statement missing from the Acknowledgments"
    txt = ("RESUBMISSION FORM FIELDS - manuscript 2020897 (revision 1)\n"
           "Copy each block into the matching field. Generated from manuscript_R1.md.\n"
           "The submission system still shows the first-submission title and keywords: replace both.\n\n"
           f"TITLE\n{title}\n\nRUNNING TITLE\n{rt}\n\nKEYWORDS\n{section(md, 'Keywords')}\n\n"
           f"ABSTRACT ({len(WORD.findall(ab_md))} words by the audit's count; journal maximum 350)\n{ab}\n\n"
           f"MAIN-BODY WORD COUNT\n{wc}\n\nFIGURES / TABLES\n{nfig} figures, {ntab} table\n\n"
           "GENERATIVE AI DECLARATION\nYes. Statement, as in the manuscript's Acknowledgments:\n" + " ".join(ai) + "\n")
    (OUT / "resubmission_form_fields.txt").write_text(txt, "utf-8")
    print("form fields written")


def upload_plan():
    rows = [
        ("1", "Manuscript - Word (clean)", "FrontImmunol_manuscript_R1.docx", "replaces the Word manuscript"),
        ("2", "Manuscript - PDF", "PDF exported by the authors from FrontImmunol_manuscript_R1.docx",
         "the journal requires the PDF to be replaced too; export it in Word (Save As PDF)"),
        ("3", "Revised manuscript with changes highlighted", "FrontImmunol_manuscript_R1_highlighted.docx",
         "revised text in yellow; text identical to the clean file"),
    ]
    rows += [(str(3 + i), f"Figure {i}", f"figures/Figure{i}.tif",
              "check the file against its legend before confirming") for i in range(1, 5)]
    rows += [("8", "Supplementary Material", "Supplementary_Material.docx",
              "plan, deviations, Supplementary Figures S1-S8 with legends"),
             ("9", "Supplementary Material", "Supplementary_Tables_S1_S10.xlsx", "one sheet per table, title in row 1"),
             ("10", "Response letter (if the system asks for a file)", "Response_to_reviewers_R1.docx",
              "same text as the three forum replies")]
    up = pd.DataFrame(rows, columns=["order", "upload_as", "file", "note"])
    sha = lambda f: hashlib.sha256((OUT / f).read_bytes()).hexdigest()[:12] if (OUT / f).is_file() else ""
    up["sha256_12"] = [sha(f) for f in up.file]
    up.to_csv(OUT / "resubmission_upload_plan.csv", index=False)
    print("upload plan:", int((up.sha256_12 != "").sum()), "files with checksums")


if __name__ == "__main__":
    forum()
    form_fields()
    upload_plan()
