#!/usr/bin/env python
"""Build the response letter as a Word file from docs/revision/response_letter_R1.md.

    python scripts/revision/build_letter_R1.py

Headings keep their level, reviewer comments stay italic and labels bold; the text is the
markdown source verbatim, so the Word file and the forum replies cannot drift apart.
"""
import re
import sys
from pathlib import Path

from docx import Document
from docx.shared import Pt

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from build_docx import _fill, _styles, clear_body  # noqa: E402

SRC = ROOT / "docs" / "revision" / "response_letter_R1.md"
OUT = ROOT / "submission" / "R1" / "Response_to_reviewers_R1.docx"


def main():
    doc = Document(str(ROOT / "submission" / "Frontiers_Template.docx"))
    clear_body(doc)
    S = _styles(doc)
    for line in SRC.read_text("utf-8").split("\n"):
        s = line.strip()
        if not s or s == "---":
            continue
        if s.startswith("# "):
            doc.add_paragraph(s[2:], style=S["title"])
        elif s.startswith("## "):
            doc.add_paragraph(s[3:], style=S["h1"])
        elif s.startswith("### "):
            doc.add_paragraph(s[4:], style=S["h2"])
        else:
            p = _fill(doc.add_paragraph(style=S["text"]), s, size=10.5)
            p.paragraph_format.space_after = Pt(6)
            if re.match(r"^(- |\d+\. )", s):
                p.paragraph_format.left_indent = Pt(14)
    doc.save(str(OUT))
    txt = "\n".join(p.text for p in Document(str(OUT)).paragraphs)
    assert not re.search(r"\*\*|<sup>|`", txt), "markdown left in the letter"
    print(f"{OUT.relative_to(ROOT)}: {len(txt.split()):,} words")


if __name__ == "__main__":
    main()
