#!/usr/bin/env python
"""Rebuild the whole revision package from its sources, in order, and audit it.

    python scripts/revision/package_R1.py

Every step is a script in this folder; a step that fails stops the run. The analysis itself
(scripts/revision/README.md, sections 1-6) is not re-run here: this packages its outputs.
"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PY = sys.executable
STEPS = [
    ("numbers quoted from the reviewers", [PY, "scripts/revision/R6_reviewer_numbers.py"]),
    ("references", [PY, "scripts/revision/build_refs_R1.py"]),
    ("manuscript text", [PY, "scripts/revision/assemble_R1.py"]),
    ("manuscript Word file", [PY, "-c",
        "import sys; sys.path.insert(0, 'scripts'); import build_docx; "
        "build_docx.build('manuscript_R1.md', 'submission/R1/FrontImmunol_manuscript_R1.docx', "
        "template='submission/Frontiers_Template.docx', drop_cover=True, line_spacing='single')"]),
    ("highlighted copy", [PY, "scripts/revision/highlight_R1.py"]),
    ("supplementary tables workbook", [PY, "scripts/revision/build_supp_tables_revision.py"]),
    ("renumbered tables and figures", [PY, "scripts/revision/renumber_supp_R1.py"]),
    ("Supplementary Material", [PY, "scripts/revision/build_supp_R1.py"]),
    ("response letter", [PY, "scripts/revision/build_letter_R1.py"]),
    ("forum replies, form fields, upload plan", [PY, "scripts/revision/build_forum_R1.py"]),
    ("audit", [PY, "scripts/revision/audit_R1.py"]),
    ("figures against legends, citations and upload copies", [PY, "scripts/revision/check_figures_R1.py"]),
    ("evidence for every answer in the letter", [PY, "scripts/revision/verify_letter_R1.py"]),
]


def main():
    for name, cmd in STEPS:
        print(f"== {name}", flush=True)
        r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
        tail = (r.stdout.strip().split("\n") or [""])[-1]
        print(f"   {tail[:160]}")
        if r.returncode != 0:
            print(r.stderr[-1500:])
            sys.exit(f"step failed: {name}")


if __name__ == "__main__":
    main()
