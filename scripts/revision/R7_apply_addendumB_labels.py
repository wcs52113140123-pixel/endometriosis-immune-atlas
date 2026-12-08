#!/usr/bin/env python
"""Carry the Addendum B label corrections into the donor-level tables.

    python scripts/revision/R7_apply_addendumB_labels.py

Fonseca et al. 2023 (Supplementary Tables 1-2) list GSE213216 patients 3, 6, 12 and 15 as women
without endometriosis; the GEO-derived sample list had labelled them as cases. None of them enters any
test (the plan admits no GSE213216 control), so no result changes, but the tables published with the
paper must not call their endometrium 'eutopic'. GSE214411 N5-N7 ('control_endometrium_unconfirmed')
are controls in the primary analysis (Addendum B.1); their label is left as is so the distinction stays
visible.
"""
import pandas as pd

IDS = ["GSE213216_pt3", "GSE213216_pt6", "GSE213216_pt12", "GSE213216_pt15"]
STATUS = "no endometriosis (Fonseca et al. 2023, Supplementary Tables 1-2)"
for path in ["results/tables/revision/donor_tissue_state_counts.csv",
             "results/tables/revision/per_donor_composition.csv"]:
    d = pd.read_csv(path)
    hit = d.donor_id.isin(IDS)
    if "donor_status" in d:
        d.loc[hit, "donor_status"] = STATUS
    eut = hit & (d.tissue_class == "eutopic")
    d.loc[eut, "tissue_class"] = "control_endometrium_not_in_P1"
    for col in [c for c in d.columns if c.startswith("set_")]:
        assert not d.loc[hit, col].astype(bool).any(), (path, col)
    d.to_csv(path, index=False)
    print(f"{path}: {int(hit.sum())} rows relabelled ({int(eut.sum())} eutopic -> control_endometrium_not_in_P1)")
