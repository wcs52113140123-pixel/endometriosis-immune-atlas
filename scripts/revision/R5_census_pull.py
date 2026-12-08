#!/usr/bin/env python
"""R5_census_pull.py - rebuild donor x cell-type counts from the CZ CELLxGENE Census,
pinned to release 2025-11-08 (cell metadata only; no expression is read).

Revision analysis plan (docs/ANALYSIS_PLAN_revision.md) section 6, items B3 and B4.

This reproduces archived cell `obs_read_2101` of the original interactive session
(docs/revision/archived_pipeline_code.json) with two declared changes:

1. `census_version` is pinned to "2025-11-08" instead of the alias "stable". The alias resolved
   to 2025-11-08 when the original benchmark was run (the manuscript cites that release and
   158,982,719 human cells) and the Census release directory still maps "stable" to it.
2. One extra column, `is_primary_data`, is read so that cells duplicated across Census datasets
   can be quantified for B4 (donor and cell reuse). It is NOT used to build the settings or the
   reproduction counts, which use the original seven columns only.

The original call passed `tiledb_config=cfg` without recording `cfg`. Here the TileDB S3 client is
given the Census defaults plus the HTTPS proxy from the environment (if any). The configuration
affects transport only, not the data returned.

Run from the repository root (needs network access to census.cellxgene.cziscience.com and
cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com):

    python scripts/revision/R5_census_pull.py

If SCRATCH/cxg_obs_2025-11-08.parquet already exists with exactly the Census cell count, it is
reused instead of downloading the cell table again; the Census category (enumeration) order of
each column is always re-read from the Census and re-applied, because pandas orders categorical
group keys by category order and that order fixes the donor rows used by the permutations.

Outputs (SCRATCH = $EAOC_SCRATCH_ROOT/benchmark; files there are > 200 MB or bulky):
  SCRATCH/cxg_obs_2025-11-08.parquet          one row per cell, 8 columns (the 7 categorical key
                                              columns and the boolean is_primary_data)
  SCRATCH/cxg_category_order_2025-11-08.json  Census category order of the seven key columns
  SCRATCH/cxg_counts_2025-11-08.parquet       cells per dataset_id x tissue_general x assay x
                                              suspension_type x disease x donor_id x cell_type x
                                              is_primary_data (categorical dtypes and category
                                              order exactly as read from the Census)
  results/tables/revision/benchmark_census_datasets.csv   census_info/datasets table
  results/tables/revision/benchmark_census_pull_log.json  release, URI, counts, timings, versions
"""
import json
import os
import sys
import time
from urllib.parse import urlparse

import numpy as np
import pandas as pd

CENSUS_VERSION = "2025-11-08"
_SCRATCH_ROOT = os.environ.get("EAOC_SCRATCH_ROOT", os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "scratch"))  # large intermediates; see scripts/revision/README.md
SCRATCH = os.path.join(_SCRATCH_ROOT, "benchmark")
TAB = "results/tables/revision"
COLS = ["dataset_id", "donor_id", "disease", "tissue_general", "assay",
        "suspension_type", "cell_type"]                 # the original seven (obs_read_2101)
EXTRA = ["is_primary_data"]                              # B4 only
KEYS = ["dataset_id", "tissue_general", "assay", "suspension_type", "disease",
        "donor_id", "cell_type"]


def tiledb_cfg():
    cfg = {"py.init_buffer_bytes": 1 * 1024 ** 3, "soma.init_buffer_bytes": 1 * 1024 ** 3,
           "vfs.s3.no_sign_request": "true", "vfs.s3.region": "us-west-2"}
    proxy = os.environ.get("HTTPS_PROXY") or os.environ.get("https_proxy")
    if proxy:
        u = urlparse(proxy)
        cfg.update({"vfs.s3.proxy_host": u.hostname, "vfs.s3.proxy_port": str(u.port or 80),
                    "vfs.s3.proxy_scheme": u.scheme or "http"})
    return cfg


def main():
    import cellxgene_census
    import pyarrow as pa
    import pyarrow.parquet as pq
    import tiledbsoma

    os.makedirs(SCRATCH, exist_ok=True)
    os.makedirs(TAB, exist_ok=True)
    obs_path = f"{SCRATCH}/cxg_obs_{CENSUS_VERSION}.parquet"
    log = {"census_version_requested": CENSUS_VERSION,
           "cellxgene_census": cellxgene_census.__version__,
           "tiledbsoma": tiledbsoma.__version__, "pyarrow": pa.__version__,
           "pandas": pd.__version__, "numpy": np.__version__, "python": sys.version.split()[0]}
    vdir = cellxgene_census.get_census_version_directory()
    log["release_record"] = vdir[CENSUS_VERSION]
    log["stable_alias_resolves_to"] = vdir["stable"].get("release_build")
    t0 = time.time()
    with cellxgene_census.open_soma(census_version=CENSUS_VERSION,
                                    tiledb_config=tiledb_cfg()) as census:
        summ = census["census_info"]["summary"].read().concat().to_pandas()
        log["census_summary"] = dict(zip(summ.label, summ.value))
        dsets = census["census_info"]["datasets"].read().concat().to_pandas()
        hs_obs = census["census_data"]["homo_sapiens"].obs
        n_expected = int(hs_obs.count)
        # Category (enumeration) order exactly as the Census returns it; a parquet round trip
        # may reorder dictionaries, and pandas sorts categorical group keys by this order.
        head = hs_obs.read(coords=(slice(0, 9),), column_names=COLS).concat()
        cat_order = {c: [str(x) for x in head.column(c).chunk(0).dictionary.to_pylist()]
                     for c in COLS}
        reuse = (os.path.exists(obs_path)
                 and pq.ParquetFile(obs_path).metadata.num_rows == n_expected)
        if not reuse:
            tbl = hs_obs.read(column_names=COLS + EXTRA).concat()
    log["n_cells_expected"] = n_expected
    log["obs_reused_from_previous_run_of_this_script"] = bool(reuse)
    with open(f"{SCRATCH}/cxg_category_order_{CENSUS_VERSION}.json", "w") as fh:
        json.dump(cat_order, fh)
    log["category_order_is_lexicographic"] = {c: v == sorted(v) for c, v in cat_order.items()}

    if reuse:
        obs = pd.read_parquet(obs_path)
    else:
        # exactly as obs_read_2101: one pandas column per Arrow column (dictionary -> Categorical)
        obs = pd.DataFrame({c: tbl.column(c).to_pandas() for c in COLS + EXTRA})
        del tbl
        obs.to_parquet(obs_path, index=False)
    log["read_seconds"] = round(time.time() - t0, 1)
    print(f"obs ready: {len(obs)} cells in {log['read_seconds']} s (reused={reuse})", flush=True)
    for c in COLS:   # restore the Census category order (no-op if already identical)
        assert set(obs[c].cat.categories) <= set(cat_order[c]), c
        obs[c] = obs[c].cat.set_categories(cat_order[c])
    log["n_cells"] = int(len(obs))
    assert log["n_cells"] == n_expected
    log["n_datasets"] = int(obs.dataset_id.nunique())
    log["n_diseases"] = int(obs.disease.nunique())
    log["n_primary_cells"] = int(obs.is_primary_data.sum())
    log["dtypes"] = {c: str(obs[c].dtype) for c in obs.columns}

    t1 = time.time()
    cnt = (obs.groupby(KEYS + EXTRA, observed=True, sort=True).size()
              .rename("n").reset_index())
    log["count_rows"] = int(len(cnt))
    log["count_total_cells"] = int(cnt.n.sum())
    assert log["count_total_cells"] == log["n_cells"], "counts do not sum to the cell total"
    log["aggregate_seconds"] = round(time.time() - t1, 1)
    cnt.to_parquet(f"{SCRATCH}/cxg_counts_{CENSUS_VERSION}.parquet", index=False)

    keep = [c for c in ["dataset_id", "collection_id", "collection_name", "collection_doi",
                        "dataset_title", "dataset_version_id", "dataset_total_cell_count"]
            if c in dsets.columns]
    dsets[keep].to_csv(f"{TAB}/benchmark_census_datasets.csv", index=False)
    log["n_datasets_info"] = int(len(dsets))
    log["outputs"] = [f"{SCRATCH}/cxg_obs_{CENSUS_VERSION}.parquet",
                      f"{SCRATCH}/cxg_counts_{CENSUS_VERSION}.parquet",
                      f"{TAB}/benchmark_census_datasets.csv"]
    with open(f"{TAB}/benchmark_census_pull_log.json", "w") as fh:
        json.dump(log, fh, indent=1, default=str)
    print(json.dumps({k: log[k] for k in ["n_cells", "n_datasets", "n_diseases",
                                          "n_primary_cells", "count_rows"]}), flush=True)


if __name__ == "__main__":
    main()
