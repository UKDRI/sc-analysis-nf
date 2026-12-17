#!/usr/bin/env python3
"""Pseudobulk profiles: the raw counts summed per sample within each combination of the group columns.

decoupler's pseudobulk (dc.pp.pseudobulk, mode 'sum', on layers['counts']) is called with one
grouping key, the group columns joined with '___'. A profile's name is '<sample>___<joined label>'.
decoupler keeps the obs columns that are constant within a profile and adds psbulk_cells and
psbulk_counts. It returns every obs column as categorical; the columns that were numeric in the input
get their dtype back, so that a numeric blocking column stays a continuous covariate in DESeq2. The
sample ids are used as text, so numeric ones (e.g. integer donor ids) work too.

Only obs, var and layers['counts'] are read, not X or the other layers. Counts that are not integers
(e.g. decontX-corrected counts) are summed as they are, with a warning: decoupler refuses them for
mode 'sum' unless its input checks are skipped, and the DESeq2 step rounds the sums.
"""

import os
import platform
import sys

os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"
os.environ["MPLCONFIGDIR"] = "./tmp/matplotlib"
os.environ["XDG_CACHE_HOME"] = "./tmp/matplotlib/cache"

import anndata as ad
import decoupler as dc
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
import yaml
from anndata.io import read_elem

h5ad = "${h5ad}"
prefix = "${prefix}"
sample_col = "${sample_col}"
group_cols = [column.strip() for column in "${group_cols}".split(",") if column.strip()]

# obs column of the joined grouping key, and the separator of its parts and of the profile names
pb_col = "pseudobulk_label"
separator = "___"

with h5py.File(h5ad, "r") as f:
    if "layers" not in f or "counts" not in f["layers"]:
        raise ValueError(f"{h5ad} has no layers['counts']; the pseudobulk profiles are sums of the raw counts")
    obs = read_elem(f["obs"])
    var = read_elem(f["var"])
    counts = read_elem(f["layers"]["counts"])

missing = [column for column in [sample_col] + group_cols if column not in obs.columns]
if missing:
    raise ValueError(f"Missing required obs columns: {missing}")

adata = ad.AnnData(obs=obs, var=var, layers={"counts": counts})
# The sample ids as text (missing ones stay missing): decoupler joins them into the profile names
adata.obs[sample_col] = adata.obs[sample_col].astype(str).where(adata.obs[sample_col].notna())
adata.obs[pb_col] = adata.obs[group_cols].astype(str).agg(separator.join, axis=1)

# decoupler checks (for mode 'sum') that the counts are non-negative integers; non-integer counts are
# accepted with a warning, negative ones are an error
values = counts.data if sp.issparse(counts) else np.asarray(counts)
if (values < 0).any():
    raise ValueError(f"layers['counts'] of {h5ad} holds negative values; it must hold the raw counts")
integer_counts = bool(np.all(np.mod(values, 1) == 0))
if not integer_counts:
    print(
        f"WARNING: DECOUPLER_PSEUDOBULK: layers['counts'] of {h5ad} holds non-integer values (e.g. "
        "decontX-corrected counts); they are summed as they are, and the DESeq2 step rounds the sums",
        file=sys.stderr,
    )

pseudobulk_adata = dc.pp.pseudobulk(
    adata,
    sample_col=sample_col,
    groups_col=pb_col,
    layer="counts",
    mode="sum",
    skip_checks=not integer_counts,
)

# Profile names: sample and joined label
pseudobulk_adata.obs_names = (
    pseudobulk_adata.obs[sample_col].astype(str) + separator + pseudobulk_adata.obs[pb_col].astype(str)
)

# The numeric obs columns of the input get their dtype back (bool columns stay categorical, the sample
# column stays text)
for column in pseudobulk_adata.obs.columns.intersection(obs.columns).drop(sample_col, errors="ignore"):
    dtype = obs[column].dtype
    if pd.api.types.is_numeric_dtype(dtype) and not pd.api.types.is_bool_dtype(dtype):
        pseudobulk_adata.obs[column] = pseudobulk_adata.obs[column].astype(dtype)

print(f"{pseudobulk_adata.n_obs} pseudobulk profiles x {pseudobulk_adata.n_vars} genes, from {adata.n_obs} cells")

pseudobulk_adata.write_h5ad(f"{prefix}.h5ad")

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "anndata": ad.__version__,
        "decoupler": dc.__version__,
        "h5py": h5py.__version__,
        "pandas": pd.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
