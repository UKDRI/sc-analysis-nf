#!/usr/bin/env python3
"""Pseudobulk profiles: the raw counts summed per sample within each combination of the group columns.

decoupler's pseudobulk (dc.pp.pseudobulk, mode 'sum', on layers['counts']) is called with one
grouping key, the group columns joined with the separator. A profile's name is
'<sample><separator><joined label>'. decoupler keeps the obs columns that are constant within a
profile and adds psbulk_cells and psbulk_counts; genes keep the input order. It returns every obs
column as categorical; the columns that were numeric in the input get their dtype back, so that a
numeric blocking column stays a continuous covariate in DESeq2. The sample ids are used as text, so
numeric ones (e.g. integer donor ids) work too.

The input is opened backed (read-only): anndata keeps X on disk (this step never reads it) but loads
layers, obsm, obsp and uns into memory. The obs columns added here change only the in-memory obs, not
the file.

The joined label must identify the combination of group values, and the profile name the sample and
label: a value that contains the separator, or starts or ends with part of it, can make two
combinations give the same text, which is an error (choose another separator). The same holds for
decoupler's internal profile names '<sample>_<label>'.

decoupler skips its own count checks for backed input, so they are done here on layers['counts']:
negative counts are an error. Counts that are not integers (e.g. decontX-corrected counts) are summed
as they are, with a warning, and the DESeq2 step rounds the sums. Float counts are summed in float64.
"""

import os
import platform
import sys

os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"
os.environ["MPLCONFIGDIR"] = "./tmp/matplotlib"
os.environ["XDG_CACHE_HOME"] = "./tmp/matplotlib/cache"

import anndata as ad
import decoupler as dc
import numpy as np
import pandas as pd
import scipy.sparse as sp
import yaml

h5ad = "${h5ad}"
prefix = "${prefix}"
sample_col = "${sample_col}"
group_cols = [column.strip() for column in "${group_cols}".split(",") if column.strip()]
# Separator of the group values in the joined label and of the sample and label in the profile names
separator = "${separator}"

# obs column of the joined grouping key
pb_col = "pseudobulk_label"

if not separator:
    raise ValueError("The separator of the group values in the pseudobulk labels is empty")

adata = ad.read_h5ad(h5ad, backed="r")
if "counts" not in adata.layers:
    raise ValueError(f"{h5ad} has no layers['counts']; the pseudobulk profiles are sums of the raw counts")

missing = [column for column in [sample_col] + group_cols if column not in adata.obs.columns]
if missing:
    raise ValueError(f"Missing required obs columns: {missing}")

# The input dtypes, before obs is changed, for the numeric columns restored below
obs_dtypes = adata.obs.dtypes.copy()

# The sample ids as text (missing ones stay missing): decoupler joins them into the profile names
adata.obs[sample_col] = adata.obs[sample_col].astype(str).where(adata.obs[sample_col].notna())
adata.obs[pb_col] = adata.obs[group_cols].astype(str).agg(separator.join, axis=1)

# Every combination of group values has its own label
combinations = adata.obs[group_cols + [pb_col]].astype(str).drop_duplicates()
clashes = combinations[combinations[pb_col].duplicated(keep=False)]
if not clashes.empty:
    examples = "; ".join(
        f"{label!r} from " + " and ".join(
            "(" + ", ".join(f"{column}={value!r}" for column, value in zip(group_cols, row)) + ")"
            for row in rows[group_cols].itertuples(index=False)
        )
        for label, rows in clashes.groupby(pb_col, sort=True)
    )
    raise ValueError(
        f"Different combinations of the group columns {', '.join(group_cols)} give the same pseudobulk label "
        f"when joined with the separator {separator!r} (a value contains it, or starts or ends with part of "
        f"it): {examples}. "
        "Choose another --diffgenes_group_sep"
    )

# Every profile has its own name. decoupler makes a profile for every sample and every label and names it
# '<sample>_<label>' internally (a clash there fails in decoupler with an unclear error); the result's
# profiles are named '<sample><separator><label>'
samples = pd.Series(adata.obs[sample_col].dropna().unique(), dtype=str)
labels = pd.Series(adata.obs[pb_col].unique(), dtype=str)
profiles = pd.MultiIndex.from_product([samples, labels], names=["sample", "label"]).to_frame(index=False)
name_schemes = [
    (separator, f"the same profile name when joined with the separator {separator!r}", "Choose another --diffgenes_group_sep"),
    ("_", "the same internal profile name in decoupler, which joins them with '_'", "Rename the samples or the group values"),
]
for joiner, clash, hint in name_schemes:
    named = profiles.assign(name=profiles["sample"] + joiner + profiles["label"])
    clashes = named[named["name"].duplicated(keep=False)]
    if not clashes.empty:
        examples = "; ".join(
            f"{name!r} from " + " and ".join(
                f"(sample {sample!r}, label {label!r})"
                for sample, label in rows[["sample", "label"]].itertuples(index=False)
            )
            for name, rows in clashes.groupby("name", sort=True)
        )
        raise ValueError(
            f"Different samples ({sample_col}) and pseudobulk labels give {clash} (a sample id contains it, or "
            "starts or ends with part of it): "
            f"{examples}. {hint}"
        )

# decoupler's own count checks (non-negative integers for mode 'sum') do not run for backed input, so
# they are done here: non-integer counts are accepted with a warning, negative ones are an error
counts = adata.layers["counts"]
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

# decoupler converts the counts to float64 only for in-memory input; for backed input it sums them in
# their own dtype, and float32 sums lose whole counts above 2**24
if counts.dtype.kind == "f" and counts.dtype.itemsize < 8:
    adata.layers["counts"] = counts.astype(np.float64, copy=False)

pseudobulk_adata = dc.pp.pseudobulk(
    adata,
    sample_col=sample_col,
    groups_col=pb_col,
    layer="counts",
    mode="sum",
    # The checks are done above (decoupler skips them for backed input anyway)
    skip_checks=True,
)

# Profile names: sample and joined label
pseudobulk_adata.obs_names = (
    pseudobulk_adata.obs[sample_col].astype(str) + separator + pseudobulk_adata.obs[pb_col].astype(str)
)

# The numeric obs columns of the input get their dtype back (bool columns stay categorical, the sample
# column stays text)
for column in pseudobulk_adata.obs.columns.intersection(obs_dtypes.index).drop(sample_col, errors="ignore"):
    dtype = obs_dtypes[column]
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
        "pandas": pd.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
