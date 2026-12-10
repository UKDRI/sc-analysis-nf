#!/usr/bin/env python3
"""Unify a sample object before merging: counts in X, gene symbols as var_names, duplicate genes
resolved, cell names prefixed with the sample id, obs batch / label / sample.

Port of the fork's ADATA_UNIFY with the same computation. Changes:
- the layer KEPT_LAYER (decontX's corrected counts) survives (DESIGN §9); everything else in
  layers, obsm, varm and uns is removed as in the fork. The layer goes through the same steps as X
  (float32 CSR, gene renaming, duplicate-gene aggregation), so it stays aligned with X;
- with a symbol_col column: before var_names_make_unique, an index with duplicates becomes plain
  strings (the column is categorical in an h5ad, and a categorical index cannot take the new
  names), and before writing, the index loses its name (the column's) when it no longer equals that
  column (after var_names_make_unique or aggregate_isoforms; anndata refuses to write such an
  index). Both paths failed in the fork; both steps do nothing on inputs that worked;
- a label column that already holds 'unknown' together with another unknown_label: both become
  'unknown' as in the fork, now with a warning (the fork's check of this looked at the cell names,
  so it never fired, fork PLAN #37);
- the custom unknown label is replaced by assignment instead of an in-place replace on the column
  (same result with pandas 2.3; the in-place form stops working under copy-on-write, pandas 3).
"""

import os
import sys

os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"

import anndata as ad
import scipy
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
import platform
import yaml

# The input is a symlink into the previous task's work directory; never write through it
if "${h5ad}" == "${prefix}.h5ad":
    raise ValueError("ADATA_UNIFY: input and output are both named ${prefix}.h5ad; set a different ext.prefix")

# The one layer that is kept: decontX's corrected counts (CELDA_DECONTX without
# ambient_corrected_integration), for the analysis after the pipeline
KEPT_LAYER = "ambient_corrected_decontx"


def aggregate_matrix(X, codes: np.ndarray, first_idx: np.ndarray, group_size: np.ndarray, method: str) -> csr_matrix:
    """Collapse the columns of X that share a group code into one column per group (see
    aggregate_duplicate_var). The fork's computation, applied to X and to the kept layer."""
    X = csr_matrix(X)
    dtype = X.dtype
    n_obs, n_var = X.shape
    n_unique = len(first_idx)

    if method in ("sum", "mean"):
        # Indicator matrix: entry (j, k) is 1 if var j belongs to unique var k
        indicator = csr_matrix(
            (np.ones(n_var, dtype=dtype), (np.arange(n_var), codes)),
            shape=(n_var, n_unique),
        )
        X_new = (X @ indicator).tocsr()
        if method == "mean":
            X_new.data = (X_new.data / group_size[X_new.indices]).astype(dtype)
    elif method == "max":
        # Columns of unique vars are already correct in the first-occurrence slice;
        # only the duplicated groups need their maximum computed.
        is_dup_group = group_size > 1
        dup_cols = np.flatnonzero(is_dup_group[codes])
        dup = X[:, dup_cols].tocoo()
        rows, cols, vals = dup.row, codes[dup_cols][dup.col], dup.data

        # Sort stored entries by (row, group) and reduce each run to its maximum
        order = np.lexsort((cols, rows))
        rows, cols, vals = rows[order], cols[order], vals[order]
        if vals.size:
            starts = np.flatnonzero(np.r_[True, (rows[1:] != rows[:-1]) | (cols[1:] != cols[:-1])])
            group_max = np.maximum.reduceat(vals, starts)
            n_stored = np.diff(np.r_[starts, vals.size])
            # A run with fewer stored entries than its group has columns also covers
            # implicit zeros, which take part in the maximum
            has_implicit_zero = n_stored < group_size[cols[starts]]
            group_max = np.where(has_implicit_zero, np.maximum(group_max, 0), group_max)
            rows, cols = rows[starts], cols[starts]
        else:
            group_max = vals
        dup_max = csr_matrix((group_max, (rows, cols)), shape=(n_obs, n_unique), dtype=dtype)

        # Clear the duplicated groups' columns in the first-occurrence slice, then add the maxima
        X_first = X[:, first_idx]
        X_first.data[is_dup_group[X_first.indices]] = 0
        X_new = (X_first + dup_max).tocsr()
    else:
        raise ValueError(f"Invalid aggregation method: {method}")

    X_new = X_new.astype(dtype, copy=False)
    X_new.eliminate_zeros()
    return X_new


def aggregate_duplicate_var(adata: ad.AnnData, method: str = "mean") -> ad.AnnData:
    """Collapse columns that share a var name into one column per unique name.

    Columns come out in first-occurrence order and keep the var row of the first
    occurrence. "sum" adds the duplicate columns, "mean" averages them (implicit zeros
    included) and "max" takes their element-wise maximum. X and every layer stay CSR
    matrices of the same dtype and are never densified.
    """
    is_first = ~adata.var_names.duplicated(keep="first")
    if is_first.all():
        return adata

    first_idx = np.flatnonzero(is_first)
    n_unique = len(first_idx)

    # Column of each var in the deduplicated matrix. get_indexer matches NaN to NaN,
    # consistent with duplicated() above.
    codes = adata.var_names[first_idx].get_indexer(adata.var_names)
    assert (codes >= 0).all(), "Could not map every var name to its first occurrence"
    group_size = np.bincount(codes, minlength=n_unique)

    X_new = aggregate_matrix(adata.X, codes, first_idx, group_size, method)
    layers_new = {
        name: aggregate_matrix(layer, codes, first_idx, group_size, method)
        for name, layer in adata.layers.items()
    }

    adata_dedup = adata[:, is_first].copy()
    adata_dedup.X = X_new
    for name, layer in layers_new.items():
        adata_dedup.layers[name] = layer
    return adata_dedup

def to_Florent_case(s: str):
    corrected = s.lower().strip()

    if corrected in ["na", "nan", "null", "unknown"]:
        return "unknown"

    corrected = s \\
        .replace(" ", "_") \\
        .replace("-", "_")

    corrected = "".join([c if c.isalnum() or c == "_" else "" for c in corrected])

    # Make sure there is never more than one underscore
    corrected = corrected.replace("__", "_")

    if corrected.endswith("s"):
        corrected = corrected[:-1]

    corrected = corrected.strip(" _")

    if not corrected:
        return "unknown"

    return corrected.capitalize()

adata = ad.read_h5ad("${h5ad}")

counts_layer = "${counts_layer}"
if counts_layer != "X":
    adata.X = adata.layers[counts_layer]

# Remove all obsm, varm, uns and layers, except the kept layer
kept_layers = {KEPT_LAYER: adata.layers[KEPT_LAYER]} if KEPT_LAYER in adata.layers else {}
adata.obsm = {}
adata.varm = {}
adata.uns = {}
adata.layers = {}

# Convert to float32 CSR matrix
adata.X = csr_matrix(adata.X.astype(np.float32))
for name, layer in kept_layers.items():
    print(f"Keeping layers['{name}']")
    adata.layers[name] = csr_matrix(layer.astype(np.float32))
del kept_layers

# Unify gene symbols
symbol_col = "${symbol_col}"

if symbol_col != "index":
    assert symbol_col in adata.var.columns, f"Symbol column {symbol_col} not found in var table"
    adata.var["original_index"] = adata.var.index
    adata.var.index = adata.var[symbol_col]

if "${aggregate_isoforms}" == "true":
    # Remove all numeric suffixes following a dot, keep non-numeric suffixes
    adata.var_names = adata.var_names.str.replace(r'\\.\\d+', '', regex=True)

# Deal with duplicate genes
method = "${duplicate_var_resolution}"
if method in ["mean", "sum", "max"]:
    adata = aggregate_duplicate_var(adata, method=method)
elif method == "make_unique":
    if not adata.var_names.is_unique:
        # Plain strings: a symbol column read from an h5ad is categorical, and a categorical index
        # cannot take the new names (the fork failed here)
        adata.var.index = adata.var.index.astype(str)
    adata.var_names_make_unique()
else:
    raise ValueError(f"Invalid aggregation method: {method}")

# Prevent duplicate cells
adata.obs_names_make_unique()
adata.obs_names = "${meta.id}_" + adata.obs_names

# Unify batches
batch_col = "${batch_col}"
if batch_col not in adata.obs:
    adata.obs[batch_col] = "${meta.id}"

if batch_col != "batch":
    if "batch" in adata.obs:
        raise ValueError("The batch column already exists.")
    adata.obs["batch"] = adata.obs[batch_col]
    del adata.obs[batch_col]
adata.obs["batch"] = adata.obs["batch"].astype(str).astype("category")

# Unify labels
label_col = "${label_col}"
unknown_label = "${unknown_label}"

if label_col:
    if label_col not in adata.obs:
        raise ValueError("The specified label column does not exist in the dataset. Existing columns: " + ", ".join(adata.obs.columns))

    if label_col != "label":
        if "label" in adata.obs:
            raise ValueError("The label column already exists.")
        adata.obs["label"] = adata.obs[label_col]
        del adata.obs[label_col]

    if unknown_label != "unknown":
        # The values, not the cell names (the fork's `"unknown" in adata.obs["label"]` checked the index)
        if (adata.obs["label"].astype(str) == "unknown").any():
            print(
                f"WARNING: ADATA_UNIFY: the label column '{label_col}' already holds 'unknown' values; "
                f"they stay 'unknown', together with the unknown label '{unknown_label}'.",
                file=sys.stderr,
            )
        # As object, so pandas does not warn about replacing a category; the column becomes strings below
        adata.obs["label"] = adata.obs["label"].astype(object).replace({unknown_label: "unknown"})

    # Replace all NaN values with "unknown"
    adata.obs["label"] = adata.obs["label"].astype(str)
    adata.obs["label"] = adata.obs["label"].fillna("unknown")
    adata.obs["label"] = adata.obs["label"].map(to_Florent_case)
    adata.obs["label"] = adata.obs["label"].astype("category")
else:
    if "label" in adata.obs:
        raise ValueError("The label column already exists.")
    adata.obs["label"] = "unknown"
adata.obs["label"] = adata.obs["label"].astype("category")

# Add "sample" column, keeping a differing pre-existing one as "sample_original"
if "sample" in adata.obs and not (adata.obs["sample"].astype(str) == "${meta.id}").all():
    if "sample_original" in adata.obs:
        raise ValueError("obs['sample'] holds values other than '${meta.id}', but obs['sample_original'] already exists, so it cannot be kept.")
    adata.obs["sample_original"] = adata.obs["sample"]
adata.obs["sample"] = "${meta.id}"
adata.obs["sample"] = adata.obs["sample"].astype("category")

# Add sample to batch column, to avoid overlap with other samples
adata.obs["batch"] = adata.obs["batch"].astype(str) + "_" + adata.obs["sample"].astype(str)
adata.obs["batch"] = adata.obs["batch"].astype("category")

# The index keeps the name of the symbol column it came from; when it no longer equals that column
# (var_names_make_unique, aggregate_isoforms), anndata refuses to write it (the fork failed here):
# drop the name. The same test as anndata's writer (pandas Series.equals), so it does nothing where
# the write works
var_index = adata.var.index
if var_index.name is not None and var_index.name in adata.var.columns and not pd.Series(var_index, index=var_index).equals(adata.var[var_index.name]):
    print(f"var_names no longer equal var['{var_index.name}']: the index is written without that name")
    adata.var.index.name = None

adata.write_h5ad("${prefix}.h5ad")

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "anndata": ad.__version__,
        "scipy": scipy.__version__,
        "numpy": np.__version__
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
