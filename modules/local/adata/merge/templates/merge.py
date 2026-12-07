#!/usr/bin/env python3
"""Merge the unified sample objects into one, on the genes they all have.

Port of the fork's ADATA_MERGE, with the same computation for the inner (gene intersection)
object: obs columns common to all objects plus force_obs_cols, mixed-dtype columns as strings,
bool columns kept as bool where every object has them as bool, X as CSR, obs columns sorted, input
files in the order of their staged names. Changes: force_obs_cols is a process input; the base
object (--base_adata), the outer (all genes) object, the gene-intersection .pkl and the
'integrate' link are not ported (DESIGN §3, §9); a layer is kept only when every object has it,
otherwise it is dropped with a warning naming the samples without it (the fork's objects had no
layers: ADATA_UNIFY removed them all).
"""

import os
import platform
import sys
from collections import defaultdict

os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"
os.environ["MPLCONFIGDIR"] = "./tmp/matplotlib"

import numpy as np
import scipy
from scipy.sparse import csr_matrix
import anndata as ad
import scanpy as sc
import yaml

prefix = "${prefix}"
# Comma-separated obs columns kept although not every object has them; '' for none
force_obs_cols = "${force_obs_cols}"

files = sorted("${h5ads}".split())
# The inputs are symlinks into earlier tasks' work directories; never write through one
if f"{prefix}.h5ad" in files:
    raise ValueError(f"ADATA_MERGE: an input and the output are both named {prefix}.h5ad; set a different ext.prefix")

adatas = [sc.read_h5ad(f) for f in files]

genes = [adata.var_names for adata in adatas]
obs_col_intersection = set(adatas[0].obs.columns).intersection(*[adata.obs.columns for adata in adatas[1:]])
forced = [col.strip() for col in force_obs_cols.split(",") if col.strip()]
obs_col_intersection = list(obs_col_intersection.union(forced))

def get_columns(adata):
    return {dtype: adata.obs.select_dtypes(include=dtype).columns for dtype in ["object", "category", "number", "bool"]}

column_dtypes = defaultdict(set)

for adata in adatas:
    for dtype, columns in get_columns(adata).items():
        for column in columns:
            column_dtypes[column].add(dtype)

# A forced column no object has would fail below without saying why
missing = sorted(col for col in forced if col not in column_dtypes)
if missing:
    raise ValueError(f"ADATA_MERGE: force_obs_cols {missing} are not obs columns of any object")

column_defaults = {}

for column, dtypes in column_dtypes.items():
    if len(dtypes) > 1:
        for adata in adatas:
            if column in adata.obs.columns:
                adata.obs[column] = adata.obs[column].astype("object")
        column_defaults[column] = "unknown"
    else:
        column_defaults[column] = np.nan if dtypes.copy().pop() == "number" else "unknown"

# Bool columns stay bool only when every object has them as bool (no default needed); otherwise they become strings
bool_columns = {
    column for column, dtypes in column_dtypes.items()
    if dtypes == {"bool"} and all(column in adata.obs.columns for adata in adatas)
}

for adata in adatas:
    for col in set(obs_col_intersection).difference(adata.obs.columns):
        adata.obs[col] = column_defaults[col]
    adata.obs = adata.obs[obs_col_intersection]

    for col in obs_col_intersection:
        if column_dtypes[col] == {"number"} or col in bool_columns:
            continue
        adata.obs[col] = adata.obs[col].astype(str).astype("category")

def sample_name(file, adata):
    """The sample of an object: its obs['sample'] (set by ADATA_UNIFY), else its file name."""
    if "sample" in adata.obs and adata.obs["sample"].nunique() == 1:
        return str(adata.obs["sample"].iloc[0])
    return file


# A layer that not every object has (ADATA_UNIFY keeps decontX's layer, and decontX can be off, or
# write to X, for single samples) would be filled with zeros for the other objects' cells by the
# outer join: it is dropped instead
common_layers = set(adatas[0].layers).intersection(*[adata.layers for adata in adatas[1:]])
for name in sorted(set().union(*[adata.layers for adata in adatas]) - common_layers):
    lacking = [sample_name(f, adata) for f, adata in zip(files, adatas) if name not in adata.layers]
    print(f"WARNING: ADATA_MERGE: layers['{name}'] is dropped: {len(lacking)} of {len(files)} samples do not have it: {', '.join(lacking)}", file=sys.stderr)
    for adata in adatas:
        if name in adata.layers:
            del adata.layers[name]

# The fork's way to the inner object: the outer join (gene order of anndata's outer join), then the
# genes every object has
adata_outer = ad.concat(adatas, join="outer")
del adatas
adata_outer.X = csr_matrix(adata_outer.X)

# Sort obs columns alphabetically to make reproducible
adata_outer.obs = adata_outer.obs.reindex(sorted(adata_outer.obs.columns), axis=1)

gene_intersection = set(genes[0]).intersection(*genes[1:])
intersection_mask = adata_outer.var_names.to_series(name='intersection').map(lambda x: x in gene_intersection)
adata_inner = adata_outer[:, intersection_mask].copy()
del adata_outer

print(f"Merged {len(files)} objects: {adata_inner.n_obs} cells, {adata_inner.n_vars} genes common to all.")
adata_inner.write(f"{prefix}.h5ad")

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "scanpy": sc.__version__,
        "anndata": ad.__version__,
        "scipy": scipy.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
