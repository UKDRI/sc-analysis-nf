#!/usr/bin/env python3
"""Split an object by an obs column: one h5ad per value, '<value>.h5ad'.

File names: every character other than letters, digits and '_' becomes '_' (dots too, so that the
name has no other extension than .h5ad), runs of '_' become one, an empty result becomes 'unnamed'; values that end up with
the same name get a numeric suffix ('_1', '_2', ...), in the order the values first occur. Cells
without a value (NaN or empty) are left out, with a warning.
"""

import platform
import re
import sys

import anndata as ad
import pandas as pd
import yaml

h5ad = "${h5ad}"
column = "${column}"

adata = ad.read_h5ad(h5ad)

if column not in adata.obs.columns:
    raise ValueError(f"Column '{column}' not found in obs of {h5ad}; available columns: {', '.join(map(str, adata.obs.columns))}")


def sanitize(name):
    """Replace characters that are unsafe in a file name with underscores, collapsing runs of them."""
    return re.sub(r"_+", "_", re.sub(r"[^A-Za-z0-9_]", "_", str(name))) or "unnamed"


values = adata.obs[column]
missing = values.isna() | (values.astype(str).str.strip() == "")
if missing.any():
    print(
        f"WARNING: ADATA_SPLITCOL: {int(missing.sum())} of {adata.n_obs} observations have no value in "
        f"obs['{column}'] and are left out",
        file=sys.stderr,
    )

# The staged input's own name is taken, so that no subset is written over it
used = {h5ad.removesuffix(".h5ad")}
n_written = 0
for value in values[~missing].unique():
    adata_subset = adata[(values == value).to_numpy()]
    name = sanitize(value)
    candidate = name
    suffix = 1
    while candidate in used:
        candidate = f"{name}_{suffix}"
        suffix += 1
    used.add(candidate)
    adata_subset.write_h5ad(f"{candidate}.h5ad")
    n_written += 1
    print(f"{value}: {adata_subset.n_obs} observations -> {candidate}.h5ad")

if n_written == 0:
    raise ValueError(f"obs['{column}'] of {h5ad} has no value; nothing to split")

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "anndata": ad.__version__,
        "pandas": pd.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
