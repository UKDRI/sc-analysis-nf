#!/usr/bin/env python3
"""UMAP on a neighbour graph, stored in obsm[key_added] rounded to 10 decimals, and as a copy in
obsm[alias_key] when alias_key is not ''.

Port of the fork's SCANPY_UMAP with the same computation (the object is opened backed, so X stays
on disk during the computation). Changes: the obsm .pkl side output (read by nothing) is dropped;
the output name is checked against the input's; the default prefix is '<meta.id>_umap' (was
'<meta.id>'); the alias key is an input instead of ext.alias_key, because the workflow chooses it
from the parameters (the UMAP of the clustering graph gets 'X_umap').
"""

import os
import platform
from importlib.metadata import version

os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"
os.environ["MPLCONFIGDIR"] = "./tmp/matplotlib"

import scanpy as sc
import numpy as np
import yaml

from threadpoolctl import threadpool_limits
threadpool_limits(int("${task.cpus}"))
sc.settings.n_jobs = int("${task.cpus}")

# The input is a symlink into the previous task's work directory; never write through it
if "${h5ad}" == "${prefix}.h5ad":
    raise ValueError("SCANPY_UMAP: input and output are both named ${prefix}.h5ad; set a different ext.prefix")

adata = sc.read_h5ad("${h5ad}", backed='r')
prefix = "${prefix}"
neighbors_key = "${neighbors_key}"
key_added = "${key_added}"
# Optional copy under a second key, e.g. X_umap for tools such as sc.pl.umap that expect it
alias_key = "${alias_key}"
# Fixed seed keeps the UMAP reproducible between runs
random_state = 0
# Rounding the coordinates keeps output hashes stable
n_decimals = 10

sc.tl.umap(adata, random_state=random_state, key_added=key_added, neighbors_key=neighbors_key)

# Round to n_decimals decimal places
# This ensures hashes are stable
adata.obsm[key_added] = np.round(adata.obsm[key_added], n_decimals)

if alias_key:
    adata.obsm[alias_key] = adata.obsm[key_added].copy()

adata.write_h5ad(f"{prefix}.h5ad")

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "scanpy": sc.__version__,
        "umap-learn": version("umap-learn"),
        "numpy": np.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
