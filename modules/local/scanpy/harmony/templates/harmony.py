#!/usr/bin/env python3
"""Harmony batch correction of the PCA (scanpy.external.pp.harmony_integrate on obsm['X_pca']),
written as a fragment h5ad with obsm['X_pca_harmony'] on the input's cells, no genes and no X;
ADATA_ADD_OBS_OBSM adds it to the object.

Port of the fork's SCANPY_HARMONY, changed (DESIGN §9): the fork applied log1p and its own PCA to
the already log-normalised HVG matrix (a double log) and wrote the result as obsm['X_emb'] of the
whole object (plus an obsm .pkl), which never reached the output. Here Harmony corrects the
stage's PCA (basis X_pca, adjusted_basis X_pca_harmony); only the batch column and X_pca are read
from the input; the unused counts_layer input is gone. As in the fork, the corrected embedding is
rounded to 6 decimals and Harmony's seed is its default (0), here passed explicitly.
"""

import os
import platform

os.environ["MPLCONFIGDIR"] = "./tmp/mpl"
os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"

from importlib.metadata import version

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
import scanpy.external as sce
import yaml
from anndata.io import read_elem
from threadpoolctl import threadpool_limits

threadpool_limits(int("${task.cpus}"))

# The input is a symlink into the previous task's work directory; never write through it
if "${h5ad}" == "${prefix}.h5ad":
    raise ValueError("SCANPY_HARMONY: input and output are both named ${prefix}.h5ad; set a different ext.prefix")

prefix = "${prefix}"
batch_col = "${batch_col}"

# The PCA Harmony corrects, and the key of the corrected embedding (structure, not a parameter)
basis = "X_pca"
adjusted_basis = "X_pca_harmony"
# harmonypy's default seed (k-means initialisation and the order of the cell blocks), passed
# explicitly so that the correction is reproducible between runs
random_state = 0
# Rounding the coordinates keeps output hashes stable (as in the fork)
n_decimals = 6

# Only the obs table and the PCA are read
with h5py.File("${h5ad}", "r") as f:
    obs = read_elem(f["obs"])
    if "obsm" not in f or basis not in f["obsm"]:
        raise ValueError(
            f"SCANPY_HARMONY: the input has no obsm['{basis}']; Harmony corrects the PCA, so run SCANPY_PCA first."
        )
    pca = read_elem(f["obsm"][basis])

if batch_col not in obs.columns:
    raise ValueError(f"SCANPY_HARMONY: the batch column '{batch_col}' is not in the input's obs.")

n_batches = obs[batch_col].nunique()
print(f"SCANPY_HARMONY: correcting {basis} ({pca.shape[0]} cells x {pca.shape[1]} components) for {n_batches} batches in '{batch_col}'")

adata = ad.AnnData(obs=obs[[batch_col]].copy(), obsm={basis: np.asarray(pca)})
sce.pp.harmony_integrate(adata, batch_col, basis=basis, adjusted_basis=adjusted_basis, random_state=random_state)

# Fragment: the corrected PCA on the input's cells, no genes and no X
fragment = ad.AnnData(
    obs=pd.DataFrame(index=adata.obs_names.copy()),
    obsm={adjusted_basis: np.round(adata.obsm[adjusted_basis], n_decimals)},
)
fragment.write_h5ad(f"{prefix}.h5ad")

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "scanpy": sc.__version__,
        "harmonypy": version("harmonypy"),
        "anndata": ad.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
