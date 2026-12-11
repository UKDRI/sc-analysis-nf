#!/usr/bin/env python3
"""Log-normalise an object: the counts are kept in layers['counts'] (taken from X when the layer
is missing, else copied back to X, so that a normalised X is never normalised twice), and X
becomes log1p(counts normalised to the median total count).

Port of the fork's SCANPY_LOG_NORMALIZE (scanpy/normalization) with the same computation. Changes:
the unused ext.batch_key is gone; the output name is checked against the input's; the None
that sc.pp.log1p stores as uns['log1p']['base'] (natural log) is not written (anndata >= 0.12
writes it as a null element that older anndata cannot read; scanpy reads a missing base as None);
the default prefix is '<meta.id>_log_normalize' (was '<meta.id>').
"""

import os
import platform

os.environ["MPLCONFIGDIR"] = "./tmp/mpl"
os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"

import scanpy as sc
import yaml
from threadpoolctl import threadpool_limits

threadpool_limits(int("${task.cpus}"))
sc.settings.n_jobs = int("${task.cpus}")

# The input is a symlink into the previous task's work directory; never write through it
if "${h5ad}" == "${prefix}.h5ad":
    raise ValueError("SCANPY_LOGNORMALIZE: input and output are both named ${prefix}.h5ad; set a different ext.prefix")

adata = sc.read_h5ad("${h5ad}")
prefix = "${prefix}"

# Saving count data in layer or restoring it to avoid double normalization
if "counts" not in adata.layers:
    print("SCANPY_LOGNORMALIZE: no 'counts' layer; the counts are taken from X and kept in layers['counts']")
    adata.layers["counts"] = adata.X.copy()
else:
    print("SCANPY_LOGNORMALIZE: the counts are taken from layers['counts']")
    adata.X = adata.layers["counts"].copy()

# Normalizing to median total counts
sc.pp.normalize_total(adata)
# Logarithmize the data
sc.pp.log1p(adata)

# No None in the h5ad: base None (the natural log) is left out; scanpy reads a missing base as None
if adata.uns["log1p"].get("base") is None:
    del adata.uns["log1p"]["base"]

adata.write_h5ad(f"{prefix}.h5ad")

# Versions
versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "scanpy": sc.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
