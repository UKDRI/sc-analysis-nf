#!/usr/bin/env python3
"""Leiden clustering on a neighbour graph. One resolution: obs[key_added]. Several (comma-separated):
obs['<key_added>_<resolution>'] for each, and obs[key_added] a copy of the first.

Port of the fork's SCANPY_LEIDEN with the same computation (the object is opened backed, so X stays
on disk during the computation). Changes: the obs .pkl side output (read by nothing) is dropped,
and so is the UMAP plot with its MultiQC section (plot_umap input), which no call of the fork
switched on; versions.yml is written with PyYAML instead of a hand-made formatter; the output
name is checked against the input's.
"""

import os
import platform

os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"
os.environ["MPLCONFIGDIR"] = "./tmp/matplotlib"

import igraph
import scanpy as sc
import yaml

from threadpoolctl import threadpool_limits
threadpool_limits(int("${task.cpus}"))
sc.settings.n_jobs = int("${task.cpus}")

# The input is a symlink into the previous task's work directory; never write through it
if "${h5ad}" == "${prefix}.h5ad":
    raise ValueError("SCANPY_LEIDEN: input and output are both named ${prefix}.h5ad; set a different ext.prefix")

adata = sc.read_h5ad("${h5ad}", backed='r')
prefix = "${prefix}"
# One or more resolutions, comma-separated
resolution = "${resolutions}"
key_added = "${key_added}"
neighbors_key = "${neighbors_key}"
# The fork's settings: igraph's Leiden implementation (scanpy's recommended flavour), with 2
# iterations of the optimisation
flavor = "igraph"
n_iterations = 2

kwargs = {
    "resolution": 1.0,
    "key_added": key_added,
    "neighbors_key": neighbors_key,
    "flavor": flavor,
    "n_iterations": n_iterations,
}

# check whether it contains multiple resolutions
if ',' in resolution:
    resolutions = [res for res in resolution.split(',')]

    default_clustering = key_added + "_" + resolutions[0]

    for res in resolutions:
        kwargs["resolution"] = float(res)
        kwargs["key_added"] = key_added + "_" + res

        sc.tl.leiden(adata, **kwargs)

    adata.obs[key_added] = adata.obs[default_clustering].copy()
else:
    kwargs["resolution"] = float(resolution)

    sc.tl.leiden(adata, **kwargs)

adata.write_h5ad(f"{prefix}.h5ad")

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "scanpy": sc.__version__,
        "python-igraph": igraph.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
