#!/usr/bin/env python3
"""Neighbour graph on an obsm representation: uns[key_added] and
obsp['<key_added>_connectivities'] / ['<key_added>_distances'].

Port of the fork's SCANPY_NEIGHBORS with the same computation (the object is opened backed, so X
stays on disk during the computation). Changes: n_pcs is a process input (the fork's ext.n_pcs);
versions.yml is written with PyYAML instead of a hand-made formatter; the output name is checked
against the input's; the warning about a capped n_pcs goes to stderr.
"""

import os
import platform
import sys

os.environ["MPLCONFIGDIR"] = "./tmp/mpl"
os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"

import scanpy as sc
import yaml
from threadpoolctl import threadpool_limits
threadpool_limits(int("${task.cpus}"))
sc.settings.n_jobs = int("${task.cpus}")

# The input is a symlink into the previous task's work directory; never write through it
if "${h5ad}" == "${prefix}.h5ad":
    raise ValueError("SCANPY_NEIGHBORS: input and output are both named ${prefix}.h5ad; set a different ext.prefix")

adata = sc.read_h5ad("${h5ad}", backed='r')
prefix = "${prefix}"
use_rep = "${use_rep}"
key_added = "${key_added}"
# Number of dimensions of use_rep; '' for all
n_pcs = "${n_pcs}"

kwargs = {
    "use_rep": use_rep,
    "key_added": key_added,
}

if n_pcs:
    n_pcs = int(n_pcs)
    n_available = adata.obsm[use_rep].shape[1]
    if n_pcs > n_available:
        print(f"WARNING: n_pcs={n_pcs} exceeds the {n_available} dimensions of {use_rep}, using {n_available}", file=sys.stderr)
        n_pcs = n_available
    kwargs["n_pcs"] = n_pcs

sc.pp.neighbors(adata, **kwargs)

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
