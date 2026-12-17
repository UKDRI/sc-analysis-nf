#!/usr/bin/env python3
"""Remove the pseudobulk profiles with too few cells or counts (decoupler's dc.pp.filter_samples, on
obs psbulk_cells and psbulk_counts). Fails when no profile is left, naming the thresholds.

Profiles without cells are always removed, whatever the thresholds (min_cells 0 acts as 1):
decoupler's pseudobulk returns every combination of sample and grouping label, and gives an empty one
the obs values of another profile of the sample, so it would enter the tests with wrong metadata.
"""

import os
import platform

os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"
os.environ["MPLCONFIGDIR"] = "./tmp/matplotlib"
os.environ["XDG_CACHE_HOME"] = "./tmp/matplotlib/cache"

import anndata as ad
import decoupler as dc
import yaml

h5ad = "${h5ad}"
prefix = "${prefix}"
min_counts = int("${min_counts}")
min_cells = int("${min_cells}")

adata = ad.read_h5ad(h5ad)
n_before = adata.n_obs

empty = (adata.obs["psbulk_cells"] == 0).to_numpy()
if empty.any():
    adata = adata[~empty].copy()
    # Flushed at once, so that this output comes before an error message when stdout and stderr end up in one
    # file
    print(f"{int(empty.sum())} of {n_before} pseudobulk profiles have no cells and are removed", flush=True)

# decoupler requires min_cells > 0; with the empty profiles removed, 0 selects the same profiles as 1
dc.pp.filter_samples(
    adata,
    min_counts=min_counts,
    min_cells=max(min_cells, 1),
)

print(
    f"{adata.n_obs} of {n_before} pseudobulk profiles have at least {min_cells} cells and {min_counts} counts",
    flush=True,
)
if adata.n_obs == 0:
    raise ValueError(
        f"No pseudobulk profile of {h5ad} has at least {min_cells} cells (--diffgenes_min_cells) and "
        f"{min_counts} counts (--diffgenes_min_counts); lower the thresholds"
    )

adata.write_h5ad(f"{prefix}.h5ad")

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "anndata": ad.__version__,
        "decoupler": dc.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
