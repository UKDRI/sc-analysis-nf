#!/usr/bin/env python3

"""
Number of cells of an h5ad, for the cell counts per QC step.

Based on the nf-core module anndata/getsize:
    Author: Leon Hafner
    Copyright (c) 2024, Leon Hafner. All rights reserved.
    License: MIT License
"""

import platform

import anndata as ad
import yaml

# backed: only the dimensions are needed, not the matrix
adata = ad.read_h5ad("${h5ad}", backed="r")

with open("${prefix}.txt", "w") as f:
    f.write(str(adata.n_obs))

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "anndata": ad.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
