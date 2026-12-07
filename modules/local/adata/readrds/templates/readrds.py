#!/usr/bin/env python3

import os
from importlib.metadata import version

import yaml

os.environ["TMPDIR"] = "."

import anndata as ad
import anndata2ri
import rpy2
import pandas as pd
import rpy2.robjects as ro
# Explicit import: rpy2.robjects does not import its packages submodule itself
import rpy2.robjects.packages
from rpy2.robjects.conversion import localconverter
seurat = ro.packages.importr('Seurat')
# Import SingleCellExperiment to check for class
sce_pkg = ro.packages.importr('SingleCellExperiment')

# Read the RDS file first
rds_obj = ro.r(f'readRDS("${rds}")')

# Check if it's already a SingleCellExperiment
is_sce = 'SingleCellExperiment' in rds_obj.extends()

# Convert only if not already a SingleCellExperiment
if not is_sce:
    sce = seurat.as_SingleCellExperiment(rds_obj)
else:
    sce = rds_obj

# anndata2ri >= 2.0 (git main in the image) removed anndata2ri.rpy2py; convert in a converter context
with localconverter(ro.default_converter + anndata2ri.converter):
    adata = ro.conversion.get_conversion().rpy2py(sce)

# Convert indices to string
adata.obs.index = adata.obs.index.astype(str)
adata.var.index = adata.var.index.astype(str)

adata.write_h5ad("${prefix}.h5ad")

versions = {
    "${task.process}": {
        "anndata": ad.__version__,
        # anndata2ri >= 2.0 has no __version__ attribute
        "anndata2ri": version("anndata2ri"),
        # rpy2 >= 3.6 is a namespace package without a top-level __version__
        "rpy2": version("rpy2"),
        "pandas": pd.__version__,
        "seurat": seurat.__version__
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
