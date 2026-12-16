#!/usr/bin/env python3
"""Make tests/slash_groups.h5ad for the ADATA_CHECKINPUT tests.

The first 40 cells and 20 genes of tests/data/h5ad/downstream_small.h5ad, with an obs column
'cell_type' whose group labels contain '/' ('T/NK', 'B', 'Myeloid/DC'), which anndata refuses in
the keys of the marker results.

Usage (from the repository root, with anndata 0.12.2):
    python modules/local/adata/checkinput/tests/make_fixtures.py \\
        tests/data/h5ad/downstream_small.h5ad modules/local/adata/checkinput/tests/slash_groups.h5ad
"""

import sys

import anndata as ad
import pandas as pd

source, target = sys.argv[1], sys.argv[2]

adata = ad.read_h5ad(source)[:40, :20].copy()
adata.obs = adata.obs[["leiden"]].copy()
labels = ["T/NK", "B", "Myeloid/DC", "B"]
adata.obs["cell_type"] = pd.Categorical([labels[i % len(labels)] for i in range(adata.n_obs)])
adata.layers = {}
adata.obsm = {}
adata.uns = {}
adata.write_h5ad(target, compression="gzip")
print(f"{target}: {adata.n_obs} cells x {adata.n_vars} genes, cell_type {sorted(adata.obs['cell_type'].unique())}")
