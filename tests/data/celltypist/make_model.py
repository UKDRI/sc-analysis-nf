#!/usr/bin/env python3
"""Train the small CellTypist test model (tests/data/celltypist/small_model.pkl).

The model lets the CELLTYPES_CELLTYPIST tests run offline (the built-in models are downloaded at
run time). It is trained on the two small h5ad fixtures (tests/data/h5ad/*_small.h5ad, made by
tests/data/h5ad/make_fixtures.py), which hold raw counts and have no real cell type labels (their
synthetic_label is random), so the labels come from a clustering:

1. both fixtures concatenated, normalised to TARGET_SUM counts per cell and log1p-transformed
   (CellTypist's expected input);
2. N_GENES highly variable genes (scanpy's 'seurat' flavour);
3. PCA (N_PCS components) on those genes, k-means with N_CLUSTERS clusters (fixed seed): the labels
   are 'Cluster_1', 'Cluster_2', ... ordered by cluster size, largest first;
4. CellTypist logistic regression on the N_GENES genes (the model's features), fixed MAX_ITER.

Only the label and confidence columns' presence is tested, never the predicted values, so the
labels need no biological meaning.

Run with the versions of docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2 (python 3.11, scanpy
1.11.4, anndata 0.12.2, scikit-learn 1.7.1, celltypist 1.6.3), so that the CellTypist module can
load the model.

Usage: python make_model.py <directory with the *_small.h5ad fixtures> <output .pkl>
"""

import os
import sys
from pathlib import Path

os.environ.setdefault("NUMBA_CACHE_DIR", "./tmp/numba")
os.environ.setdefault("MPLCONFIGDIR", "./tmp/matplotlib")

import anndata as ad
import celltypist
import numpy as np
import scanpy as sc
from sklearn.cluster import KMeans

FIXTURES = ["SRR28679756_small.h5ad", "SRR28679759_small.h5ad"]
TARGET_SUM = 1e4
N_GENES = 300
N_PCS = 10
N_CLUSTERS = 3
SEED = 0
MAX_ITER = 200


def main(fixture_dir: str, output: str) -> None:
    adata = ad.concat(
        [ad.read_h5ad(Path(fixture_dir) / name) for name in FIXTURES],
        join="inner",
    )
    sc.pp.normalize_total(adata, target_sum=TARGET_SUM)
    sc.pp.log1p(adata)

    sc.pp.highly_variable_genes(adata, n_top_genes=N_GENES, flavor="seurat")
    adata = adata[:, adata.var["highly_variable"]].copy()

    sc.pp.pca(adata, n_comps=N_PCS, random_state=SEED)
    clusters = KMeans(n_clusters=N_CLUSTERS, random_state=SEED, n_init=10).fit_predict(adata.obsm["X_pca"])
    # Name the clusters by size, largest first, so the names do not depend on k-means' numbering
    sizes = np.bincount(clusters, minlength=N_CLUSTERS)
    rank = {cluster: i + 1 for i, cluster in enumerate(np.argsort(-sizes, kind="stable"))}
    adata.obs["label"] = [f"Cluster_{rank[c]}" for c in clusters]
    print(adata.obs["label"].value_counts().to_dict())

    # The data are log1p of TARGET_SUM-normalised counts over the selected genes only, so CellTypist's
    # check of the expression matrix (all genes sum to 10,000) does not apply
    model = celltypist.train(
        adata,
        labels="label",
        check_expression=False,
        max_iter=MAX_ITER,
        n_jobs=1,
        details="Test model of sc-analysis-nf: k-means clusters of tests/data/h5ad/*_small.h5ad",
    )
    model.write(output)
    print(f"{output}: {len(model.features)} genes, cell types {list(model.cell_types)}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
