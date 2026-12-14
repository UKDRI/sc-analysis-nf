#!/usr/bin/env python3
"""Write the two-batch fixture of the Seurat integration tests (tests/data/h5ad/seurat_small.h5ad).

Source: tests/data/h5ad/merged_small.h5ad (tests/data/h5ad/make_fixtures.py; 600 cells x 3000 genes,
the raw counts in X, obs batch / label / sample).

The fixture is the stage's PCA object as SEURAT_NORMALIZE gets it in qc_clustering, made with the
calls of the stage modules (SCANPY_LOGNORMALIZE, SCANPY_HVGS, SCANPY_PCA), on two batches:
- genes: the N_GENES genes detected in the most cells (ties in the file's order), in the file's
  order, which keeps the file small;
- obs 'batch' is the sample (SRR28679756, SRR28679759: 300 cells each), plus 'sample'; the source's
  six donor batches are too small for Seurat's anchors with its default settings;
- the first N_ZERO_CELLS cells have no counts at all (SEURAT_NORMALIZE removes them with SCT);
- layers['counts'] holds the counts, X log1p of the counts scaled to the median total count
  (SCANPY_LOGNORMALIZE);
- var['highly_variable']: N_HVGS genes, flavor seurat_v3 on the counts over all cells
  (SCANPY_HVGS as qc_clustering calls it, without a batch key and without subsetting);
- obsm['X_pca']: N_PCS components on the highly variable genes, random_state 0, rounded to 8
  decimals (SCANPY_PCA);
- layers['counts'] and X are written as CSR with the column indices of every row in descending
  order (unsorted), as a concatenated matrix can be (anndata's concat in ADATA_MERGE leaves them
  unsorted); SEURAT_NORMALIZE must read both kinds;
- layers['counts'] is stored as int32 (X stays float32), so that the tests read integer counts as
  well as floats (SEURAT_NORMALIZE sums them as doubles).

Run with the pipeline's anndata generation, e.g. the conda environment of
modules/local/scanpy/hvgs/environment.yml (python 3.11, anndata 0.12.2, scanpy 1.11.4, pandas
2.3.2, numpy 2.2.6, scikit-misc 0.5.1). The committed file was made on osx-arm64 (OpenBLAS); the
PCA may differ in the last digits elsewhere, which the tests do not depend on.

The output is gzip-compressed.

Usage: python make_seurat_fixture.py <merged_small.h5ad> <output h5ad>
"""

import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

N_GENES = 1500
N_HVGS = 500
N_PCS = 20
N_ZERO_CELLS = 2
SEED = 0


def unsorted(matrix: sp.csr_matrix) -> sp.csr_matrix:
    """The same CSR matrix with the column indices of every row in descending order."""
    matrix = sp.csr_matrix(matrix)
    matrix.sort_indices()
    order = np.concatenate(
        [np.arange(matrix.indptr[row + 1] - 1, matrix.indptr[row] - 1, -1) for row in range(matrix.shape[0])]
    ).astype(np.int64)
    out = sp.csr_matrix((matrix.data[order], matrix.indices[order], matrix.indptr.copy()), shape=matrix.shape)
    out.has_sorted_indices = False
    return out


def main(source: str, output: str) -> None:
    full = ad.read_h5ad(source)
    detected = np.asarray((full.X > 0).sum(axis=0)).ravel()
    genes = np.sort(np.argsort(-detected, kind="stable")[:N_GENES])

    counts = sp.lil_matrix(sp.csr_matrix(full.X[:, genes], dtype=np.float32))
    counts[:N_ZERO_CELLS, :] = 0
    counts = sp.csr_matrix(counts, dtype=np.float32)
    counts.eliminate_zeros()

    obs = pd.DataFrame(
        {"batch": full.obs["sample"].astype(str).to_numpy(), "sample": full.obs["sample"].astype(str).to_numpy()},
        index=full.obs_names.copy(),
    )
    for col in obs.columns:
        obs[col] = obs[col].astype("category")
    adata = ad.AnnData(X=counts.copy(), obs=obs, var=pd.DataFrame(index=full.var_names[genes].copy()), layers={"counts": counts})

    # SCANPY_LOGNORMALIZE
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    del adata.uns["log1p"]

    # SCANPY_HVGS (qc_clustering: no batch key, no subset)
    sc.pp.highly_variable_genes(adata, flavor="seurat_v3", n_top_genes=N_HVGS, layer="counts")

    # SCANPY_PCA
    sc.pp.pca(adata, n_comps=N_PCS, random_state=SEED)
    adata.obsm["X_pca"] = np.round(adata.obsm["X_pca"], 8)

    adata.layers["counts"] = unsorted(sp.csr_matrix(adata.layers["counts"]).astype(np.int32))
    adata.X = unsorted(adata.X)
    assert adata.layers["counts"].dtype == np.int32
    assert not adata.layers["counts"].has_sorted_indices and not adata.X.has_sorted_indices

    adata.write_h5ad(output, compression="gzip")
    sizes = adata.obs["batch"].value_counts().sort_index().to_dict()
    print(
        f"{output}: {adata.n_obs} cells x {adata.n_vars} genes, {int(adata.var['highly_variable'].sum())} HVGs, "
        f"X_pca {adata.obsm['X_pca'].shape[1]} components, batches {sizes}, {N_ZERO_CELLS} cells without counts, "
        "unsorted CSR indices in layers['counts'] (int32) and X"
    )


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
