#!/usr/bin/env python3
"""Write the fixtures of the QC report tests (modules/local/report/qc_clustering):
tests/data/h5ad/qc_clustering_small.h5ad and tests/data/h5ad/qc_clustering_minimal.h5ad.

Source: tests/data/h5ad/merged_small.h5ad (tests/data/h5ad/make_fixtures.py; 600 cells x 3000 genes,
two samples, the raw counts in X, obs batch / label / sample).

Both fixtures stand in for the published stage object ([<project_name>_]qc_clustering.h5ad) and hold
the keys the report reads, made with the calls of the stage modules where that is cheap:
- cells: N_CELLS_PER_SAMPLE cells of each sample, drawn at random (fixed seed, kept in their order);
- obs QC metrics as SCANPY_QC computes them (sc.pp.calculate_qc_metrics with the mt / ribo / hb gene
  flags, log1p=True) on all genes, then the genes cut to the N_GENES detected in the most cells (ties
  in the file's order, kept in the file's order), which keeps the files small;
- layers['counts'] the counts, X log1p of the counts scaled to the median total count
  (SCANPY_LOGNORMALIZE), uns['log1p'] dropped (scanpy stores base None there; DESIGN §9);
- var['highly_variable'] and the HVG statistics of SCANPY_HVGS (N_HVGS genes, no batch key);
- obsm['X_pca'], varm['PCs'], uns['pca'] (SCANPY_PCA, N_PCS components, random_state SEED);
- the PCA graph's uns['neighbors_pca'] (N_NEIGHBORS_PCS PCs) and its UMAP obsm['X_umap_pca']
  (SCANPY_NEIGHBORS, SCANPY_UMAP); the graph itself (obsp) is dropped after the UMAP, since the report
  does not read it.

qc_clustering_small.h5ad: every key the report knows.
- HVG flavor seurat_v3 with span HVG_SPAN (uns['hvg'] flavor and span, the seurat_v3 var columns);
- stand-ins for the integrations, no models run: obsm['X_scvi'], ['X_pca_harmony'] and
  ['X_seurat_rpca'] (the first N_LATENT PCs, scaled), and their UMAPs obsm['X_umap_scvi'],
  ['X_umap_harmony'] and ['X_umap_seurat_rpca'] (X_umap_pca rotated and shifted, so that each one
  differs); obsm['X_umap'] is a copy of X_umap_scvi (Leiden on neighbors_scvi, the default);
- Leiden stand-ins: obs['leiden_<res>'] for RESOLUTIONS, k-means on X_pca with the given number of
  clusters (labels '0', '1', ... by cluster size), obs['leiden'] a copy of the first;
- doublet stand-ins: obs['doublet_score'] (beta-distributed) and obs['predicted_doublet']
  (score > DOUBLET_THRESHOLD);
- obs['outlier'] (bool, N_OUTLIERS cells True, as with --filtering_keep_outliers);
- label stand-ins: obs['celltypist:<CELLTYPIST_MODEL>'] (one of CELLTYPIST_LABELS per k-means
  cluster) and obs['scanvi:<SCANVI_MODEL>'] (N_SCANVI_LABELS labels, each on at least one cell, more than the report's default
  of 50 shown, so the "other" grouping is exercised), each with its ':conf' column (uniform in
  [0.3, 1]);
- layers['ambient_corrected_decontx'] (floor(DECONTX_FACTOR * counts)), the decontX stand-in.

qc_clustering_minimal.h5ad: the PCA-only stage object of a run without doublet detection, labels or
kept outliers, one resolution: HVG flavor seurat (dispersions on X), X_pca, the PCA graph, X_umap_pca
and X_umap a copy of it (Leiden on neighbors_pca), obs['leiden'] only (k-means, as above), no
doublet, outlier or label columns, no decontX layer.

Values are rounded (N_DECIMALS) to keep the files small. obs strings are categorical, var/obs names
plain object strings, and no None is stored (DESIGN §9), so anndata 0.12.2 reads and writes the files.

Run with the pipeline's anndata generation, e.g. the conda environment of
modules/local/scanpy/hvgs/environment.yml (python 3.11, anndata 0.12.2, scanpy 1.11.4, pandas
2.3.2, numpy 2.2.6, scikit-misc 0.5.1, scikit-learn 1.7.1). The committed files were made on
osx-arm64 (OpenBLAS); PCA, UMAP and k-means may differ elsewhere, which the tests do not depend on.

The output is gzip-compressed.

Usage: python make_qc_clustering_fixtures.py <merged_small.h5ad> <output directory>
"""

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from sklearn.cluster import KMeans

N_CELLS_PER_SAMPLE = 150
N_GENES = 500
N_HVGS = 200
HVG_SPAN = 0.5
N_PCS = 20
N_NEIGHBORS_PCS = 15
N_LATENT = 10
RESOLUTIONS = {"0.5": 4, "1.0": 7}  # resolution label -> number of k-means clusters
DOUBLET_THRESHOLD = 0.25
N_OUTLIERS = 12
CELLTYPIST_MODEL = "Immune_All_Low"
CELLTYPIST_LABELS = ["T cells", "B cells", "NK cells", "Monocytes", "DC", "Plasma cells", "pDC"]
SCANVI_MODEL = "small_reference"
N_SCANVI_LABELS = 60
DECONTX_FACTOR = 0.9
N_DECIMALS = 4
SEED = 0


def kmeans_labels(coords: np.ndarray, n_clusters: int) -> pd.Categorical:
    """k-means clusters labelled '0', '1', ... from the largest to the smallest."""
    raw = KMeans(n_clusters=n_clusters, n_init=10, random_state=SEED).fit_predict(coords)
    sizes = pd.Series(raw).value_counts()
    rename = {cluster: str(rank) for rank, cluster in enumerate(sizes.index)}
    labels = [rename[c] for c in raw]
    return pd.Categorical(labels, categories=[str(i) for i in range(n_clusters)])


def rotate(coords: np.ndarray, degrees: float, shift: float) -> np.ndarray:
    angle = np.deg2rad(degrees)
    rotation = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    return (coords @ rotation.T + shift).astype(np.float32)


def assert_no_none(value, where: str) -> None:
    if value is None:
        raise AssertionError(f"None at {where}")
    if isinstance(value, dict):
        for key, item in value.items():
            assert_no_none(item, f"{where}/{key}")


def base_object(source: str, flavor: str) -> ad.AnnData:
    full = ad.read_h5ad(source)
    rng = np.random.default_rng(SEED)
    keep = []
    for sample in sorted(full.obs["sample"].astype(str).unique()):
        idx = np.flatnonzero(full.obs["sample"].astype(str).to_numpy() == sample)
        keep.extend(np.sort(rng.choice(idx, N_CELLS_PER_SAMPLE, replace=False)))
    adata = full[np.array(keep)].copy()
    adata.X = sp.csr_matrix(adata.X, dtype=np.float32)

    # SCANPY_QC on all genes
    adata.var["mt"] = adata.var_names.str.lower().str.startswith("mt-")
    adata.var["ribo"] = adata.var_names.str.lower().str.startswith(("rps", "rpl"))
    adata.var["hb"] = adata.var_names.str.lower().str.contains("^hb[^(p)]")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], inplace=True, percent_top=None, log1p=True)

    # The genes detected in the most cells
    detected = np.asarray((adata.X > 0).sum(axis=0)).ravel()
    genes = np.sort(np.argsort(-detected, kind="stable")[:N_GENES])
    adata = adata[:, genes].copy()
    adata.layers["counts"] = adata.X.copy()

    # SCANPY_LOGNORMALIZE
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    del adata.uns["log1p"]
    adata.X.data = np.round(adata.X.data, N_DECIMALS)

    # SCANPY_HVGS (no batch key, no subset)
    if flavor == "seurat_v3":
        sc.pp.highly_variable_genes(adata, flavor="seurat_v3", n_top_genes=N_HVGS, layer="counts", span=HVG_SPAN)
        adata.uns["hvg"]["span"] = HVG_SPAN
    else:
        sc.pp.highly_variable_genes(adata, flavor="seurat", n_top_genes=N_HVGS)

    # SCANPY_PCA
    sc.pp.pca(adata, n_comps=N_PCS, random_state=SEED)
    adata.obsm["X_pca"] = np.round(adata.obsm["X_pca"], N_DECIMALS).astype(np.float32)
    adata.varm["PCs"] = np.round(adata.varm["PCs"], N_DECIMALS)

    # SCANPY_NEIGHBORS / SCANPY_UMAP on the PCA
    sc.pp.neighbors(adata, use_rep="X_pca", n_pcs=N_NEIGHBORS_PCS, key_added="neighbors_pca", random_state=SEED)
    sc.tl.umap(adata, neighbors_key="neighbors_pca", random_state=SEED)
    adata.obsm["X_umap_pca"] = np.round(adata.obsm.pop("X_umap"), N_DECIMALS).astype(np.float32)
    adata.uns.pop("umap", None)
    for key in list(adata.obsp.keys()):
        del adata.obsp[key]
    return adata


def finish(adata: ad.AnnData, output: Path) -> None:
    for col in adata.obs.columns:
        if adata.obs[col].dtype == object:
            adata.obs[col] = adata.obs[col].astype("category")
    for key, value in adata.uns.items():
        assert_no_none(value, f"uns/{key}")
    adata.write_h5ad(output, compression="gzip")
    print(
        f"{output}: {adata.n_obs} cells x {adata.n_vars} genes; obs {list(adata.obs.columns)}; "
        f"obsm {list(adata.obsm.keys())}; layers {list(adata.layers.keys())}; uns {list(adata.uns.keys())}"
    )


def small(source: str, output: Path) -> None:
    adata = base_object(source, "seurat_v3")
    rng = np.random.default_rng(SEED + 1)
    latent = adata.obsm["X_pca"][:, :N_LATENT]

    # Integration stand-ins
    adata.obsm["X_scvi"] = np.round(latent / 10, N_DECIMALS).astype(np.float32)
    adata.obsm["X_pca_harmony"] = np.round(latent * 0.9, N_DECIMALS).astype(np.float32)
    adata.obsm["X_seurat_rpca"] = np.round(latent * 1.1, N_DECIMALS).astype(np.float32)
    adata.obsm["X_umap_scvi"] = np.round(rotate(adata.obsm["X_umap_pca"], 90, 5.0), N_DECIMALS)
    adata.obsm["X_umap_harmony"] = np.round(rotate(adata.obsm["X_umap_pca"], 180, -5.0), N_DECIMALS)
    adata.obsm["X_umap_seurat_rpca"] = np.round(rotate(adata.obsm["X_umap_pca"], 270, 2.0), N_DECIMALS)
    adata.obsm["X_umap"] = adata.obsm["X_umap_scvi"].copy()

    # Leiden stand-ins: one column per resolution, 'leiden' a copy of the first
    for res, n_clusters in RESOLUTIONS.items():
        adata.obs[f"leiden_{res}"] = kmeans_labels(adata.obsm["X_pca"], n_clusters)
    adata.obs["leiden"] = adata.obs[f"leiden_{next(iter(RESOLUTIONS))}"].copy()

    # Doublet and outlier stand-ins
    adata.obs["doublet_score"] = np.round(rng.beta(1.5, 8.0, adata.n_obs), N_DECIMALS)
    adata.obs["predicted_doublet"] = adata.obs["doublet_score"].to_numpy() > DOUBLET_THRESHOLD
    outlier = np.zeros(adata.n_obs, dtype=bool)
    outlier[rng.choice(adata.n_obs, N_OUTLIERS, replace=False)] = True
    adata.obs["outlier"] = outlier

    # Label stand-ins
    clusters = adata.obs["leiden_1.0"].astype(int).to_numpy()
    celltypist_col = f"celltypist:{CELLTYPIST_MODEL}"
    adata.obs[celltypist_col] = pd.Categorical([CELLTYPIST_LABELS[c % len(CELLTYPIST_LABELS)] for c in clusters])
    adata.obs[f"{celltypist_col}:conf"] = np.round(rng.uniform(0.3, 1.0, adata.n_obs), N_DECIMALS)
    scanvi_col = f"scanvi:{SCANVI_MODEL}"
    # Every label at least once, the other cells with skewed frequencies (a few large labels, many small ones)
    weights = 1.0 / np.arange(1, N_SCANVI_LABELS + 1)
    scanvi_labels = rng.permutation(np.concatenate([
        np.arange(N_SCANVI_LABELS),
        rng.choice(N_SCANVI_LABELS, adata.n_obs - N_SCANVI_LABELS, p=weights / weights.sum()),
    ]))
    adata.obs[scanvi_col] = pd.Categorical([f"Type {i + 1:02d}" for i in scanvi_labels])
    adata.obs[f"{scanvi_col}:conf"] = np.round(rng.uniform(0.3, 1.0, adata.n_obs), N_DECIMALS)

    # decontX stand-in
    adata.layers["ambient_corrected_decontx"] = sp.csr_matrix(
        np.floor(DECONTX_FACTOR * adata.layers["counts"].toarray()), dtype=np.float32
    )
    finish(adata, output)


def minimal(source: str, output: Path) -> None:
    adata = base_object(source, "seurat")
    adata.obsm["X_umap"] = adata.obsm["X_umap_pca"].copy()
    adata.obs["leiden"] = kmeans_labels(adata.obsm["X_pca"], next(iter(RESOLUTIONS.values())))
    finish(adata, output)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out_dir = Path(sys.argv[2])
    small(sys.argv[1], out_dir / "qc_clustering_small.h5ad")
    minimal(sys.argv[1], out_dir / "qc_clustering_minimal.h5ad")
