#!/usr/bin/env python3
"""Train the small scVI and scANVI test models (tests/data/models/{scvi_small,scanvi_small}/model.pt).

Source: tests/data/h5ad/merged_small.h5ad (tests/data/h5ad/make_fixtures.py; 600 cells x 3000 genes,
raw counts in X, obs batch / label / sample, label 'unknown' for every cell).

- Genes: the N_GENES genes detected in the most cells (ties in the file's order), in the file's
  order. The pipeline test data keeps only about 1000 genes after its per-sample filtering and
  the merge; the most widely detected genes of the fixture are nearly all among them, so the
  models also work as references for the pipeline tests (--scvi_model / --scanvi_model; the
  scANVI query refuses a query with less than half of the model's genes).
- scvi_small: SCVI.setup_anndata(layer='counts', batch_key='batch') on the counts, a small
  architecture (N_HIDDEN, N_LAYERS, N_LATENT), SCVI_EPOCHS epochs, seed SEED.
- Labels: the fixture has none, so the cells get cluster labels: k-means (N_CLUSTERS, seed SEED)
  on the scVI latent space, 'cluster_0', 'cluster_1', ...; every UNLABELLED_EVERY-th cell is
  'unknown' (unlabelled), so scANVI trains semi-supervised as in the pipeline.
- scanvi_small: SCANVI.from_scvi_model(scvi_small, labels_key='label', unlabeled_category='unknown'),
  SCANVI_EPOCHS epochs. The model folder's name is the model name the pipeline gives a reference
  scANVI model, so the query's prediction columns are scanvi:scanvi_small.

- labelled_small.h5ad: CELLS_PER_BATCH cells of every batch (the first ones), all genes, for the
  module tests that train scANVI on labels or drop cells without counts: obs batch / sample, label
  (the k-means labels above), the counts in layers['counts'] and log-normalised X (log1p of the
  counts scaled to the median total count, as SCANPY_LOGNORMALIZE writes it), and the first
  N_ZERO_CELLS cells without any counts (their rows are zero in X and the layer).

The models are saved without the AnnData (model.pt only). The k-means labels and the latent space
depend on the BLAS library and the CPU, so retraining gives different but equally valid models;
the tests assert keys, shapes and cell counts, not values.

Run in the scvi-tools conda environment of modules/local/scvitools/scvi/environment.yml. The
committed models were made with: python 3.13.5, scvi-tools 1.3.3, anndata 0.12.1, pandas 2.3.1,
numpy 2.2.6, torch 2.7.1 (CPU), lightning 2.5.2, scikit-learn 1.7.1 (conda-forge, osx-arm64).

The output is gzip-compressed and written with anndata 0.12.1 (the scvi-tools images'), which the
pipeline's anndata 0.12.2 reads.

Usage: python make_models.py <merged_small.h5ad> <output directory>
"""

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp
import scvi
import torch
from scvi.model import SCANVI, SCVI
from sklearn.cluster import KMeans

N_GENES = 500
N_HIDDEN = 32
N_LAYERS = 1
N_LATENT = 8
SCVI_EPOCHS = 30
SCANVI_EPOCHS = 10
N_CLUSTERS = 4
UNLABELLED_EVERY = 5
SEED = 0
CELLS_PER_BATCH = 20
N_ZERO_CELLS = 3

BATCH_KEY = "batch"
LABELS_KEY = "label"
UNLABELLED = "unknown"


def labelled_small(full: ad.AnnData, labels) -> ad.AnnData:
    cells = np.concatenate(
        [np.flatnonzero(full.obs[BATCH_KEY].to_numpy() == batch)[:CELLS_PER_BATCH] for batch in full.obs[BATCH_KEY].cat.categories]
    )
    cells.sort()
    sub = full[cells].copy()
    counts = sp.csr_matrix(sub.X, dtype=np.float32)
    counts = sp.lil_matrix(counts)
    counts[:N_ZERO_CELLS, :] = 0
    counts = sp.csr_matrix(counts, dtype=np.float32)
    counts.eliminate_zeros()

    totals = np.asarray(counts.sum(axis=1)).ravel()
    target = np.median(totals[totals > 0])
    scale = np.divide(target, totals, out=np.zeros_like(totals), where=totals > 0)
    lognorm = sp.csr_matrix(sp.diags(scale) @ counts, dtype=np.float32)
    lognorm.data = np.log1p(lognorm.data)

    obs = sub.obs[[BATCH_KEY, "sample"]].copy()
    obs[LABELS_KEY] = labels.loc[sub.obs_names].astype("category")
    return ad.AnnData(X=lognorm, obs=obs, var=sub.var.copy(), layers={"counts": counts})


def main(source: str, outdir: str) -> None:
    out = Path(outdir)
    scvi.settings.seed = SEED
    torch.use_deterministic_algorithms(True)

    full = ad.read_h5ad(source)
    adata = full
    detected = np.asarray((adata.X > 0).sum(axis=0)).ravel()
    genes = np.sort(np.argsort(-detected, kind="stable")[:N_GENES])
    adata = adata[:, genes].copy()
    adata.layers["counts"] = adata.X.copy()
    print(f"{adata.n_obs} cells x {adata.n_vars} genes (detected in at least {detected[genes].min()} cells)")

    SCVI.setup_anndata(adata, layer="counts", batch_key=BATCH_KEY)
    scvi_model = SCVI(adata, n_hidden=N_HIDDEN, n_layers=N_LAYERS, n_latent=N_LATENT)
    scvi_model.train(max_epochs=SCVI_EPOCHS, accelerator="cpu")
    scvi_model.save(out / "scvi_small", overwrite=True)

    latent = scvi_model.get_latent_representation()
    clusters = KMeans(n_clusters=N_CLUSTERS, random_state=SEED, n_init=10).fit_predict(latent)
    labels = np.array([f"cluster_{c}" for c in clusters], dtype=object)
    labels[::UNLABELLED_EVERY] = UNLABELLED
    adata.obs[LABELS_KEY] = labels
    print(adata.obs[LABELS_KEY].value_counts().to_string())

    scanvi_model = SCANVI.from_scvi_model(scvi_model, labels_key=LABELS_KEY, unlabeled_category=UNLABELLED)
    scanvi_model.train(max_epochs=SCANVI_EPOCHS, accelerator="cpu")
    scanvi_model.save(out / "scanvi_small", overwrite=True)

    labelled = labelled_small(full, adata.obs[LABELS_KEY])
    labelled.write_h5ad(out / "labelled_small.h5ad", compression="gzip")
    print(f"labelled_small.h5ad: {labelled.n_obs} cells x {labelled.n_vars} genes")

    for name in ["scvi_small", "scanvi_small"]:
        size = (out / name / "model.pt").stat().st_size
        print(f"{name}/model.pt: {size / 1024:.0f} KB")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
