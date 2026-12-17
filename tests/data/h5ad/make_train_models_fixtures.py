#!/usr/bin/env python3
"""Write the fixtures of the train_models tests (modules/local/{adata/trainsplit,celltypes/celltypist_train,
celltypes/evaluate,report/train_models}, tests/train_models.nf.test):
tests/data/h5ad/train_models_small.h5ad, train_models_x_only.h5ad and train_models_predictions.h5ad.

train_models_small.h5ad stands in for an annotated reference written by this pipeline: integer raw counts in layers['counts'] and
log-normalised values in X (so the stage's automatic counts choice must take the layer). Synthetic, no source
data:
- 600 cells (obs_names cell_000, ...);
- obs 'cell_type', the labels (categorical): 'T cell' (200 cells), 'Monocyte' (170), 'B cell' (160),
  'NK cell' (30, below the default --train_min_cells_per_label of 50, so it is dropped), 'unknown' (35,
  the default --train_unknown_label) and missing values (5); together 40 unlabelled cells;
- obs 'donor' (categorical): 6 donors, d1 to d6, each with cells of every label (for
  --train_test_split_by donor; a group split with the default test fraction 0.25 needs 4 groups);
- obs 'batch' (categorical): 'b1' for d1 to d3, 'b2' for d4 to d6, with a mild batch effect on every gene;
- genes: MARKERS_PER_LABEL planted marker genes per label (e.g. TCELL01, 8-fold higher in that label) and
  background genes GENE001, ..., N_GENES in total; var 'gene_ids' holds made-up ids (ID00001, ...);
- counts: per cell Poisson(gene mean x label profile x batch effect x cell size factor), stored as
  integer-valued float32 CSR in layers['counts']; X is log1p of the counts scaled to 1e4 per cell
  (CSR float32), no uns['log1p'] (scanpy stores base None there; DESIGN §9). Every cell has counts.

train_models_x_only.h5ad: every third cell of train_models_small.h5ad (200 cells; T cell 67, Monocyte 57,
B cell 53, NK cell 10, 13 unlabelled), the integer counts in X and no layers, for the counts choice without
a counts layer.

train_models_predictions.h5ad: predicted and true labels of 90 test cells, obs only (no genes), for
CELLTYPES_EVALUATE: obs 'label_true' ('T cell' 40, 'Monocyte' 25, 'B cell' 20, 'unknown' 5) and
'celltypist:reference_eval' (PREDICTION_ERRORS: wrong labels, one missing prediction and a predicted
label that is not a true label, 'NK cell'), both categorical.

Run with the pipeline's anndata generation (anndata 0.12.2, pandas 2.3, numpy 2.2), e.g. the conda
environment of modules/local/adata/trainsplit, from the repository root:

    python tests/data/h5ad/make_train_models_fixtures.py
"""

import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

SEED = 0
# More than CellTypist's top_genes (300): its feature selection needs at least that many genes
N_GENES = 320
MARKERS_PER_LABEL = 8
MARKER_FOLD = 8.0
# Cells per label; None is a missing label
LABEL_SIZES = {"T cell": 200, "Monocyte": 170, "B cell": 160, "NK cell": 30, "unknown": 35, None: 5}
MARKER_PREFIX = {"T cell": "TCELL", "Monocyte": "MONO", "B cell": "BCELL", "NK cell": "NKCELL"}
DONORS = {"d1": "b1", "d2": "b1", "d3": "b1", "d4": "b2", "d5": "b2", "d6": "b2"}
# Spread of the per-batch effect on each gene (log scale)
BATCH_SD = 0.2
# train_models_predictions.h5ad: cells per true label, and per true label the wrong predictions
# (predicted label: cells; None is a missing prediction); every other cell is predicted correctly
PREDICTION_TRUTH = {"T cell": 40, "Monocyte": 25, "B cell": 20, "unknown": 5}
PREDICTION_ERRORS = {"T cell": {"Monocyte": 3, None: 1}, "Monocyte": {"NK cell": 2}, "B cell": {"T cell": 2}}
PREDICTION_COL = "celltypist:reference_eval"

# nf-core pipelines lint (template_strings) flags this pattern in every tracked file read as text, binary
# files included; the compressed bytes of an h5ad can contain it by chance. gzip level 9 gives a file
# without it (the default level 4 does not), and every written file is checked
TEMPLATE_STRING = re.compile(r"[^$]{{[^:}]*}}")
GZIP_LEVEL = 9

ROOT = Path(__file__).resolve().parents[3]
H5AD_DIR = ROOT / "tests" / "data" / "h5ad"


def gene_names() -> list[str]:
    markers = [f"{prefix}{i:02d}" for prefix in MARKER_PREFIX.values() for i in range(1, MARKERS_PER_LABEL + 1)]
    return markers + [f"GENE{i:03d}" for i in range(1, N_GENES - len(markers) + 1)]


def lognormalise(counts: sp.csr_matrix) -> sp.csr_matrix:
    """log1p of the counts scaled to 1e4 per cell (sc.pp.normalize_total(target_sum=1e4) + sc.pp.log1p)."""
    totals = np.asarray(counts.sum(axis=1)).ravel()
    scaled = sp.diags((1e4 / np.maximum(totals, 1)).astype(np.float32)) @ counts
    scaled = sp.csr_matrix(scaled, dtype=np.float32)
    scaled.data = np.log1p(scaled.data)
    return scaled


def make_adata(rng: np.random.Generator) -> ad.AnnData:
    genes = gene_names()
    n_genes = len(genes)
    gene_mean = rng.lognormal(mean=0.0, sigma=0.8, size=n_genes)
    batch_effect = {batch: rng.lognormal(0.0, BATCH_SD, n_genes) for batch in sorted(set(DONORS.values()))}
    # Unlabelled cells (unknown or missing) are drawn from the labelled profiles, as in real data
    labelled = [label for label in MARKER_PREFIX]
    profile = {}
    for label, prefix in MARKER_PREFIX.items():
        profile[label] = np.where([gene.startswith(prefix) for gene in genes], MARKER_FOLD, 1.0)

    labels = [label for label, size in LABEL_SIZES.items() for _ in range(size)]
    # Donors in turn, so every label has cells from every donor
    donors = [list(DONORS)[i % len(DONORS)] for i in range(len(labels))]
    blocks = []
    for label, donor in zip(labels, donors):
        source = label if label in profile else labelled[rng.integers(len(labelled))]
        mean = gene_mean * profile[source] * batch_effect[DONORS[donor]] * rng.lognormal(0.0, 0.2)
        blocks.append(rng.poisson(mean))

    obs = pd.DataFrame(
        {
            "cell_type": pd.Categorical(labels, categories=[label for label in LABEL_SIZES if label is not None]),
            "donor": pd.Categorical(donors),
            "batch": pd.Categorical([DONORS[donor] for donor in donors]),
        },
        index=pd.Index([f"cell_{i:03d}" for i in range(len(labels))]),
    )
    var = pd.DataFrame({"gene_ids": [f"ID{i:05d}" for i in range(1, n_genes + 1)]}, index=pd.Index(genes))
    counts = sp.csr_matrix(np.vstack(blocks).astype(np.float32))
    if np.any(np.asarray(counts.sum(axis=1)).ravel() == 0):
        raise RuntimeError("a cell without counts; change SEED")
    adata = ad.AnnData(X=lognormalise(counts), obs=obs, var=var)
    adata.layers["counts"] = counts
    return adata


def make_predictions() -> ad.AnnData:
    truth, predicted = [], []
    for label, size in PREDICTION_TRUTH.items():
        wrong = [prediction for prediction, n in PREDICTION_ERRORS.get(label, {}).items() for _ in range(n)]
        truth += [label] * size
        # The unlabelled cells get some prediction, which is not evaluated
        predicted += wrong + [label if label != "unknown" else "T cell"] * (size - len(wrong))
    obs = pd.DataFrame(
        {"label_true": pd.Categorical(truth), PREDICTION_COL: pd.Categorical(predicted)},
        index=pd.Index([f"test_{i:03d}" for i in range(len(truth))]),
    )
    return ad.AnnData(obs=obs)


def write(adata: ad.AnnData, name: str) -> None:
    path = H5AD_DIR / name
    adata.write_h5ad(path, compression="gzip", compression_opts=GZIP_LEVEL)
    matches = [m.start() for m in TEMPLATE_STRING.finditer(path.read_bytes().decode("latin1"))]
    if matches:
        raise RuntimeError(f"{path} matches nf-core's template_strings pattern at byte(s) {matches}; change GZIP_LEVEL")


def main() -> None:
    adata = make_adata(np.random.default_rng(SEED))
    write(adata, "train_models_small.h5ad")
    x_only = adata[::3].copy()
    x_only.X = x_only.layers["counts"]
    del x_only.layers["counts"]
    write(x_only, "train_models_x_only.h5ad")
    write(make_predictions(), "train_models_predictions.h5ad")
    print(adata)
    print(adata.obs.groupby(["cell_type", "donor"], observed=True, dropna=False).size().unstack(fill_value=0))


if __name__ == "__main__":
    main()
