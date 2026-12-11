#!/usr/bin/env python3
"""Write the small h5ad test fixtures (tests/data/h5ad/).

Source: two public test samples of nf-core/test-datasets, branch scdownstream, commit 4d8b997:
  https://raw.githubusercontent.com/nf-core/test-datasets/4d8b9974c14cf11280d29bfe16f94e284793e499/pbmc/SRR28679756_filtered_matrix.h5ad
  https://raw.githubusercontent.com/nf-core/test-datasets/4d8b9974c14cf11280d29bfe16f94e284793e499/pbmc/SRR28679759_filtered_matrix.h5ad
(384 cells x 3000 genes each, raw counts in X, gene symbols as var_names and in var['symbols'],
obs with the synthetic columns synthetic_donor, synthetic_condition, synthetic_label).

Fixtures:
- SRR28679756_small.h5ad, SRR28679759_small.h5ad: N_CELLS cells drawn at random (fixed seed, kept in
  their original order) with all genes, obs and var as in the source, X as CSR float32. Module and
  subworkflow tests from DESIGN §11 step 4a on use these (DESIGN §10, "Small fixtures").
- unify_input.h5ad: the first UNIFY_CELLS cells and the UNIFY_GENES genes with the most counts of
  SRR28679756_small, set up to exercise ADATA_UNIFY (tests of modules/local/adata/unify):
  - var_names are the gene symbols, not unique: DUPLICATE_SYMBOL on the first three genes (one symbol,
    three columns) and ISOFORM_SYMBOLS on the next three ('ISO', 'ISO.1', 'ISO.2': one gene after
    --aggregate_isoforms); var['gene_ids'] holds unique placeholder ids (GENE0001, ...) and
    var['gene_symbol'] the same symbols as the var_names, both symbol_col values other than 'index';
  - X holds log-normalised values (as after a previous analysis), layers['counts'] the raw counts,
    layers['ambient_corrected_decontx'] a stand-in for decontX's corrected counts
    (floor(DECONTX_FACTOR * counts));
  - obs['cell_type'] cycles through CELL_TYPES (with 'NA' and the custom unknown label 'Unassigned');
    obs['cell_type_unknown'] is the same with 'unknown' in place of 'NA' (a label column that
    holds both 'unknown' and the custom unknown label 'Unassigned'); the source's obs['sample'] ('SRR28679756') is kept;
    obs['synthetic_label'] is OVERWRITE_LABEL for every cell, unlike the source's TypeA / TypeB (for
    ADATA_ADD_OBS_OBSM's overwrite test);
  - obsm['X_pca'], varm['PCs'] and uns['log1p'] are placeholders that ADATA_UNIFY removes.
- merged_small.h5ad: both *_small objects as ADATA_MERGE writes them (the input of the clustering
  steps, tests of modules/local/scanpy/{lognormalize,hvgs,pca,neighbors,umap,leiden} and
  modules/local/adata/publish): obs_names '<sample>_<barcode>', obs 'batch'
  ('<synthetic_donor>_<sample>', as ADATA_UNIFY with batch_col synthetic_donor), 'label'
  ('unknown') and 'sample' (categorical, sorted columns), the genes both samples have (var without
  columns, as anndata's concat leaves it), the raw counts in X as CSR float32, no layers.

The h5ad files are gzip-compressed. Run with the pipeline's anndata generation (anndata 0.12.2,
pandas 2.3.2, numpy 2.2.6: the base image docker.io/gcfntnu/scanpy:1.11.4 or a conda environment
with those versions), so that the files are what the pipeline's images read and write.

Usage: python make_fixtures.py <directory with the two source h5ad files> <output directory>
"""

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

SAMPLES = ["SRR28679756", "SRR28679759"]
N_CELLS = 300
SEED = 0

UNIFY_CELLS = 60
UNIFY_GENES = 200
DUPLICATE_SYMBOL = "DUPGENE"
ISOFORM_SYMBOLS = ["ISO", "ISO.1", "ISO.2"]
DECONTX_FACTOR = 0.9
CELL_TYPES = ["T cells", "B-cells", "NA", "Unassigned", "Monocytes"]
OVERWRITE_LABEL = "TypeC"


def small(adata: ad.AnnData, rng: np.random.Generator) -> ad.AnnData:
    cells = np.sort(rng.choice(adata.n_obs, size=N_CELLS, replace=False))
    sub = adata[cells].copy()
    sub.X = sp.csr_matrix(sub.X, dtype=np.float32)
    return sub


def unify_input(adata: ad.AnnData) -> ad.AnnData:
    sub = adata[:UNIFY_CELLS].copy()
    counts = sp.csr_matrix(sub.X, dtype=np.float32)
    gene_totals = np.asarray(counts.sum(axis=0)).ravel()
    genes = np.sort(np.argsort(-gene_totals, kind="stable")[:UNIFY_GENES])
    counts = counts[:, genes]

    symbols = sub.var_names[genes].astype(str).tolist()
    symbols[0:3] = [DUPLICATE_SYMBOL] * 3
    symbols[3:6] = ISOFORM_SYMBOLS
    var = pd.DataFrame(
        {"gene_ids": [f"GENE{i + 1:04d}" for i in range(len(genes))], "gene_symbol": symbols},
        index=pd.Index(symbols, name=None),
    )

    obs = sub.obs[["sample", "synthetic_donor", "synthetic_condition"]].copy()
    obs["cell_type"] = [CELL_TYPES[i % len(CELL_TYPES)] for i in range(sub.n_obs)]
    obs["cell_type_unknown"] = obs["cell_type"].replace({"NA": "unknown"})
    obs["synthetic_label"] = OVERWRITE_LABEL

    decontx = counts.copy()
    decontx.data = np.floor(decontx.data * DECONTX_FACTOR).astype(np.float32)
    decontx.eliminate_zeros()

    lognorm = counts.copy()
    totals = np.asarray(counts.sum(axis=1)).ravel()
    totals[totals == 0] = 1
    lognorm = sp.csr_matrix(sp.diags(1e4 / totals) @ lognorm, dtype=np.float32)
    lognorm.data = np.log1p(lognorm.data)

    # var_names are deliberately not unique (anndata warns)
    out = ad.AnnData(
        X=lognorm,
        obs=obs,
        var=var,
        layers={"counts": counts, "ambient_corrected_decontx": decontx},
        obsm={"X_pca": np.zeros((sub.n_obs, 2), dtype=np.float32)},
        varm={"PCs": np.zeros((len(genes), 2), dtype=np.float32)},
        uns={"log1p": {"base": "e"}},
    )
    return out


def merged_small(smalls: dict[str, ad.AnnData]) -> ad.AnnData:
    parts = []
    for sample in SAMPLES:
        sub = smalls[sample]
        obs = pd.DataFrame(
            {
                "batch": (sub.obs["synthetic_donor"].astype(str) + "_" + sample).to_numpy(),
                "label": "unknown",
                "sample": sample,
            },
            index=pd.Index((sample + "_" + sub.obs["source_barcode"].astype(str)).to_numpy(), name=None),
        )
        parts.append(ad.AnnData(X=sp.csr_matrix(sub.X, dtype=np.float32), obs=obs, var=pd.DataFrame(index=sub.var_names.copy())))
    merged = ad.concat(parts, join="inner", merge="same")
    merged.X = sp.csr_matrix(merged.X, dtype=np.float32)
    for col in merged.obs.columns:
        merged.obs[col] = merged.obs[col].astype("category")
    return merged


def main(source_dir: str, outdir: str) -> None:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    smalls = {}
    for sample in SAMPLES:
        adata = ad.read_h5ad(Path(source_dir) / f"{sample}_filtered_matrix.h5ad")
        smalls[sample] = small(adata, rng)
        smalls[sample].write_h5ad(out / f"{sample}_small.h5ad", compression="gzip")
        print(f"{sample}_small.h5ad: {smalls[sample].n_obs} cells x {smalls[sample].n_vars} genes")

    unify = unify_input(smalls[SAMPLES[0]])
    unify.write_h5ad(out / "unify_input.h5ad", compression="gzip")
    print(f"unify_input.h5ad: {unify.n_obs} cells x {unify.n_vars} genes")

    merged = merged_small(smalls)
    merged.write_h5ad(out / "merged_small.h5ad", compression="gzip")
    print(f"merged_small.h5ad: {merged.n_obs} cells x {merged.n_vars} genes")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
