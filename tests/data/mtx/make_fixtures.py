#!/usr/bin/env python3
"""Write the Matrix Market test fixtures of SCANPY_READMTX (tests/data/mtx/<variant>/).

No public Matrix Market test data of the right size exists, so the fixtures are cut from a public
test sample: nf-core/test-datasets, branch scdownstream, commit 4d8b997,
pbmc/SRR28679759_filtered_matrix.h5ad
(https://raw.githubusercontent.com/nf-core/test-datasets/4d8b9974c14cf11280d29bfe16f94e284793e499/pbmc/SRR28679759_filtered_matrix.h5ad).

Two data sets:
- v3 is the whole sample (384 cells x 3000 genes): its counts, cell names (as barcodes) and gene
  symbols are the source's, so it loads to the same X, cells and genes as the source h5ad, and it
  is big enough for scrublet's defaults in the pipeline test;
- the small variants (legacy, legacy_gz, csv, mixed) hold the N_CELLS cells with the most counts and the
  N_GENES genes with the most counts among them. The source has no mitochondrial genes, so 13 of
  these genes are renamed to the mitochondrial protein-coding genes (MT-ND1, ...), so that the QC
  metrics see some.
In both, the gene ids (column 1) are placeholders GENE0001, ... (the source has gene symbols only),
and two "Antibody Capture" features (with counts) are added to the variants that have a
feature_types column, so that the reader's Gene Expression filter is tested.

Layouts (index = symbols, gene_ids, feature_types where given):
- v3:        matrix.mtx.gz, features.tsv.gz (3 columns), barcodes.tsv.gz  (scanpy's v3 layout)
- legacy:    matrix.mtx, genes.tsv (2 columns), barcodes.tsv               (scanpy's legacy layout)
- legacy_gz: matrix.mtx.gz, genes.tsv.gz, barcodes.tsv.gz                  (gzipped legacy)
- csv:       matrix.mtx.gz, features.csv and barcodes.csv with a header row
- mixed:     matrix.mtx.gz, an uncompressed 1-column features.tsv (symbols) with a header row,
             barcodes.tsv.gz                                               (mixed compression)
The four small variants load to the same cells, gene names and counts.

One more small variant for SCANPY_FILTER's tests, not a reader layout:
- mt_sparse: as legacy_gz, but the MT- genes keep their counts only in every fifth cell, so the
             median and MAD of pct_counts_mt are 0

The output is deterministic (sorted entries, gzip without time stamp or file name).

Usage: python make_fixtures.py <SRR28679759_filtered_matrix.h5ad> <output directory>
"""

import gzip
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

N_CELLS = 150
N_GENES = 120
MT_GENES = [
    "MT-ND1", "MT-ND2", "MT-CO1", "MT-CO2", "MT-ATP8", "MT-ATP6", "MT-CO3",
    "MT-ND3", "MT-ND4L", "MT-ND4", "MT-ND5", "MT-ND6", "MT-CYB",
]
# Rank (by counts) of the first gene renamed to an MT- gene, so that the MT- share stays moderate
MT_FIRST_RANK = 20
ANTIBODY_FEATURES = ["CD3_TotalSeqB", "CD19_TotalSeqB"]


def write_text(path: Path, text: str) -> None:
    data = text.encode()
    if path.suffix == ".gz":
        with open(path, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as f:
            f.write(data)
    else:
        path.write_bytes(data)


def mtx_text(matrix: sp.coo_matrix) -> str:
    """Integer coordinate Matrix Market text, features x barcodes, entries sorted by column then row."""
    order = np.lexsort((matrix.row, matrix.col))
    lines = [
        "%%MatrixMarket matrix coordinate integer general",
        f"{matrix.shape[0]} {matrix.shape[1]} {matrix.nnz}",
    ]
    lines += [
        f"{r + 1} {c + 1} {int(v)}"
        for r, c, v in zip(matrix.row[order], matrix.col[order], matrix.data[order])
    ]
    return "\n".join(lines) + "\n"


def table_text(rows: list[list[str]], sep: str, header: list[str] | None = None) -> str:
    lines = [sep.join(header)] if header else []
    lines += [sep.join(row) for row in rows]
    return "\n".join(lines) + "\n"


def antibody_counts(n_cells: int) -> sp.csr_matrix:
    """A fixed pattern, so the antibody features are not empty."""
    rng = np.random.default_rng(0)
    return sp.csr_matrix(rng.poisson(3, size=(n_cells, len(ANTIBODY_FEATURES))))


def features(gene_ids: list[str], symbols: list[str]) -> tuple[list[list[str]], list[list[str]]]:
    """3-column features (with the antibody features) and 2-column genes rows."""
    features_3 = [[i, s, "Gene Expression"] for i, s in zip(gene_ids, symbols)]
    features_3 += [[f, f, "Antibody Capture"] for f in ANTIBODY_FEATURES]
    genes_2 = [[i, s] for i, s in zip(gene_ids, symbols)]
    return features_3, genes_2


def main(source: str, outdir: str) -> None:
    adata = ad.read_h5ad(source)
    counts = sp.csr_matrix(adata.X)
    out = Path(outdir)

    # v3: the whole sample
    full_ids = [f"GENE{i + 1:04d}" for i in range(adata.n_vars)]
    full_features_3, _ = features(full_ids, adata.var_names.astype(str).tolist())
    full_barcodes = [[b] for b in adata.obs_names.astype(str)]
    full_matrix = sp.vstack([counts.T, antibody_counts(adata.n_obs).T]).tocoo()
    v3 = {
        "matrix.mtx.gz": mtx_text(full_matrix),
        "features.tsv.gz": table_text(full_features_3, "\t"),
        "barcodes.tsv.gz": table_text(full_barcodes, "\t"),
    }
    (out / "v3").mkdir(parents=True, exist_ok=True)
    for name, text in v3.items():
        write_text(out / "v3" / name, text)
    print(f"v3: {adata.n_obs} cells x {adata.n_vars} genes, {counts.nnz} non-zero entries")

    # The small variants
    cell_totals = np.asarray(counts.sum(axis=1)).ravel()
    cells = np.sort(np.argsort(-cell_totals, kind="stable")[:N_CELLS])
    sub = counts[cells]
    gene_totals = np.asarray(sub.sum(axis=0)).ravel()
    ranked = np.argsort(-gene_totals, kind="stable")[:N_GENES]
    genes = np.sort(ranked)
    sub = sub[:, genes]

    symbols = adata.var_names[genes].astype(str).tolist()
    # The MT- genes replace the genes ranked MT_FIRST_RANK, MT_FIRST_RANK + 1, ... by counts
    renamed = ranked[MT_FIRST_RANK:MT_FIRST_RANK + len(MT_GENES)]
    for gene, mt in zip(renamed, MT_GENES):
        symbols[int(np.searchsorted(genes, gene))] = mt
    gene_ids = [f"GENE{i + 1:04d}" for i in range(len(genes))]
    barcode_rows = [[b] for b in adata.obs_names[cells].astype(str)]

    gex = sub.T.tocoo()  # features x barcodes
    with_antibody = sp.vstack([sub.T, antibody_counts(len(cells)).T]).tocoo()
    features_3, genes_2 = features(gene_ids, symbols)

    # mt_sparse: MT- counts only in every fifth cell
    mt_columns = [int(np.searchsorted(genes, g)) for g in renamed]
    sparse_mt = sub.tolil()
    for row in range(sparse_mt.shape[0]):
        if row % 5:
            for col in mt_columns:
                sparse_mt[row, col] = 0
    sparse_mt = sparse_mt.tocsr()
    sparse_mt.eliminate_zeros()

    variants = {
        "legacy": {
            "matrix.mtx": mtx_text(gex),
            "genes.tsv": table_text(genes_2, "\t"),
            "barcodes.tsv": table_text(barcode_rows, "\t"),
        },
        "legacy_gz": {
            "matrix.mtx.gz": mtx_text(gex),
            "genes.tsv.gz": table_text(genes_2, "\t"),
            "barcodes.tsv.gz": table_text(barcode_rows, "\t"),
        },
        "csv": {
            "matrix.mtx.gz": mtx_text(with_antibody),
            "features.csv": table_text(features_3, ",", header=["gene_id", "gene_symbol", "feature_type"]),
            "barcodes.csv": table_text(barcode_rows, ",", header=["barcode"]),
        },
        "mixed": {
            "matrix.mtx.gz": mtx_text(gex),
            "features.tsv": table_text([[s] for s in symbols], "\t", header=["gene_symbol"]),
            "barcodes.tsv.gz": table_text(barcode_rows, "\t"),
        },
        "mt_sparse": {
            "matrix.mtx.gz": mtx_text(sparse_mt.T.tocoo()),
            "genes.tsv.gz": table_text(genes_2, "\t"),
            "barcodes.tsv.gz": table_text(barcode_rows, "\t"),
        },
    }
    for variant, files in variants.items():
        (out / variant).mkdir(parents=True, exist_ok=True)
        for name, text in files.items():
            write_text(out / variant / name, text)

    mt_share = float(np.asarray(sub[:, mt_columns].sum()) / sub.sum())
    print(f"small variants: {len(cells)} cells x {len(genes)} genes, {sub.nnz} non-zero entries, MT- share of counts {mt_share:.1%}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
