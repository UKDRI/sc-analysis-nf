#!/usr/bin/env python3
"""Read a Matrix Market directory (10x layout) into an h5ad.

The two layouts scanpy 1.11.4 reads itself go through sc.read_10x_mtx, so they load exactly
as there; every other layout (uncompressed v3, gzipped legacy, mixed compression, .csv, 1- or
2-column features, header rows) is read with anndata's read_mtx plus pandas, with the same result
layout: var index = gene symbols, var gene_ids and feature_types where given, only the Gene
Expression features when feature types are given, X float32 CSR.

Gene names are not made unique here. Downstream, QC_RAW (SCANPY_PLOTQC, as in the fork) calls
var_names_make_unique() on every sample, whatever its reader.

Gene names that pandas reads as missing values (e.g. "NA", "nan"): sc.read_10x_mtx reads the table
with pandas' defaults, so in its two layouts such a name becomes the text "nan" (checked with
scanpy 1.11.4); the fallback reads every column as text without NA conversion and keeps the name.
"""

import os
import platform
from pathlib import Path

os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"
os.environ["MPLCONFIGDIR"] = "./tmp/matplotlib"

import anndata as ad
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp
import yaml

mtx_dir = Path("${mtx_dir}")
prefix = "${prefix}"

# The file names a 10x Matrix Market directory may use, per role
MATRIX_NAMES = ["matrix.mtx", "matrix.mtx.gz"]
FEATURE_NAMES = [
    f"{base}.{ext}{gz}" for base in ("features", "genes") for ext in ("tsv", "csv") for gz in ("", ".gz")
]
BARCODE_NAMES = [f"barcodes.{ext}{gz}" for ext in ("tsv", "csv") for gz in ("", ".gz")]

# The two layouts sc.read_10x_mtx reads in scanpy 1.11.4 (v3 needs >= 3 feature columns, legacy >= 2)
SCANPY_V3 = {"matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"}
SCANPY_LEGACY = {"matrix.mtx", "genes.tsv", "barcodes.tsv"}


def find_file(role: str, names: list[str]) -> Path:
    found = [mtx_dir / name for name in names if (mtx_dir / name).is_file()]
    if len(found) != 1:
        present = ", ".join(sorted(p.name for p in mtx_dir.iterdir())) or "nothing"
        problem = "no" if not found else "more than one"
        raise ValueError(
            f"SCANPY_READMTX: {mtx_dir} has {problem} {role} file (one of {', '.join(names)}); it holds: {present}"
        )
    return found[0]


def read_table(path: Path, expected_rows: int, role: str) -> tuple[pd.DataFrame, bool]:
    """Read a features or barcodes table; a header row is detected from the row count."""
    sep = "," if path.name.removesuffix(".gz").endswith(".csv") else "\\t"
    table = pd.read_csv(path, sep=sep, header=None, dtype=str, keep_default_na=False)
    if len(table) == expected_rows + 1:
        print(f"{path.name}: first row taken as a header: {', '.join(table.iloc[0])}")
        return table.iloc[1:].reset_index(drop=True), True
    if len(table) != expected_rows:
        raise ValueError(
            f"SCANPY_READMTX: {path.name} has {len(table)} rows, but the matrix has {expected_rows} {role} "
            "(the matrix is read as features x barcodes, as 10x writes it)"
        )
    return table, False


matrix_path = find_file("matrix", MATRIX_NAMES)
features_path = find_file("features", FEATURE_NAMES)
barcodes_path = find_file("barcodes", BARCODE_NAMES)

n_features, n_barcodes, *_ = scipy.io.mminfo(matrix_path)
features, features_header = read_table(features_path, n_features, "features")
barcodes, barcodes_header = read_table(barcodes_path, n_barcodes, "barcodes")
n_feature_columns = features.shape[1]

names = {matrix_path.name, features_path.name, barcodes_path.name}
use_scanpy = not (features_header or barcodes_header) and (
    (names == SCANPY_V3 and n_feature_columns >= 3) or (names == SCANPY_LEGACY and n_feature_columns >= 2)
)

if use_scanpy:
    print(f"Reading {', '.join(sorted(names))} with sc.read_10x_mtx")
    adata = sc.read_10x_mtx(mtx_dir, var_names="gene_symbols", make_unique=False)
else:
    print(f"Reading {matrix_path.name}, {features_path.name}, {barcodes_path.name} with anndata.io.read_mtx and pandas")
    # float32, as scanpy reads it; the file is features x barcodes
    adata = ad.io.read_mtx(matrix_path).T
    # Columns as in 10x: gene id, gene symbol, feature type; a single column is taken as the names
    adata.var_names = pd.Index(features[1 if n_feature_columns >= 2 else 0].values)
    if n_feature_columns >= 2:
        adata.var["gene_ids"] = features[0].values
    else:
        print(f"{features_path.name} has one column: taken as the gene names, no gene_ids")
    if n_feature_columns >= 3:
        adata.var["feature_types"] = features[2].values
    adata.obs_names = barcodes[0].values
    # Only the Gene Expression features, as sc.read_10x_mtx(gex_only=True) keeps
    if "feature_types" in adata.var:
        adata = adata[:, (adata.var["feature_types"] == "Gene Expression").to_numpy()].copy()

if adata.X.format != "csr":
    adata.X = sp.csr_matrix(adata.X)

n_duplicated = int(adata.var_names.duplicated().sum())
print(f"{adata.n_obs} cells x {adata.n_vars} genes; {n_duplicated} duplicated gene names (made unique by QC_RAW)")

adata.write_h5ad(f"{prefix}.h5ad")

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "scanpy": sc.__version__,
        "anndata": ad.__version__,
        "pandas": pd.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
