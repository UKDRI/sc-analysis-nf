#!/usr/bin/env python3
"""Write the fixtures of the downstream tests (modules/local/{adata/checkinput,markers/*,scanpy/enrich,
scanpy/export_markers,liana/rankaggregate,report/downstream}, tests/downstream.nf.test):
tests/data/h5ad/downstream_small.h5ad, tests/data/hcop/human_mouse_hcop_fifteen_column.txt.gz and
tests/data/hcop_no_interactions/human_mouse_hcop_fifteen_column.txt.gz.

Source: tests/data/h5ad/merged_small.h5ad (tests/data/h5ad/make_fixtures.py; 600 cells x 3000 genes,
two samples, the raw counts in X, obs batch / label / sample, gene symbols as var_names) and the
LIANA+ consensus ligand-receptor resource bundled with liana 1.6.1 (li.rs.select_resource('consensus'),
liana/resource/omni_resource.csv; no download).

downstream_small.h5ad stands in for a stage 1 output ([<project_name>_]qc_clustering.h5ad) with the
keys downstream reads (DESIGN §2), made with the calls of the stage modules where that is cheap:
- cells: N_CELLS_PER_SAMPLE cells of each sample, drawn at random (fixed seed, kept in their order);
- genes: the N_TOP_GENES genes detected in the most cells, plus every gene of the consensus resource
  (ligands, receptors and the subunits of complexes) detected in at least MIN_LR_CELLS cells, so that
  LIANA+ finds interactions; kept in the file's order;
- layers['counts'] the counts, X log1p of the counts scaled to the median total count
  (SCANPY_LOGNORMALIZE), uns['log1p'] dropped (scanpy stores base None there; DESIGN §9);
- obsm['X_pca'] (sc.pp.pca, N_PCS components, random_state SEED) and the PCA UMAP obsm['X_umap_pca']
  (sc.pp.neighbors + sc.tl.umap; the graph itself is not kept);
- stand-ins for scVI, no model run: obsm['X_scvi'] (the first N_LATENT PCs, scaled) and
  obsm['X_umap_scvi'] (X_umap_pca rotated and shifted); obsm['X_umap'] is a copy of X_umap_scvi
  (Leiden on neighbors_scvi, the default);
- a Leiden stand-in: obs['leiden'], k-means on X_pca with N_CLUSTERS clusters (labels '0', '1', ...
  by cluster size, categorical);
- label stand-ins: obs['celltypist:<CELLTYPIST_MODEL>'] and obs['scanvi:<SCANVI_MODEL>'] (one of
  CELL_LABELS per k-means cluster, the scANVI one with a few cells relabelled), each with its ':conf'
  column (uniform in [0.3, 1]);
- obs sample, batch and label from the source.

human_mouse_hcop_fifteen_column.txt.gz: a tiny HCOP ortholog table in the layout of
https://www.genenames.org/download/hcop/tsv/ (15 tab-separated columns, header line), for the mouse path
of LIANA_RANKAGGREGATE. The fixture's genes are human symbols, so the table maps most of them to
themselves (as if the data were mouse genes with the same symbols) with support from MIN_EVIDENCE
sources, so that LIANA+ still finds interactions on the translated resource; MOUSE_CASE_GENES are mapped
to their mouse-style symbol (first letter upper case), which the fixture does not have, so the
interactions of those genes are absent from the mouse result; LOW_SUPPORT_GENES have a single source and
are dropped by LIANA_RANKAGGREGATE's evidence filter (min_evidence 3).

hcop_no_interactions/human_mouse_hcop_fifteen_column.txt.gz: the same layout, mapping only the two genes
of one ligand-receptor pair of the resource (single genes, no complex) that are each detected in fewer
than LIANA+'s expr_prop (10%) of the cells of every cluster: the translated resource holds that pair
only, all its genes are in the data, and LIANA+ finds no interaction (its "cannot set a frame with no
defined index and a scalar" error), the case LIANA_RANKAGGREGATE turns into an empty liana_res.

Values are rounded (N_DECIMALS) to keep the file small. obs strings are categorical, var/obs names plain
object strings, and no None is stored (DESIGN §9), so anndata 0.12.2 reads and writes the file.

Run with the pipeline's anndata generation, e.g. the conda environment of
modules/local/liana/rankaggregate/environment.yml plus scikit-learn 1.7.1 (python 3.11, anndata 0.12.2,
scanpy 1.11.4, pandas 2.3.2, numpy 2.2.6, liana 1.6.1). The committed files were made on osx-arm64
(OpenBLAS); PCA, UMAP and k-means may differ elsewhere, which the tests do not depend on.

The output is gzip-compressed.

Usage: python make_downstream_fixtures.py <merged_small.h5ad> <h5ad output directory> <hcop output directory>
       <no-interaction hcop output directory>

e.g. python make_downstream_fixtures.py tests/data/h5ad/merged_small.h5ad tests/data/h5ad tests/data/hcop
     tests/data/hcop_no_interactions
"""

import gzip
import sys
from pathlib import Path

import anndata as ad
import liana as li
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from sklearn.cluster import KMeans

N_CELLS_PER_SAMPLE = 150
N_TOP_GENES = 300
MIN_LR_CELLS = 10
N_PCS = 20
N_NEIGHBORS_PCS = 15
N_LATENT = 10
N_CLUSTERS = 4
CELLTYPIST_MODEL = "Immune_All_Low"
SCANVI_MODEL = "small_reference"
CELL_LABELS = ["T cells", "Monocytes", "B cells", "NK cells"]
N_SCANVI_RELABELLED = 20
MIN_EVIDENCE = 3
# LIANA+ rank_aggregate's default expr_prop
LIANA_EXPR_PROP = 0.1
N_MOUSE_CASE_GENES = 20
N_LOW_SUPPORT_GENES = 10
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


def resource_genes() -> set:
    resource = li.rs.select_resource("consensus")
    genes = set()
    for column in ("ligand", "receptor"):
        for entry in resource[column].astype(str):
            genes.update(entry.split("_"))
    return genes


def downstream_object(source: str, lr_genes: set) -> ad.AnnData:
    full = ad.read_h5ad(source)
    rng = np.random.default_rng(SEED)
    keep = []
    for sample in sorted(full.obs["sample"].astype(str).unique()):
        idx = np.flatnonzero(full.obs["sample"].astype(str).to_numpy() == sample)
        keep.extend(np.sort(rng.choice(idx, N_CELLS_PER_SAMPLE, replace=False)))
    adata = full[np.array(keep)].copy()
    adata.X = sp.csr_matrix(adata.X, dtype=np.float32)

    # The genes detected in the most cells, plus the detected ligand / receptor genes
    detected = np.asarray((adata.X > 0).sum(axis=0)).ravel()
    top = set(np.argsort(-detected, kind="stable")[:N_TOP_GENES])
    is_lr = adata.var_names.isin(list(lr_genes)) & (detected >= MIN_LR_CELLS)
    genes = np.array(sorted(top | set(np.flatnonzero(is_lr))))
    adata = adata[:, genes].copy()
    adata.var = pd.DataFrame(index=adata.var_names.astype(str).astype(object))
    adata.layers["counts"] = adata.X.copy()

    # SCANPY_LOGNORMALIZE
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    del adata.uns["log1p"]
    adata.X.data = np.round(adata.X.data, N_DECIMALS)

    # PCA, the PCA graph and its UMAP; the graph is not kept
    sc.pp.pca(adata, n_comps=N_PCS, random_state=SEED)
    adata.obsm["X_pca"] = np.round(adata.obsm["X_pca"], N_DECIMALS).astype(np.float32)
    sc.pp.neighbors(adata, use_rep="X_pca", n_pcs=N_NEIGHBORS_PCS, key_added="neighbors_pca", random_state=SEED)
    sc.tl.umap(adata, neighbors_key="neighbors_pca", random_state=SEED)
    adata.obsm["X_umap_pca"] = np.round(adata.obsm.pop("X_umap"), N_DECIMALS).astype(np.float32)
    for key in list(adata.obsp.keys()):
        del adata.obsp[key]
    for key in list(adata.uns.keys()):
        del adata.uns[key]
    del adata.varm["PCs"]

    # scVI stand-ins and X_umap (a copy of the UMAP of the clustered graph)
    pcs = adata.obsm["X_pca"][:, :N_LATENT]
    adata.obsm["X_scvi"] = np.round(pcs / np.abs(pcs).max(), N_DECIMALS).astype(np.float32)
    adata.obsm["X_umap_scvi"] = np.round(rotate(adata.obsm["X_umap_pca"], 40, 3.0), N_DECIMALS)
    adata.obsm["X_umap"] = adata.obsm["X_umap_scvi"].copy()

    # Leiden stand-in
    adata.obs["leiden"] = kmeans_labels(adata.obsm["X_pca"][:, :N_NEIGHBORS_PCS], N_CLUSTERS)

    # Label stand-ins, one label per cluster; scANVI with a few cells relabelled
    codes = adata.obs["leiden"].cat.codes.to_numpy()
    celltypist = np.array(CELL_LABELS)[codes % len(CELL_LABELS)]
    scanvi = celltypist.copy()
    relabel = rng.choice(adata.n_obs, N_SCANVI_RELABELLED, replace=False)
    scanvi[relabel] = np.array(CELL_LABELS)[(codes[relabel] + 1) % len(CELL_LABELS)]
    for column, values in ((f"celltypist:{CELLTYPIST_MODEL}", celltypist), (f"scanvi:{SCANVI_MODEL}", scanvi)):
        adata.obs[column] = pd.Categorical(values, categories=CELL_LABELS)
        adata.obs[f"{column}:conf"] = np.round(rng.uniform(0.3, 1.0, adata.n_obs), N_DECIMALS)

    adata.obs_names = adata.obs_names.astype(str).astype(object)
    return adata


def unexpressed_pair(adata: ad.AnnData) -> list:
    """The two genes of the first resource pair (single genes) detected in < LIANA_EXPR_PROP of every cluster."""
    resource = li.rs.select_resource("consensus")
    single = resource[~resource["ligand"].str.contains("_") & ~resource["receptor"].str.contains("_")]
    detected = adata.X > 0
    fraction = pd.DataFrame(
        {c: np.asarray(detected[(adata.obs["leiden"] == c).to_numpy()].mean(axis=0)).ravel()
         for c in adata.obs["leiden"].cat.categories},
        index=adata.var_names,
    ).max(axis=1)
    pairs = single[single["ligand"].isin(adata.var_names) & single["receptor"].isin(adata.var_names)]
    pairs = pairs[(pairs["ligand"].map(fraction) < LIANA_EXPR_PROP) & (pairs["receptor"].map(fraction) < LIANA_EXPR_PROP)]
    if pairs.empty:
        raise AssertionError("no resource pair is detected in fewer than expr_prop of the cells of every cluster")
    return [pairs.iloc[0]["ligand"], pairs.iloc[0]["receptor"]]


def hcop_table(genes: list, n_mouse_case: int, n_low_support: int) -> pd.DataFrame:
    """HCOP fifteen-column rows for the given human genes (see the module docstring)."""
    rng = np.random.default_rng(SEED)
    genes = sorted(genes)
    picked = rng.permutation(len(genes))
    mouse_case = {genes[i] for i in picked[:n_mouse_case]}
    low_support = {genes[i] for i in picked[n_mouse_case:n_mouse_case + n_low_support]}
    rows = []
    for n, gene in enumerate(genes):
        mouse = gene[:1].upper() + gene[1:].lower() if gene in mouse_case else gene
        support = "Ensembl" if gene in low_support else "Ensembl,HGNC,NCBI"
        rows.append({
            "human_entrez_gene": str(100000 + n),
            "human_ensembl_gene": f"ENSG{n:011d}",
            "hgnc_id": f"HGNC:{n + 1}",
            "human_name": gene,
            "human_symbol": gene,
            "human_chr": "1",
            "human_assert_ids": f"ENSG{n:011d}",
            "mouse_entrez_gene": str(200000 + n),
            "mouse_ensembl_gene": f"ENSMUSG{n:011d}",
            "mgi_id": f"MGI:{n + 1}",
            "mouse_name": mouse,
            "mouse_symbol": mouse,
            "mouse_chr": "1",
            "mouse_assert_ids": f"ENSMUSG{n:011d}",
            "support": support,
        })
    return pd.DataFrame(rows)


def main(source: str, h5ad_dir: str, hcop_dir: str, hcop_dir_no_interactions: str) -> None:
    lr_genes = resource_genes()
    adata = downstream_object(source, lr_genes)
    h5ad_path = Path(h5ad_dir) / "downstream_small.h5ad"
    adata.write_h5ad(h5ad_path, compression="gzip")
    print(f"{h5ad_path}: {adata.n_obs} cells x {adata.n_vars} genes, "
          f"{int(adata.var_names.isin(list(lr_genes)).sum())} resource genes, "
          f"clusters {adata.obs['leiden'].value_counts().to_dict()}")

    hcop = hcop_table([gene for gene in adata.var_names if gene in lr_genes], N_MOUSE_CASE_GENES, N_LOW_SUPPORT_GENES)
    write_hcop(hcop, Path(hcop_dir))
    pair = unexpressed_pair(adata)
    write_hcop(hcop_table(pair, 0, 0), Path(hcop_dir_no_interactions))
    print(f"No-interaction pair: {' - '.join(pair)}")


def write_hcop(table: pd.DataFrame, directory: Path) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / "human_mouse_hcop_fifteen_column.txt.gz"
    # mtime=0: the same bytes on every run
    with gzip.GzipFile(path, "wb", mtime=0) as f:
        f.write(table.to_csv(sep="\t", index=False).encode())
    print(f"{path}: {len(table)} rows")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4])
