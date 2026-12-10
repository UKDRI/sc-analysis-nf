#!/usr/bin/env python3
"""Predict cell types with one or more CellTypist models.

Port of the fork's CELLTYPES_CELLTYPIST with the same computation: the raw counts (layers['counts'],
else X) normalised to 10,000 counts per cell and log-transformed, gene names from symbol_col unless
it is 'index', the prediction ('best match') per model. The output is a fragment h5ad (DESIGN §6):
obs celltypist:<model> and celltypist:<model>:conf for every model, on the input's cells, without
genes; ADATA_ADD_OBS_OBSM adds it to the object. Only the counts, var and the cell names are read
from the input (the fork read the whole object).
"""

import os
import platform
import sys
from pathlib import Path

# These are needed to prevent errors during import of scanpy
# when using singularity/apptainer
os.environ["MPLCONFIGDIR"] = "./tmp/mpl"
os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"
# CellTypist downloads its built-in models to CELLTYPIST_FOLDER (default ~/.celltypist): the work
# directory instead. Read when celltypist is imported
os.environ["CELLTYPIST_FOLDER"] = "./tmp/celltypist"

import anndata as ad
import h5py
import pandas as pd
import scanpy as sc
import celltypist
import yaml
from anndata.io import read_elem
from celltypist import models as ct_models
from threadpoolctl import threadpool_limits
threadpool_limits(int("${task.cpus}"))

# The input is a symlink into the previous task's work directory; never write through it
if "${h5ad}" == "${prefix}.h5ad":
    raise ValueError("CELLTYPES_CELLTYPIST: input and output are both named ${prefix}.h5ad; set a different ext.prefix")

prefix = "${prefix}"
symbol_col = "${symbol_col}"  # var column with the gene symbols; 'index' or '': the var_names

# Share of a model's genes the data should have; below it a warning (the missing genes count as not
# expressed, which degrades the predictions)
min_feature_overlap_warn = 0.5
# CellTypist's expected input: counts normalised to this many counts per cell, then log1p
counts_per_cell_after = 10**4

models = "${models.join(' ')}".split()
# Local model files, staged by the process into this folder (stageAs: 'celltypist_models/*')
model_files = sorted(str(path) for path in Path("celltypist_models").glob("*") if path.is_file())

if not models and not model_files:
    raise ValueError("CELLTYPES_CELLTYPIST: no CellTypist model given (neither a model name nor a .pkl file).")

# (column name, model to load): built-in models are downloaded, local files are loaded as they are
model_specs = []
for model in models:
    model_file = f"{model}.pkl" if not model.endswith(".pkl") else model
    ct_models.download_models(model=model_file)
    model_specs.append((model_file[:-4], model_file))
for model_file in model_files:
    model_specs.append((Path(model_file).stem, model_file))

model_names = [name for name, _ in model_specs]
duplicated = sorted({name for name in model_names if model_names.count(name) > 1})
if duplicated:
    raise ValueError(f"CELLTYPES_CELLTYPIST: more than one model named {duplicated}; the prediction columns would clash.")

# CellTypist input: the raw counts, normalised and log-transformed. Only what it needs is read from
# the input (which can be a processed object with graphs and several layers): the counts from
# layers['counts'] when there is one, otherwise from X, var and the cell names. The fork read the
# whole object and worked on a copy of it, with the same values in X, var_names and obs_names.
with h5py.File("${h5ad}", "r") as f:
    if "layers" in f and "counts" in f["layers"]:
        print("CellTypist input: raw counts from layers['counts']")
        counts = read_elem(f["layers"]["counts"])
    else:
        print("CellTypist input: raw counts from X")
        counts = read_elem(f["X"])
    var = read_elem(f["var"])
    obs_names = pd.Index(read_elem(f["obs"][f["obs"].attrs["_index"]]))
adata = ad.AnnData(X=counts, obs=pd.DataFrame(index=obs_names), var=var)
del counts
sc.pp.normalize_per_cell(adata, counts_per_cell_after=counts_per_cell_after)
sc.pp.log1p(adata)

if symbol_col != "index" and symbol_col:
    if symbol_col not in adata.var.columns:
        raise ValueError(f"Symbol column {symbol_col} not found in adata.var.columns")
    adata.var_names = adata.var[symbol_col]

df_list = []

for model_name, model_file in model_specs:
    # A path with a '/' is opened as a file; a bare name is looked up in the downloaded models
    model_obj = ct_models.Model.load(model_file)

    model_features = pd.Index(model_obj.features)
    n_found = int(model_features.isin(adata.var_names).sum())
    fraction = n_found / len(model_features) if len(model_features) else 0.0
    print(f"CellTypist model {model_name}: {n_found} of {len(model_features)} model genes ({fraction:.1%}) are in the data.")
    if fraction < min_feature_overlap_warn:
        print(
            f"WARNING: CELLTYPES_CELLTYPIST: only {fraction:.1%} of the genes of the model {model_name} are in the data. "
            "Check that the var_names are the same kind of gene identifiers as the model (e.g. gene symbols, "
            f"not Ensembl IDs; first data genes: {list(adata.var_names[:5])}, first model genes: "
            f"{list(model_features[:5])}).",
            file=sys.stderr,
        )

    predictions = celltypist.annotate(adata, model=model_obj)
    predictions_adata = predictions.to_adata()

    df_celltypist = predictions_adata.obs.loc[obs_names, ["predicted_labels", "conf_score"]]

    df_celltypist.columns = [f"celltypist:{model_name}", f"celltypist:{model_name}:conf"]
    df_list.append(df_celltypist)

df_celltypist = pd.concat(df_list, axis=1)

# Fragment: the prediction columns on the input's cells, no genes and no X
ad.AnnData(obs=df_celltypist).write_h5ad(f"{prefix}.h5ad")

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "pandas": pd.__version__,
        "scanpy": sc.__version__,
        "anndata": ad.__version__,
        "celltypist": celltypist.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
