#!/usr/bin/env python3
"""scVI latent space (obsm['X_scvi']) of the raw counts, trained from scratch or mapped onto a
reference scVI model (scArches query), written as a fragment h5ad (obsm X_scvi on the cells with
counts, no genes and no X) for ADATA_ADD_OBS_OBSM, plus the model (model.pt).

The mode follows the reference_model input: none staged = train from scratch on the input's
genes; reference_model/model.pt staged = query (the input is subset to the reference genes,
missing ones are filled with zeros).

Port of the fork's SCVITOOLS_SCVI with the same computation. Changes:
- the settings are process inputs (batch_col, the covariates, the scvi map) instead of ext.*,
  and the mode follows the reference model instead of a mode input;
- cells without counts (on the genes the model reads) are removed here, with a warning. In the
  fork's qc_clustering integration path a separate SCANPY_FILTER call before scVI removed them
  (min_counts 1 on the summed log-normalised HVG X, plus pct_counts_mt < 100; skipped when
  n_hvgs < 0): nearly the same cells, the same on the test data. The fork's other paths removed
  none: its qc_clustering query (--scvi_model) and its train_models scVI. Query mode now removes
  cells without counts on the reference genes too;
- the output is a fragment (obsm X_scvi only): no obsm X_emb (the fork's copy of X_scvi), no
  scvi-tools _scvi_* obs columns or uns keys, no obsm .pkl;
- only obs, var and the counts are read from the input;
- the GPU is used when the task has an accelerator (-profile gpu), set explicitly as the
  accelerator of scvi-tools (the fork read ext.use_gpu, which the pipeline no longer sets);
- the covariate lists are split on commas with surrounding spaces removed;
- the output name is checked against the input's; the default prefix is '<meta.id>_scvi';
- versions.yml: the key 'scvi' is now 'scvi-tools', and anndata, pandas and torch are added;
- the container's ext.singularity_pull_docker_container escape hatch is dropped (Singularity and
  Apptainer always get the Singularity image).
scanpy is not imported: the scvi-tools images do not have it.
"""

import os
import platform
import sys

# Deterministic cuBLAS on GPUs (torch.use_deterministic_algorithms needs it); read when CUDA starts
os.environ["CUBLAS_WORKSPACE_CONFIG"] = ":4096:8"
os.environ["MPLCONFIGDIR"] = "./tmp/mpl"
os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scvi
import torch
import yaml
from anndata.io import read_elem
from scvi.model import SCVI
from threadpoolctl import threadpool_limits

threadpool_limits(int("${task.cpus}"))

# The input is a symlink into the previous task's work directory; never write through it
if "${h5ad}" == "${prefix}.h5ad":
    raise ValueError("SCVITOOLS_SCVI: input and output are both named ${prefix}.h5ad; set a different ext.prefix")

prefix = "${prefix}"
batch_col = "${batch_col}"
categorical_covariates = "${categorical_covariates}"  # comma-separated obs columns; '' for none
continuous_covariates = "${continuous_covariates}"  # comma-separated obs columns; '' for none
n_hidden = int("${scvi.n_hidden}")
n_layers = int("${scvi.n_layers}")
n_latent = int("${scvi.n_latent}")
dispersion = "${scvi.dispersion}"
gene_likelihood = "${scvi.gene_likelihood}"
max_epochs = "${scvi.max_epochs ?: ''}"  # '' for the scvi-tools heuristic
query_max_epochs = int("${scvi.query_max_epochs}")
# The GPU when the task has an accelerator (-profile gpu sets it for label process_gpu)
use_gpu = "${task.accelerator ? 'true' : 'false'}" == "true"

# Folder the process stages the reference model into (stageAs: 'reference_model/model.pt')
reference_model_path = "reference_model"
# Layer with the raw counts (X when the input does not have it)
counts_layer = "counts"
# obsm key of the latent space (structure of the output)
latent_key = "X_scvi"

# Fixed seed so that training is reproducible between runs
random_seed = 0
# "medium" allows bfloat16 matmuls on GPUs that support them (faster, slightly less precise)
matmul_precision = "medium"
# A model trained from scratch stops once the validation loss no longer improves
scratch_early_stopping = True
# scArches query mapping: no weight decay, so the frozen reference weights are not shrunk,
# and a fixed number of epochs without early stopping
query_weight_decay = 0.0
query_early_stopping = False

torch.set_float32_matmul_precision(matmul_precision)
torch.use_deterministic_algorithms(True)

scvi.settings.num_threads = int("${task.cpus}")
scvi.settings.seed = random_seed

accelerator = "gpu" if use_gpu else "cpu"


def warn(message):
    print(f"WARNING: SCVITOOLS_SCVI: {message}", file=sys.stderr)


def split_columns(text):
    return [col.strip() for col in text.split(",") if col.strip()] or None


def read_counts(path):
    # obs, var and the raw counts only, the counts as X of the object built (one copy: the query
    # padding and the removal of cells copy X and every layer)
    with h5py.File(path, "r") as f:
        obs = read_elem(f["obs"])
        var = read_elem(f["var"])
        if "layers" in f and counts_layer in f["layers"]:
            print(f"SCVITOOLS_SCVI: the counts are taken from layers['{counts_layer}']")
            counts = read_elem(f["layers"][counts_layer])
        elif "X" in f:
            print(f"SCVITOOLS_SCVI: no '{counts_layer}' layer; the counts are taken from X, which must hold raw counts")
            counts = read_elem(f["X"])
        else:
            raise ValueError(f"SCVITOOLS_SCVI: the input has neither layers['{counts_layer}'] nor X.")
    return ad.AnnData(X=counts, obs=obs, var=var)


def drop_cells_without_counts(adata):
    # A cell without counts has no library size, which the model cannot use
    totals = np.asarray(adata.X.sum(axis=1)).ravel()
    keep = totals > 0
    n_dropped = int((~keep).sum())
    if n_dropped == adata.n_obs:
        raise ValueError(f"SCVITOOLS_SCVI: none of the {adata.n_obs} cells has counts on the {adata.n_vars} genes.")
    if n_dropped:
        warn(
            f"{n_dropped} of {adata.n_obs} cells have no counts on the {adata.n_vars} genes the model reads "
            "and are removed; the output has no latent space for them."
        )
        adata = adata[keep].copy()
    return adata


def use_counts_in_model_layer(adata, model_layer):
    # The model reads the layer it was set up with ("counts" for models trained by this pipeline),
    # or X: the counts (X) are given that layer, as the same matrix (no copy). Called after the
    # query padding and the removal of cells, so the counts are copied only once
    if model_layer is not None:
        adata.layers[model_layer] = adata.X


def check_obs_columns(adata, columns, what):
    missing = [col for col in columns if col and col not in adata.obs.columns]
    if missing:
        raise ValueError(f"SCVITOOLS_SCVI: {what} needs the obs column(s) {missing}, which the input data does not have.")


def check_model_obs_columns(adata, setup_args, model_desc):
    # The query must have every obs column the reference model was set up with
    needed = [setup_args.get("batch_key"), setup_args.get("size_factor_key")]
    needed += setup_args.get("categorical_covariate_keys") or []
    needed += setup_args.get("continuous_covariate_keys") or []
    check_obs_columns(adata, needed, f"the {model_desc}")


adata = read_counts("${h5ad}")

if os.path.exists(os.path.join(reference_model_path, "model.pt")):
    print("SCVITOOLS_SCVI: mapping the cells onto the reference scVI model (query)")
    registry = SCVI.load_registry(reference_model_path)
    if registry["model_name"] != "SCVI":
        raise ValueError(
            f"SCVITOOLS_SCVI: the reference model is a {registry['model_name']} model; SCVITOOLS_SCVI needs an SCVI model."
        )
    setup_args = registry["setup_args"]
    check_model_obs_columns(adata, setup_args, "reference scVI model")

    SCVI.prepare_query_anndata(adata, reference_model_path)
    adata = drop_cells_without_counts(adata)
    use_counts_in_model_layer(adata, setup_args.get("layer"))

    model = SCVI.load_query_data(adata, reference_model_path, accelerator=accelerator)
    train_kwargs = {
        "max_epochs": query_max_epochs,
        "early_stopping": query_early_stopping,
        "plan_kwargs": {"weight_decay": query_weight_decay},
    }
else:
    print("SCVITOOLS_SCVI: training a model from scratch")
    categorical_covariates = split_columns(categorical_covariates)
    continuous_covariates = split_columns(continuous_covariates)
    check_obs_columns(
        adata, [batch_col] + (categorical_covariates or []) + (continuous_covariates or []), "the scVI model"
    )

    adata = drop_cells_without_counts(adata)
    use_counts_in_model_layer(adata, counts_layer)

    SCVI.setup_anndata(
        adata,
        layer=counts_layer,
        batch_key=batch_col,
        categorical_covariate_keys=categorical_covariates,
        continuous_covariate_keys=continuous_covariates,
    )

    model = SCVI(
        adata,
        n_hidden=n_hidden,
        n_layers=n_layers,
        n_latent=n_latent,
        dispersion=dispersion,
        gene_likelihood=gene_likelihood,
    )
    train_kwargs = {
        "max_epochs": int(max_epochs) if max_epochs else None,
        "early_stopping": scratch_early_stopping,
    }

model.train(accelerator=accelerator, **train_kwargs)

latent = model.get_latent_representation()

# Fragment: the latent space on the cells the model saw, no genes and no X
fragment = ad.AnnData(obs=pd.DataFrame(index=adata.obs_names.copy()), obsm={latent_key: latent})
fragment.write_h5ad(f"{prefix}.h5ad")
print(f"SCVITOOLS_SCVI: {latent_key} ({latent.shape[1]} dimensions) for {fragment.n_obs} cells")

model.save(f"{prefix}_model")

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "scvi-tools": scvi.__version__,
        "anndata": ad.__version__,
        "pandas": pd.__version__,
        # str(): torch.__version__ is a str subclass, which yaml.dump writes as a Python object
        "torch": str(torch.__version__),
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
