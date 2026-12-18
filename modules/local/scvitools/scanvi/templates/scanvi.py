#!/usr/bin/env python3
"""scANVI latent space (obsm[latent_key], e.g. 'X_scanvi') and label predictions (obs
scanvi:<model_name>, the most likely label, and scanvi:<model_name>:conf, its probability), written
as a fragment h5ad (on the cells with counts, no genes and no X) for ADATA_ADD_OBS_OBSM, plus the
model (model.pt).

Modes:
- 'query' (label transfer with a pre-trained model, --scanvi_model): the cells are mapped onto
  a reference scANVI model (scArches); the input's own labels are hidden from the model and kept
  as obs label_input;
- 'from_scvi' (a reference model): a scANVI model initialised from a scVI model, trained on the
  input's labels (label_col; unknown_label marks unlabelled cells);
- 'scratch' (a reference model): a scANVI model trained from scratch on the input's labels.

Port of the fork's SCVITOOLS_SCANVI with the same computation. Changes:
- the settings are process inputs (the scvi map) instead of ext.*; label_col and the unknown
  label are two inputs instead of a tuple;
- cells without counts (on the genes the model reads) are removed here, with a warning. In the
  fork's qc_clustering integration path a SCANPY_FILTER call before scVI removed them (min_counts
  1 on the summed log-normalised HVG X, plus pct_counts_mt < 100; skipped when n_hvgs < 0), so
  from_scvi got nearly the same cells, the same on the test data. The fork's other paths removed
  none: its qc_clustering query (--scanvi_model / --scvi_model) and its train_models scANVI
  (from_scvi, and the query test). Query mode now removes cells without counts on the reference
  genes too;
- the output is a fragment (obsm latent_key, the prediction columns and, in query mode,
  label_input): no obsm X_emb, no scvi-tools _scvi_* obs columns or uns keys, no .pkl files;
- the obsm key of the latent space is the latent_key input instead of ext.latent_key;
- only obs, var and the counts are read from the input;
- the GPU is used when the task has an accelerator (-profile gpu), set explicitly as the
  accelerator of scvi-tools (the fork read ext.use_gpu, which the pipeline no longer sets);
- the covariate lists are split on commas with surrounding spaces removed;
- the output name is checked against the input's; the default prefix is '<meta.id>_scanvi';
- versions.yml: the key 'scvi' is now 'scvi-tools', and anndata, pandas and torch are added;
- the container's ext.singularity_pull_docker_container escape hatch is dropped (Singularity and
  Apptainer always get the Singularity image).
scanpy is not imported: the scvi-tools images do not have it.
"""

import math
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
from scvi import REGISTRY_KEYS
from scvi.model import SCANVI, SCVI
from threadpoolctl import threadpool_limits

threadpool_limits(int("${task.cpus}"))

# The input is a symlink into the previous task's work directory; never write through it
if "${h5ad}" == "${prefix}.h5ad":
    raise ValueError("SCVITOOLS_SCANVI: input and output are both named ${prefix}.h5ad; set a different ext.prefix")

prefix = "${prefix}"
mode = "${mode}"
batch_col = "${batch_col}"
label_col = "${label_col}"
unlabeled_category = "${unknown_label}"
categorical_covariates = "${categorical_covariates}"  # comma-separated obs columns; '' for none
continuous_covariates = "${continuous_covariates}"  # comma-separated obs columns; '' for none
model_name = "${model_name}"
# obsm key of the latent space in the fragment (qc_clustering and train_models: X_scanvi; annotate:
# X_scanvi_<model>, so that a second model does not replace X_scanvi)
latent_key = "${latent_key}".strip()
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
# Name of the obs column that keeps the query's own labels, which are hidden from the model
label_input_col = "label_input"

# Fixed seed so that training is reproducible between runs
random_seed = 0
# "medium" allows bfloat16 matmuls on GPUs that support them (faster, slightly less precise)
matmul_precision = "medium"
# Training on labelled data (scratch / from_scvi) stops once the validation loss no longer improves
reference_early_stopping = True
# scArches query mapping: no weight decay, so the frozen reference weights are not shrunk,
# and a fixed number of epochs without early stopping
query_weight_decay = 0.0
query_early_stopping = False
# Share of the reference model's genes a query must have: below the first a warning, below the second
# an error. Missing genes are filled with zeros, which degrades the mapping without any other message.
min_gene_overlap_warn = 0.8
min_gene_overlap_error = 0.5
# scvi-tools' defaults for SCANVI.train (1.3.3): the mini-batch size and the share of the cells in
# the training set; the rest is the validation set
default_batch_size = 128
train_size = 0.9
# Smallest last mini-batch allowed in training: torch's BatchNorm fails on a batch of one cell, and
# scvi-tools warns below 3 (validate_data_split)
min_last_batch = 3

torch.set_float32_matmul_precision(matmul_precision)
torch.use_deterministic_algorithms(True)

scvi.settings.num_threads = int("${task.cpus}")
scvi.settings.seed = random_seed

accelerator = "gpu" if use_gpu else "cpu"

pred_col = f"scanvi:{model_name}"
conf_col = f"{pred_col}:conf"


def warn(message):
    print(f"WARNING: SCVITOOLS_SCANVI: {message}", file=sys.stderr)


if not latent_key:
    raise ValueError("SCVITOOLS_SCANVI: no obsm key for the latent space given (latent_key is empty).")


def train_batch_size(model):
    """
    The mini-batch size for model.train(): scvi-tools' default, unless a training data loader would
    end on a batch of fewer than min_last_batch cells; then the next larger size that avoids it.

    SCANVI.train passes train_size=0.9 to SemiSupervisedDataSplitter (scvi-tools 1.3.3), which
    splits the labelled and the unlabelled cells separately, ceil(train_size * n) training cells of
    each, and moves no cells for a small last batch (it does so only with train_size None, and only
    within each set). Training iterates over all training cells and, cycled alongside, over the
    labelled ones (SemiSupervisedDataLoader), so a last batch of one cell is possible in either.
    A loader of fewer than min_last_batch cells is a single small batch whatever the batch size, so
    it is not considered (otherwise the batch size would grow to all training cells).
    """
    labels_registry = model.adata_manager.get_state_registry(REGISTRY_KEYS.LABELS_KEY)
    labels = model.adata.obs[labels_registry.original_key].to_numpy()
    n_labelled = int((labels != labels_registry.unlabeled_category).sum())
    n_train_labelled = math.ceil(train_size * n_labelled)
    n_train_unlabelled = math.ceil(train_size * (len(labels) - n_labelled))
    loader_sizes = [n_train_labelled + n_train_unlabelled] + ([n_train_labelled] if n_labelled else [])

    checked_sizes = [n for n in loader_sizes if n >= min_last_batch]

    batch_size = default_batch_size
    while batch_size < max(loader_sizes) and any(0 < n % batch_size < min_last_batch for n in checked_sizes):
        batch_size += 1
    if batch_size != default_batch_size:
        print(
            f"SCVITOOLS_SCANVI: mini-batch size {batch_size} instead of {default_batch_size}: with "
            f"{default_batch_size}, training on {loader_sizes[0]} cells ({n_train_labelled} labelled) "
            f"would end on a batch of fewer than {min_last_batch} cells"
        )
    return batch_size


def split_columns(text):
    return [col.strip() for col in text.split(",") if col.strip()] or None


def read_counts(path):
    # obs, var and the raw counts only, the counts as X of the object built (one copy: the query
    # padding and the removal of cells copy X and every layer)
    with h5py.File(path, "r") as f:
        obs = read_elem(f["obs"])
        var = read_elem(f["var"])
        if "layers" in f and counts_layer in f["layers"]:
            print(f"SCVITOOLS_SCANVI: the counts are taken from layers['{counts_layer}']")
            counts = read_elem(f["layers"][counts_layer])
        elif "X" in f:
            print(f"SCVITOOLS_SCANVI: no '{counts_layer}' layer; the counts are taken from X, which must hold raw counts")
            counts = read_elem(f["X"])
        else:
            raise ValueError(f"SCVITOOLS_SCANVI: the input has neither layers['{counts_layer}'] nor X.")
    return ad.AnnData(X=counts, obs=obs, var=var)


def drop_cells_without_counts(adata):
    # A cell without counts has no library size, which the model cannot use
    totals = np.asarray(adata.X.sum(axis=1)).ravel()
    keep = totals > 0
    n_dropped = int((~keep).sum())
    if n_dropped == adata.n_obs:
        raise ValueError(f"SCVITOOLS_SCANVI: none of the {adata.n_obs} cells has counts on the {adata.n_vars} genes.")
    if n_dropped:
        warn(
            f"{n_dropped} of {adata.n_obs} cells have no counts on the {adata.n_vars} genes the model reads "
            "and are removed; the output has no latent space or prediction for them."
        )
        adata = adata[keep].copy()
    return adata


def use_counts_in_model_layer(adata, model_layer):
    # The model reads the layer it was set up with ("counts" for models trained by this pipeline),
    # or X: the counts (X) are given that layer, as the same matrix (no copy). Called after the
    # query padding and the removal of cells, so the counts are copied only once
    if model_layer is not None:
        adata.layers[model_layer] = adata.X


def require_reference_model(mode):
    if not os.path.exists(os.path.join(reference_model_path, "model.pt")):
        raise ValueError(f"SCVITOOLS_SCANVI: mode '{mode}' needs a reference model, but none was given.")


def load_checked_registry(model_cls, model_desc):
    registry = model_cls.load_registry(reference_model_path)
    if registry["model_name"] != model_cls.__name__:
        raise ValueError(
            f"SCVITOOLS_SCANVI: the {model_desc} is a {registry['model_name']} model; mode '{mode}' needs a {model_cls.__name__} model."
        )
    return registry


def check_obs_columns(adata, columns, what):
    missing = [col for col in columns if col and col not in adata.obs.columns]
    if missing:
        raise ValueError(f"SCVITOOLS_SCANVI: {what} needs the obs column(s) {missing}, which the input data does not have.")


def check_model_obs_columns(adata, setup_args, model_desc):
    # The query must have every obs column the reference model was set up with
    needed = [setup_args.get("batch_key"), setup_args.get("size_factor_key")]
    needed += setup_args.get("categorical_covariate_keys") or []
    needed += setup_args.get("continuous_covariate_keys") or []
    check_obs_columns(adata, needed, f"the {model_desc}")


def check_gene_overlap(adata, model_cls, model_desc):
    # Must run before prepare_query_anndata, which pads the missing reference genes with zeros
    reference_genes = model_cls.prepare_query_anndata(
        adata, reference_model_path, return_reference_var_names=True
    )
    n_found = int(reference_genes.isin(adata.var_names).sum())
    fraction = n_found / len(reference_genes) if len(reference_genes) else 0.0
    print(f"{n_found} of {len(reference_genes)} genes of the {model_desc} ({fraction:.1%}) are in the query data.")
    if fraction < min_gene_overlap_warn:
        message = (
            f"only {fraction:.1%} of the genes of the {model_desc} are in the query data; the missing genes "
            "are filled with zeros. Check that the query's var_names are the same kind of gene identifiers "
            f"as the reference (e.g. gene symbols, not Ensembl IDs; first query genes: {list(adata.var_names[:5])}, "
            f"first reference genes: {list(reference_genes[:5])}). Gene symbols in a var column are used "
            "with --annotate_symbol_col in --stage annotate, or the symbol_col of the samplesheet."
        )
        if fraction < min_gene_overlap_error:
            raise ValueError(f"SCVITOOLS_SCANVI: {message}")
        warn(message)


def report_new_categories(adata, registry):
    # A query may have batches and categorical covariate values the reference has not seen; scArches
    # adds them to the model (load_query_data extends the categories), so this only reports them
    field_registries = registry.get("field_registries", {})
    batch_key = registry["setup_args"].get("batch_key")
    batch_mapping = field_registries.get("batch", {}).get("state_registry", {}).get("categorical_mapping")
    known = {batch_key: batch_mapping} if batch_key and batch_mapping is not None else {}
    known.update(field_registries.get("extra_categorical_covs", {}).get("state_registry", {}).get("mappings", {}))
    for col, mapping in known.items():
        if col not in adata.obs.columns:
            continue
        new = sorted(set(adata.obs[col].astype(str).unique()) - set(str(c) for c in mapping))
        if new:
            shown = ", ".join(new[:20]) + (f", ... ({len(new)} in total)" if len(new) > 20 else "")
            print(f"'{col}': {len(new)} categories not in the reference model, added as new categories: {shown}")


def check_known_labels(adata, label_col, unlabeled_category):
    check_obs_columns(adata, [label_col], "scANVI's label column")
    known_labels = set(adata.obs[label_col].dropna().unique())
    known_labels.discard(unlabeled_category)
    if len(known_labels) < 2:
        raise ValueError(
            f"SCVITOOLS_SCANVI: not enough labels to run scANVI: '{label_col}' needs at least 2 labels "
            f"other than '{unlabeled_category}'."
        )


adata = read_counts("${h5ad}")
# The query's own labels (query mode only)
label_input = None

if mode == "scratch":
    categorical_covariates = split_columns(categorical_covariates)
    continuous_covariates = split_columns(continuous_covariates)
    check_obs_columns(
        adata, [batch_col] + (categorical_covariates or []) + (continuous_covariates or []), "the scANVI model"
    )

    adata = drop_cells_without_counts(adata)
    check_known_labels(adata, label_col, unlabeled_category)
    use_counts_in_model_layer(adata, counts_layer)

    SCANVI.setup_anndata(
        adata,
        layer=counts_layer,
        batch_key=batch_col,
        labels_key=label_col,
        unlabeled_category=unlabeled_category,
        categorical_covariate_keys=categorical_covariates,
        continuous_covariate_keys=continuous_covariates,
    )

    model = SCANVI(
        adata,
        n_hidden=n_hidden,
        n_layers=n_layers,
        n_latent=n_latent,
        dispersion=dispersion,
        gene_likelihood=gene_likelihood,
    )
    train_kwargs = {
        "max_epochs": int(max_epochs) if max_epochs else None,
        "early_stopping": reference_early_stopping,
    }

elif mode == "from_scvi":
    require_reference_model(mode)
    registry = load_checked_registry(SCVI, "reference scVI model")
    check_model_obs_columns(adata, registry["setup_args"], "reference scVI model")

    SCVI.prepare_query_anndata(adata, reference_model_path)
    adata = drop_cells_without_counts(adata)
    use_counts_in_model_layer(adata, registry["setup_args"].get("layer"))
    check_known_labels(adata, label_col, unlabeled_category)

    scvi_model = SCVI.load(reference_model_path, adata, accelerator=accelerator)
    model = SCANVI.from_scvi_model(
        scvi_model,
        labels_key=label_col,
        unlabeled_category=unlabeled_category,
    )
    train_kwargs = {
        "max_epochs": int(max_epochs) if max_epochs else None,
        "early_stopping": reference_early_stopping,
    }

elif mode == "query":
    require_reference_model(mode)
    registry = load_checked_registry(SCANVI, "reference scANVI model")
    setup_args = registry["setup_args"]
    check_model_obs_columns(adata, setup_args, "reference scANVI model")

    # Hide the query's labels from the model: keep them as label_input, and mark every cell as
    # unlabelled with the model's own unlabelled category, so no unknown label category is introduced
    model_labels_key = setup_args["labels_key"]
    model_unlabeled_category = setup_args["unlabeled_category"]
    if model_labels_key in adata.obs.columns:
        label_input = adata.obs[model_labels_key].copy()
    adata.obs[model_labels_key] = model_unlabeled_category

    check_gene_overlap(adata, SCANVI, "reference scANVI model")
    report_new_categories(adata, registry)
    SCANVI.prepare_query_anndata(adata, reference_model_path)
    adata = drop_cells_without_counts(adata)
    use_counts_in_model_layer(adata, setup_args.get("layer"))

    model = SCANVI.load_query_data(adata, reference_model_path, accelerator=accelerator)
    train_kwargs = {
        "max_epochs": query_max_epochs,
        "early_stopping": query_early_stopping,
        "plan_kwargs": {"weight_decay": query_weight_decay},
    }

else:
    raise ValueError(
        f"SCVITOOLS_SCANVI: unknown mode '{mode}'; expected 'scratch', 'from_scvi' or 'query'."
    )

# A query needs no check: load_query_data puts the module in eval mode (model.module.eval()), and
# Lightning (>= 2.2; 2.5.2 here) keeps it there during fit, so no BatchNorm layer computes batch
# statistics and a last batch of one cell is harmless (checked with scvi-tools 1.3.3). It does not
# rely on freeze_batchnorm_decoder (False by default; it only sets the momentum to 0). An upgrade of
# scvi-tools or Lightning could change this. Only the reference modes need the batch size check.
model.train(
    accelerator=accelerator,
    train_size=train_size,
    batch_size=default_batch_size if mode == "query" else train_batch_size(model),
    **train_kwargs,
)

latent = model.get_latent_representation()

# Label probabilities, cells x labels: the most likely label and its probability
probs = model.predict(soft=True)

# Fragment: the latent space and the predictions on the cells the model saw, no genes and no X
obs = pd.DataFrame(index=adata.obs_names.copy())
obs[pred_col] = pd.Categorical(probs.idxmax(axis=1).to_numpy())
obs[conf_col] = probs.max(axis=1).to_numpy()
if label_input is not None:
    # .values keeps a categorical column categorical
    obs[label_input_col] = label_input.loc[adata.obs_names].values

fragment = ad.AnnData(obs=obs, obsm={latent_key: latent})
fragment.write_h5ad(f"{prefix}.h5ad")
print(f"SCVITOOLS_SCANVI: {latent_key} ({latent.shape[1]} dimensions) and {pred_col} for {fragment.n_obs} cells")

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
