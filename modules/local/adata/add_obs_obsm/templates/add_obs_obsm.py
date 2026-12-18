#!/usr/bin/env python3
"""Add the obs columns, obsm entries and top-level uns entries of fragment h5ad files to a base object,
by cell name.

Port of the fork's ADATA_ADD_OBS_OBSM with the same computation. Changes: the fragments' obs and
obsm are read with anndata.io.read_elem instead of whole files; without fragments the base is
passed through unchanged (the fork failed); the fork's ext.obs_prefixes and ext.obsm_keys filters
are not ported: every obs column and obsm key is copied. Two per-alias options of the fork, used by
--stage annotate: ext.remove_unused_categories and ext.added_obs_tsv (the TSV of the copied obs
columns, which the fork wrote when ext.obs_prefixes was set). uns fragments (DESIGN §6, step 6):
the fragments' top-level uns entries are copied too (downstream's marker, enrichment and LIANA+
results), under the same rules as obs and obsm (the first file wins, ext.overwrite replaces the
base's); an uns fragment carries the base's full obs index, so it removes no cells.
"""

import platform
import shutil
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import yaml
from anndata.io import read_elem

# The input is a symlink into the previous task's work directory; never write through it
if "${base}" == "${prefix}.h5ad":
    raise ValueError("ADATA_ADD_OBS_OBSM: input and output are both named ${prefix}.h5ad; set a different ext.prefix")

prefix = "${prefix}"
# Per-call setting (task.ext.overwrite): replace obs columns, obsm keys and uns entries the base
# already has (default: keep the base's)
overwrite = "${task.ext.overwrite ?: false}" == "true"
# Per-call setting (task.ext.remove_unused_categories): after the base is cut to the fragments' cells,
# drop the categories no remaining cell has from every categorical obs column (default: keep them)
remove_unused_categories = "${task.ext.remove_unused_categories ?: false}" == "true"
# Per-call setting (task.ext.added_obs_tsv): also write <prefix>_added_obs.tsv, the cells x the obs
# columns copied from the fragments (default: no table)
added_obs_tsv = "${task.ext.added_obs_tsv ?: false}" == "true"

# Folder the process stages the fragments into (stageAs: 'add/*')
add_dir = Path("add")
# Index name of the TSV of the copied obs columns
tsv_index_label = "barcode"


def warn(message):
    print(f"WARNING: ADATA_ADD_OBS_OBSM: {message}", file=sys.stderr)


def write_versions():
    versions = {
        "${task.process}": {
            "python": platform.python_version(),
            "anndata": ad.__version__,
            "pandas": pd.__version__,
            "numpy": np.__version__,
        }
    }
    with open("versions.yml", "w") as f:
        yaml.dump(versions, f)


# Sorted by staged name, so the first file wins the same way whatever the channel order
add_files = sorted(str(path) for path in add_dir.iterdir() if path.is_file()) if add_dir.is_dir() else []
if not add_files:
    # Nothing to add (no tool produced a fragment for this object): the base as it is
    print("No fragment to add; the base object is passed through unchanged.")
    shutil.copyfile("${base}", f"{prefix}.h5ad")
    write_versions()
    sys.exit(0)

adata = ad.read_h5ad("${base}")

# obs columns, obsm entries and uns entries to copy from each file, with its cell names; only obs,
# obsm and uns are read from the fragments
to_add = []
add_uns = {}
for add_file in add_files:
    with h5py.File(add_file, "r") as f:
        add_obs = read_elem(f["obs"])
        add_obsm = read_elem(f["obsm"]) if "obsm" in f else {}
        add_uns[add_file] = read_elem(f["uns"]) if "uns" in f else {}
    add_obsnames = [str(bc) for bc in add_obs.index]
    to_add.append((add_file, add_obs, add_obsm, add_obsnames))

# subset to the cells every file to add from has
keep = np.ones(adata.n_obs, dtype=bool)
for add_file, _, _, add_obsnames in to_add:
    in_add = adata.obs_names.isin(add_obsnames)
    if not in_add.all():
        warn(f"{int((~in_add).sum())} of {adata.n_obs} cells are not in {add_file} and are removed.")
    keep &= in_add
adata = adata[keep].copy()

# add to base adata; a column or key two files share is taken from the first file
added_obs = {}
added_obsm = {}
replaced = []
for add_file, add_obs, add_obsm, add_obsnames in to_add:
    dict_idx = {bc: idx for idx, bc in enumerate(add_obsnames)}
    order_add = [dict_idx[bc] for bc in adata.obs_names]

    rows = add_obs.iloc[order_add, :]
    for col in rows.columns:
        if col in added_obs:
            warn(f"obs column '{col}' is in {added_obs[col]} and {add_file}; keeping the one from {added_obs[col]}.")
            continue
        if col in adata.obs:
            if not overwrite:
                continue
            replaced.append(f"obs['{col}']")
        values = rows[col].copy()
        values.index = adata.obs_names
        adata.obs[col] = values
        added_obs[col] = add_file

    for emb, value in add_obsm.items():
        if emb in added_obsm:
            warn(f"obsm key '{emb}' is in {added_obsm[emb]} and {add_file}; keeping the one from {added_obsm[emb]}.")
            continue
        if emb in adata.obsm:
            if not overwrite:
                continue
            replaced.append(f"obsm['{emb}']")
        if isinstance(value, pd.DataFrame):
            value = value.iloc[order_add].copy()
            value.index = adata.obs_names
        else:
            value = value[order_add, :].copy()
        adata.obsm[emb] = value
        added_obsm[emb] = add_file

# top-level uns entries, not tied to cells
added_uns = {}
for add_file in add_files:
    for key, value in add_uns[add_file].items():
        if key in added_uns:
            warn(f"uns entry '{key}' is in {added_uns[key]} and {add_file}; keeping the one from {added_uns[key]}.")
            continue
        if key in adata.uns:
            if not overwrite:
                continue
            replaced.append(f"uns['{key}']")
        adata.uns[key] = value
        added_uns[key] = add_file

if remove_unused_categories:
    # e.g. a subset of clusters: no empty groups in the categorical columns
    trimmed = []
    for col in adata.obs.columns:
        if isinstance(adata.obs[col].dtype, pd.CategoricalDtype):
            categories = adata.obs[col].cat.categories
            adata.obs[col] = adata.obs[col].cat.remove_unused_categories()
            kept = categories.isin(adata.obs[col].cat.categories)
            if not kept.all():
                trimmed.append(col)
                # keep the colours stored per category in step with the categories
                colors_key = f"{col}_colors"
                if colors_key in adata.uns and len(adata.uns[colors_key]) == len(categories):
                    adata.uns[colors_key] = np.asarray(adata.uns[colors_key])[kept]
    if trimmed:
        print(f"Removed unused categories from {len(trimmed)} obs columns: {', '.join(map(str, trimmed))}")

if replaced:
    warn(f"replaced {len(replaced)} existing entries of the base object: {', '.join(replaced)}")
print(f"Added {len(added_obs)} obs columns, {len(added_obsm)} obsm keys and {len(added_uns)} uns entries to {adata.n_obs} cells.")

adata.write_h5ad(f"{prefix}.h5ad")

if added_obs_tsv:
    if not added_obs:
        warn("no obs column was copied from the fragments; the table holds the cell names only.")
    adata.obs[list(added_obs)].to_csv(f"{prefix}_added_obs.tsv", sep="\\t", index_label=tsv_index_label)

write_versions()
