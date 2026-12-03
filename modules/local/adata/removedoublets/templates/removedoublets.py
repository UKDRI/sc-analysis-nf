#!/usr/bin/env python3
"""Remove the cells scrublet called doublets (obs["predicted_doublet"]).

Port of the fork's DOUBLET_REMOVAL with its one method: the fork read the same column from
scrublet's .pkl side output and removed the cells called by at least `threshold` (always 1)
methods, so the removal mask is the same.
"""

import json
import platform

import anndata as ad
import pandas as pd
import yaml

# The input is a symlink into the previous task's work directory; never write through it
if "${h5ad}" == "${prefix}.h5ad":
    raise ValueError("ADATA_REMOVEDOUBLETS: input and output are both named ${prefix}.h5ad; set a different ext.prefix")

adata = ad.read_h5ad("${h5ad}")
prefix = "${prefix}"

if "predicted_doublet" not in adata.obs:
    raise ValueError(
        "ADATA_REMOVEDOUBLETS: obs has no 'predicted_doublet' column; doublet detection (scrublet) must run first"
    )

# Cells without a call count as not doublets (SCANPY_SCRUBLET already fills them with False)
predicted = adata.obs["predicted_doublet"]
n_missing = int(predicted.isna().sum())
if n_missing:
    print(f"WARNING: {n_missing} cells have no doublet call; counted as not doublets")
mask = predicted.astype("boolean").fillna(False).astype(bool).to_numpy()

n_cells = adata.n_obs
n_removed = int(mask.sum())
print(f"Removed {n_removed} of {n_cells} cells predicted as doublets")

adata = adata[~mask].copy()
adata.write_h5ad(f"{prefix}.h5ad")

# MultiQC

summary_html = f"<p>{n_removed} of {n_cells} cells removed (predicted as doublets by scrublet).</p>"

with open(f"{prefix}_mqc.json", "w") as f_json:
    custom_json = {
        "id": prefix,
        "parent_id": "doublet_predictions",
        "parent_name": "Doublet predictions",
        "parent_description": "Doublets removed per sample.",

        "section_name": "${meta.id}",
        "plot_type": "html",
        "data": summary_html,
    }

    json.dump(custom_json, f_json)

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "anndata": ad.__version__,
        "pandas": pd.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
