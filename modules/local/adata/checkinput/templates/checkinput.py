#!/usr/bin/env python3
"""Check the input object of --stage downstream before any analysis (DESIGN §2, §9).

New module (the fork checked nothing: with fewer than 2 groups presto and LIANA wrote no output and
the run exited 0). Reads only what it checks, with h5py and anndata.io.read_elem: whether X exists,
the var names, one obs column and the obsm key names. Fails with a clear message when:
- the object has no X (the marker genes and LIANA+ are computed on X);
- obs has no column obs_key, or the column has fewer than 2 groups with cells, or a group label holds '/'
  (anndata refuses '/' in the keys of the marker results, so presto would fail only when writing);
- the var names are not unique (COSG matches its scores to the genes by name);
- an obsm key of obsm_keys is missing (accepted as given or with the X_ prefix, as the report does).
"""

import platform
import sys

import anndata as ad
import h5py
import pandas as pd
import yaml
from anndata.io import read_elem

h5ad = "${h5ad}"
obs_key = "${obs_key}"
# Comma-separated, '' for none
obsm_keys = [key.strip() for key in "${obsm_keys}".split(",") if key.strip()]


def fail(message):
    print(f"ERROR: ADATA_CHECKINPUT: {message}", file=sys.stderr)
    sys.exit(1)


def preview(names, n=20):
    names = [str(name) for name in names]
    return ", ".join(names[:n]) + (f", ... ({len(names)} in total)" if len(names) > n else "")


with h5py.File(h5ad, "r") as f:
    # X
    if "X" not in f:
        fail(f"{h5ad} has no X; the marker genes and LIANA+ are computed on adata.X (log-normalised values)")

    # obs column and its groups (cells without a label are left out by the analysis)
    obs_columns = list(f["obs"].keys()) if "obs" in f else []
    index_name = f["obs"].attrs.get("_index", "_index") if "obs" in f else "_index"
    obs_columns = [col for col in obs_columns if col != index_name]
    if obs_key not in obs_columns:
        fail(
            f"{h5ad} has no obs column '{obs_key}' (--selected_clustering); "
            f"available columns: {preview(obs_columns, 50)}"
        )
    labels = pd.Series(read_elem(f["obs"][obs_key]))
    counts = labels.value_counts(dropna=True)
    counts = counts[counts > 0]
    if len(counts) < 2:
        fail(
            f"adata.obs['{obs_key}'] (--selected_clustering) has {len(counts)} group(s) with cells "
            f"({preview(counts.index)}); marker genes and cell-cell communication need at least 2"
        )
    # The group labels become keys of the marker results in uns, and anndata refuses '/' in a key
    slash_groups = sorted(str(group) for group in counts.index if "/" in str(group))
    if slash_groups:
        fail(
            f"the group label(s) {preview(slash_groups)} of adata.obs['{obs_key}'] (--selected_clustering) contain '/', "
            "which anndata does not allow in the keys of the marker results; rename the groups"
        )

    # var names
    var_index_name = f["var"].attrs.get("_index", "_index")
    var_names = pd.Index(read_elem(f["var"][var_index_name])).astype(str)
    if not var_names.is_unique:
        duplicated = var_names[var_names.duplicated()].unique()
        fail(
            f"the var names of {h5ad} are not unique ({len(duplicated)} duplicated: {preview(duplicated)}); "
            "COSG matches its scores to the genes by name"
        )

    # obsm keys
    available = list(f["obsm"].keys()) if "obsm" in f else []
    missing = [key for key in obsm_keys if key not in available and f"X_{key}" not in available]
    if missing:
        fail(f"obsm key(s) not in {h5ad}: {', '.join(missing)}; available: {preview(available, 50) or 'none'}")

    n_obs = labels.size
    n_vars = var_names.size

print(f"{h5ad}: {n_obs} cells x {n_vars} genes")
print(f"adata.obs['{obs_key}']: {len(counts)} groups with cells; {int(labels.isna().sum())} cells without a label")
if obsm_keys:
    print(f"obsm keys present: {', '.join(obsm_keys)}")

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "anndata": ad.__version__,
        "h5py": h5py.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
