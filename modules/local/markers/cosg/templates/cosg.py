#!/usr/bin/env python3

# Marker genes by the COSG score (Dai et al. 2022, cosine similarity between a gene and a group
# indicator, penalised by the gene's similarity to the other groups; https://github.com/genecell/COSG).
# The results are built from COSG alone in the structure of sc.tl.rank_genes_groups: names, scores
# and cosg_scores (the COSG score), logfoldchanges (COSG's, computed like scanpy's), pts and
# pts_rest. No AUC and no p-values. They are stored in uns["rank_genes_groups_cosg"].
# Ranking keys, in order (the stored order is the ranking used by the marker export and the report):
#   COSG score desc, log2 fold change desc, fraction of expressing cells in the group desc
# Remaining ties keep the gene order of adata.var_names.
#
# Port of the fork's MARKERS_COSG, its "presto_ran false" case (--markers_method cosg), with the same
# computation. Changes (DESIGN §2, §6, §9): COSG always runs on its own, in parallel with presto, and
# writes uns["rank_genes_groups_cosg"] (the fork merged its score into presto's
# uns["rank_genes_groups"] when presto ran; that merge and re-sort is MARKERS_COMBINE now), so the
# rank_by and presto_ran inputs are gone; the output is an uns fragment (the input's obs index, no X,
# the uns entry) instead of the whole object; only X, obs and var are read.

import os
import platform
from importlib.metadata import version

os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"
os.environ["MPLCONFIGDIR"] = "./tmp/matplotlib"

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
import yaml
import cosg
from anndata.io import read_elem

from threadpoolctl import threadpool_limits
threadpool_limits(int("${task.cpus}"))


prefix = "${prefix}"
obs_key = "${obs_key}"
mu = float("${mu}")

# Only X, obs and var are read (not the layers, obsm, obsp and uns of the stage object)
with h5py.File("${h5ad}", "r") as f:
    adata = ad.AnnData(
        X=read_elem(f["X"]) if "X" in f else None,
        obs=read_elem(f["obs"]),
        var=read_elem(f["var"]),
    )

# The COSG entry (DESIGN §2); MARKERS_COMBINE builds the combined uns["rank_genes_groups"] from it
uns_key = "rank_genes_groups_cosg"
# Where COSG writes its own result (in the light AnnData below, which is not written)
cosg_key = "cosg"
# No expression filter in COSG, so every gene gets a score (COSG gives filtered genes -1). The
# marker export and the report filter on the fraction of expressing cells themselves.
remove_lowly_expressed = False


# Checks
if obs_key not in adata.obs.columns:
    raise ValueError(
        f"The grouping '{obs_key}' is not a column of adata.obs; "
        f"available columns: {', '.join(map(str, adata.obs.columns))}"
    )

var_names = adata.var_names.astype(str)
if not var_names.is_unique:
    raise ValueError("adata.var_names are not unique, so the COSG scores cannot be matched to the genes")
n_genes = len(var_names)

# Groups as MARKERS_PRESTO defines them: the categories with cells, in category order (else the
# sorted values); cells without a label are left out (COSG raises on them)
labels = adata.obs[obs_key]
labelled = labels.notna().to_numpy()
counts = labels.value_counts(dropna=True)
if isinstance(labels.dtype, pd.CategoricalDtype):
    groups = [group for group in labels.cat.categories if counts.get(group, 0) > 0]
else:
    try:
        groups = sorted(counts.index)
    except TypeError:
        groups = sorted(counts.index, key=str)
group_names = [str(group) for group in groups]
n_groups = len(group_names)

if len(set(group_names)) != n_groups:
    raise ValueError(f"The values of adata.obs['{obs_key}'] are not unique when written as text: {group_names}")
if n_groups < 2:
    raise ValueError(f"adata.obs['{obs_key}'] has fewer than 2 groups with cells ({n_groups}), so there are no marker genes")
n_unlabelled = int((~labelled).sum())
if n_unlabelled > 0:
    print(f"{n_unlabelled} cells have no '{obs_key}' label and are left out.")

codes = pd.Categorical(labels[labelled], categories=groups).codes.astype(np.intp)

X = adata.X
if X is None:
    raise ValueError("adata.X is empty; the COSG score is computed on adata.X")
if not labelled.all():
    X = X[labelled]

print("The marker results are built from COSG alone (no AUC, no p-values)")

# COSG on the labelled cells, with the group names as labels, in group order. A light AnnData that
# only references X; no uns, so COSG's fold change uses the natural log, as MARKERS_PRESTO does.
adata_cosg = ad.AnnData(
    X=X,
    obs=pd.DataFrame(
        {obs_key: pd.Categorical.from_codes(codes, categories=group_names)},
        index=adata.obs_names[labelled],
    ),
    var=pd.DataFrame(index=var_names),
)

# Fractions of cells with a non-zero value, genes x groups: in the group (pts) and in all other
# cells (pts_rest), as scanpy's pts / pts_rest and MARKERS_PRESTO. count_nonzero tests X != 0, so
# stored zeros count as zeros. aggregate drops empty categories and may order the groups
# differently, so its rows are matched to the groups by name. Taken before COSG runs on adata_cosg.
aggregated = sc.get.aggregate(adata_cosg, by=obs_key, func=["count_nonzero"])
group_rows = aggregated.obs_names.get_indexer(group_names)
if (group_rows < 0).any() or aggregated.n_obs != n_groups:
    raise ValueError(f"sc.get.aggregate returned the groups {list(aggregated.obs_names)}, expected {group_names}")
nonzero_in = np.asarray(aggregated.layers["count_nonzero"][group_rows], dtype=np.float64).T
del aggregated
group_size = np.bincount(codes, minlength=n_groups).astype(np.float64)
pts = nonzero_in / group_size
pts_rest = (nonzero_in.sum(axis=1, keepdims=True) - nonzero_in) / (codes.size - group_size)

print(f"COSG on adata.X, grouped by '{obs_key}' ({n_groups} groups, {adata_cosg.n_obs} cells), mu = {mu}")

cosg.cosg(
    adata_cosg,
    groupby=obs_key,
    mu=mu,
    remove_lowly_expressed=remove_lowly_expressed,
    n_genes_user=n_genes,
    key_added=cosg_key,
    use_raw=False,
    layer=None,
    calculate_logfoldchanges=True,
    calculate_pvalues=False,
    return_by_group=False,
)
cosg_result = adata_cosg.uns[cosg_key]
del adata_cosg, X

cosg_fields = {str(field): field for field in cosg_result["names"].dtype.names}
if set(cosg_fields) != set(group_names):
    raise ValueError(f"COSG returned the groups {list(cosg_fields)}, expected {group_names}")
if "logfoldchanges" not in cosg_result:
    raise ValueError("COSG returned no log fold changes (calculate_logfoldchanges=True)")


def cosg_in_var_order(key: str, group: str, fill: float) -> tuple[np.ndarray, int]:
    """COSG's per-group field `key` in adata.var_names order; genes COSG did not return get `fill`."""
    field = cosg_fields[group]
    values = pd.Series(
        np.asarray(cosg_result[key][field], dtype=np.float32),
        index=np.asarray(cosg_result["names"][field]).astype(str),
    ).reindex(var_names)
    n_missing = int(values.isna().sum())
    return values.fillna(fill).to_numpy(dtype=np.float32), n_missing


# Per-group fields as genes x groups arrays in adata.var_names order, so that sorting with a stable
# sort leaves the remaining ties in var_names order
fields = {
    "cosg_scores": np.empty((n_genes, n_groups), dtype=np.float32),
    "logfoldchanges": np.empty((n_genes, n_groups), dtype=np.float32),
}
n_missing = 0
for g, name in enumerate(group_names):
    # Genes without a COSG score get 0, the score COSG itself gives a gene with no expression
    fields["cosg_scores"][:, g], missing = cosg_in_var_order("scores", name, 0.0)
    n_missing += missing
    fields["logfoldchanges"][:, g], _ = cosg_in_var_order("logfoldchanges", name, np.nan)

if n_missing > 0:
    print(f"{n_missing} gene-group pairs had no COSG score and got 0")

# "scores" is the primary metric: the COSG score
fields["scores"] = fields["cosg_scores"].copy()

# Ranking per group (np.lexsort: stable, the last key is the primary one; descending = negated).
# The keys are compared as stored, so the stored values explain the order.
order = np.empty((n_genes, n_groups), dtype=np.intp)
for g in range(n_groups):
    keys = (-pts[:, g], -fields["logfoldchanges"][:, g].astype(np.float32), -fields["cosg_scores"][:, g])
    order[:, g] = np.lexsort(keys)


def per_group_records(values: np.ndarray, dtype) -> np.recarray:
    """genes x groups matrix as scanpy's record array: one field per group, in ranking order."""
    frame = pd.DataFrame({name: values[order[:, g], g] for g, name in enumerate(group_names)})
    return frame.to_records(index=False, column_dtypes={name: dtype for name in group_names})


gene_names = np.broadcast_to(var_names.to_numpy()[:, np.newaxis], (n_genes, n_groups))
records = {"names": per_group_records(gene_names, "O")}
records.update({key: per_group_records(fields[key], np.float32) for key in ("cosg_scores", "logfoldchanges", "scores")})

results = {
    "params": {
        "groupby": obs_key,
        "reference": "rest",
        "use_raw": False,
        # No "layer": None: anndata >= 0.12 writes None as a 'null' element older anndata cannot read
        "method": "cosg",
        "ranked_by": "cosg",
        "methods": "cosg",
        "cosg_mu": mu,
    },
    **records,
    "pts": pd.DataFrame(pts, index=var_names, columns=group_names),
    "pts_rest": pd.DataFrame(pts_rest, index=var_names, columns=group_names),
}

# uns fragment (DESIGN §6): the input's obs index (no cells removed), no X, the COSG entry
fragment = ad.AnnData(obs=pd.DataFrame(index=adata.obs_names), uns={uns_key: results})
fragment.write_h5ad(f"{prefix}.h5ad")
print(f"Wrote adata.uns['{uns_key}']: {n_groups} groups x {n_genes} genes, ranked by the COSG score")

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "scanpy": sc.__version__,
        "anndata": ad.__version__,
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "cosg": version("cosg"),
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
