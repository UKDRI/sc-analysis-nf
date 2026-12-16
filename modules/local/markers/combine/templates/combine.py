#!/usr/bin/env python3

# The combined marker table, uns["rank_genes_groups"], from the per-method entries of MARKERS_PRESTO
# (uns["rank_genes_groups_presto"]) and MARKERS_COSG (uns["rank_genes_groups_cosg"]) (DESIGN §2).
# - Both entries: the presto results plus the COSG score as "cosg_scores" (matched by gene name),
#   every per-group field re-sorted with the keys of rank_by. "scores" is the primary metric (AUC or
#   COSG score); logfoldchanges, pts and pts_rest are presto's.
# - One entry: a copy of it (rank_by must be the method's own ranking: auc for presto, cosg for COSG).
# params record the methods ("presto,cosg"), the source entries ("sources"), the ranking
# ("ranked_by") and COSG's mu ("cosg_mu") when COSG ran.
# Ranking keys, in order (the stored order is the ranking used by the marker export and the report):
#   auc:  AUC desc, adjusted p-value asc, log2 fold change desc, COSG score desc
#   cosg: COSG score desc, log2 fold change desc, fraction of expressing cells in the group desc
# Remaining ties keep the gene order of adata.var_names (the order of the entries' pts index).
#
# New module: the merge and re-sort of the fork's MARKERS_COSG ("presto_ran true" case), moved out of
# COSG so that presto and COSG run independently, each with its own entry (DESIGN §9). The combined
# table equals the fork's presto + COSG table: the fork took the fractions of expressing cells for the
# cosg ranking from its own count (the same values as presto's pts) and the COSG scores from COSG's
# result reindexed to the genes (genes without a score got 0, as MARKERS_COSG stores them).
# New: params "sources".

import platform
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import yaml
from anndata.io import read_elem

prefix = "${prefix}"
# Ranking of the combined table: "auc" (needs presto) or "cosg" (needs COSG); '' = auc when presto
# ran, else cosg (--markers_rank_by unset)
rank_by = "${rank_by}".strip().lower()

# Folder the process stages the fragments into (stageAs: 'markers/*'); sorted by staged name, so
# the order does not depend on the channel
markers_dir = Path("markers")
fragment_files = sorted(str(path) for path in markers_dir.iterdir() if path.is_file()) if markers_dir.is_dir() else []

# The combined entry (DESIGN §2), read by the enrichment, the marker export and the report through
# --markers_key
uns_key = "rank_genes_groups"
method_keys = {"presto": "rank_genes_groups_presto", "cosg": "rank_genes_groups_cosg"}


def is_per_group(value, group_names: list) -> bool:
    """True for scanpy's per-group record arrays (one field per group)."""
    return (isinstance(value, np.ndarray) and value.dtype.names is not None
            and set(value.dtype.names) == set(group_names))


# The per-method entries and the obs index of each fragment
entries = {}
obs_names = None
for fragment_file in fragment_files:
    with h5py.File(fragment_file, "r") as f:
        found = [method for method, key in method_keys.items() if "uns" in f and key in f["uns"]]
        if len(found) != 1:
            raise ValueError(
                f"{fragment_file} must hold exactly one of the entries "
                f"{', '.join(method_keys.values())} in uns; it holds {len(found)}"
            )
        method = found[0]
        if method in entries:
            raise ValueError(f"More than one fragment holds uns['{method_keys[method]}']")
        entries[method] = read_elem(f["uns"][method_keys[method]])
        fragment_obs_names = pd.Index(read_elem(f["obs"]).index).astype(str)
    if obs_names is None:
        obs_names = fragment_obs_names
    elif not obs_names.equals(fragment_obs_names):
        raise ValueError("The marker fragments do not have the same cells (obs index); they must come from the same input")

if not entries:
    raise ValueError("No marker fragment was given (MARKERS_PRESTO and/or MARKERS_COSG)")

has_presto = "presto" in entries
has_cosg = "cosg" in entries
if rank_by == "":
    rank_by = "auc" if has_presto else "cosg"
if rank_by not in ("auc", "cosg"):
    raise ValueError(f"rank_by must be 'auc' or 'cosg' (--markers_rank_by), not '{rank_by}'")
if rank_by == "auc" and not has_presto:
    raise ValueError(f"rank_by is '{rank_by}', but there are no presto results: ranking by AUC needs MARKERS_PRESTO (--markers_method presto)")
if rank_by == "cosg" and not has_cosg:
    raise ValueError(f"rank_by is '{rank_by}', but there are no COSG results: ranking by the COSG score needs MARKERS_COSG (--markers_method cosg)")

sources = ",".join(method_keys[method] for method in ("presto", "cosg") if method in entries)

if not (has_presto and has_cosg):
    # One method: its entry as it is, ranked by its own metric
    method = "presto" if has_presto else "cosg"
    rgg = entries[method]
    print(f"Only {method} ran: uns['{uns_key}'] is a copy of uns['{method_keys[method]}'], ranked by {rank_by}")
    rgg["params"]["sources"] = sources
else:
    rgg = entries["presto"]
    cosg_entry = entries["cosg"]
    params = rgg.get("params", {})
    cosg_params = cosg_entry.get("params", {})
    if params.get("method") != "presto" or cosg_params.get("method") != "cosg":
        raise ValueError(
            f"uns['{method_keys['presto']}'] and uns['{method_keys['cosg']}'] hold methods "
            f"'{params.get('method')}' and '{cosg_params.get('method')}', not presto and cosg"
        )
    obs_key = params.get("groupby")
    if obs_key != cosg_params.get("groupby"):
        raise ValueError(
            f"presto grouped by '{obs_key}' and COSG by '{cosg_params.get('groupby')}'; "
            "the combined table needs the same grouping"
        )

    group_names = [str(name) for name in rgg["names"].dtype.names]
    n_groups = len(group_names)
    if set(cosg_entry["names"].dtype.names) != set(group_names):
        raise ValueError(
            f"The groups of the COSG results {list(cosg_entry['names'].dtype.names)} differ from the groups "
            f"of the presto results {group_names}"
        )
    # The genes in adata.var_names order (presto's and COSG's pts are indexed by them)
    var_names = pd.Index(rgg["pts"].index).astype(str)
    if not var_names.is_unique or not var_names.equals(pd.Index(cosg_entry["pts"].index).astype(str)):
        raise ValueError("The presto and COSG results do not hold the same unique genes")
    n_genes = len(var_names)
    print(f"Adding the COSG score to the presto results ({n_groups} groups of '{obs_key}', {n_genes} genes)")

    # Per-group fields as genes x groups arrays in var_names order (dtype per field), so that sorting
    # with a stable sort leaves the remaining ties in var_names order
    fields = {}
    dtypes = {}
    for key in [key for key, value in rgg.items() if is_per_group(value, group_names) and key != "names"]:
        dtypes[key] = rgg[key].dtype[group_names[0]]
        fields[key] = np.empty((n_genes, n_groups), dtype=dtypes[key])
    for g, name in enumerate(group_names):
        position = var_names.get_indexer(np.asarray(rgg["names"][name]).astype(str))
        if (position < 0).any() or np.unique(position).size != n_genes:
            raise ValueError(f"The presto results of group '{name}' do not hold each gene once")
        for key in fields:
            fields[key][position, g] = np.asarray(rgg[key][name])

    # COSG scores in var_names order; genes without one get 0, the score COSG gives a gene with no
    # expression (MARKERS_COSG stores every gene, so none is missing)
    fields["cosg_scores"] = np.empty((n_genes, n_groups), dtype=np.float32)
    dtypes["cosg_scores"] = np.float32
    n_missing = 0
    for g, name in enumerate(group_names):
        values = pd.Series(
            np.asarray(cosg_entry["cosg_scores"][name], dtype=np.float32),
            index=np.asarray(cosg_entry["names"][name]).astype(str),
        ).reindex(var_names)
        n_missing += int(values.isna().sum())
        fields["cosg_scores"][:, g] = values.fillna(0.0).to_numpy(dtype=np.float32)
    if n_missing > 0:
        print(f"{n_missing} gene-group pairs had no COSG score and got 0")

    # "scores" is the primary metric: the AUC (as MARKERS_PRESTO stores it, float32) or the COSG score
    fields["scores"] = fields["auc"].astype(np.float32) if rank_by == "auc" else fields["cosg_scores"].copy()
    dtypes["scores"] = np.float32

    # Fraction of expressing cells in the group, genes x groups in var_names order
    pts = rgg["pts"].reindex(index=var_names, columns=group_names).to_numpy(dtype=np.float64)

    # Ranking per group (np.lexsort: stable, the last key is the primary one; descending = negated).
    # The keys are compared as stored, so the stored values explain the order.
    order = np.empty((n_genes, n_groups), dtype=np.intp)
    for g in range(n_groups):
        if rank_by == "auc":
            keys = (-fields["cosg_scores"][:, g], -fields["logfoldchanges"][:, g].astype(np.float32),
                    fields["pvals_adj"][:, g], -fields["auc"][:, g])
        else:
            keys = (-pts[:, g], -fields["logfoldchanges"][:, g].astype(np.float32), -fields["cosg_scores"][:, g])
        order[:, g] = np.lexsort(keys)

    def per_group_records(values: np.ndarray, dtype) -> np.recarray:
        """genes x groups matrix as scanpy's record array: one field per group, in ranking order."""
        frame = pd.DataFrame({name: values[order[:, g], g] for g, name in enumerate(group_names)})
        return frame.to_records(index=False, column_dtypes={name: dtype for name in group_names})

    gene_names = np.broadcast_to(var_names.to_numpy()[:, np.newaxis], (n_genes, n_groups))
    records = {"names": per_group_records(gene_names, "O")}
    records.update({key: per_group_records(fields[key], dtypes[key]) for key in fields})

    rgg.update(records)
    rgg["params"]["ranked_by"] = rank_by
    rgg["params"]["methods"] = "presto,cosg"
    rgg["params"]["cosg_mu"] = float(cosg_params["cosg_mu"])
    rgg["params"]["sources"] = sources

print(f"uns['{uns_key}']: methods {rgg['params']['methods']}, ranked by {rank_by}, from {sources}")

# uns fragment (DESIGN §6): the input's obs index (no cells removed), no X, the combined entry
fragment = ad.AnnData(obs=pd.DataFrame(index=obs_names), uns={uns_key: rgg})
fragment.write_h5ad(f"{prefix}.h5ad")

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "anndata": ad.__version__,
        "numpy": np.__version__,
        "pandas": pd.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
