#!/usr/bin/env python3
"""g:Profiler enrichment of each group's marker genes (sc.queries.enrich; needs internet).

Port of the fork's SCANPY_ENRICH with the same computation: the marker entry is filtered with
sc.tl.filter_rank_genes_groups (min_in_group_fraction, min_fold_change, max_out_group_fraction); each
group's query is the genes kept by the filter, in the stored ranking order, and, when the entry has
adjusted p-values (presto), only those with pvals_adj < pval_cutoff.

Changes (DESIGN §2, §6, §9):
- reads the entry named by markers_key (--markers_key) from an uns fragment (its obs index and that
  entry only; the filter uses the entry's logfoldchanges, pts and pts_rest, not X), and writes an uns
  fragment with uns['enrich_gprofiler'] = {'params': {...}, 'results': {group: DataFrame}} (the fork
  wrote the whole object with the results under uns['rank_genes_groups']['enrich']);
- #3a: only network and HTTP errors of the g:Profiler query are caught (requests' exceptions, and the
  AssertionError gprofiler-official raises for a non-200 response): a warning, and the group gets a
  table with one 'note' row saying so. Anything else fails the task (the fork's bare except wrote
  'empty set' for any error, an ImportError included);
- a group without genes after the filters is not queried; its table has one 'note' row (the fork sent
  the empty query, whose error the bare except turned into 'empty set').
"""

import os
import platform
import sys

os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"
os.environ["MPLCONFIGDIR"] = "./tmp/matplotlib"

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import requests
import scanpy as sc
import yaml
from anndata.io import read_elem
from importlib.metadata import version

from threadpoolctl import threadpool_limits
threadpool_limits(int("${task.cpus}"))

# parameters
prefix = "${prefix}"
species = "${species}"
markers_key = "${markers_key}"

min_in_group_fraction = float("${min_in_group_fraction}")
min_fold_change = float("${min_fold_change}")
max_out_group_fraction = float("${max_out_group_fraction}")

# Where the filtered entry goes (in the light AnnData below, which is not written)
markers_key_filtered = markers_key + "_filtered"
# Adjusted p-value cutoff for the genes sent to g:Profiler; the default of sc.queries.enrich, which
# the fork called on the AnnData before, so the presto results are queried with the same genes
pval_cutoff = 0.05
# The result entry (DESIGN §2)
uns_key = "enrich_gprofiler"

dict_species = {
    'human': 'hsapiens',
    'homo_sapiens': 'hsapiens',
    'homo sapiens': 'hsapiens',
    'hs': 'hsapiens',
    'mouse': 'mmusculus',
    'mus_musculus': 'mmusculus',
    'mus musculus': 'mmusculus',
    'mm': 'mmusculus'
}
organism = dict_species[species] if species in dict_species else species


def warn(message):
    print(f"WARNING: SCANPY_ENRICH: {message}", file=sys.stderr)


# The marker entry and the obs index of the fragment
with h5py.File("${h5ad}", "r") as f:
    if "uns" not in f or markers_key not in f["uns"]:
        available = ", ".join(f["uns"].keys()) if "uns" in f else "none"
        raise ValueError(f"${h5ad} has no uns['{markers_key}'] (--markers_key); uns entries: {available}")
    entry = read_elem(f["uns"][markers_key])
    obs_names = pd.Index(read_elem(f["obs"]).index)

for field in ("names", "logfoldchanges", "pts", "pts_rest", "params"):
    if field not in entry:
        raise ValueError(f"uns['{markers_key}'] has no '{field}'; it was not made by the marker steps of this pipeline")

# A light AnnData holding the entry; sc.tl.filter_rank_genes_groups reads only the entry here,
# because it has the fold changes and the fractions for the same grouping
adata = ad.AnnData(obs=pd.DataFrame(index=obs_names), uns={markers_key: entry})

# filter genes
sc.tl.filter_rank_genes_groups(adata, key=markers_key, key_added=markers_key_filtered,
                               min_in_group_fraction=min_in_group_fraction, min_fold_change=min_fold_change,
                               max_out_group_fraction=max_out_group_fraction)

# compute enrichment per group
dict_enrich = {}
failed = []

# Gene list per group from the filtered results: the genes kept by the filter (non-NaN names), in the
# stored ranking order, and, when presto ran (pvals_adj exists), only those with pvals_adj < pval_cutoff.
# This is what sc.queries.enrich(adata, group, key=...) selected via sc.get.rank_genes_groups_df, which
# raises a KeyError on COSG-only results (no p-values).
filtered = adata.uns[markers_key_filtered]
has_pvals_adj = 'pvals_adj' in filtered

for grp in filtered['names'].dtype.names:

    names = pd.Series(filtered['names'][grp], dtype=object)
    keep = names.notna().to_numpy()
    if has_pvals_adj:
        keep &= np.asarray(filtered['pvals_adj'][grp], dtype=float) < pval_cutoff
    gene_list = names[keep].astype(str).tolist()

    if not gene_list:
        print(f"Group '{grp}': no genes pass the filters; not queried.")
        dict_enrich[grp] = pd.DataFrame({'note': ['No marker genes passed the filters, so g:Profiler was not queried.']})
        continue

    try:
        enrichment = sc.queries.enrich(gene_list, org=organism)
    except (requests.exceptions.RequestException, AssertionError) as err:
        # Network errors (requests) and non-200 responses (gprofiler-official raises AssertionError)
        warn(f"the g:Profiler query of group '{grp}' failed ({type(err).__name__}: {err}).")
        failed.append(str(grp))
        dict_enrich[grp] = pd.DataFrame({'note': [f"The g:Profiler query failed (network or HTTP error: {err})."]})
        continue
    enrichment['significant'] = [str(val) for val in enrichment['significant']]
    enrichment['parents'] = [",".join(golist) for golist in enrichment['parents']]
    dict_enrich[grp] = enrichment.copy()
    print(f"Group '{grp}': {len(gene_list)} genes queried, {len(enrichment)} terms.")

if failed:
    warn(f"the g:Profiler queries of {len(failed)} group(s) failed: {', '.join(failed)}; their tables hold a note instead.")

params = {
    "markers_key": markers_key,
    "organism": organism,
    "min_in_group_fraction": min_in_group_fraction,
    "min_fold_change": min_fold_change,
    "max_out_group_fraction": max_out_group_fraction,
}
if has_pvals_adj:
    params["pval_cutoff"] = pval_cutoff

# uns fragment (DESIGN §6): the input's obs index (no cells removed), no X, the enrichment entry
fragment = ad.AnnData(obs=pd.DataFrame(index=obs_names), uns={uns_key: {"params": params, "results": dict_enrich}})
fragment.write_h5ad(f"{prefix}.h5ad")


# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "scanpy": sc.__version__,
        "anndata": ad.__version__,
        "pandas": pd.__version__,
        "gprofiler-official": version("gprofiler-official"),
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
