#!/usr/bin/env python3
"""Cell-cell communication with LIANA+ rank aggregate on the consensus ligand-receptor resource.

Port of the fork's LIANA_RANKAGGREGATE with the same computation: the consensus resource (bundled with
liana, no download), translated to the species' gene symbols with the HCOP ortholog table for a
non-human species (mappings with support from at least min_evidence sources, one-to-one), the object cut
to the resource's ligand and receptor genes, li.mt.rank_aggregate on X grouped by obs_key.

Changes (DESIGN §2, §6, §9):
- the output is an uns fragment (the input's obs index, no X, uns['liana_res']); no .pkl copy of the
  result (DESIGN §6); only X, obs and var are read;
- LIANA+ finding no interaction (its "cannot set a frame with no defined index and a scalar" error,
  which the fork printed and then wrote no output) gives a warning and an empty liana_res with the
  result columns, and the run goes on (user decision 2026-12-16);
- fewer than 2 groups fail the task (the fork skipped LIANA+ and wrote no output); so does an object
  without any gene of the (translated) resource, with a message naming --species and
  --ortholog_hcop_directory (the fork failed there with LIANA+'s ZeroDivisionError);
- a missing HCOP file fails with a message naming the file it looked for.
"""

import os
import platform
import sys
from pathlib import Path

os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"
os.environ["MPLCONFIGDIR"] = "./tmp/matplotlib"

import anndata as ad
import h5py
import pandas as pd
import scanpy as sc
import liana as li
import yaml
from anndata.io import read_elem

from threadpoolctl import threadpool_limits

threadpool_limits(int("${task.cpus}"))

hcop_dir = "${hcop_dir}"
prefix = "${prefix}"
obs_key = "${obs_key}"
species = "${species}"
# Minimum number of sources supporting an HCOP ortholog mapping (the fork's value)
min_evidence = 3
# The result entry (DESIGN §2), as li.mt.rank_aggregate names it
uns_key = "liana_res"
# The text of LIANA+'s error when no interaction passes its filters
no_interaction_error = "cannot set a frame with no defined index and a scalar"

dict_species = {
    'homo_sapiens': 'human',
    'homo sapiens': 'human',
    'hs': 'human',
    'mus_musculus': 'mouse',
    'mus musculus': 'mouse',
    'mm': 'mouse'
}

species = dict_species[species] if species in dict_species.keys() else species


def warn(message):
    print(f"WARNING: LIANA_RANKAGGREGATE: {message}", file=sys.stderr)


# Only X, obs and var are read (not the layers, obsm, obsp and uns of the stage object)
with h5py.File("${h5ad}", "r") as f:
    adata = ad.AnnData(
        X=read_elem(f["X"]) if "X" in f else None,
        obs=read_elem(f["obs"]),
        var=read_elem(f["var"]),
    )

if obs_key not in adata.obs.columns:
    raise ValueError(
        f"The grouping '{obs_key}' is not a column of adata.obs; "
        f"available columns: {', '.join(map(str, adata.obs.columns))}"
    )
n_groups = adata.obs[obs_key].nunique()
if n_groups < 2:
    raise ValueError(f"adata.obs['{obs_key}'] has fewer than 2 groups ({n_groups}), so there is no cell-cell communication to infer")

# Getting ortholog mappings if needed
if species != "human" and not hcop_dir.strip():
    raise ValueError(
        f"--ortholog_hcop_directory is required for LIANA+ with species '{species}'. Download "
        f"human_{species}_hcop_fifteen_column.txt.gz from https://www.genenames.org/download/hcop/tsv/ "
        "into a directory and pass that directory."
    )

resource = None
if species != "human":
    path_ortho = hcop_dir + "/human_" + species + "_hcop_fifteen_column.txt.gz"
    if not Path(path_ortho).is_file():
        raise ValueError(
            f"The HCOP ortholog table {Path(path_ortho).name} is not in --ortholog_hcop_directory; download it "
            "from https://www.genenames.org/download/hcop/tsv/"
        )
    try:
        source_colname = species + "_symbol"

        resource = li.rs.select_resource('consensus')

        # code adpated from https://github.com/saezlab/liana-py/blob/main/src/liana/resource/_orthology.py
        map_df = pd.read_csv(path_ortho, sep='\t', low_memory=False)
        map_df['evidence'] = map_df['support'].apply(lambda x: len(x.split(',')))
        map_df = map_df[map_df['evidence'] >= min_evidence]
        map_df = map_df.rename(columns={'human_symbol': 'source', source_colname: 'target'})
        map_df = map_df[['source', 'target']].copy()

        resource = li.rs.translate_resource(resource,
                                            map_df=map_df,
                                            columns=['ligand', 'receptor'],
                                            replace=True,
                                            # Here, we will be harsher and only keep mappings that don't map to more than 1 mouse gene
                                            one_to_many=1
                                            )
    except RuntimeWarning:
        warn(f"Failed to load or create HCOP orthlog mapping for {species}. Treating gene names as human gene names.")
        resource = None

# assign default resource if none
if resource is None:
    resource = li.rs.select_resource('consensus')

# get  all genes
liana_genes = list(set(resource['ligand']).union(set(resource['receptor'])))
shared_genes = [gene for gene in liana_genes if gene in adata.var_names]
if not shared_genes:
    raise ValueError(
        f"None of the {len(liana_genes)} ligand and receptor genes of the LIANA+ resource ({species} symbols) "
        "is in adata.var_names; check --species (and --ortholog_hcop_directory for non-human data)"
    )

# subset anndata
adata_liana = adata[:, shared_genes].copy()
del adata

try:
    li.mt.rank_aggregate(
        adata_liana, obs_key, use_raw=False, resource=resource, verbose=True, n_jobs=int("${task.cpus}")
    )
    liana_res = adata_liana.uns["liana_res"].copy()
    print(f"LIANA+ found {len(liana_res)} interactions between the groups of '{obs_key}'.")
except ValueError as e:
    if no_interaction_error not in str(e):
        raise e
    # No interaction passed LIANA+'s filters: an empty result with the columns of rank_aggregate's
    # result (the groups, the complexes, each method's magnitude and specificity score, the two ranks)
    warn(f"LIANA+ found no interaction between the groups of '{obs_key}' ({e}); uns['{uns_key}'] is empty.")
    method_columns = []
    for method in li.mt.rank_aggregate.methods:
        for column in (method.magnitude, method.specificity):
            if column is not None and column not in method_columns:
                method_columns.append(column)
    liana_res = pd.DataFrame(
        columns=["source", "target", "ligand_complex", "receptor_complex", *method_columns,
                 "specificity_rank", "magnitude_rank"]
    )

# uns fragment (DESIGN §6): the input's obs index (no cells removed), no X, the LIANA+ result
fragment = ad.AnnData(obs=pd.DataFrame(index=adata_liana.obs_names), uns={uns_key: liana_res})
fragment.write_h5ad(f"{prefix}.h5ad")

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "scanpy": sc.__version__,
        "anndata": ad.__version__,
        "pandas": pd.__version__,
        "liana": li.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
