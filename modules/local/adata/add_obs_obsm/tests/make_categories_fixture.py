#!/usr/bin/env python3
"""Make categories_fragment.h5ad, the fragment of the ADATA_ADD_OBS_OBSM tests of
ext.remove_unused_categories and ext.added_obs_tsv (built from scratch).

A fragment of 6 of the 10 cells of uns_base.h5ad (cell_0 to cell_5; make_uns_fixtures.py), no X, with
the categorical obs column 'pred' (values A and B, categories A, B and 'unused') and its colours
uns['pred_colors'] (one per category).

Usage (with anndata 0.12.2): python make_categories_fixture.py <output directory>
"""

import sys
from pathlib import Path

import anndata as ad
import pandas as pd

out = Path(sys.argv[1])
obs = pd.DataFrame(index=[f"cell_{i}" for i in range(6)])
obs["pred"] = pd.Categorical(["A", "B", "A", "B", "A", "A"], categories=["A", "B", "unused"])

fragment = ad.AnnData(obs=obs, uns={"pred_colors": ["#1f77b4", "#ff7f0e", "#2ca02c"]})
fragment.write_h5ad(out / "categories_fragment.h5ad")

print(f"Wrote categories_fragment.h5ad to {out}")
