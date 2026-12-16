#!/usr/bin/env python3
"""Make the uns fixtures of the ADATA_ADD_OBS_OBSM tests (10 cells each, built from scratch).

- uns_base.h5ad: a 10 x 3 object with uns entries 'entry' and 'base_only' ({'source': 'base'});
- uns_fragment_a.h5ad and uns_fragment_b.h5ad: uns fragments (the same 10 cells, no X, no obs
  columns) with the uns entries 'entry' and 'new_entry' ({'source': 'fragment_a'} or
  {'source': 'fragment_b'}).

Usage (with anndata 0.12.2): python make_uns_fixtures.py <output directory>
"""

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

out = Path(sys.argv[1])
obs = pd.DataFrame(index=[f"cell_{i}" for i in range(10)])

base = ad.AnnData(
    X=np.arange(30, dtype=np.float32).reshape(10, 3),
    obs=obs.copy(),
    var=pd.DataFrame(index=["gene_a", "gene_b", "gene_c"]),
    uns={"entry": {"source": "base"}, "base_only": {"source": "base"}},
)
base.write_h5ad(out / "uns_base.h5ad")

for name in ("fragment_a", "fragment_b"):
    fragment = ad.AnnData(obs=obs.copy(), uns={"entry": {"source": name}, "new_entry": {"source": name}})
    fragment.write_h5ad(out / f"uns_{name}.h5ad")

print(f"Wrote uns_base.h5ad, uns_fragment_a.h5ad and uns_fragment_b.h5ad to {out}")
