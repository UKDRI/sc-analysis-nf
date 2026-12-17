#!/usr/bin/env python3
"""Write tests/split_values.h5ad, the fixture of the ADATA_SPLITCOL test of file names and missing values.

9 observations x 3 genes (X zeros); obs 'group' holds 'T cell' (twice), 'T/cell' and 'T & cell' (the
same file-safe name as 'T cell', the second after collapsing '___'), 'B.cell', 'B - naive' (collapsed to
'B_naive'), '-' (no letter or digit left), a missing value (NaN) and an empty value; categorical, no
None stored. Expected files: T_cell.h5ad, T_cell_1.h5ad, T_cell_2.h5ad, B_cell.h5ad, B_naive.h5ad,
_.h5ad (one observation each, T_cell two), and 2 observations left out with a warning.

Run with the pipeline's anndata generation (anndata 0.12.2), from this directory:

    python make_fixtures.py
"""

import anndata as ad
import numpy as np
import pandas as pd

groups = ["T cell", "T cell", "T/cell", "T & cell", "B.cell", "B - naive", "-", np.nan, ""]
obs = pd.DataFrame({"group": pd.Categorical(groups)}, index=[f"obs{i}" for i in range(len(groups))])
adata = ad.AnnData(X=np.zeros((len(groups), 3), dtype=np.float32), obs=obs, var=pd.DataFrame(index=["g1", "g2", "g3"]))
adata.write_h5ad("split_values.h5ad")
print(adata)
