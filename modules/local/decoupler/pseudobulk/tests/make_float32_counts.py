#!/usr/bin/env python3
"""Write float32_counts.h5ad, the fixture of the float32 test of DECOUPLER_PSEUDOBULK.

4 cells, 2 genes, float32 counts in layers['counts'] (CSR; X holds the same matrix): 3 cells of sample
's1' and 1 cell of 's2', all in obs cell_type 'T cell'. Gene G1 has 9,999,999 counts in every cell:
float32 stores each value exactly (< 2**24), but not the sum of s1, 29,999,997 (> 2**24 and odd), so a
float32 sum gives a different number (also in psbulk_counts, since G2 has no counts in s1). Gene G2 has 1
count in the cell of s2.

Run with the pipeline's anndata generation (anndata 0.12.2), e.g. the conda environment of the module,
from the repository root:

    python modules/local/decoupler/pseudobulk/tests/make_float32_counts.py
"""

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

counts = sp.csr_matrix(np.array([[9_999_999, 0]] * 3 + [[9_999_999, 1]], dtype=np.float32))
obs = pd.DataFrame(
    {"sample": pd.Categorical(["s1", "s1", "s1", "s2"]), "cell_type": pd.Categorical(["T cell"] * 4)},
    index=[f"cell{i}" for i in range(1, 5)],
)
adata = ad.AnnData(X=counts.copy(), obs=obs, var=pd.DataFrame(index=["G1", "G2"]))
adata.layers["counts"] = counts
adata.write_h5ad(Path(__file__).resolve().parent / "float32_counts.h5ad")
