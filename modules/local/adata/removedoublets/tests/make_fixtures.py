#!/usr/bin/env python3
"""Write the test fixtures of ADATA_REMOVEDOUBLETS (doublets.h5ad, doublets_missing.h5ad).

The removal step is tested on fixed doublet calls, not on SCANPY_SCRUBLET's: scrublet's automatic
threshold on the public test sample lies at the far tail of the observed scores, so it calls a few
cells or none depending on the platform (conda on macOS vs the linux/amd64 image).

Both fixtures hold N_CELLS cells x N_GENES genes of synthetic counts (Poisson, fixed seed) in X, and
the obs columns SCANPY_SCRUBLET writes:
- doublets.h5ad:         predicted_doublet (bool) is True for the DOUBLETS cells, False for the others;
                         doublet_score is 0.9 for the doublets and 0.1 for the others
- doublets_missing.h5ad: as doublets.h5ad, but predicted_doublet is a nullable boolean with no call
                         (NA) for the MISSING cells, which ADATA_REMOVEDOUBLETS keeps

Written with anndata 0.12.2 and pandas 2.3.2 (the pipeline's generation; the SCANPY_SCRUBLET conda
env), with no None in the object.

Usage: python make_fixtures.py <output directory>
"""

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

N_CELLS = 40
N_GENES = 8
# Cells called doublets (0-based): every sixth cell from the fourth, 7 of 40
DOUBLETS = list(range(3, N_CELLS, 6))
# Cells without a call in doublets_missing.h5ad; none of them is a doublet
MISSING = [0, 1, 2]
SEED = 0


def base() -> ad.AnnData:
    rng = np.random.default_rng(SEED)
    counts = rng.poisson(2.0, size=(N_CELLS, N_GENES)).astype(np.float32)
    is_doublet = np.zeros(N_CELLS, dtype=bool)
    is_doublet[DOUBLETS] = True
    obs = pd.DataFrame(
        {
            "sample": pd.Categorical(["test"] * N_CELLS),
            "doublet_score": np.where(is_doublet, 0.9, 0.1),
            "predicted_doublet": is_doublet,
        },
        index=[f"cell_{i:02d}" for i in range(N_CELLS)],
    )
    var = pd.DataFrame(index=[f"GENE{i:02d}" for i in range(N_GENES)])
    return ad.AnnData(X=sp.csr_matrix(counts), obs=obs, var=var)


def main() -> None:
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)

    adata = base()
    adata.write_h5ad(out / "doublets.h5ad")

    adata = base()
    predicted = adata.obs["predicted_doublet"].astype("boolean")
    predicted.iloc[MISSING] = pd.NA
    adata.obs["predicted_doublet"] = predicted
    adata.write_h5ad(out / "doublets_missing.h5ad")


if __name__ == "__main__":
    main()
