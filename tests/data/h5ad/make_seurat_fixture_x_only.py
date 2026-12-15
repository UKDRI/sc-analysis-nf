#!/usr/bin/env python3
"""Write tests/data/h5ad/seurat_small_x_only.h5ad: seurat_small.h5ad without layers['counts'] and
obsm['X_pca'] (make_seurat_fixture.py).

ANNDATA_TO_SEURAT converts it to a Seurat object without a counts layer, total_counts and a pca
reduction; SEURAT_NORMALIZE's tests check that sct then stops for the missing counts and
lognormalize for the missing PCA. Everything else (X, obs, var['highly_variable']) is copied
unchanged with h5py, so the anndata version does not matter; layers and obsm stay as empty groups.

Usage: python make_seurat_fixture_x_only.py <seurat_small.h5ad> <output h5ad>
"""

import sys

import h5py

DROP = {"layers/counts", "obsm/X_pca"}


def copy_group(src: h5py.Group, dst: h5py.Group) -> None:
    dst.attrs.update(src.attrs)
    for name, item in src.items():
        path = item.name.lstrip("/")
        if path in DROP:
            continue
        if isinstance(item, h5py.Group) and path.count("/") == 0:
            copy_group(item, dst.create_group(name))
        else:
            src.copy(item, dst, name=name)


def main(source: str, output: str) -> None:
    with h5py.File(source, "r") as src, h5py.File(output, "w") as dst:
        copy_group(src, dst)
    with h5py.File(output, "r") as out:
        assert "counts" not in out["layers"] and "X_pca" not in out["obsm"]
        print(f"{output}: {', '.join(sorted(out.keys()))}; layers {list(out['layers'])}, obsm {list(out['obsm'])}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
