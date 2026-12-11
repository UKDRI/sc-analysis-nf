# Container images

The processes hand h5ad files to each other, so every image that reads or writes an h5ad uses the pipeline's
anndata/pandas generation: the base image `docker.io/gcfntnu/scanpy:1.11.4` (python 3.11, scanpy 1.11.4,
anndata 0.12.2, pandas 2.3.2, numpy 2.2.6). Most modules run on the base image itself
(`docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44`, tag `1.11.4`).
The images here add the tools the base does not ship.

| Image                                           | Dockerfile                                            | Modules                                                       |
| ----------------------------------------------- | ----------------------------------------------------- | ------------------------------------------------------------- |
| `docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2` | `scanpy-ukdri-suite/Dockerfile`                       | `scanpy/scrublet`, `celltypes/celltypist`, `adata/upsetgenes` |
| `docker.io/nhecker/seurat-ukdri-suite:5.5.1-1`  | `seurat-ukdri-suite/Dockerfile` (+ `environment.yml`) | `celda/decontx`                                               |

Pinned in the modules as `docker.io/nhecker/scanpy-ukdri-suite@sha256:4516240c15d5e8bf434497904741a6587d8327846f70ca7481843258abeab248`
(tag `1.11.4-2`) and `docker.io/nhecker/seurat-ukdri-suite@sha256:3c60267acff7e270b9eb579f7c92aebbb55743b28608425efd3a16d0d6683eca`
(tag `5.5.1-1`); see "Reference form" below.

The image names are deliberately not tied to the pipeline or repository name, so they stay valid if the
pipeline moves. Tags are `<main tool version>-<build number>` (scanpy for `scanpy-ukdri-suite`, Seurat for
`seurat-ukdri-suite`); the build number increases when the image is rebuilt with the same main tool version.

`scanpy-ukdri-suite` contains: Quarto 1.9.38, celltypist 1.6.3, harmonypy 0.0.10, upsetplot 0.9.0,
mygene 3.2.2, hugo-unifier 0.3.2, cosg 1.2.1, liana 1.6.1, pydeseq2 0.5.4, papermill 2.7.0, nbconvert 7.17.1,
gprofiler-official 1.0.0 and, from `1.11.4-2` on, scikit-image 0.25.2 (for scrublet's automatic threshold).
Packages of tools that are not ported (harmonypy, mygene, hugo-unifier) stay until a later rebuild.

`1.11.4-2` is built from the same Dockerfile as `1.11.4-1` plus scikit-image, now `FROM` the base pinned by
digest. What is guaranteed to be the same: the base image (same digest), Quarto, and every package pinned
above; the base's own packages, which are pip constraints. What is not: the transitive dependencies of the
pip packages that the base does not have (e.g. scikit-image's imageio, tifffile, lazy-loader, and those of
the other tools), which pip resolves anew at build time and may come out newer than in `1.11.4-1`. After
building, compare the two images:

```bash
docker run --rm docker.io/nhecker/scanpy-ukdri-suite:1.11.4-1 pip list --format=freeze | sort > suite-1.txt
docker run --rm docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2 pip list --format=freeze | sort > suite-2.txt
diff suite-1.txt suite-2.txt
```

The expected difference is scikit-image and its new dependencies only; any other change is reviewed before
the image is used. The comparison of the pushed `1.11.4-2` showed scikit-image with imageio, tifffile and
lazy-loader, and httpx 0.28.1 → 0.29.0; celltypist 1.6.3, upsetplot 0.9.0 and the other tools are the same.
So `1.11.4-2` is the one suite image: every module on `scanpy-ukdri-suite` uses it (DESIGN.md §7), including
the fork's `1.11.4-1` modules (`celltypes/celltypist`, `adata/upsetgenes`, and the later ones); `1.11.4-1` is
no longer used.

`seurat-ukdri-suite` is not built on the base: anndataR 1.2.1 needs R >= 4.5 and rhdf5 >= 2.52.1, and the base has
R 4.4.1. It is a micromamba image like the Wave images, with R 4.5.3, anndataR 1.2.1, celda 1.26.0,
scds 1.26.1, SoupX 1.6.2 and Seurat 5.5.1. anndataR is pinned to exactly 1.2.1: 1.2.2 and later write R
character vectors containing `NA` as `nullable-string-array`, which anndata 0.12.2 reads but refuses to write
back (`allow_write_nullable_strings is False`). Packages of tools that are not ported (scds, SoupX, Seurat,
glmGamPoi) stay until a later rebuild with a new tag.

## Known differences between the images and conda

Each module's `environment.yml` matches its image wherever conda can provide the image's version.
Where it cannot, the difference is accepted and listed here:

- **anndata2ri in `adata/readrds`**: the base image installs anndata2ri with pip from git
  (theislab/anndata2ri commit `92b5ac2`, the v2.0 release plus four CI-only commits), which reports
  itself as `2.1.dev4`. Neither conda nor PyPI has that version, so the conda environment pins
  `anndata2ri==2.0`, the release with the same code. `versions.yml` reports `2.0` under conda and
  `2.1.dev4` in the container; the `LOAD_H5AD` test snapshot leaves that key out.
- **BLAS**: numpy, scipy and scikit-learn in the base image use MKL; the conda environments use
  OpenBLAS (conda-forge has no MKL for osx-arm64). The package versions match, but floating-point
  results can differ in the last digits. scrublet's automatic threshold (skimage
  `threshold_minimum`) is sensitive to this, so its doublet calls can differ between conda and the
  containers, and with the thread count. Tests do not assert on scrublet's calls. CellTypist's
  confidence scores (`celltypist:<model>:conf`) can differ in the last digits in the same way; tests
  do not assert on the predictions. The same goes for the PCA (`scanpy/pca`) and everything built on
  it: the neighbour graph, the UMAP coordinates and the Leiden clusters can differ between conda and
  the containers, so their tests assert keys, shapes and encodings, not values.

## Build and push

From the repository root, for each image (example for `scanpy-ukdri-suite`):

```bash
docker build --platform linux/amd64 -t docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2 containers/scanpy-ukdri-suite
docker push docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2
docker buildx imagetools inspect docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2   # the digest to pin
```

The tag of each image is in the `# Image:` line at the top of its Dockerfile. A changed image gets a new
tag (a new main tool version, or the same one with the build number increased), and the modules are
pointed at it, pinned by digest (see "Reference form").

## Reference form

A module's `container` is the image by digest only, with the tag in a comment on the line directly above:

```groovy
conda "${moduleDir}/environment.yml"
// docker.io/gcfntnu/scanpy:1.11.4
container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"
```

Why digest only: Docker accepts `<image>:<tag>@sha256:<digest>`, but Singularity and Apptainer, which pull
through the containers/image library, reject a reference with both a tag and a digest ("Docker references
with both a tag and digest are currently not supported"). The digest is what makes the run reproducible; the
tag in the comment keeps the reference readable and lets `tests/containers/check_containers.sh` warn when
the tag has moved to another digest. The comment line is exactly `// <image>:<tag>`, with nothing else on
it; for an `oras://` reference it omits the scheme. A `container` with several images (a conditional) has one
such comment line per digest-only image, directly above it, in the same order as the images.

## Rules for a new or changed image

- Build `FROM docker.io/gcfntnu/scanpy:1.11.4` for anything that reads or writes h5ad. Don't use
  BioContainers or Seqera/Wave images with unpinned or newer anndata/pandas (pandas >= 3, anndata >= 0.13).
- Pin the version of every tool that is installed.
- Install Python packages with the base packages as constraints, so that no base package changes:

  ```dockerfile
  RUN pip list --format=freeze > /opt/base-constraints.txt && \
      pip install --no-cache-dir -c /opt/base-constraints.txt <tool>==<version>
  ```

  Use `pip list --format=freeze`, not `pip freeze`: pip freeze lists the conda packages as `@ file://` URLs,
  which pip rejects as constraints. Leave a package out of the constraints only when it has to change, and
  say why in a comment.

- End with a check step that imports the tools and asserts the anndata version.
- Update the `environment.yml` of the modules using the image to the image's versions.
- Pin the image by digest in the modules once it is pushed, in the reference form above.
  `tests/containers/check_containers.sh` fails on a Docker Hub reference pinned by a tag only, on a
  reference with both a tag and a digest, and on a digest-only reference without the matching
  `// <image>:<tag>` comment directly above.
