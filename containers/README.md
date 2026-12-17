# Container images

The processes hand h5ad files to each other, so every image that reads or writes an h5ad uses the pipeline's
anndata/pandas generation: the base image `docker.io/gcfntnu/scanpy:1.11.4` (python 3.11, scanpy 1.11.4,
anndata 0.12.2, pandas 2.3.2, numpy 2.2.6). Most modules run on the base image itself
(`docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44`, tag `1.11.4`).
The images here add the tools the base does not ship.

| Image                                           | Dockerfile                                            | Modules                                                                                                                                                                                                                                          |
| ----------------------------------------------- | ----------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2` | `scanpy-ukdri-suite/Dockerfile`                       | `scanpy/scrublet`, `celltypes/celltypist`, `adata/upsetgenes`, `scanpy/harmony`, `report/qc_clustering`, `markers/cosg`, `scanpy/enrich`, `liana/rankaggregate`, `report/downstream`, `pydeseq2/differential_genes`, `report/differential_genes` |
| `docker.io/nhecker/seurat-ukdri-suite:5.5.1-1`  | `seurat-ukdri-suite/Dockerfile` (+ `environment.yml`) | `celda/decontx`, `anndata/to_seurat`, `seurat/normalize`, `seurat/integratelayers`                                                                                                                                                               |

Pinned in the modules as `docker.io/nhecker/scanpy-ukdri-suite@sha256:4516240c15d5e8bf434497904741a6587d8327846f70ca7481843258abeab248`
(tag `1.11.4-2`) and `docker.io/nhecker/seurat-ukdri-suite@sha256:3c60267acff7e270b9eb579f7c92aebbb55743b28608425efd3a16d0d6683eca`
(tag `5.5.1-1`); see "Reference form" below.

The image names are deliberately not tied to the pipeline or repository name, so they stay valid if the
pipeline moves. Tags are `<main tool version>-<build number>` (scanpy for `scanpy-ukdri-suite`, Seurat for
`seurat-ukdri-suite`); the build number increases when the image is rebuilt with the same main tool version.

`scanpy-ukdri-suite` contains: Quarto 1.9.38, celltypist 1.6.3, harmonypy 0.0.10, upsetplot 0.9.0,
mygene 3.2.2, hugo-unifier 0.3.2, cosg 1.2.1, liana 1.6.1, pydeseq2 0.5.4, papermill 2.7.0, nbconvert 7.17.1,
gprofiler-official 1.0.0 and, from `1.11.4-2` on, scikit-image 0.25.2 (for scrublet's automatic threshold).
harmonypy is pinned to 0.0.10 on purpose: 0.1.0 and later return the corrected matrix as cells x PCs, and
scanpy 1.11.4's `harmony_integrate` transposes it again. Packages of tools that are not ported (mygene,
hugo-unifier) stay until a later rebuild.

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
R 4.4.1. It is a micromamba image like the Wave images, with R 4.5.3, anndataR 1.2.1, rhdf5 2.54.1,
celda 1.26.0, scds 1.26.1, SoupX 1.6.2, Seurat 5.5.1, SeuratObject 5.4.0, glmGamPoi 1.22.0 and, pulled in by
Seurat, sctransform 0.4.3 (from the image's `conda-meta`). anndataR is pinned to exactly 1.2.1: 1.2.2 and later
write R character vectors containing `NA` as `nullable-string-array`, which anndata 0.12.2 reads but refuses to
write back (`allow_write_nullable_strings is False`). Seurat, sctransform and glmGamPoi serve the Seurat
integration (`anndata/to_seurat`, `seurat/normalize`, `seurat/integratelayers`). Packages of tools that are not ported (scds, SoupX)
stay until a later rebuild with a new tag.

## scvi-tools images (`scvitools/scvi`, `scvitools/scanvi`)

scVI and scANVI run on images that are not built here, chosen by `task.accelerator` (set by `-profile gpu`
for the `process_gpu` label):

| Use                              | Image (tag)                                                                            | Pinned as                                                                                                                                                     |
| -------------------------------- | -------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| CPU, Docker/Podman               | `community.wave.seqera.io/library/scvi-tools:1.3.3--df115aabdccb7d6b`                  | `community.wave.seqera.io/library/scvi-tools@sha256:551e3b44c38300767c20c993a8ef3203adc3fc2727cd4f56b3cc3fad4872b837`                                         |
| CPU, Singularity/Apptainer       | `community.wave.seqera.io/library/scvi-tools:1.3.3--5f405cffe4bb52f5` (SIF)            | `https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c8/c8764e4208e9639a54d636fc65c839c55dedbfd68def57baea90d1d2007d6a7f/data` (its SIF blob) |
| GPU (`-profile gpu`), any engine | `ghcr.io/scverse/scvi-tools:py3.12-cu12-1.3.3-` (the trailing dash is part of the tag) | `ghcr.io/scverse/scvi-tools@sha256:f206c30548d66c4c6dde141edec820ce6e2fbd7c5b82419037dcbc87d02f1c72`                                                          |

Both have scvi-tools 1.3.3, anndata 0.12.1, pandas 2.3.1, numpy 2.2.6 and lightning 2.5.2 (torch 2.7.1 on
the CPU image), so they read and write h5ad files that the pipeline's anndata 0.12.2 reads; python is 3.13 (CPU)
and 3.12 (GPU). Neither has scanpy, so the templates do not import it. The CPU image is a Wave conda image; its
lock is <https://wave.seqera.io/v1alpha1/builds/bd-df115aabdccb7d6b_1/condalock>, and the modules'
`environment.yml` pins its versions (pandas explicitly: anndata 0.12.x on conda-forge has no upper bound on
pandas). The Singularity build of the same environment (manifest digest
`sha256:ef73f2ad0e00b031dbaaad2765128c83958267646bac2d05171b0cadbb835af0`) is referenced by the URL of its SIF
layer, as the fork and nf-core modules do: the URL is content-addressed, so it is as fixed as a digest, and
Singularity/Apptainer download it as a file. The GPU image is built by scverse, not from this lock.

## MultiQC image (`multiqc`)

MultiQC reads no h5ad, so it runs on its BioContainer, not on an image built from the base:
`quay.io/biocontainers/multiqc:1.30--pyhdfd78af_0`, pinned as
`quay.io/biocontainers/multiqc@sha256:705b850db50035fd8a6973cf8c8280f0c2a1869930a14f0184a087b13f6596da`, and for
Singularity/Apptainer its Galaxy depot build `https://depot.galaxyproject.org/singularity/multiqc:1.30--pyhdfd78af_0`
(a fixed build string, not a mutable tag). The image has python 3.13.5, plotly 6.2.0 and python-kaleido 0.2.1 (from its
`conda-meta`); the module's `environment.yml` pins the same three, because the bioconda recipe of multiqc 1.30 has no
upper bound on plotly, and plotly 7 (what conda resolves without the pin) needs kaleido >= 1, so every plot export
(`export_plots: true`) fails. conda-forge's multiqc 1.30 build is `pyhdfd78af_1`, the image's `pyhdfd78af_0`; both are
the same noarch release.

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

- **Quarto reports (`report/qc_clustering`, `report/downstream`, `report/differential_genes`)**: the image installs Quarto 1.9.38 from its `.deb` and has the full
  `matplotlib` 3.10.5 of the base; the conda environment has conda-forge's `quarto` 1.9.38 and `matplotlib-base`
  3.10.5 (the report draws with the non-interactive backend). The versions are the same. nbclient, nbformat and the
  other Jupyter dependencies of papermill and nbconvert are not pinned in the image either (pip resolved them at
  build time), so they can differ; the HTML is checked by its text, not by md5. conda-forge's quarto needs its
  activation script (`QUARTO_*` variables), which Nextflow's conda activation runs; a manual `quarto` call in the
  environment needs `conda activate` (or `conda run`) too. The `.deb` bundles dart-sass 1.87.0; conda-forge's quarto depends on
  an unbounded `dart-sass` package, and dart-sass 2 removed `color.red()`, which Quarto's themes use, so the
  conda environments pin `dart-sass` 1.109.0 (the newest 1.x on conda-forge, which has no 1.87.0).

- **pydeseq2 (`pydeseq2/differential_genes`)**: the image installs pydeseq2 0.5.4 with pip, with the base packages
  as constraints; the conda environment has bioconda's pydeseq2 0.5.4. Its dependencies formulaic and
  formulaic-contrasts (which build the design matrix) are not in the base; the conda environment pins them to the
  versions pip resolved in the image (formulaic 1.2.2, formulaic-contrasts 1.0.0). formulaic's dependency
  interface_meta is 2.0.1 in the image and 1.3.0 in conda (conda-forge has no 2.x).

- **decoupler (`decoupler/pseudobulk`, `decoupler/filter_pseudobulk`)**: the base image installed decoupler-py 2.1.1
  from conda-forge, and the conda environments pin it and its direct dependencies to the versions in the base's
  `conda-meta` (adjusttext 1.3.0, dcor 0.6, docrep 0.3.2, ipywidgets 8.1.7, legendkit 0.3.4, marsilea 0.5.5,
  python-igraph 0.11.6, xgboost 3.0.4), so the two match.

- **liana (`liana/rankaggregate`, `report/downstream`)**: the image installs liana 1.6.1 with pip. bioconda's
  liana 1.6.1 requires `numba < 0.61`, and no numba below 0.61 installs with the base's numpy 2.2.6, so the conda
  environments install the same liana release from PyPI (`pip: [liana==1.6.1]`) and list its dependencies as
  conda packages (plotnine, mudata, docrep, session-info2, tqdm), so that pip installs only liana. The image's pip
  resolved those dependencies at build time (they are not pinned in the Dockerfile), so their versions can differ
  from the conda pins; the LIANA+ consensus resource is bundled with liana itself (no download).

- **scvi-tools (`scvitools/scvi`, `scvitools/scanvi`)**: the CPU image's numpy, scipy and pytorch use MKL
  (`pytorch 2.7.1 cpu_mkl`); conda-forge on osx-arm64 gives the `cpu_generic` pytorch build and other BLAS
  libraries, and the GPU image runs on CUDA. The package versions match the CPU image, but the latent spaces
  (X_scvi, X_scanvi) and the scANVI predictions differ between conda, the CPU image and the GPU, so the tests
  assert keys, shapes and cell counts, not values. `versions.yml` can report torch with a build suffix on the
  GPU image (e.g. `2.7.1+cu126`).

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
such comment line per digest-only image, directly above it, in the same order as the images. A Singularity
image of the Seqera community registry referenced by its content-addressed blob URL
(`https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/<xx>/<digest>/data`) counts as pinned
and gets a comment too, naming the Singularity image's tag
(`// community.wave.seqera.io/library/scvi-tools:1.3.3--5f405cffe4bb52f5`); the check warns when that tag's
manifest no longer has the blob as its layer.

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
