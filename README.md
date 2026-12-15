# sc-analysis-nf

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.10.3-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)

## Introduction

**ukdri/sc-analysis-nf** is the UK DRI Nextflow pipeline for single-cell RNA-seq analysis: quality
control, doublet detection, optional ambient RNA correction, integration and clustering, marker
genes, enrichment and cell–cell communication, pseudobulk differential expression, and training and
applying cell type models.

The pipeline runs as stages, chosen with `--stage`:

| Stage                | Input                                    | Does                                               |
| -------------------- | ---------------------------------------- | -------------------------------------------------- |
| `qc_clustering`      | samplesheet (`.csv`)                     | QC, doublets, ambient RNA, integration, clustering |
| `downstream`         | h5ad from `qc_clustering`                | marker genes, enrichment, cell–cell communication  |
| `differential_genes` | h5ad from `downstream`, contrasts        | pseudobulk differential expression per contrast    |
| `train_models`       | annotated reference h5ad                 | train CellTypist / scANVI cell type models         |
| `annotate`           | processed h5ad, CellTypist/scANVI models | add cell type predictions                          |

How the stages connect (dashed boxes: not ported yet):

```mermaid
flowchart LR
    samplesheet[/"samplesheet (.csv)"/] --> qc["qc_clustering"]
    qc -->|"qc_clustering.h5ad"| ds["downstream"]
    ds -->|"downstream.h5ad"| dg["differential_genes"]
    reference[/"annotated reference h5ad"/] --> tm["train_models"]
    tm -->|"CellTypist / scANVI models"| an["annotate"]
    tm -.->|"--celltypist_model, --scanvi_model"| qc
    processed[/"processed h5ad"/] --> an
    classDef todo stroke-dasharray: 5 5,color:#888
    class ds,dg,tm,an todo
```

The tools each stage chains are shown in [`docs/usage.md`](docs/usage.md) (e.g.
[`qc_clustering`](docs/usage.md#workflow-overview)).

> [!WARNING]
> **Under development.** `qc_clustering` runs loading, per-sample quality control (QC metrics,
> doublets, ambient RNA, filtering), CellTypist annotation, gene harmonisation, the merge of all
> samples, normalisation, PCA, integration (scVI, Harmony, Seurat RPCA/CCA; Seurat for small to
> medium datasets only, see [usage](docs/usage.md#integration)), scANVI label transfer, UMAP and
> Leiden clustering. The QC report and MultiQC are not ported yet. The
> other stages stop with "not yet ported" (exit code 1). The stages are added one by one; see
> [`CHANGELOG.md`](CHANGELOG.md).

## Requirements

- [Nextflow](https://www.nextflow.io/) ≥ 26.10.3
- Docker, Singularity / Apptainer, or conda (`-profile docker|singularity|apptainer|conda`)

## Usage

Each stage has its own parameters; a parameter of another stage is rejected. To list a stage's
parameters:

```bash
nextflow run ukdri/sc-analysis-nf --stage qc_clustering --help
```

Run a stage with a parameter file (recommended) or on the command line:

```bash
nextflow run ukdri/sc-analysis-nf \
   -profile docker \
   -params-file qc_clustering.yml
```

with, for example, `qc_clustering.yml`:

```yaml
stage: qc_clustering
input: samplesheet.csv
outdir: results
```

See [`docs/usage.md`](docs/usage.md) for the parameters and [`docs/output.md`](docs/output.md) for
the outputs.

## Credits

This pipeline is derived from **nf-core/scdownstream**, originally written by
[Nico Trummer](https://github.com/nictru), and would not exist without the work of its authors and
contributors. Attribution is in [`ACKNOWLEDGEMENTS.md`](ACKNOWLEDGEMENTS.md). It is maintained by UK
DRI Informatics.

## Contributions and support

Contributions are welcome via pull request against `main` of
[UKDRI/sc-analysis-nf](https://github.com/UKDRI/sc-analysis-nf); see
[`docs/CONTRIBUTING.md`](docs/CONTRIBUTING.md). For help, open an issue in this repository.

## Citations

An extensive list of references for the tools used by the pipeline can be found in the
[`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the
[nf-core](https://nf-co.re) community, reused here under the [MIT license](LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm,
> Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
