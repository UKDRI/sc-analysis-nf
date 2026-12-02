# Acknowledgements and provenance

## Origin

ukdri/sc-analysis-nf is a cleaned-up port of the UK DRI fork of
**[nf-core/scdownstream](https://github.com/nf-core/scdownstream)**
([UKDRI/scdownstream](https://github.com/UKDRI/scdownstream)). The upstream pipeline is documented
at [nf-co.re/scdownstream](https://nf-co.re/scdownstream) and is released under the MIT licence,
which this pipeline retains.

Its architecture, module and subworkflow layout, QC and integration logic, samplesheet design and
much of its code originate upstream. The UK DRI changes are additions, restrictions and a
restructuring layered on top of that foundation.

## Original authors

nf-core/scdownstream was originally written and is maintained by:

- **[Nico Trummer](https://github.com/nictru)**: Technical University of Munich; original author
  and maintainer; ORCID [0000-0002-4639-0935](https://orcid.org/0000-0002-4639-0935)
- **[Leon Hafner](https://github.com/LeonHafner)**: Technical University of Munich; contributor

## Upstream contributors

The upstream project thanks the following people for their extensive assistance in the development
of the pipeline (alphabetical). We gratefully carry that acknowledgement forward:

- [Fabian Rost](https://github.com/fbnrst)
- [Fabiola Curion](https://github.com/bio-la)
- [Gregor Sturm](https://github.com/grst)
- [Jonathan Talbot-Martin](https://github.com/jtalbotmartin)
- [Lukas Heumos](https://github.com/zethson)
- [Matiss Ozols](https://github.com/maxozo)
- [Nathan Skene](https://github.com/NathanSkene)
- [Nurun Fancy](https://github.com/nfancy)
- [Riley Grindle](https://github.com/Riley-Grindle)
- [Ryan Seaman](https://github.com/RPSeaman)
- [Steffen Möller](https://github.com/smoe)
- [Wojtek Sowinski](https://github.com/WojtekSowinski)

## The nf-core community

This pipeline is not part of nf-core, but it was created with the nf-core template (nf-core tools
4.2.2) and uses nf-core framework code, module conventions and shared tooling. We acknowledge the
nf-core community for that infrastructure.

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm,
> Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).

## Pipelines this work builds on

Upstream nf-core/scdownstream drew on the learnings and implementations of several earlier
single-cell pipelines, and so, transitively, does this pipeline:

- [panpipes](https://github.com/DendrouLab/panpipes)
- [scFlow](https://combiz.github.io/scFlow/)
- [scRAFIKI / SIMBA](https://github.com/Mye-InfoBank/SIMBA)
- [YASCP](https://github.com/wtsi-hgi/yascp)

Their citations are listed in [`CITATIONS.md`](CITATIONS.md).

## This pipeline

**ukdri/sc-analysis-nf** is maintained by **UK DRI Informatics** (UK Dementia Research Institute).
Its departures from upstream (separately runnable stages, a curated tool set, per-stage
parameters, Quarto reports, pseudobulk differential expression with PyDESeq2, and its own
containers) are UK DRI's responsibility and should not be attributed to nf-core or to the original
authors. Please raise anything concerning this pipeline at
[UKDRI/sc-analysis-nf](https://github.com/UKDRI/sc-analysis-nf) rather than with the upstream
project.

## Licence

This pipeline is under the **MIT licence** inherited from nf-core/scdownstream; see
[`LICENSE`](LICENSE).
