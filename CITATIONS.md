# ukdri/sc-analysis-nf: Citations

If you use this pipeline, please cite the tools it ran for your analysis. Tools are added to this
list as the pipeline stages are ported.

## Frameworks

- [Nextflow](https://pubmed.ncbi.nlm.nih.gov/28398311/)

  > Di Tommaso P, Chatzou M, Floden EW, Barja PP, Palumbo E, Notredame C. Nextflow enables reproducible computational workflows. Nat Biotechnol. 2017 Apr 11;35(4):316-319. doi: 10.1038/nbt.3820. PubMed PMID: 28398311.

- [nf-core](https://pubmed.ncbi.nlm.nih.gov/32055031/)

  This pipeline is not part of nf-core, but it was created with the nf-core template and uses
  nf-core framework code. See [`ACKNOWLEDGEMENTS.md`](ACKNOWLEDGEMENTS.md).

  > Ewels PA, Peltzer A, Fillinger S, Patel H, Alneberg J, Wilm A, Garcia MU, Di Tommaso P, Nahnsen S. The nf-core framework for community-curated bioinformatics pipelines. Nat Biotechnol. 2020 Mar;38(3):276-278. doi: 10.1038/s41587-020-0439-x. PubMed PMID: 32055031.

## Tools

### Data handling and QC

- [Scanpy](https://pubmed.ncbi.nlm.nih.gov/29409532/)

  > Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. Genome Biol. 2018 Feb 6;19(1):15. doi: 10.1186/s13059-017-1382-0. PubMed PMID: 29409532; PubMed Central PMCID: PMC5802054.

- [anndata](https://doi.org/10.21105/joss.04371)

  > Virshup I, Rybakov S, Theis FJ, Angerer P, Wolf FA. anndata: Access and store annotated data matrices. Journal of Open Source Software. 2024;9(101):4371. doi: 10.21105/joss.04371.

- [anndataR](https://github.com/scverse/anndataR): used by decontX to read and write h5ad files

  > Cannoodt R, Zappia L, Morgan M, Deconinck L. anndataR: AnnData interoperability in R. R package.

- [Seurat](https://pubmed.ncbi.nlm.nih.gov/29608179/), with
  [rpy2](https://rpy2.github.io/) and [anndata2ri](https://github.com/scverse/anndata2ri): used
  to convert `.rds` input

  > Butler A, Hoffman P, Smibert P, Papalexi E, Satija R. Integrating single-cell transcriptomic data across different conditions, technologies, and species. Nat Biotechnol. 2018 Jun;36(5):411-420. doi: 10.1038/nbt.4096. PubMed PMID: 29608179; PubMed Central PMCID: PMC6700744.

### Doublet detection

- [Scrublet](https://pubmed.ncbi.nlm.nih.gov/30954476/)

  > Wolock SL, Lopez R, Klein AM. Scrublet: Computational Identification of Cell Doublets in Single-Cell Transcriptomic Data. Cell Syst. 2019 Apr 24;8(4):281-291.e9. doi: 10.1016/j.cels.2018.11.005. PubMed PMID: 30954476; PubMed Central PMCID: PMC6625319.

### Ambient RNA correction

- [decontX](https://pubmed.ncbi.nlm.nih.gov/32138770/) (R package celda)

  > Yang S, Corbett SE, Koga Y, Wang Z, Johnson WE, Yajima M, Campbell JD. Decontamination of ambient RNA in single-cell RNA-seq with DecontX. Genome Biol. 2020 Mar 5;21(1):57. doi: 10.1186/s13059-020-1950-6. PubMed PMID: 32138770; PubMed Central PMCID: PMC7059395.

## Base pipelines

nf-core/scdownstream, from which this pipeline is derived, drew on the learnings and
implementations of:

- [panpipes](https://doi.org/10.1101/2023.03.11.532085)

  > Curion F, Rich-Griffin C, Agarwal D, et al. Panpipes: a pipeline for multiomic single-cell and spatial transcriptomic data analysis. Published online December 18, 2023:2023.03.11.532085. doi:10.1101/2023.03.11.532085

- [scFlow](https://doi.org/10.1101/2021.08.16.456499)

  > Khozoie C, Fancy N, Marjaneh MM, Murphy AE, Matthews PM, Skene N. scFlow: A Scalable and Reproducible Analysis Pipeline for Single-Cell RNA Sequencing Data. Published online August 19, 2021:2021.08.16.456499. doi:10.1101/2021.08.16.456499

- [SIMBA](https://github.com/Mye-InfoBank/SIMBA)

  > Trummer, N. et al. 2024. SIMBA (Single-cell Integration Methods pipeline for Big Atlases)

- [YASCP](https://github.com/wtsi-hgi/yascp)

  > Ozols, M. et al. 2023. YASCP (Yet Another Single Cell Pipeline)

## Software packaging/containerisation tools

- [Anaconda](https://anaconda.com)

  > Anaconda Software Distribution. Computer software. Vers. 2-2.4.0. Anaconda, Nov. 2016. Web.

- [Bioconda](https://pubmed.ncbi.nlm.nih.gov/29967506/)

  > Grüning B, Dale R, Sjödin A, Chapman BA, Rowe J, Tomkins-Tinch CH, Valieris R, Köster J; Bioconda Team. Bioconda: sustainable and comprehensive software distribution for the life sciences. Nat Methods. 2018 Jul;15(7):475-476. doi: 10.1038/s41592-018-0046-7. PubMed PMID: 29967506.

- [BioContainers](https://pubmed.ncbi.nlm.nih.gov/28379341/)

  > da Veiga Leprevost F, Grüning B, Aflitos SA, Röst HL, Uszkoreit J, Barsnes H, Vaudel M, Moreno P, Gatto L, Weber J, Bai M, Jimenez RC, Sachsenberg T, Pfeuffer J, Alvarez RV, Griss J, Nesvizhskii AI, Perez-Riverol Y. BioContainers: an open-source and community-driven framework for software standardization. Bioinformatics. 2017 Aug 15;33(16):2580-2582. doi: 10.1093/bioinformatics/btx192. PubMed PMID: 28379341; PubMed Central PMCID: PMC5870671.

- [Docker](https://dl.acm.org/doi/10.5555/2600239.2600241)

  > Merkel, D. (2014). Docker: lightweight linux containers for consistent development and deployment. Linux Journal, 2014(239), 2. doi: 10.5555/2600239.2600241.

- [Singularity](https://pubmed.ncbi.nlm.nih.gov/28494014/)

  > Kurtzer GM, Sochat V, Bauer MW. Singularity: Scientific containers for mobility of compute. PLoS One. 2017 May 11;12(5):e0177459. doi: 10.1371/journal.pone.0177459. eCollection 2017. PubMed PMID: 28494014; PubMed Central PMCID: PMC5426675.
