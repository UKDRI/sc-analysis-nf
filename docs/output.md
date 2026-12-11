# ukdri/sc-analysis-nf: Output

## Introduction

This page describes the files the pipeline writes to `--outdir`. The stage outputs are added here
as the stages are ported. `<sample>` is the samplesheet `sample` id.

## Stage `qc_clustering`

### Quality control

<details markdown="1">
<summary>Output files</summary>

- `quality_control/`
  - `qc_raw/<sample>_raw_qc_violin_plots.png`, `<sample>_raw_total_counts_vs_n_genes_by_counts.png`:
    QC metrics before filtering.
  - `doublet_detection/scrublet/<sample>_scrublet_distributions.png`: scrublet's doublet score
    distributions.
  - `sizes/sizes.tsv`: the number of cells per sample (columns, plus `total`) after each step
    (rows: `unfiltered`, `filtered`, `dedoubleted`, `thresholded`; `dedoubleted` only with
    `--doublet_removal`).

</details>

### Main result

<details markdown="1">
<summary>Output files</summary>

- `[<project_name>_]qc_clustering.h5ad` (in `--outdir` itself): all samples in one object, with
  the genes every sample has. It is the input of `--stage downstream`.
  - `X`: log-normalised values (sparse CSR, gzip-compressed); `layers["counts"]`: the counts
    (raw, or decontX-corrected with `ambient_corrected_integration`); the layer
    `ambient_corrected_decontx` when every sample has it.
  - `obs`: `sample`, `batch`, `label`, `leiden` and (with several resolutions)
    `leiden_<resolution>`, the CellTypist
    predictions (`celltypist:<model>`, `celltypist:<model>:conf`), the `--metadata` and
    `--force_obs_cols` columns and the QC columns every sample has. Cell names are
    `<sample>_<barcode>`.
  - `var["highly_variable"]`; `obsm`: `X_pca`, `X_umap_pca` and its copy `X_umap`; the neighbour
    graph `neighbors_pca` (`uns`, and `obsp["neighbors_pca_connectivities"]` /
    `obsp["neighbors_pca_distances"]`).

</details>

### Merge

<details markdown="1">
<summary>Output files</summary>

- `combine/merge/upset_genes.png`: UpSet plot of the genes shared between the samples (only with
  two or more samples).

</details>

### Intermediate files

<details markdown="1">
<summary>Output files (only with `--save_intermediates`)</summary>

- `load_h5ad/<sample>_converted_filtered.h5ad`, `<sample>_converted_unfiltered.h5ad`: input
  matrices converted to h5ad (not written for h5ad input).
- `load/<sample>_sample.h5ad`: with the sample id in `obs["sample"]`.
- `load/<sample>_metadata.h5ad`: with the `--metadata` columns.
- `quality_control/qc_raw/<sample>_raw.h5ad`: with the QC metrics.
- `quality_control/doublet_detection/scrublet/<sample>_scrublet.h5ad`: with the scrublet calls.
- `quality_control/doublet_detection/<sample>_dedoubleted.h5ad`: after `--doublet_removal`.
- `quality_control/ambient_rna_removal/<sample>_decontx.h5ad`: after decontX.
- `quality_control/custom_thresholds/<sample>_filtered.h5ad`: the sample after QC and filtering.
  `obs` holds the sample id, the `--metadata` columns, the QC metrics, the scrublet calls
  (`doublet_score`, `predicted_doublet`) and, with `--filtering_keep_outliers`, `outlier`. With
  decontX, the corrected counts are in the layer `ambient_corrected_decontx` or, with
  `--ambient_corrected_integration`, in `X`.
- `celltypes/celltypist/<sample>_celltypes.h5ad`: with the CellTypist predictions (only with
  `--celltypist_model`).
- `unify/<sample>_unified.h5ad`: after gene harmonisation.
- `combine/merge/merged.h5ad`: all samples merged, with the counts in `X`.
- `scanpy/merged/merged_log_normalize.h5ad`, `merged_hvg.h5ad`, `merged_pca.h5ad`,
  `merged_neighbors_PCA.h5ad`, `merged_umap_PCA.h5ad`, `merged_leiden.h5ad`: after each
  normalisation and clustering step.

</details>

## Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - `params.json`: every parameter of the run, as used.
  - `<stage>_software_mqc_versions.yml`: the software versions used by the stage's processes.
  - `execution_report_<timestamp>.html`, `execution_timeline_<timestamp>.html`,
    `execution_trace_<timestamp>.txt`, `pipeline_dag_<timestamp>.html`: Nextflow's own reports.
  - `pipeline_report.html`, `pipeline_report.txt`: the completion summary, written only with
    `--email` or `--email_on_fail`.

</details>

Nextflow's reports describe the run: which tasks ran, with what resources, for how long. They help
to troubleshoot errors and to tune resources. `--help` and `--version` write none of these files.
A run that stops early (an unknown parameter, a stage that is not ported yet) still writes
Nextflow's own reports, but no `params.json`.
