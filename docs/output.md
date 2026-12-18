# ukdri/sc-analysis-nf: Output

## Introduction

This page describes the files the pipeline writes to `--outdir`, per stage. `<sample>` is the
samplesheet `sample` id.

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
    `leiden_<resolution>`, the CellTypist predictions (`celltypist:<model>`,
    `celltypist:<model>:conf`), with `--scanvi_model` the scANVI predictions
    (`scanvi:<model>`, `scanvi:<model>:conf`) and `label_input`, the `--metadata` and
    `--force_obs_cols` columns and the QC columns every sample has. Cell names are
    `<sample>_<barcode>`.
  - `var["highly_variable"]`.
  - `obsm`: `X_pca`, `X_umap_pca`; with scVI `X_scvi`, `X_umap_scvi`; with Harmony
    `X_pca_harmony`, `X_umap_harmony`; with Seurat `X_seurat_<method>`,
    `X_umap_seurat_<method>` (`<method>` = `rpca` or `cca`); with `--scanvi_model` `X_scanvi`;
    and `X_umap`, a copy of the UMAP of the graph Leiden clustered on.
  - Neighbour graphs `neighbors_pca`, and `neighbors_scvi` / `neighbors_harmony` /
    `neighbors_seurat_<method>` for the integration methods that ran (each in `uns`, and `obsp["<graph>_connectivities"]` /
    `obsp["<graph>_distances"]`).

</details>

### Integration and label transfer

<details markdown="1">
<summary>Output files</summary>

- `combine/integrate/scvi/model.pt`: the trained scVI model (with `--scvi_model`: the model after
  mapping these cells onto it). Only with `scvi` in `--integration_methods`.
- `combine/integrate/scanvi/model.pt`: the scANVI model after mapping these cells onto
  `--scanvi_model`. Only with `--scanvi_model`.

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
- `combine/integrate/input_hvg/merged_integration_hvg.h5ad`: scVI's input, the log-normalised
  object cut to the per-batch highly variable genes (counts in `layers["counts"]`; not with
  `--scvi_model`).
- `combine/integrate/scvi/merged_scvi.h5ad`, `combine/integrate/harmony/merged_harmony.h5ad`,
  `combine/integrate/seurat/merged_seurat.h5ad`, `combine/integrate/scanvi/merged_scanvi.h5ad`:
  each method's results only (`obsm`, and the scANVI predictions and `label_input` in `obs`),
  with no `X`. The Seurat objects passed between the Seurat steps (conversion, normalisation,
  integration) are not published.
- `combine/integrate/merged_integrated.h5ad`: the PCA object with these results added (only the
  cells every step kept).
- `scanpy/merged/merged_log_normalize.h5ad`, `merged_hvg.h5ad`, `merged_pca.h5ad`,
  `merged_neighbors_PCA.h5ad`, `merged_umap_PCA.h5ad`, `merged_neighbors_SCVI.h5ad`,
  `merged_umap_SCVI.h5ad`, `merged_neighbors_HARMONY.h5ad`, `merged_umap_HARMONY.h5ad`,
  `merged_neighbors_SEURAT.h5ad`, `merged_umap_SEURAT.h5ad`, `merged_leiden.h5ad`: after each
  normalisation, graph, UMAP and clustering step (the SCVI, HARMONY and SEURAT files only with
  that method).

</details>

### Reports

<details markdown="1">
<summary>Output files</summary>

- `report/[<project_name>_]qc_clustering_report.html`: the QC and clustering report (Quarto),
  made from the main result: cells per sample, highly variable genes, PCA, QC metrics, doublet
  scores and QC outliers on the UMAP, the `--umap_color_by` columns, the CellTypist and scANVI
  predictions, and the Leiden clusters. One self-contained HTML file.
- `multiqc/<project_name or qc_clustering>_multiqc_report.html`: the MultiQC report, titled
  "QC and clustering: <project_name or qc_clustering>": per-sample QC plots, scrublet, filtering,
  cell counts per QC step, the gene UpSet plot, the software versions, the parameter summary and
  a methods description with the tools' references.
- `multiqc/<project_name or qc_clustering>_multiqc_report_data/`: the data behind the MultiQC
  report (e.g. `multiqc_sizes.txt`, the cell counts).
- `multiqc/<project_name or qc_clustering>_multiqc_report_plots/`: the MultiQC plots as image
  files.

</details>

The Quarto report is the view of the clustering and the predictions; MultiQC collects the
per-sample QC. With `--email`, the MultiQC report is attached to the completion email (up to
`--max_multiqc_email_size`).

## Stage `downstream`

### Main result

<details markdown="1">
<summary>Output files</summary>

- `[<project_name>_]downstream.h5ad` (in `--outdir` itself): the input object with the results
  added to `uns`:
  - `rank_genes_groups_presto` and/or `rank_genes_groups_cosg`: each marker method's own table
    (scanpy's `rank_genes_groups` layout, with the method's `params`);
  - `rank_genes_groups`: the combined marker table, ordered by `--markers_rank_by`;
  - `enrich_gprofiler`: `params` and one g:Profiler result table per group, from the
    `--markers_key` table;
  - `liana_res`: the LIANA+ ligand–receptor results (empty when none was found).

  Run on an object that already has these entries, the stage replaces the ones it computes. A
  per-method table it does not compute (e.g. `rank_genes_groups_cosg` with
  `--markers_method presto`) stays in the object; the report marks it as from an earlier run.

- `[<project_name>_]downstream_markers.json.gz`: the marker genes per group from the
  `--markers_key` table, filtered by the `--markers_*` thresholds, with their statistics and the
  parameters used.
- `report/[<project_name>_]downstream_report.html`: the downstream report (Quarto).

</details>

### Intermediate files

<details markdown="1">
<summary>Output files</summary>

Only with `--save_intermediates`. Each holds the cells' names and one step's `uns` entry, no
`X`:

- `downstream/markers/<name>_markers_presto.h5ad`, `<name>_markers_cosg.h5ad`,
  `<name>_markers.h5ad` (combined);
- `downstream/enrichment/<name>_enrich.h5ad`;
- `downstream/liana/<name>_liana.h5ad`.

`<name>` is `[<project_name>_]downstream`.

</details>

## Stage `differential_genes`

### Main results

<details markdown="1">
<summary>Output files</summary>

- `differential_genes/deseq2/<group>/<name>___<group>---<contrast>.tsv` (separators
  `--diffgenes_group_sep`, `--diffgenes_contrast_sep`): the DESeq2 results of one
  contrast in one group, one row per gene: `feature`, `baseMean`, `log2FoldChange` (target vs
  reference), `lfcSE`, `stat` (Wald statistic), `pvalue`, `padj` (Benjamini–Hochberg). `<group>`
  and `<contrast>` are the group value and contrast id made file-safe (e.g. `T cell` → `T_cell`).
  A skipped fit has no table; the report lists it with its reason.
- `[<project_name>_]differential_genes_markers.json.gz` (in `--outdir` itself): per group,
  contrast and direction, the top genes that pass `--diffgenes_markers_thr_adj_pvalue` and
  `--diffgenes_markers_min_logfc`, ranked by the Wald statistic, with their statistics and the
  parameters used. Set ids are `genes<sep><contrast><sep><group><sep><up|down>` with the original
  group value.
- `report/[<project_name>_]differential_genes_report.html`: the differential genes report
  (Quarto).

`<name>` is `[<project_name>_]differential_genes`.

</details>

### Intermediate files

<details markdown="1">
<summary>Output files</summary>

Only with `--save_intermediates`:

- `differential_genes/pseudobulk/<name>_pseudobulk.h5ad`: the pseudobulk profiles (summed counts
  per sample × group × contrast variables), and `<name>_pseudobulk_filtered.h5ad` after
  `--diffgenes_min_counts` / `--diffgenes_min_cells`;
- `differential_genes/pseudobulk/per_group/<group>.h5ad`: the filtered profiles of one group.

</details>

## Stage `train_models`

### Main results

<details markdown="1">
<summary>Output files</summary>

- `models/`
  - `celltypist/<name>.pkl`: the CellTypist model, for `--celltypist_model`.
  - `scvi/<name>/model.pt`: the scVI model, for `--scvi_model` (reference mapping in
    `qc_clustering`).
  - `scanvi/<name>/model.pt`: the scANVI model, for `--scanvi_model`. The folder name is the model
    name of the prediction columns (`scanvi:<name>`).
  - `<name>_reference.h5ad` (with `scanvi` in `--train_methods`): the cells the published scANVI
    model was trained on (all kept cells; the training split with `--train_final_on_all false`),
    as prepared for training (raw counts in `X` and `layers["counts"]`, obs `label` and `batch`,
    all genes), with the scANVI latent space (`obsm["X_scanvi"]`) and its predictions.
  - `evaluation/<name>/<name>_label_counts.tsv`: cells per label in total, in the training and the test
    set, whether the label was dropped (`--train_min_cells_per_label`), and the cells used after
    `--train_max_cells_per_label`.
  - `evaluation/<name>/<method>/` (`celltypist`, `scanvi`; with `--train_evaluate true`):
    `<method>_metrics.tsv` (cells, accuracy, balanced accuracy, macro and weighted F1),
    `<method>_per_label.tsv` (precision, recall, F1, support, cells predicted) and
    `<method>_confusion.tsv` (true labels × predicted labels).
- `report/<name>_train_models_report.html`: the training report (Quarto).

`<name>` is `--train_model_name` (default `reference`). With `--train_final_on_all false` the
models of the training split are the published models.

</details>

### Intermediate files

<details markdown="1">
<summary>Output files</summary>

Only with `--save_intermediates`, under `models/intermediates/`:

- `trainsplit/`: the prepared reference (all cells) and, with the evaluation, its training and
  test split;
- `celltypist/`: the CellTypist model of the training split (`<name>_eval.pkl`, when final models
  are refit) and the predictions for the test cells;
- `hvgs/`: the HVG subsets scVI was trained on;
- `scvi/`, `scanvi/`: the latent spaces, the test-cell mapping, and the models of the training
  split (`<name>_eval/model.pt`).

</details>

## Stage `annotate`

### Main results

<details markdown="1">
<summary>Output files</summary>

- `[<project_name>_]annotate.h5ad` (in `--outdir` itself): the input object with the predictions
  added:
  - obs `celltypist:<model>` and `celltypist:<model>:conf` per CellTypist model (the built-in
    name, or the `.pkl` file name without the extension);
  - obs `scanvi:<model>`, `scanvi:<model>:conf` and obsm `X_scanvi_<model>` (the scANVI latent
    space), `<model>` being the name of the folder holding `model.pt`; obs `label_input` (the
    input's own `label`, when it has that column).

  Columns of an earlier annotation with the same model are replaced; other columns stay. With
  `--annotate_subset_col` / `--annotate_subset_values`, the object holds only the selected cells,
  and categories without cells are removed.

- `annotate/[<project_name>_]annotate_predictions.tsv`: the added obs columns per cell.
- `report/[<project_name>_]annotate_report.html`: the annotation report (Quarto): the labels,
  confidences and UMAPs per model, the agreement between the methods, the labels per Leiden
  cluster and the label composition per sample.

</details>

### Intermediate files

<details markdown="1">
<summary>Output files</summary>

Only with `--save_intermediates`, under `annotate/intermediates/`:

- `<name>_input.h5ad`: the working copy the tools ran on (the subset, raw counts in
  `layers["counts"]`, obs `batch`, gene symbols as `var_names`);
- `<name>_celltypist.h5ad`, `<name>_scanvi.h5ad`: the predictions of each tool, without genes.

`<name>` is `[<project_name>_]annotate`. The scANVI model fitted to the query is not kept.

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
A run that stops early (e.g. an unknown parameter or a failed parameter check) still writes
Nextflow's own reports, but no `params.json`.
