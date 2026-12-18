# ukdri/sc-analysis-nf: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [unreleased]

Initial development of ukdri/sc-analysis-nf, a port of the UK DRI fork of nf-core/scdownstream
(`UKDRI/scdownstream`, `dev_ukdri` @ `794a37e`), created with the nf-core template (nf-core tools
4.2.2). `DESIGN.md` describes the port.

### `Added`

- Flowchart (Mermaid) of the steps and tools of `qc_clustering` (`docs/usage.md`, "Workflow
  overview").
- Pipeline skeleton: one `main.nf` with stage selection (`--stage qc_clustering`, `downstream`,
  `differential_genes`, `train_models`, `annotate`).
- Per-stage parameters: each stage validates only its own parameters (per-stage schemas generated
  from `nextflow_schema.json` and `assets/param_stages.yml` by `scripts/sync_params.py`), and a
  parameter of another stage stops the run. Typed parameters (Nextflow `params {}` block).
- `--help` per stage and `--help <parameter>`; help and version write no files.
- Completion summary by email and webhook (`--hook_url`, hidden from the parameter summary) and
  `pipeline_info/params.json`: wired, and run once a stage is ported.
- `qc_clustering`, first part: samplesheet input; readers for h5ad, 10x `.h5`, Matrix Market
  directories (new), `.rds` and `.csv`; sample id and `--metadata`; QC metrics and plots; scrublet
  doublet detection and `--doublet_removal`; decontX ambient RNA correction; cell and gene
  filtering with per-sample overrides from the samplesheet; a cell-count table per QC step.
- `qc_clustering`, second part: CellTypist annotation (`--celltypist_model`), gene harmonisation
  (samplesheet `symbol_col`, `label_col`, `unknown_label`; `--duplicate_var_resolution`,
  `--aggregate_isoforms`), the gene UpSet plot and the merge of all samples (`--force_obs_cols`).
- `qc_clustering`, third part: log-normalisation, highly variable genes, PCA, the PCA neighbour
  graph, UMAP and Leiden clustering (`--n_hvgs`, `--hvg_flavor`, `--hvg_span`, `--pca_n_comps`,
  `--neighbors_n_pcs`, `--clustering_resolutions`, `--cluster_neighbors`); the stage publishes
  `[<project_name>_]qc_clustering.h5ad` (`--project_name`).
- `qc_clustering`, fourth part: integration with scVI (default; incl. mapping onto a pre-trained
  model with `--scvi_model`) and/or Harmony (`--integration_methods scvi|harmony|none`,
  `--integration_hvgs`, `--scvi_*`), each with its own neighbour graph and UMAP; scANVI label
  transfer with a pre-trained model (`--scanvi_model`); Leiden clusters on the scVI graph by
  default. scVI and scANVI run on a GPU with `-profile gpu`. The report and MultiQC follow.
- `qc_clustering`, Seurat integration: `--integration_methods seurat` with Seurat v5
  `IntegrateLayers`, RPCA (default) or CCA (`--seurat_integration_method`), on SCTransform v2 of
  the highly variable genes (not kept) or the stage's log-normalisation
  (`--seurat_normalization_method`), `--seurat_dims`, `--seurat_k_weight`, `--seurat_seed`; it adds
  `X_seurat_<method>` with its own neighbour graph and UMAP. Meant for small to medium datasets;
  too small batches and data beyond R's sparse-matrix limit stop the run before normalising.
- `qc_clustering` reports, completing the stage: the QC and clustering report
  (`report/[<project_name>_]qc_clustering_report.html`, Quarto; `--umap_for_plots`,
  `--umap_color_by`, `--umap_color_by_embeddings`, `--report_max_celltype_labels`), with
  CellTypist and scANVI predictions in their own sections and every UMAP the run built; and
  MultiQC (`multiqc/<project_name or qc_clustering>_multiqc_report.html`; `--multiqc_config`,
  `--multiqc_logo`, `--multiqc_methods_description`) with the per-sample QC, the cell counts per
  QC step, the gene UpSet plot, the software versions, the parameter summary and a methods
  description citing the tools the run used. The MultiQC report is attached to the completion
  email.
- `downstream` stage (`--stage downstream`, `--input` a `qc_clustering` h5ad): an input check;
  marker genes with presto and COSG (`--markers_method`), each in its own `uns` table
  (`rank_genes_groups_presto`, `rank_genes_groups_cosg`), plus the combined `rank_genes_groups`
  (`--markers_rank_by`); g:Profiler enrichment (`uns["enrich_gprofiler"]`, `--species`,
  `--enrich_*`); LIANA+ cell–cell communication (`uns["liana_res"]`, `--ortholog_hcop_directory`
  for mouse); the marker gene JSON (`[<project_name>_]downstream_markers.json.gz`, `--markers_*`);
  and the downstream report (`report/[<project_name>_]downstream_report.html`,
  `--report_table_row_limit`). The stage publishes `[<project_name>_]downstream.h5ad`.
  `--markers_key` chooses the marker table the enrichment, the JSON and the report read. With its
  own flowchart in `docs/usage.md`.
- `differential_genes` stage (`--stage differential_genes`, `--input` a `downstream` h5ad):
  pseudobulk differential expression per group of `--diffgenes_group_col` and contrast of
  `--diffgenes_contrasts` (decoupler pseudobulk, PyDESeq2 Wald test), with an input and contrasts
  check first; one DESeq2 table per group × contrast
  (`differential_genes/deseq2/<group>/<name>___<group>---<contrast>.tsv`,
  `--diffgenes_group_sep`, also used in the pseudobulk profile names, `--diffgenes_contrast_sep`),
  the marker gene JSON
  (`[<project_name>_]differential_genes_markers.json.gz`) and the differential genes report
  (`report/[<project_name>_]differential_genes_report.html`, `--diffgenes_report_padj`,
  `--diffgenes_report_min_logfc`). With its own flowchart in `docs/usage.md`.
- `train_models` stage (`--stage train_models`, `--input` an annotated reference h5ad): CellTypist
  and scVI → scANVI models (`--train_methods`), evaluated on a held-out test set
  (`--train_evaluate`, `--train_test_fraction`, `--train_test_split_by`) and refit on all cells;
  publishes `models/celltypist/<name>.pkl`, `models/{scvi,scanvi}/<name>/model.pt`,
  `models/<name>_reference.h5ad`, the evaluation tables and
  `report/<name>_train_models_report.html` (`<name>` = `--train_model_name`). With its own
  flowchart in `docs/usage.md`.
- `annotate` stage (`--stage annotate`, `--input` a processed h5ad): CellTypist predictions
  (`--celltypist_model`) and/or scANVI label transfer (`--scanvi_model`), optionally for a subset
  of the cells (`--annotate_subset_col`, `--annotate_subset_values`); publishes
  `[<project_name>_]annotate.h5ad`, `annotate/[<project_name>_]annotate_predictions.tsv` and
  `report/[<project_name>_]annotate_report.html`. With its own flowchart in `docs/usage.md`.
- Collated software versions per stage (`pipeline_info/<stage>_software_mqc_versions.yml`).
- Container recipes in `containers/` (`scanpy-ukdri-suite:1.11.4-2` adds scikit-image for
  scrublet) and a registry check for every container reference (`tests/containers/`). Every image
  is pinned by digest; references are digest-only so that Singularity/Apptainer can pull them.
  Each module's conda environment matches its image; the known differences (anndata2ri in the
  `.rds` reader, MKL vs OpenBLAS; dart-sass 1.109.0 in the conda report environments, because
  conda-forge's Quarto would otherwise get dart-sass 2, which Quarto 1.9.38's theme cannot compile)
  are listed in `containers/README.md`.
- Checks: `scripts/check_nextflow.sh` (Nextflow lint plus checks for deprecated and discouraged
  constructs), `scripts/sync_params.py --check`, nf-test tests, CI on GitHub Actions. The `test`
  profile caps every task at 2 CPUs and 7 GB, the size of the GitHub-hosted runners.

### `Changed`

Compared with the fork (details in `DESIGN.md` §5.3):

- `--base_adata` / `--train_adata` → `--input`.
- One parameter file per stage: parameters of other stages are no longer silently ignored.
- Samplesheet: `min_counts_cell` → `min_counts`; `ambient_correction` is the method (`none` /
  `decontx`) instead of `true` / `false`; `filtered` is required.
- Only scrublet (doublets) and decontX (ambient RNA) are ported; `--doublet_detection_threshold`
  is removed. `--doublet_removal` without doublet detection stops the run.
- The QC plots and the cell-count table are published without `--save_intermediates`; per-step
  cell counts and MultiQC files are no longer published. The per-sample filtered and the merged
  h5ad files are intermediates (`--save_intermediates`), as in the fork.
- `symbol_col` `none` (MyGene) and `--unify_gene_symbols` (HUGO) are not ported.
- Gene harmonisation keeps the decontX layer; the merge keeps a layer only when every sample has
  it, and no longer writes the unused outer-join object.
- With decontX and `ambient_corrected_integration`, the corrected counts are kept even when the
  samplesheet's `counts_layer` names another layer (the fork replaced them with the raw counts).
- `--duplicate_var_resolution make_unique` and `--aggregate_isoforms` work with a `symbol_col`
  column (both failed in the fork). A `label_col` holding `unknown` next to a different
  `unknown_label` gives a warning.
- CellTypist predictions are added to the per-sample objects once, from an h5ad (the fork merged
  them from a `.pkl`).
- `--max_mito_percentage` accepts decimals.
- The automatic-filtering N-MAD multipliers are parameters (`--filtering_nmads_*`, fork defaults);
  plot size, DPI and font size are common parameters (`--figure_width`, `--figure_height`,
  `--figure_dpi`, `--figure_fontsize`) instead of being fixed in each step.
- The `scanpy/plotqc` module is now `scanpy/qc`; its output file names are unchanged.
- Automatic filtering records its N-MAD settings in `uns["n_mads_obs_thresholds"]` as
  `{metric: {lower, upper}}` (was `[lower, upper]`); the mitochondrial percentage has only an upper
  bound, so its lower threshold is recorded as 0 (the fork recorded an N-MAD lower bound it never
  applied).
- The scrublet score plot is written with `--figure_dpi` and the scanpy figure style (the fork
  used matplotlib's defaults).
- A duplicated sample id in the samplesheet stops the run at validation. The file type of
  `filtered` / `unfiltered` is checked when the run starts, since a directory (Matrix Market) is
  now accepted.
- Automatic cell filtering: a sample without mitochondrial genes is no longer emptied (the
  mitochondrial criterion is skipped with a warning), and a derived mitochondrial bound of 0
  falls back to `--max_mito_percentage`.

- `--name` → `--project_name`; unset, the main output has no prefix (`qc_clustering.h5ad`; the
  fork: `scdownstream_qc_clustering.h5ad`).
- `--cluster_neighbors` has no default and follows the graph that was built; a graph that is not
  built stops the run. Without scVI the fork produced no `qc_clustering.h5ad` at all (nothing
  after the merge ran); the stage now clusters on the PCA graph.
- The PCA HVG intermediate is under `scanpy/merged/` (the fork: `combine/integrate/input_hvg/`;
  scVI's per-batch HVG file stays there, named `merged_integration_hvg.h5ad`), and
  the intermediates folder of the normalisation and clustering steps is `scanpy/merged/` (the
  fork: `scanpy/integrated_scvi/`).
- The `.pkl` side outputs of the HVG, PCA, UMAP, Leiden, scVI and scANVI steps are no longer
  written.
- `--integration_methods` takes `scvi`, `harmony`, `seurat` or `none` (BBKNN and ComBat are not
  ported). scANVI is no longer an integration method: it runs as label transfer when
  `--scanvi_model` is given, independent of scVI; training scANVI on the run's own scVI model is
  not available in `qc_clustering`.
- Harmony corrects the stage's PCA, and its embedding, graph and UMAP reach the output (the fork
  applied a second `log1p` and never used the result).
- Seurat integration uses Seurat v5 `IntegrateLayers` with RPCA (default) or CCA, and its
  embedding, graph and UMAP reach the output (the fork: Seurat v4 anchors with CCA only and
  SCTransform on all genes, written as `X_emb` and never used).
- `obsm["X_umap"]` copies the UMAP of the clustering graph (the fork: always the PCA UMAP);
  `obsm["X_emb"]` and scvi-tools' `_scvi_*` columns are no longer written.
- The scVI and scANVI `model.pt` files are always published (the fork: scVI only with
  `--save_intermediates`), at `combine/integrate/{scvi,scanvi}/model.pt` (the fork:
  `combine/integrate/scvi/scvi_model/model.pt`, `…/scanvi/scanvi_model/model.pt`).
- The HVGs and PCA are computed on all merged cells; cells left out by scVI/scANVI (no counts) are
  removed before the neighbour graphs (the fork integrated first).
- The QC report: `--umap_for_plots` and `--umap_color_by_embeddings` have no defaults and follow
  the UMAPs the run built (the fork: `X_umap_scvi` and `X_umap_pca,X_umap_scvi`); a UMAP that is
  not built stops the run at the start. Clusters are drawn on `--umap_for_plots` (the fork:
  always `X_umap_scvi`); a missing column skips its plot with a note instead of failing the
  render (e.g. with `--doublet_detection none`).
- `--multiqc_title` → the title "QC and clustering: <project_name or qc_clustering>"; MultiQC's
  section order matches the sections the pipeline writes, and the versions file also lists
  MultiQC and the report.
- `downstream`: `--markers_uns_key` → `--markers_key`; presto and COSG keep their own tables and
  the combined `rank_genes_groups` (the fork's single table, same content and order) is built
  from them; the enrichment is `uns["enrich_gprofiler"]` (the fork:
  `uns["rank_genes_groups"]["enrich"]`). A failed g:Profiler query is reported as such, other
  errors stop the run (the fork returned empty tables). A clustering with fewer than 2 groups
  stops the run, and LIANA+ without interactions writes an empty result with a warning (the fork
  finished without results in both cases). The steps run in parallel and the object is written
  once; LIANA+'s `.pkl` is no longer written. `--skip_liana` and `--skip_rankgenesgroups` (no
  effect in the fork) are removed. The report shows the published object, follows its UMAPs and
  cites the tools the run used.
- `differential_genes`: `--diffgenes_group_col` and `--diffgenes_sample_col` are required; the
  contrasts file is read by column name and its ids must be unique. A group × contrast that cannot
  be fitted (too few samples, a missing blocking value, a confounded design) is skipped with a
  reason shown in the report (the fork skipped some silently and stopped on a confounded design);
  if nothing can be fitted the run stops. A numeric blocking column is a continuous covariate with
  a warning, and non-integer counts are rounded with a warning (the fork failed on both). The
  report's significance rule is configurable (the fork: fixed padj < 0.05, |log2FC| > 1); the
  report and the JSON use the original group values; the JSON is
  `[<project_name>_]differential_genes_markers.json.gz`. Numeric and boolean contrast levels are
  accepted; a variable or blocking column that varies within a sample stops the run (the fork
  split samples into pseudo-replicates). The genes in the result tables keep the input order
  (the fork: decoupler's shuffled order).
- `train_models`: `--train_adata` → `--input`, `--train_name` → `--train_model_name`; unset
  `--train_counts_layer` takes `layers["counts"]` when present (the fork: always `X`); the
  reference h5ad has all genes; the report is `report/<name>_train_models_report.html`.
  `--scvi_categorical_covariates` / `--scvi_continuous_covariates` are also read by
  `train_models`. Training scANVI no longer crashes when the last mini-batch would hold a single
  cell (the batch size grows slightly, only in that case; the fork crashed).
  The evaluation tables are under `models/evaluation/<name>/`.
- `annotate`: `--base_adata` → `--input`; the output is `[<project_name>_]annotate.h5ad`. A
  `--umap_for_plots` that the input does not have stops the run at its first step (the fork's
  report used another UMAP). With scANVI, the input's own labels are added as `label_input`, as in
  `qc_clustering`.
- `downstream` and `annotate` stop at start-up when `--input` is the h5ad the run would write
  (the fork overwrote it). Local CellTypist `.pkl` names and the scANVI model folder name may hold
  only letters, digits, `_`, `.` and `-` (they become column names); missing `.pkl` files stop
  `qc_clustering` at start-up.
- Paths given as parameters (`--input`, models, `--metadata`, the contrasts file, MultiQC files,
  the HCOP directory, `--outdir`) are read literally, so names with `[`, `]`, `*` or `?` work (the
  fork read them as glob patterns).

- Requires Nextflow ≥ 26.10.3 (strict syntax) and nf-schema 3.1.0. 26.10.0 fails on a workflow
  variable named `published` (fixed in 26.10.1, nextflow-io/nextflow#7814); 26.10.3 is the
  version the pipeline is developed and tested on.

### `Dependencies`

| Dependency | Version   |
| ---------- | --------- |
| Nextflow   | ≥ 26.10.3 |
| nf-schema  | 3.1.0     |
