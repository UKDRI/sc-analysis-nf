# ukdri/sc-analysis-nf: Usage

> [!WARNING]
> This is a development version. `--stage qc_clustering` runs loading, per-sample quality
> control, CellTypist annotation, the merge of all samples, normalisation, PCA, integration (scVI,
> Harmony, Seurat), scANVI label transfer, UMAP, Leiden clustering, the QC report and MultiQC;
> `--stage downstream` runs marker genes, enrichment, cell–cell communication and its report;
> `--stage differential_genes` runs pseudobulk differential expression and its report;
> `--stage train_models` trains CellTypist and scANVI models on an annotated reference;
> `--stage annotate` adds cell type predictions from such models to a processed object. All
> stages are ported; a parity run against the fork is still to come.

## Introduction

The pipeline runs as separate stages, selected with `--stage`. The three main stages run one after
the other, each reading the h5ad written by the previous one; the two special stages train and
apply cell type models.

| Stage                | `--input`                                |
| -------------------- | ---------------------------------------- |
| `qc_clustering`      | samplesheet (`.csv`), one row per sample |
| `downstream`         | h5ad written by `qc_clustering`          |
| `differential_genes` | h5ad written by `downstream`             |
| `train_models`       | annotated reference h5ad                 |
| `annotate`           | processed h5ad                           |

## Running the pipeline

Give the parameters in a YAML or JSON file with `-params-file` (recommended) or on the command line:

```bash
nextflow run ukdri/sc-analysis-nf -profile docker -params-file params.yml
```

```yaml title="params.yml"
stage: qc_clustering
input: samplesheet.csv
outdir: results
```

Parameters are written in snake_case (`--memory_scale`, not `--memory-scale`); a kebab-case name is
not recognised and the run stops at launch. A parameter that is declared nowhere also stops the run
at launch.

> [!WARNING]
> Don't set parameters with `-c` config files; use `-params-file`. Custom config files are for
> tuning the run (resources, executors, containers), not for pipeline parameters, and parameters
> set there are not checked against the stage (see below).

### One parameter set per stage

Each stage accepts only the common parameters and its own. A parameter of another stage, given on
the command line or in the `-params-file`, stops the run with a message naming the stage it belongs
to, so use one parameter file per stage. Each stage validates its parameters against its own
schema: for example, `--input` must be a `.csv` samplesheet in `qc_clustering` and an `.h5ad`
in the other stages.

### Help

```bash
nextflow run ukdri/sc-analysis-nf --stage downstream --help        # the downstream parameters
nextflow run ukdri/sc-analysis-nf --stage qc_clustering --help input # one parameter in detail
nextflow run ukdri/sc-analysis-nf --help                           # all parameters of all stages
nextflow run ukdri/sc-analysis-nf --version
```

`--help_full` also lists hidden parameters, and `--show_hidden` shows them in `--help`. Help and
version print and exit without running anything; they don't write to `--outdir`.

## Common parameters

| Parameter                                                                | Description                                                                                              |
| ------------------------------------------------------------------------ | -------------------------------------------------------------------------------------------------------- |
| `--stage`                                                                | Stage to run (required)                                                                                  |
| `--input`                                                                | Main input of the stage (required; see above)                                                            |
| `--outdir`                                                               | Output directory (required)                                                                              |
| `--project_name`                                                         | Prefix of the main output files (`<project_name>_<stage>.h5ad`); letters, digits, `_` and `-`            |
| `--email` / `--email_on_fail`                                            | Send a completion summary (always / only on failure)                                                     |
| `--plaintext_email`                                                      | Send the summary as plain text                                                                           |
| `--hook_url`                                                             | Incoming webhook (Microsoft Teams or Slack) for a completion message; not shown in the parameter summary |
| `--publish_dir_mode`                                                     | How results are saved in `--outdir` (default `copy`)                                                     |
| `--memory_scale`                                                         | Factor applied to every process's memory request (default `1.0`, e.g. `1.5`)                             |
| `--validate_params`                                                      | Validate the parameters against the stage's schema (default `true`)                                      |
| `--monochrome_logs`, `--trace_report_suffix`, `--max_multiqc_email_size` | Logging and reporting details                                                                            |

The completion summary is sent with `sendmail`, or `mail` if `sendmail` fails, on the machine
running Nextflow. If neither works, the run only logs a warning; the summary is still written to
`pipeline_info/` (see [output](output.md)).

Plots are written with the common plot settings: `--figure_width` and `--figure_height` (inches;
set both or neither; unset, each plot keeps its own size), `--figure_dpi` (default `120`) and
`--figure_fontsize` (default `18`).

`--save_intermediates` (default `false`) also publishes the h5ad written after each step (see
[output](output.md)).

Stage-specific parameters are described in the stage sections below.

## Stage `qc_clustering`

### Workflow overview

The steps of `qc_clustering` and the tools they use. Dashed boxes are optional: they run only
when their parameter or samplesheet column turns them on, and are passed through otherwise. The
per-sample steps run for each samplesheet row in parallel; everything after the merge runs on
one object.

```mermaid
flowchart TD
    input[/"samplesheet rows<br/>h5ad, 10x h5, Matrix Market, rds, csv"/] --> read["Read and convert to h5ad<br/>scanpy, anndata2ri"]

    subgraph per_sample ["Per sample"]
        read --> addsample["Add sample id and --metadata columns"]
        addsample --> qcm["QC metrics and plots<br/>scanpy"]
        qcm --> scrublet["Doublet detection and optional removal<br/>scrublet, --doublet_detection, --doublet_removal"]
        scrublet --> decontx["Ambient RNA correction<br/>decontX, --ambient_correction"]
        decontx --> filter["Cell and gene filtering<br/>thresholds or automatic N-MAD"]
        filter --> celltypist["Cell type annotation<br/>CellTypist, --celltypist_model"]
        celltypist --> unify["Gene harmonisation<br/>symbols, duplicate genes, batch and label"]
    end

    unify --> merge["Merge all samples<br/>gene UpSet plot"]
    merge --> lognorm["Log-normalisation<br/>scanpy"]
    lognorm --> hvg["Highly variable genes<br/>--n_hvgs, --hvg_flavor"]
    hvg --> pca["PCA<br/>--pca_n_comps"]

    pca --> harmony["Harmony<br/>harmonypy: X_pca_harmony"]
    pca --> seurat_convert
    subgraph seurat ["Seurat integration (Seurat v5)"]
        seurat_convert["Convert to a Seurat object<br/>HVGs, PCA, batch"] --> seurat_norm["Normalise per batch<br/>sct: SCTransform v2, new PCA on the residuals<br/>lognormalize: stage PCA reused"]
        seurat_norm --> seurat_int["IntegrateLayers<br/>RPCA or CCA: X_seurat_method"]
    end
    lognorm --> scvi_hvg
    subgraph scvi ["scVI integration (scvi-tools)"]
        scvi_hvg["Highly variable genes per batch<br/>--integration_hvgs; skipped with --scvi_model"] --> scvi_model["scVI, trained or mapped onto --scvi_model<br/>X_scvi, model.pt"]
    end
    lognorm --> scanvi["scANVI label transfer<br/>--scanvi_model: X_scanvi, labels"]

    pca --> add["Add the results to the PCA object"]
    harmony --> add
    seurat_int --> add
    scvi_model --> add
    scanvi --> add

    add --> graphs["Neighbour graph and UMAP per embedding<br/>PCA, and each integration method"]
    graphs --> leiden["Leiden clustering<br/>--clustering_resolutions, --cluster_neighbors"]
    leiden --> output[/"qc_clustering.h5ad"/]
    output --> report[/"QC and clustering report<br/>Quarto: --umap_for_plots, --umap_color_by"/]
    filter --> multiqc[/"MultiQC<br/>QC plots, scrublet, filtering, cell counts,<br/>gene UpSet plot, versions, methods"/]
    merge --> multiqc

    classDef optional stroke-dasharray: 5 5
    class scrublet,decontx,celltypist,harmony,seurat_convert,seurat_norm,seurat_int,scvi_hvg,scvi_model,scanvi optional
```

Which integration methods run is set by `--integration_methods` (`scvi` by default; see
[Integration](#integration)); scANVI runs only with `--scanvi_model`. Each method's embedding gets
its own neighbour graph and UMAP, and Leiden clusters on one of the graphs (scVI's by default).

### Samplesheet

`--input` is a comma-separated samplesheet with a header row and one row per sample:

```csv title="samplesheet.csv"
sample,filtered,unfiltered,batch_col,min_genes
S1,data/S1/filtered_feature_bc_matrix.h5,data/S1/raw_feature_bc_matrix.h5,,
S2,data/S2/filtered_feature_bc_matrix/,,,300
S3,data/S3.h5ad,,library,
```

| Column                          | Required | Description                                                                                                                      |
| ------------------------------- | -------- | -------------------------------------------------------------------------------------------------------------------------------- |
| `sample`                        | yes      | Sample id, no spaces; unique. Written to `obs["sample"]`                                                                         |
| `filtered`                      | yes      | Matrix of called cells (see [input formats](#input-formats))                                                                     |
| `unfiltered`                    | no       | Raw matrix including empty droplets; used only as the decontX background                                                         |
| `batch_col`                     | no       | `obs` column with batches within the sample (e.g. libraries); scrublet and decontX run per batch when it has more than one value |
| `counts_layer`                  | no       | Layer with the raw counts (default `X`); decontX corrects it, and gene harmonisation moves it to `X`                             |
| `symbol_col`                    | no       | `var` column with the gene symbols used as gene names for CellTypist and the merge (default `index`: the current gene names)     |
| `label_col`                     | no       | `obs` column with known cell type labels, moved to `obs["label"]`; empty: every cell is `unknown`                                |
| `unknown_label`                 | no       | Value of `label_col` that means "no label"; it becomes `unknown` (default `unknown`)                                             |
| `ambient_correction`            | no       | `none` or `decontx` for this sample; empty → `--ambient_correction`                                                              |
| `ambient_corrected_integration` | no       | `true` / `false` for this sample; empty → `--ambient_corrected_integration`                                                      |
| `automatic_cell_filtering`      | no       | `true` / `false` for this sample; empty → `--automatic_cell_filtering`                                                           |

The filtering thresholds `min_genes`, `max_genes`, `min_counts`, `max_counts`, `min_cells`,
`min_counts_gene` and `max_mito_percentage` can be columns too (see
[quality control](#quality-control)). A non-empty cell overrides the parameter of the same name
for that sample only. Relative paths in the samplesheet
are resolved against the directory Nextflow is launched from, not against the samplesheet's
directory; absolute paths and URLs (`s3://`, `https://`, …) work too.

### Input formats

The reader is chosen per file:

| Input     | Read as                                                                                                                                              |
| --------- | ---------------------------------------------------------------------------------------------------------------------------------------------------- |
| `.h5ad`   | used as is                                                                                                                                           |
| `.h5`     | 10x Genomics HDF5 (Cell Ranger `filtered_feature_bc_matrix.h5` / `raw_feature_bc_matrix.h5`); gene symbols as names                                  |
| directory | Matrix Market: `matrix.mtx[.gz]`, `barcodes.tsv[.gz]` and `features.tsv[.gz]` (or older 10x `genes.tsv[.gz]`); `.csv` is accepted in place of `.tsv` |
| `.rds`    | Seurat or SingleCellExperiment object, converted with Seurat, rpy2 and anndata2ri                                                                    |
| `.csv`    | dense matrix with cells as rows and genes as columns; the first column holds the cell barcodes                                                       |

Only Gene Expression features are kept from 10x and Matrix Market input. The readers keep gene
names as they are; the QC metrics step (as in the fork) then uses a `gene_name` / `gene_names` /
`gene_symbol` / `gene_symbols` column of `var` as the names when there is one, and makes duplicate
names unique (`GENE`, `GENE-1`, …).

### Sample metadata

`--metadata` adds per-sample columns to every cell's `obs`. It is a tab-separated file with a
header and one row per sample; the column named by `--metadata_sample_col` (default `sample`)
holds the samplesheet sample ids, and the other columns are added as they are. Every sample
needs a row (extra rows are fine). The column names `batch`, `label`, `sample_original` and
`outlier` are reserved, and a column that already exists in the sample's `obs` is an error.

### Quality control

Per sample, in this order:

1. QC metrics (`n_genes_by_counts`, `total_counts`, `pct_counts_mt`, from genes starting with
   `MT-` or `mt-`) and plots.
2. Doublet detection with scrublet (`--doublet_detection scrublet`, the default; `none` skips it).
   It adds `obs["doublet_score"]` and `obs["predicted_doublet"]`. With `--doublet_removal`, the
   predicted doublets are removed; this needs scrublet and stops the run at launch otherwise.
3. Ambient RNA correction with decontX (`--ambient_correction decontx`; the default is `none`).
   The `unfiltered` matrix is the background when given. The corrected counts go to the layer
   `ambient_corrected_decontx`, or replace `X` with `--ambient_corrected_integration`.
4. Cell and gene filtering.

Filtering removes cells outside the thresholds and genes in fewer than `--min_cells` cells or
with fewer than `--min_counts_gene` counts:

| Parameter               | Default | Description                                       |
| ----------------------- | ------- | ------------------------------------------------- |
| `--min_genes`           | `200`   | Minimum number of genes per cell                  |
| `--max_genes`           | unset   | Maximum number of genes per cell; unset: no limit |
| `--min_counts`          | `0`     | Minimum counts per cell                           |
| `--max_counts`          | unset   | Maximum counts per cell; unset: no limit          |
| `--max_mito_percentage` | `25.0`  | Cells must have a lower mitochondrial percentage  |
| `--min_cells`           | `5`     | Minimum number of cells a gene is expressed in    |
| `--min_counts_gene`     | `0`     | Minimum counts per gene                           |

With `--automatic_cell_filtering`, the cell thresholds are derived per sample instead, from the
median and the median absolute deviation (MAD) of each metric:

| Bound                           | Parameter                        | Default |
| ------------------------------- | -------------------------------- | ------- |
| genes per cell, lower           | `--filtering_nmads_genes_lower`  | `2.5`   |
| genes per cell, upper           | `--filtering_nmads_genes_upper`  | `5.0`   |
| counts per cell, lower          | `--filtering_nmads_counts_lower` | `2.5`   |
| counts per cell, upper          | `--filtering_nmads_counts_upper` | `5.0`   |
| mitochondrial percentage, upper | `--filtering_nmads_mito_upper`   | `5.0`   |

A lower bound is median − N × MAD, an upper bound median + N × MAD. These parameters have no
effect without automatic filtering. `--min_genes` and `--min_counts` still apply as lower floors;
`--max_genes` and `--max_counts` are not used. `--max_mito_percentage` is used only when the
derived mitochondrial bound is 0 (most cells without mitochondrial counts, common in
single-nucleus data).

A sample without mitochondrial genes is not filtered on the mitochondrial percentage; the task log
notes this, and `uns["cell_filtering"]["skipped_criteria"]` records it.

`--filtering_keep_outliers` keeps the cells that fail and marks them in `obs["outlier"]` instead.

### Cell type annotation

`--celltypist_model` runs [CellTypist](https://www.celltypist.org/) on each sample after
filtering. It takes a comma-separated list of built-in model names (e.g. `Adult_COVID19_PBMC`,
downloaded at run time, so the run needs internet access) and/or local `.pkl` model files. Each
model adds `obs["celltypist:<model>"]` (the predicted cell type) and
`obs["celltypist:<model>:conf"]` (its confidence); for a file, `<model>` is the file name without
`.pkl`. CellTypist uses the counts in a layer named `counts`, or `X` when there is none (not the
samplesheet's `counts_layer`), normalised to 10,000 counts per cell and log-transformed, and the
gene names from the samplesheet's `symbol_col`. Without `--celltypist_model` the step is skipped.
A local `.pkl` file's name without the extension may hold only letters, digits, `_`, `.` and `-`
(it becomes the column name); the files are checked at start-up.

`--scanvi_model` transfers cell type labels from a pre-trained [scANVI](https://docs.scvi-tools.org/)
model (the path to its `model.pt`). After the merge, all cells are mapped onto the model
(scArches-style query training, `--scvi_query_max_epochs` epochs, on the raw counts of all genes;
genes the model has but the data lacks are filled with zeros). This is label transfer only:
scANVI is not an integration method here and runs independently of `--integration_methods`. It
adds:

- `obs["scanvi:<model>"]` (the predicted cell type) and `obs["scanvi:<model>:conf"]` (its
  probability), where `<model>` is the name of the folder that holds `model.pt`;
- `obs["label_input"]`: the data's own values of the model's label column (`obs["label"]` from
  `label_col` for models trained by this pipeline), which are hidden from the model during
  mapping; only when the data has that column;
- `obsm["X_scanvi"]`: the cells in the model's latent space.

The data needs `obs["batch"]` and every covariate the model was trained with. If fewer than half
of the model's genes are in the data, the run stops (below 80% it warns). Cells without counts on
the model's genes are left out, with a warning, and then removed from the whole object. The
mapped model is published (`combine/integrate/scanvi/model.pt`). Training scANVI models on an
annotated reference comes with `--stage train_models`. The folder name may hold only letters,
digits, `_`, `.` and `-`.

### Gene harmonisation and merge

Each sample is then brought into a common form:

- the counts in `counts_layer` become `X`. With decontX and `ambient_corrected_integration`, the
  corrected counts replace `X` and are used from then on, even when `counts_layer` names another
  layer (the fork silently fell back to that layer's raw counts). Other layers, `obsm`, `varm` and `uns` are removed, except the
  decontX layer `ambient_corrected_decontx`;
- the gene names are taken from `symbol_col`; with `--aggregate_isoforms`, every `.<digits>`
  isoform suffix (`GENE.1`, `GENE.2`) is then removed;
- genes that end up with the same name are combined by `--duplicate_var_resolution`: `sum`
  (default), `mean` or `max` of their counts, or `make_unique` to keep them as `GENE`, `GENE-1`, …
  (names that were already duplicated in the input were made unique by the QC metrics step);
- cell names become `<sample>_<barcode>`;
- `obs["batch"]` is `<batch>_<sample>`, where `<batch>` is the `batch_col` value (empty
  `batch_col`: an existing `obs["batch"]`, else the sample id; a `batch_col` the object does not
  have also gives the sample id);
- `obs["label"]` holds the `label_col` values in a normalised spelling (e.g. `B-cells` →
  `B_cell`), with `unknown_label` mapped to `unknown`. An input that already has an
  `obs["label"]` column other than `label_col` stops the run.

The samples are then merged into one object with all cells and the genes that every sample has.
`obs` keeps the columns that every sample has, plus `sample`, the `--metadata` columns and the
columns named in `--force_obs_cols` (comma-separated); a forced column missing in some samples is
filled with `unknown` (NaN for a numeric column), and a forced column that no sample has stops the
run. Columns with values of mixed types become text. A layer is kept only when every sample has it (e.g. decontX on for every
sample); otherwise it is dropped with a warning. An UpSet plot shows how many genes the samples
share.

### Normalisation, HVGs and PCA

The merged object is log-normalised (counts per cell scaled to the median total, then `log1p`;
the raw counts stay in `layers["counts"]`). Highly variable genes are selected over all cells:

| Parameter           | Default     | Description                                                                                              |
| ------------------- | ----------- | -------------------------------------------------------------------------------------------------------- |
| `--n_hvgs`          | `3000`      | Number of highly variable genes; `0` = automatic (only with `--hvg_flavor seurat`); negative = all genes |
| `--hvg_flavor`      | `seurat_v3` | `seurat_v3` (on the raw counts), `seurat` (on log-normalised data) or `pearson_residuals`                |
| `--hvg_span`        | `0.3`       | Loess span of `seurat_v3`                                                                                |
| `--pca_n_comps`     | `50`        | Principal components computed on the highly variable genes (`obsm["X_pca"]`)                             |
| `--neighbors_n_pcs` | unset       | Components used for the PCA neighbour graph and its UMAP; unset: all; at most `--pca_n_comps`            |

All genes stay in the object; `var["highly_variable"]` marks the selected ones.

### Integration

`--integration_methods` chooses how the samples' batch effects are corrected: `scvi` (default),
`harmony`, `seurat`, several of them comma-separated (e.g. `scvi,harmony`), or `none` (PCA
only). Batches are taken from `obs["batch"]` (see the samplesheet's `batch_col`). Each method
adds its own embedding, neighbour graph and UMAP; the other methods' results stay in the object,
so the methods can be compared.

- **scVI** ([scvi-tools](https://docs.scvi-tools.org/)) is trained on the raw counts of
  `--integration_hvgs` highly variable genes, selected per batch (with `--hvg_flavor` and
  `--hvg_span`). Cells without counts on these genes are left out, with a warning, and then
  removed from the whole object. It adds `obsm["X_scvi"]`, the graph `neighbors_scvi` and
  `obsm["X_umap_scvi"]`; the trained model is published (`combine/integrate/scvi/model.pt`).
  With `--scvi_model`, the cells are mapped onto a pre-trained scVI model instead (all genes,
  `--scvi_query_max_epochs` epochs); the data needs the model's batch and covariate columns.
- **Harmony** ([harmonypy](https://github.com/slowkow/harmonypy) via scanpy) corrects the PCA
  for the batches: `obsm["X_pca_harmony"]`, the graph `neighbors_harmony` and
  `obsm["X_umap_harmony"]`. It is fast and needs little memory.
- **Seurat** ([Seurat v5](https://satijalab.org/seurat/) `IntegrateLayers`) integrates the
  batches with reciprocal PCA (`--seurat_integration_method rpca`, default) or canonical
  correlation analysis (`cca`). It adds `obsm["X_seurat_<method>"]`, the graph
  `neighbors_seurat_<method>` and `obsm["X_umap_seurat_<method>"]`, e.g. `X_seurat_rpca`. The
  data is normalised for the integration only, per batch, with SCTransform v2 on the raw counts
  of the stage's highly variable genes (`--seurat_normalization_method sct`, default); the
  SCTransform values are not kept. `lognormalize` instead reuses the stage's log-normalised data
  and PCA, which is cheaper. With `sct`, cells without counts on these genes are left out, with
  a warning, and then removed from the whole object.

Which to choose: scVI tends to do better on complex integration tasks (many batches, nested batch
effects, atlases); Harmony is a good choice for a few, simple batches and for small datasets, and
it is much cheaper to run. There is no fixed cell-count threshold; with a small dataset, run both
(`scvi,harmony`) and compare the UMAPs. `none` skips integration: clustering then runs on the
PCA graph. In a parameter file, an empty value (`integration_methods: ''`) also means no
integration; on the command line use `none`.

For Seurat, RPCA is faster, needs less memory and corrects more conservatively, so it suits the
larger datasets within Seurat's size limit (see below) and batches that do not share all cell
types; CCA finds more anchors and
corrects more strongly, which suits small datasets with similar batches.

> [!WARNING]
> Seurat integration is meant for small to medium datasets; use scVI or Harmony for large ones.
> R's sparse matrices hold at most 2³¹−1 (about 2.1 billion) non-zero values. Only the highly
> variable genes go into R, which raises that limit several-fold, and the pipeline stops before
> normalising, with a message, when the data still exceeds it. The dense SCTransform residuals
> (or scaled data) of 3000 genes × all cells are the main memory cost: about 24 GB per million
> cells, held during the normalisation and integration steps (label `process_high`; raise
> `--memory_scale` if needed). The Seurat objects passed between the steps are also written
> uncompressed to the work directory: the converted object holds the counts and the
> log-normalised values of the highly variable genes (about 24 bytes per non-zero value), the
> normalised object the dense residuals or scaled data. From roughly a million cells (fewer with
> many detected genes per cell), Seurat is not a good choice.

Seurat also needs enough cells in every batch: a batch with 30 cells or fewer (Seurat's anchor
scoring needs more), or with no more cells than `--seurat_k_weight` (default 100) or
`--seurat_dims`, stops the run before normalising, listing the batch sizes. Leave out or combine
small batches, or lower `--seurat_k_weight` (and `--seurat_dims`), and rerun with `-resume`. On
small or very different batches, Seurat can also find fewer anchor cells than
`--seurat_k_weight`; the integration step then stops with a message naming the parameter to lower.

With `sct`, SCTransform models each cell's total counts over all genes but sees only the counts of
the highly variable genes. Its results are close to SCTransform on all genes, not identical.

| Parameter                       | Default | Description                                                                                                                                                                                                                                                                    |
| ------------------------------- | ------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `--integration_methods`         | `scvi`  | `scvi`, `harmony`, `seurat` (comma-separated), or `none`                                                                                                                                                                                                                       |
| `--integration_hvgs`            | `5000`  | Highly variable genes for scVI, selected per batch; `0` = automatic (only with `--hvg_flavor seurat`); negative = all genes; not used with `--scvi_model`                                                                                                                      |
| `--scvi_model`                  | unset   | Pre-trained scVI model (`model.pt`) to map the cells onto; needs `scvi`                                                                                                                                                                                                        |
| `--scvi_categorical_covariates` | unset   | `obs` columns used as categorical covariates by scVI, comma-separated; only when scVI trains a new model (also in `train_models`)                                                                                                                                              |
| `--scvi_continuous_covariates`  | unset   | `obs` columns used as continuous covariates by scVI, comma-separated; only when scVI trains a new model (also in `train_models`)                                                                                                                                               |
| `--scvi_n_latent`               | `30`    | Latent dimensions                                                                                                                                                                                                                                                              |
| `--scvi_n_hidden`               | `128`   | Hidden units per layer                                                                                                                                                                                                                                                         |
| `--scvi_n_layers`               | `2`     | Hidden layers                                                                                                                                                                                                                                                                  |
| `--scvi_dispersion`             | `gene`  | `gene`, `gene-batch`, `gene-label` or `gene-cell`                                                                                                                                                                                                                              |
| `--scvi_gene_likelihood`        | `zinb`  | `zinb`, `nb`, `poisson` or `normal`                                                                                                                                                                                                                                            |
| `--scvi_max_epochs`             | unset   | Training epochs; unset: scvi-tools' default for the data size; early stopping is on                                                                                                                                                                                            |
| `--scvi_query_max_epochs`       | `100`   | Epochs to map cells onto a pre-trained scVI or scANVI model (no early stopping)                                                                                                                                                                                                |
| `--seurat_integration_method`   | `rpca`  | Seurat method: `rpca` or `cca`                                                                                                                                                                                                                                                 |
| `--seurat_normalization_method` | `sct`   | Normalisation inside the Seurat integration: `sct` (SCTransform v2, not kept) or `lognormalize` (the stage's log-normalised data and PCA)                                                                                                                                      |
| `--seurat_dims`                 | `30`    | Dimensions of the Seurat integration (and of `X_seurat_<method>`); fewer than the highly variable genes, and at most `--pca_n_comps` with `lognormalize`                                                                                                                       |
| `--seurat_k_weight`             | `100`   | Neighbours for weighting the anchors (Seurat's `k.weight`); every batch needs more cells than this                                                                                                                                                                             |
| `--seurat_seed`                 | `0`     | Random seed of the Seurat normalisation with `sct`: SCTransform's sample of 2000 genes (with more HVGs, e.g. the default 3000) and of 5000 cells per larger batch, and the start of the PCA; no effect with `lognormalize`; Seurat's integration step uses its own fixed seeds |

scVI and scANVI run on a GPU with `-profile gpu` (see [Profiles](#profiles)); without it they run
on the CPU.

### Clustering

A neighbour graph and a UMAP are built for the PCA (`neighbors_pca`, `obsm["X_umap_pca"]`) and
for each integration method, and Leiden clustering runs on one of the graphs:

| Parameter                  | Default   | Description                                                                                                                                                                 |
| -------------------------- | --------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--clustering_resolutions` | `0.5,1.0` | Leiden resolutions, comma-separated: `obs["leiden_<resolution>"]` each, and the first also as `obs["leiden"]` (one resolution: only `leiden`)                               |
| `--cluster_neighbors`      | unset     | Graph to cluster on: `neighbors_scvi`, `neighbors_harmony`, `neighbors_seurat_rpca`, `neighbors_seurat_cca` or `neighbors_pca`; unset: the first graph built, in this order |

A graph that the run does not build (e.g. `neighbors_scvi` with `--integration_methods harmony`,
or `neighbors_seurat_cca` with the default `--seurat_integration_method rpca`) stops the run at
the start, listing the graphs that are built. `obsm["X_umap"]` is a copy of the
UMAP of the graph Leiden clustered on (e.g. `X_umap_scvi` by default), so plots of `X_umap` show
the clusters on the matching embedding.

### Report and MultiQC

The stage writes two reports (see [output](output.md#reports)):

- **The QC and clustering report** (Quarto, HTML), made from the final h5ad. It covers the cells
  per sample, the highly variable genes, the PCA (with an elbow plot), the QC metrics, doublet
  scores and QC outliers on the UMAP, the `--umap_color_by` columns, the CellTypist and scANVI
  predictions, and the Leiden clusters. A plot whose data the run did not produce (e.g. doublet
  scores with `--doublet_detection none`) is skipped with a note.
- **MultiQC**, with the per-sample QC plots, the scrublet and filtering results, the cell
  counts per QC step, the gene UpSet plot, the software versions, the parameter summary and a
  methods description with the references of the tools the run used.

| Parameter                       | Default | Description                                                                                                                                                                                                                   |
| ------------------------------- | ------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--umap_for_plots`              | unset   | UMAP (`obsm` key) of the report's main plots and clusters; unset: `X_umap`, the UMAP of the clustered graph                                                                                                                   |
| `--umap_color_by`               | unset   | `obs` columns to colour the UMAPs by, comma-separated (e.g. `--metadata` columns such as `sex,diagnosis`); a missing column is listed in the report and skipped                                                               |
| `--umap_color_by_embeddings`    | unset   | UMAPs the `--umap_color_by` columns and the samples are plotted on (and compared with the main UMAP), comma-separated; unset: every UMAP built (`X_umap_pca`, then `X_umap_scvi`, `X_umap_harmony`, `X_umap_seurat_<method>`) |
| `--report_max_celltype_labels`  | `50`    | Predicted labels shown per CellTypist or scANVI model; the others are drawn in grey as `other`                                                                                                                                |
| `--multiqc_config`              | unset   | MultiQC config file, read after the pipeline's own (`assets/multiqc_config.yml`), so it only needs the settings it changes                                                                                                    |
| `--multiqc_logo`                | unset   | Logo for the MultiQC report                                                                                                                                                                                                   |
| `--multiqc_methods_description` | unset   | MultiQC YAML file with an HTML methods description, replacing the pipeline's template (`assets/methods_description_template.yml`, whose placeholders it can use)                                                              |

The UMAPs a run builds are `X_umap`, `X_umap_pca` and one per integration method (`X_umap_scvi`,
`X_umap_harmony`, `X_umap_seurat_rpca` or `X_umap_seurat_cca`). A UMAP in `--umap_for_plots` or
`--umap_color_by_embeddings` that the run does not build stops the run at the start, listing the
UMAPs that are built.

### Changes from the UKDRI/scdownstream fork

- The samplesheet column `min_counts_cell` is now `min_counts`.
- The samplesheet column `ambient_correction` is the method (`none` / `decontx`), no longer
  `true` / `false`.
- `filtered` is required; rows with only an `unfiltered` matrix (CellBender empty-droplet
  removal) are not supported.
- Only scrublet (doublets) and decontX (ambient RNA) are available; `--doublet_detection_threshold`
  is removed.
- `--doublet_removal` without doublet detection stops the run instead of being ignored.
- Automatic cell filtering no longer removes every cell of a sample whose mitochondrial
  percentage has median and MAD 0 (see above).
- With an empty `batch_col`, decontX still uses an `obs["batch"]` column if the input has one;
  scrublet does not (as in the fork).
- Matrix Market directories are accepted as input.
- `symbol_col` `none` (gene symbols looked up with MyGene) is not supported; the HUGO symbol
  unifier (`--unify_gene_symbols`) is removed.
- Gene harmonisation keeps the decontX layer `ambient_corrected_decontx`; the merged object keeps
  it when every sample has it.
- With decontX and `ambient_corrected_integration`, a `counts_layer` other than `X` no longer
  replaces the corrected counts with the raw ones.
- `--duplicate_var_resolution make_unique` and `--aggregate_isoforms` work with a `symbol_col`
  column (both failed in the fork).
- A `label_col` that already contains `unknown` next to a different `unknown_label` gives a
  warning (both become `unknown`, as before).
- The merge no longer writes the outer-join object (all genes), which nothing used.
- `--name` is now `--project_name`; unset, the main output is `qc_clustering.h5ad` (the fork:
  `scdownstream_qc_clustering.h5ad`).
- `--cluster_neighbors` has no default: it follows the graph that was built. With the fork's
  default `neighbors_scvi` and no scVI, the fork produced no `qc_clustering.h5ad` at all.
  `--neighbors_n_pcs` ≤ `--pca_n_comps` is checked in `qc_clustering` only.
- The intermediates of the normalisation, PCA HVG and clustering steps are under
  `scanpy/merged/` (the fork: `scanpy/integrated_scvi/`, and `combine/integrate/input_hvg/` for
  the PCA HVGs). scVI's per-batch HVG file stays in `combine/integrate/input_hvg/`, now named
  `merged_integration_hvg.h5ad` (the fork: `<id>_hvg.h5ad`).
- `--integration_methods` takes `scvi`, `harmony`, `seurat` or `none`. scANVI is no longer an integration
  method: it runs as label transfer when `--scanvi_model` is given, with or without scVI.
  Training scANVI on this run's scVI model (the fork's `scanvi` without a model, which needed
  known labels) is not available in `qc_clustering`; reference models are trained in
  `--stage train_models`.
- Harmony's results reach the output (`X_pca_harmony`, `neighbors_harmony`, `X_umap_harmony`).
  It corrects the stage's PCA; the fork log-transformed the already log-normalised data a second
  time and never used the result. BBKNN and ComBat are not ported.
- Seurat integration's results reach the output (`X_seurat_<method>`,
  `neighbors_seurat_<method>`, `X_umap_seurat_<method>`). It uses Seurat v5 `IntegrateLayers`
  with RPCA (default) or CCA; the fork used Seurat v4 anchors with CCA only, ran SCTransform on
  all genes and never used the result. SCTransform now runs on the highly variable genes, or is
  replaced by the stage's log-normalisation with `--seurat_normalization_method lognormalize`.
- `obsm["X_umap"]` copies the UMAP of the clustering graph (the fork: always the PCA UMAP).
- scVI no longer writes `obsm["X_emb"]` (a copy of `X_scvi`) or scvi-tools' internal
  `_scvi_batch` / `_scvi_labels` columns.
- The scVI and scANVI models are always published (the fork: the scVI model only with
  `--save_intermediates`), as `combine/integrate/{scvi,scanvi}/model.pt` (the fork:
  `combine/integrate/scvi/scvi_model/model.pt`, `…/scanvi/scanvi_model/model.pt`). Because the
  scANVI prediction columns are named after the model's folder, copy a published model into a
  folder with a meaningful name before reusing it as `--scanvi_model`.
- The HVGs and the PCA are computed on all merged cells; cells that scVI or scANVI leave out are
  removed afterwards, before the neighbour graphs (the fork ran integration first). The result
  differs only when such cells exist. Cells without counts are now also left out when mapping
  onto a pre-trained model.
- The report's UMAPs follow what the run built: `--umap_for_plots` is unset by default
  (`X_umap`, the UMAP of the clustered graph; the fork: `X_umap_scvi`, with a fallback), and
  `--umap_color_by_embeddings` too (every UMAP built; the fork: `X_umap_pca,X_umap_scvi`). A
  UMAP that the run does not build stops the run at the start. The clusters are drawn on
  `--umap_for_plots` (the fork: always `X_umap_scvi`), and the Harmony and Seurat UMAPs are
  shown too.
- The report no longer fails when a column it plots is missing (e.g. the doublet scores with
  `--doublet_detection none`); the plot is skipped with a note. CellTypist and scANVI predictions
  have their own sections.
- `--multiqc_title` is gone: the MultiQC title is "QC and clustering: <project_name or
  qc_clustering>". The MultiQC methods description lists the references of the tools the run
  used, and the software versions now include MultiQC and the report.
- The report is named `[<project_name>_]qc_clustering_report.html` (the fork:
  `<name or scdownstream>_qc_clustering_report.html`).

## Stage `downstream`

`--stage downstream` starts from the result of `qc_clustering` and adds marker genes, gene set
enrichment and cell–cell communication per cluster, a marker gene JSON and a report:

```bash
nextflow run ukdri/sc-analysis-nf -profile docker --stage downstream \
    --input results/qc_clustering.h5ad --outdir results_downstream
```

`--input` is an h5ad with the keys `qc_clustering` writes (log-normalised `X`, the clustering
column, the UMAPs). Any object with the same keys works, e.g. an annotated one. `--input` must not
be the file the run writes (`<outdir>/[<project_name>_]downstream.h5ad`); the run stops at
start-up if it is.

### Workflow overview

```mermaid
flowchart TD
    input[/"qc_clustering.h5ad"/] --> check["Input check<br/>X, --selected_clustering (at least 2 groups),<br/>unique gene names, the given UMAPs"]
    check --> presto["Marker genes: presto<br/>AUC, p-values, logFC"]
    check --> cosg["Marker genes: COSG<br/>COSG scores, logFC"]
    check --> liana["Cell–cell communication<br/>LIANA+ rank aggregate"]
    presto --> combine["Combined marker table<br/>ordered by --markers_rank_by"]
    cosg --> combine
    combine --> key{"--markers_key"}
    presto -.-> key
    cosg -.-> key
    key --> enrich["Gene set enrichment<br/>g:Profiler (internet)"]
    key --> export["Marker gene JSON"]
    presto --> merge["Add the results to the input object"]
    cosg --> merge
    combine --> merge
    enrich --> merge
    liana --> merge
    merge --> output[/"downstream.h5ad"/]
    export --> json[/"downstream_markers.json.gz"/]
    output --> report[/"Downstream report<br/>Quarto"/]

    classDef optional stroke-dasharray: 5 5
    class presto,cosg optional
```

presto and COSG run as chosen with `--markers_method` (both by default) and side by side with
LIANA+. The enrichment, the JSON and the report's marker tables read the marker table named by
`--markers_key`: the combined table by default, or one method's own table.

### Marker genes

Each method writes its own table to `uns`, and a combined table is built from them once:

- `uns["rank_genes_groups_presto"]`: presto (a Wilcoxon AUC test, one group against the rest):
  AUC, p-values (Benjamini–Hochberg), log2 fold change, and the fraction of cells expressing each
  gene in and outside the group.
- `uns["rank_genes_groups_cosg"]`: COSG scores, log2 fold change and the same fractions.
- `uns["rank_genes_groups"]`: the combined table, presto's statistics plus the COSG scores (with
  one method: that method's table), ordered by `--markers_rank_by`. Its `params` record the
  methods and the ordering.

All three use scanpy's `rank_genes_groups` layout, so e.g.
`sc.get.rank_genes_groups_df(adata, group="3", key="rank_genes_groups_cosg")` reads them.

The marker gene JSON (`[<project_name>_]downstream_markers.json.gz`) lists the top genes of
each group that pass the `--markers_*` thresholds, with their statistics. Its set ids are
`genes<sep>cluster<sep><group>` (`<sep>` is `--markers_sep`).

| Parameter                  | Default             | Description                                                                                                                                |
| -------------------------- | ------------------- | ------------------------------------------------------------------------------------------------------------------------------------------ |
| `--selected_clustering`    | `leiden`            | `obs` column with the groups of the marker genes, LIANA+ and the report (e.g. `leiden_1.0`, or a cell type column)                         |
| `--markers_method`         | `presto,cosg`       | Methods to run, comma-separated                                                                                                            |
| `--markers_rank_by`        | unset               | Order of the combined table: `auc` or `cosg`; unset: `auc` if presto runs, else `cosg`                                                     |
| `--markers_key`            | `rank_genes_groups` | Table the enrichment, the JSON and the report read: `rank_genes_groups` (combined), `rank_genes_groups_presto` or `rank_genes_groups_cosg` |
| `--markers_cosg_mu`        | `1.0`               | COSG's `mu` (penalty on expression in other groups)                                                                                        |
| `--markers_n_top`          | `100`               | Largest number of genes per group in the JSON                                                                                              |
| `--markers_min_auc`        | `0.7`               | Minimum AUC of a gene in the JSON (only with presto)                                                                                       |
| `--markers_pct_nz`         | `0.1`               | Minimum fraction of the group's cells expressing a gene in the JSON                                                                        |
| `--markers_min_logfc`      | `0.0`               | Minimum log2 fold change of a gene in the JSON                                                                                             |
| `--markers_min_cosg_score` | unset               | Minimum COSG score of a gene in the JSON (only with COSG)                                                                                  |
| `--markers_sep`            | `--`                | Separator in the JSON's set ids                                                                                                            |

`--markers_key rank_genes_groups_presto` needs presto in `--markers_method` (and `_cosg` needs
COSG); `--markers_rank_by auc` needs presto, `cosg` and `--markers_min_cosg_score` need COSG, and
`--markers_min_cosg_score` also needs a `--markers_key` table with COSG scores (not
`rank_genes_groups_presto`). A combination that cannot run stops the run at the start.

### Gene set enrichment

For each group, the genes of the `--markers_key` table that pass the thresholds below (and, with
presto's p-values, an adjusted p-value below 0.05) are queried with
[g:Profiler](https://biit.cs.ut.ee/gprofiler/). The results go to `uns["enrich_gprofiler"]`
(`params`, and one table per group). **This step needs internet access.** When g:Profiler cannot
be reached, the run still finishes: each affected group gets a table with a note, and the report
shows it.

| Parameter                         | Default | Description                                                     |
| --------------------------------- | ------- | --------------------------------------------------------------- |
| `--species`                       | `human` | `human` or `mouse`; also used by LIANA+                         |
| `--enrich_min_in_group_fraction`  | `0.25`  | Minimum fraction of the group's cells expressing a queried gene |
| `--enrich_min_fold_change`        | `1.0`   | Minimum log2 fold change of a queried gene                      |
| `--enrich_max_out_group_fraction` | `0.5`   | Maximum fraction of the other groups' cells expressing the gene |

### Cell–cell communication

[LIANA+](https://liana-py.readthedocs.io/) scores ligand–receptor pairs between the groups with
its rank aggregate of several methods, using LIANA's consensus resource (shipped with LIANA, no
download). The result is `uns["liana_res"]`. When no ligand–receptor pair is found (e.g. gene
symbols that don't match the resource), `liana_res` is empty, the run warns and the report says
so.

The resource is human. For `--species mouse`, `--ortholog_hcop_directory` must point to a
directory holding `human_mouse_hcop_fifteen_column.txt.gz` from
[HCOP](https://www.genenames.org/download/hcop/tsv/); the resource is translated with the
orthologs that have at least 3 supporting sources. With `--species human` the directory is not used (a warning).

### Report

`report/[<project_name>_]downstream_report.html` shows the cells per sample, the CellTypist and
scANVI predictions, the clusters (with their overlap with the predicted labels), the
`--umap_color_by` columns, the marker genes (dot plot and searchable tables), the enrichment and
the LIANA+ interactions. It takes the report parameters of `qc_clustering`
([Report and MultiQC](#report-and-multiqc)) except the MultiQC ones, plus
`--report_table_row_limit` (default `250`, rows per table). In `downstream`, `--umap_for_plots`
(unset: `X_umap`) and `--umap_color_by_embeddings` (unset: every `X_umap_*` in the object) are
checked against the input object by the first step.

### Changes from the UKDRI/scdownstream fork

- `--base_adata` → `--input`.
- presto and COSG each keep their own table (`rank_genes_groups_presto`,
  `rank_genes_groups_cosg`); the combined table the fork wrote to `rank_genes_groups` is built
  from them, with the same content and order. `--markers_uns_key` is replaced by
  `--markers_key`, which also chooses the table the enrichment reads (the fork: always
  `rank_genes_groups`).
- The enrichment results are `uns["enrich_gprofiler"]` (the fork:
  `uns["rank_genes_groups"]["enrich"]`). A failed g:Profiler query is reported as such; any
  other error stops the run (the fork turned every error into an empty table).
- The input is checked first. A clustering column with fewer than 2 groups stops the run (the
  fork finished without writing results). LIANA+ without any interaction writes an empty result
  with a warning (the fork wrote nothing).
- The steps run in parallel and the object is written once (the fork rewrote it after every
  step). LIANA+'s `.pkl` file is no longer written.
- `--skip_liana` and `--skip_rankgenesgroups` are gone (they had no effect).
- An `--input` that is the stage's own result in the same outdir stops the run (the fork
  overwrote it).
- The report shows the published object, follows the UMAPs in the object, has separate
  CellTypist and scANVI sections, and cites the tools the run used.
- The stage collects the software versions of every process
  (`pipeline_info/downstream_software_mqc_versions.yml`) and sends the completion email.

## Stage `differential_genes`

`--stage differential_genes` tests contrasts between conditions within each group (cluster or cell
type) on pseudobulk profiles: the counts of each sample's cells in a group are summed, and DESeq2
(PyDESeq2) compares the samples of two levels of a variable. It starts from the result of
`downstream` (any object with `layers["counts"]` and the columns named below works):

```bash
nextflow run ukdri/sc-analysis-nf -profile docker --stage differential_genes \
    --input results_downstream/downstream.h5ad \
    --diffgenes_contrasts contrasts.tsv \
    --diffgenes_group_col cell_type --diffgenes_sample_col sample \
    --outdir results_differential_genes
```

### Workflow overview

```mermaid
flowchart TD
    input[/"downstream.h5ad"/] --> check["Input check<br/>counts layer, group, sample and contrast columns,<br/>contrast levels"]
    contrasts[/"contrasts.tsv"/] --> check
    check --> pseudobulk["Pseudobulk<br/>decoupler: counts summed per sample × group<br/>× contrast variables"]
    pseudobulk --> filter["Filter profiles<br/>--diffgenes_min_counts, --diffgenes_min_cells"]
    filter --> split["One object per group"]
    split --> deseq["DESeq2 per group × contrast<br/>PyDESeq2 Wald test"]
    deseq --> skipped["Fits that cannot run:<br/>skipped with a reason"]
    deseq --> tsv[/"DE tables per group × contrast"/]
    tsv --> json[/"differential_genes_markers.json.gz"/]
    tsv --> report[/"Differential genes report<br/>Quarto"/]
    skipped --> report

    classDef optional stroke-dasharray: 5 5
    class skipped optional
```

### Contrasts file

`--diffgenes_contrasts` is a tab-separated file with a header row and one contrast per row. The
columns are read by name:

| Column                   | Required | Description                                                                                |
| ------------------------ | -------- | ------------------------------------------------------------------------------------------ |
| `id`                     | yes      | Unique name of the contrast, used in file names and set ids                                |
| `variable`               | yes      | `obs` column with the condition                                                            |
| `reference`              | yes      | Level of `variable` compared against (the denominator of the fold change)                  |
| `target`                 | yes      | Level of `variable` tested (log2 fold change > 0: higher in `target`)                      |
| `blocking`               | no       | `obs` columns added to the design, comma-separated (`~ variable + blocking…`)              |
| `exclude_samples_col`    | no       | Sample-level `obs` column; samples whose value is in `exclude_samples_values` are left out |
| `exclude_samples_values` | no       | Comma-separated values of `exclude_samples_col`; set both columns or neither               |

```tsv
id	variable	reference	target	blocking	exclude_samples_col	exclude_samples_values
treated_vs_control	condition	control	treated
treated_vs_control_batch	condition	control	treated	batch
treated_vs_control_qc_pass	condition	control	treated		qc_flag	fail
```

Every contrast is tested in every group of `--diffgenes_group_col`. Samples with other levels of
`variable` stay in the fit (they help estimate the dispersions) but are not compared.

A numeric blocking column (e.g. an integer `batch`) enters the design as a continuous covariate;
the run warns. To treat it as a factor, store it as text (e.g. `batch_1`, `batch_2`). Text,
categorical and boolean blocking columns are factors. Profiles with a missing value in `variable`
are left out of that contrast.

Levels are compared as text with the values of `variable`, so `0`/`1` or `True`/`False` work as
written. Contrast ids may contain letters, digits and `. _ + : ~ / -`.

The variable and the blocking columns must have one value per sample within each group: a column
that varies within a sample (e.g. a cell-level annotation) would split the sample into several
profiles that DESeq2 would treat as independent replicates, so the run stops.

### What stops the run, and what is skipped

These stop the run before any fit, with a message naming the problem:

- a missing `--diffgenes_contrasts`, `--diffgenes_group_col` or `--diffgenes_sample_col`, or the
  same column for both;
- a duplicate contrast `id`, an `id` containing `--markers_sep`, `target` equal to `reference`,
  or only one of the two exclude columns;
- no `layers["counts"]`, cells without a sample value, a missing column, a `target` or `reference` that is not a level of
  `variable` anywhere in the object, an exclude column that varies within a sample, or a variable
  or blocking column that varies within a sample × group;
- a separator (`--diffgenes_group_sep`, `--diffgenes_contrast_sep`) inside a file-safe group value
  or contrast id, or two contrast ids that give the same file-safe name (e.g. `a-b` and `a_b`);
- (at the pseudobulk step) a value of the group, variable or blocking columns, or a sample id,
  that makes two pseudobulk labels or profile names equal, joined with `--diffgenes_group_sep` or
  with the `_` decoupler uses internally (e.g. samples `ctrl` and `ctrl_1` with groups `1_Oligo`
  and `Oligo`).

A group × contrast that cannot be fitted is **skipped**, with a warning and the reason in the
report:

- fewer than `--diffgenes_min_samples` samples on either side (after the profile filter and the
  exclusion), e.g. a cell type found only in control samples;
- a missing value in a blocking column;
- a design that cannot be fitted: a blocking variable confounded with the contrast or with
  another blocking variable, or constant in that group;
- no residual degrees of freedom (no more samples than design columns, e.g. 2 against 2 samples
  with a 3-level blocking variable).

If no group × contrast can be fitted at all, the run stops and lists the reasons.

Counts that are not whole numbers (e.g. decontX-corrected counts) are summed and then rounded for
DESeq2, with a warning.

### Parameters

| Parameter                            | Default | Description                                                                              |
| ------------------------------------ | ------- | ---------------------------------------------------------------------------------------- |
| `--diffgenes_contrasts`              | —       | Contrasts file (required)                                                                |
| `--diffgenes_group_col`              | —       | `obs` column with the groups (clusters or cell types) to test within (required)          |
| `--diffgenes_sample_col`             | —       | `obs` column with the biological sample (required)                                       |
| `--diffgenes_min_counts`             | `1000`  | Minimum counts of a pseudobulk profile                                                   |
| `--diffgenes_min_cells`              | `10`    | Minimum cells of a pseudobulk profile                                                    |
| `--diffgenes_min_samples`            | `2`     | Minimum samples on each side of a contrast                                               |
| `--diffgenes_markers_n_top`          | `100`   | Genes per set in the marker gene JSON                                                    |
| `--diffgenes_markers_thr_adj_pvalue` | `0.05`  | Largest adjusted p-value of a gene in the JSON                                           |
| `--diffgenes_markers_min_logfc`      | `0`     | Smallest absolute log2 fold change of a gene in the JSON                                 |
| `--diffgenes_report_padj`            | `0.05`  | Largest adjusted p-value of a significant gene in the report                             |
| `--diffgenes_report_min_logfc`       | `1.0`   | Smallest absolute log2 fold change of a significant gene in the report                   |
| `--diffgenes_group_sep`              | `___`   | Separator before the group in the result file names, and in the pseudobulk profile names |
| `--diffgenes_contrast_sep`           | `---`   | Separator before the contrast in the result file names                                   |
| `--markers_sep`                      | `--`    | Separator in the JSON's set ids (`genes<sep><contrast><sep><group><sep><up\|down>`)      |
| `--report_table_row_limit`           | `250`   | Rows per table in the report                                                             |

The result tables are named `<name><group_sep><group><contrast_sep><contrast>.tsv`, with the group
value and contrast id made file-safe (characters other than letters, digits and `_` become `_`,
and runs of `_` become one, e.g. `B - naive` → `B_naive`),
e.g. `differential_genes___T_cell---treated_vs_control.tsv`. Change a separator if a group value or
contrast id contains it. `--diffgenes_group_sep` also joins the sample and the values of the group,
variable and blocking columns into the pseudobulk profile names
(`<sample><group_sep><group><group_sep><variable>…`).

The log2 fold changes are DESeq2's maximum-likelihood estimates (not shrunken), as in the fork.

### Report

`report/[<project_name>_]differential_genes_report.html` lists the contrasts, the number of
significant genes per group and contrast (by the `--diffgenes_report_*` rule, which it states),
the skipped fits with their reasons, a summary of the pseudobulk profiles, and per group a volcano
plot and searchable tables of the genes up and down in each contrast.

### Changes from the UKDRI/scdownstream fork

- `--base_adata` → `--input`; `--diffgenes_group_col` and `--diffgenes_sample_col` are required.
- The input and the contrasts are checked first; the contrasts file is read by column name, and
  contrast ids must be unique.
- A group × contrast that cannot be fitted is skipped with a reason that the report shows (the fork
  skipped too few samples silently and stopped the whole run on a confounded design); if nothing
  can be fitted, the run stops (the fork finished without a report).
- A numeric blocking column is a continuous covariate, with a warning (the fork failed on it).
  Non-integer counts are rounded with a warning (the fork failed on them).
- The report's significance rule is set with `--diffgenes_report_padj` and
  `--diffgenes_report_min_logfc` (the fork: fixed at 0.05 and 1). It shows the skipped fits.
- The report and the marker gene JSON use the original group values (e.g. `T cell`, the fork:
  `T_cell`); the result files keep file-safe names.
- The marker gene JSON is `[<project_name>_]differential_genes_markers.json.gz` (the fork:
  `<name or scdownstream>_differential_genes.json.gz`); the result tables are
  `<name>___<group>---<contrast>.tsv` (the fork: `<name>_<group>_<contrast>.tsv`, ambiguous).
- Numeric and boolean contrast levels are accepted (the fork refused them); a variable or blocking
  column that varies within a sample stops the run (the fork split the samples silently).
- The pseudobulk profile names are joined with `--diffgenes_group_sep`, and names that clash stop
  the run (the fork: `___` fixed, and a clash merged profiles or failed with an unclear error).
- The genes in the result tables keep the order of the input object (the fork: decoupler's
  shuffled order); the values are the same. The pseudobulk step leaves `X` on disk (backed mode).
- The stage collects the software versions of every process
  (`pipeline_info/differential_genes_software_mqc_versions.yml`) and sends the completion email.

## Stage `train_models`

`--stage train_models` trains cell type annotation models on an annotated reference h5ad: a
CellTypist model and an scVI → scANVI model. It holds out a test set to evaluate each method,
then refits the final models on all cells. The models are used by `qc_clustering`
(`--celltypist_model`, `--scanvi_model`, and `--scvi_model` for reference mapping) and by
[`--stage annotate`](#stage-annotate).

```bash
nextflow run ukdri/sc-analysis-nf -profile docker --stage train_models \
    --input reference.h5ad --train_label_col cell_type \
    --train_model_name my_reference --outdir results_train_models
```

### Workflow overview

```mermaid
flowchart TD
    input[/"annotated reference h5ad"/] --> split["Prepare and split<br/>counts, labels, batch, symbols;<br/>drop small labels, test set per label or group"]
    split --> ct_eval["CellTypist on the training split"]
    split --> sc_eval["HVGs per batch → scVI → scANVI<br/>on the training split"]
    ct_eval --> ct_test["Predict the test cells"]
    sc_eval --> sc_test["Map the test cells"]
    ct_test --> evaluate["Evaluation per method<br/>accuracy, F1, confusion matrix"]
    sc_test --> evaluate
    split --> ct_final["CellTypist on all cells"]
    split --> sc_final["HVGs per batch → scVI → scANVI<br/>on all cells"]
    ct_final --> pkl[/"celltypist/&lt;name&gt;.pkl"/]
    sc_final --> pt[/"scvi/&lt;name&gt;/model.pt,<br/>scanvi/&lt;name&gt;/model.pt"/]
    sc_final --> reference[/"&lt;name&gt;_reference.h5ad"/]
    evaluate --> report[/"Training report<br/>Quarto"/]
    split --> report

    classDef optional stroke-dasharray: 5 5
    class ct_eval,sc_eval,ct_test,sc_test,evaluate,ct_final,sc_final optional
```

The evaluation steps run with `--train_evaluate true` (default); the steps on all cells run
unless `--train_final_on_all false` keeps the models of the training split. `--train_methods`
chooses the CellTypist and/or the scANVI branch.

### The reference

- **Labels**: `--train_label_col`. Cells with `--train_unknown_label` (default `unknown`), an
  empty or a missing label are unlabelled: scANVI uses them, CellTypist doesn't, and they are
  never tested. Labels with fewer than `--train_min_cells_per_label` cells are dropped from
  training and evaluation; at least 2 labels must remain.
- **Counts**: raw counts. Unset `--train_counts_layer` takes `layers["counts"]` when the
  reference has it (as every h5ad this pipeline writes), otherwise `X`; `X` or a layer name forces
  one. Negative or non-integer counts give a warning.
- **Batches**: `--train_batch_col` (default `batch`), used for the HVG selection and by scVI and
  scANVI; without that column all cells are one batch.
- **Gene names**: the var index, or the var column `--train_symbol_col`. Use the same gene
  names as the data you will annotate.

### Evaluation and final models

With `--train_evaluate true`, `--train_test_fraction` of each label's cells (default 0.25) are
held out, or, with `--train_test_split_by` (e.g. the donor), whole groups. Each method is trained
on the rest, predicts the test cells, and is scored against their labels (accuracy, balanced
accuracy, macro and weighted F1, per-label precision, recall and F1, confusion matrix). The final
models are then trained on all cells (`--train_final_on_all true`). With
`--train_final_on_all false` the models of the training split are kept as the final models
instead; without evaluation, the final models are always trained on all cells.
`--train_max_cells_per_label` caps the training cells per label for large references; the test
set is never capped.

### Parameters

| Parameter                              | Default             | Description                                                             |
| -------------------------------------- | ------------------- | ----------------------------------------------------------------------- |
| `--train_label_col`                    | (required)          | `obs` column with the cell type labels                                  |
| `--train_model_name`                   | `reference`         | Name of the models and of their prediction columns                      |
| `--train_methods`                      | `celltypist,scanvi` | Models to train, comma-separated                                        |
| `--train_unknown_label`                | `unknown`           | Label of unlabelled cells                                               |
| `--train_batch_col`                    | `batch`             | `obs` column with the batches                                           |
| `--train_counts_layer`                 | unset               | Layer with the raw counts, or `X`; unset: `counts` if present, else `X` |
| `--train_symbol_col`                   | `index`             | `var` column with the gene names, or `index`                            |
| `--train_min_cells_per_label`          | `50`                | Labels with fewer cells are dropped                                     |
| `--train_max_cells_per_label`          | unset               | At most this many training cells per label                              |
| `--train_evaluate`                     | `true`              | Hold out a test set and evaluate each method                            |
| `--train_test_fraction`                | `0.25`              | Share of each label's cells held out                                    |
| `--train_test_split_by`                | unset               | `obs` column whose groups are held out as a whole                       |
| `--train_final_on_all`                 | `true`              | Refit the final models on all cells after the evaluation                |
| `--train_hvgs`                         | `5000`              | HVGs for the scVI/scANVI model, selected per batch on the counts        |
| `--train_hvg_flavor`                   | `seurat_v3`         | `seurat_v3` or `pearson_residuals`                                      |
| `--train_hvg_span`                     | `0.3`               | Loess span of `seurat_v3`                                               |
| `--train_celltypist_feature_selection` | `true`              | CellTypist's two-pass feature selection                                 |
| `--train_celltypist_use_sgd`           | `false`             | Train CellTypist with stochastic gradient descent (large references)    |
| `--train_celltypist_mini_batch`        | `false`             | Mini-batch SGD; needs `--train_celltypist_use_sgd`                      |
| `--train_celltypist_batch_size`        | `1000`              | Cells per mini-batch                                                    |

The scVI architecture and training parameters (`--scvi_n_latent`, `--scvi_max_epochs`, the
covariates, …; see [Integration](#integration)) apply to the scVI and scANVI models, and
`--scvi_query_max_epochs` to mapping the test cells.

### Using the models

```bash
# qc_clustering or --stage annotate: annotate the cells
--celltypist_model results_train_models/models/celltypist/my_reference.pkl \
--scanvi_model results_train_models/models/scanvi/my_reference/model.pt
# qc_clustering: map the cells onto the reference's scVI model
--integration_methods scvi --scvi_model results_train_models/models/scvi/my_reference/model.pt
```

The predictions are written to `celltypist:my_reference` and `scanvi:my_reference` (with `:conf`).
A query must have the obs columns of the scVI covariates the model was trained with.

### Changes from the UKDRI/scdownstream fork

- `--train_adata` is `--input`, `--train_name` is `--train_model_name`.
- Unset `--train_counts_layer` takes `layers["counts"]` when present (the fork: always `X`, which
  for this pipeline's outputs holds log values).
- The reference h5ad has all genes of the prepared reference with the scANVI latent space and
  predictions (the fork: the HVG subset scANVI was trained on).
- The report is `report/<name>_train_models_report.html` (the fork: `<name>_training_report.html`)
  and shows only the models that were trained, with this pipeline's parameter names.
- The split, the label counts, the CellTypist model and the evaluation tables are identical to the
  fork's for the same input and settings.

## Stage `annotate`

`--stage annotate` adds cell type predictions from pre-trained models to an object that is already
processed, e.g. a `qc_clustering.h5ad` or a `downstream.h5ad`, without running QC, integration and
clustering again. The models are the same as in `qc_clustering`:

- CellTypist: built-in model names and/or local `.pkl` files in `--celltypist_model`;
- scANVI: a `model.pt` in `--scanvi_model`, e.g. `models/scanvi/<name>/model.pt` from
  [`--stage train_models`](#stage-train_models).

Give at least one of them; a method runs only when its model is given.

```bash
nextflow run ukdri/sc-analysis-nf -profile docker --stage annotate \
    --input results_qc/qc_clustering.h5ad \
    --celltypist_model Adult_Human_Brain,results_train_models/models/celltypist/my_reference.pkl \
    --scanvi_model results_train_models/models/scanvi/my_reference/model.pt \
    --outdir results_annotate
```

### Workflow overview

```mermaid
flowchart TD
    input[/"processed h5ad"/] --> subset["Subset of cells<br/>--annotate_subset_col / _values"]
    subset --> prep["Working copy<br/>raw counts, batch, gene symbols"]
    prep --> celltypist["CellTypist<br/>built-in and .pkl models"]
    prep --> scanvi["scANVI<br/>map onto the reference model"]
    input --> add["Add the predictions<br/>to the input object"]
    celltypist --> add
    scanvi --> add
    add --> h5ad[/"annotate.h5ad,<br/>predictions TSV"/]
    add --> report[/"Annotation report<br/>Quarto"/]

    classDef optional stroke-dasharray: 5 5
    class subset,celltypist,scanvi optional
```

CellTypist runs with `--celltypist_model`, scANVI with `--scanvi_model`. The working copy holds
only the cells of `--annotate_subset_col` / `--annotate_subset_values` when they are set.

### Input

- **Raw counts** in `layers["counts"]`, as every h5ad of this pipeline has them; without that
  layer, `X` is taken as the counts, with a warning. The stage does not check that these are raw
  counts: normalised or log values give wrong predictions without an error. Non-integer counts
  (e.g. after decontX) are fine. Negative or non-finite values and cells without counts stop the
  run.
- **Each tool works from the raw counts**: CellTypist normalises them to 10,000 counts per cell and
  log-transforms them, scANVI maps the counts. The object's `X`, other layers and embeddings are
  not used and not changed.
- **Gene names** must be the kind the models were trained on, usually gene symbols; if they are in
  a `var` column, give it with `--annotate_symbol_col`. scANVI stops when fewer than half of the
  model's genes are found.
- **Batches for scANVI**: the cells are mapped onto the model as new batches, from
  `--annotate_batch_col` (default `batch`, one value per sample in this pipeline's outputs).
  Without that column, all cells are one batch, with a warning. Only the working copy is changed.
- **Covariates**: a model trained with scVI covariates needs the same `obs` columns.
- **Labels** in the model's label column (`label`) are hidden during the mapping and kept as
  `label_input`, as in `qc_clustering`.

### Annotating only some cells

`--annotate_subset_col` and `--annotate_subset_values` (comma-separated, set together) restrict the
stage to the cells whose column has one of the values, e.g. `leiden` and `3,7`, or a stage 1
prediction such as `celltypist:Adult_Human_Brain` and `Microglia` with a model for one cell
population.

- **The output holds only the selected cells.** Categories without cells are removed (e.g. empty
  Leiden clusters). The UMAPs and clusterings are those of the full object; they are not
  recomputed.
- Values that contain a comma, `"` or `\` cannot be selected. Numbers work as they are (`3,7`,
  also unquoted in a params file); in a params file, quote values with leading zeros or trailing
  decimal zeros (`"007"`, `"1.10"`), which YAML would otherwise read as `7` and `1.1`.

### Parameters

| Parameter                      | Default | Description                                                             |
| ------------------------------ | ------- | ----------------------------------------------------------------------- |
| `--input`                      | —       | Processed h5ad with raw counts in `layers["counts"]`, or in `X`         |
| `--celltypist_model`           | —       | CellTypist model names and/or `.pkl` files, comma-separated             |
| `--scanvi_model`               | —       | scANVI `model.pt`; the columns are named after its folder               |
| `--scvi_query_max_epochs`      | `100`   | Epochs of the scANVI mapping                                            |
| `--annotate_batch_col`         | `batch` | `obs` column with the batches for scANVI; one batch if missing          |
| `--annotate_symbol_col`        | `index` | `var` column with the gene symbols, or `index`                          |
| `--annotate_subset_col`        | —       | `obs` column to select the cells by                                     |
| `--annotate_subset_values`     | —       | Comma-separated values of that column whose cells are annotated         |
| `--umap_for_plots`             | unset   | UMAP of the report; unset: `X_umap`, else `X_umap_scvi` or `X_umap_pca` |
| `--report_max_celltype_labels` | `50`    | Labels shown in the report's tables and UMAPs; the rest are `other`     |

A given `--umap_for_plots` that the input does not have stops the run at its first step, and so
does a missing `--annotate_symbol_col` or `--annotate_subset_col` column. `--input` must not be
the file the run writes (`<outdir>/[<project_name>_]annotate.h5ad`); to annotate a result again,
use another `--outdir` or `--project_name`.

### Output

`[<project_name>_]annotate.h5ad` is the input object with, per model, the columns
`celltypist:<model>` / `scanvi:<model>` and their confidence `:conf`, and the scANVI latent space
`obsm["X_scanvi_<model>"]`. `<model>` is the CellTypist model name (the `.pkl` file name without
the extension) or the name of the folder holding the scANVI `model.pt`. Annotating again with a
model of the same name replaces its columns; other columns stay. The predictions are also in
`annotate/[<project_name>_]annotate_predictions.tsv`, and the report is
`report/[<project_name>_]annotate_report.html` (see [output](output.md#stage-annotate)).

The annotated object is a valid `--input` for `--stage downstream`; to group by a prediction, use
e.g. `--selected_clustering scanvi:my_reference`.

### Changes from the UKDRI/scdownstream fork

- `--base_adata` is `--input`; the output is `[<project_name>_]annotate.h5ad` (the fork:
  `<name>_annotate.h5ad` with the `scdownstream` default).
- A `--umap_for_plots` that the input does not have stops the run at its first step (the fork:
  the report used another UMAP); unset, the report uses `X_umap` first.
- With scANVI and a `label` column in the input, `label_input` (the input's own labels) is also
  added to the object and the predictions table, as `qc_clustering` does.
- `--annotate_subset_values` takes numbers as they are, also on the command line (the fork's
  validation rejected `--annotate_subset_values 3`).
- An `--input` that is the stage's own result in the same outdir stops the run (the fork
  overwrote it); so do model file or folder names with characters other than letters, digits,
  `_`, `.` and `-`.
- The report lists no software versions; they are in
  `pipeline_info/annotate_software_mqc_versions.yml`.

## Profiles

Choose how software is provided with `-profile`:

- `docker`, `singularity`, `apptainer`: run every step in its pinned container (images are
  `linux/amd64`);
- `conda`: build conda environments from each module's `environment.yml`;
- `gpu`: request a GPU for the steps that can use one (scVI / scANVI), and pass it into their
  containers (a CUDA 12 image; without the profile they use a CPU image);
- `test`: a minimal test configuration (combine it with a software profile, e.g.
  `-profile test,docker`);
- `debug`: keep the work files and print extra information.

Several profiles are combined with commas.

## Resources

Every process has a resource label (`process_single`, `process_low`, `process_medium`,
`process_high`, …) with defaults in `conf/base.config`. A task that fails with an exit code
that usually means it ran out of resources (104, 130–145, 175–177) is retried once with more
resources. Use `--memory_scale` to scale all memory requests, or a custom config (`-c`) with
`process { withName: … }` selectors to change single processes.

## Running in the background

Nextflow keeps running only while the launching terminal is open. Use `-bg`, `screen` / `tmux`, or
submit the Nextflow head job to your cluster's scheduler. Nextflow's Java process can need a lot of
memory; limit it with, for example, `export NXF_OPTS='-Xms1g -Xmx4g'`.
