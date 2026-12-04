# ukdri/sc-analysis-nf: Usage

> [!WARNING]
> This is a development version. `--stage qc_clustering` runs loading and per-sample quality
> control and stops there: integration and clustering are not ported yet. The other stages stop
> with `Stage '<stage>' is not yet ported` (exit code 1). The stage sections below are filled in
> as the stages are ported.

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
| `counts_layer`                  | no       | Layer with the raw counts that decontX corrects (default `X`)                                                                    |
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

## Profiles

Choose how software is provided with `-profile`:

- `docker`, `singularity`, `apptainer`: run every step in its pinned container (images are
  `linux/amd64`);
- `conda`: build conda environments from each module's `environment.yml`;
- `gpu`: request a GPU for the steps that can use one (scVI / scANVI), and pass it into their
  containers;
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
