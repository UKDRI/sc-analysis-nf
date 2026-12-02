# ukdri/sc-analysis-nf: Usage

> [!WARNING]
> This version is the pipeline skeleton. Parameter handling, validation and help work, but every
> stage stops with `Stage '<stage>' is not yet ported` (exit code 1). The stage sections below are
> filled in as the stages are ported.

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

Stage-specific parameters are added here as the stages are ported.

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
