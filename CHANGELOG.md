# ukdri/sc-analysis-nf: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [unreleased]

Initial development of ukdri/sc-analysis-nf, a port of the UK DRI fork of nf-core/scdownstream
(`UKDRI/scdownstream`, `dev_ukdri` @ `794a37e`), created with the nf-core template (nf-core tools
4.2.2). `DESIGN.md` describes the port.

### `Added`

- Pipeline skeleton: one `main.nf` with stage selection (`--stage qc_clustering`, `downstream`,
  `differential_genes`, `train_models`, `annotate`); stages that are not ported yet stop with an
  error.
- Per-stage parameters: each stage validates only its own parameters (per-stage schemas generated
  from `nextflow_schema.json` and `assets/param_stages.yml` by `scripts/sync_params.py`), and a
  parameter of another stage stops the run. Typed parameters (Nextflow `params {}` block).
- `--help` per stage and `--help <parameter>`; help and version write no files.
- Completion summary by email and webhook (`--hook_url`, hidden from the parameter summary) and
  `pipeline_info/params.json`: wired, and run once a stage is ported.
- Checks: `scripts/check_nextflow.sh` (Nextflow lint plus checks for deprecated and discouraged
  constructs), `scripts/sync_params.py --check`, nf-test tests, CI on GitHub Actions.

### `Changed`

Compared with the fork (details in `DESIGN.md` §5.3):

- `--base_adata` / `--train_adata` → `--input`.
- One parameter file per stage: parameters of other stages are no longer silently ignored.

Planned renames, added with the stages that use them: `--name` → `--project_name`, `--train_name` →
`--train_model_name`, `--multiqc_title` → a title derived from `--project_name`.

- Requires Nextflow ≥ 26.10.0 (strict syntax) and nf-schema 3.1.0.

### `Dependencies`

| Dependency | Version   |
| ---------- | --------- |
| Nextflow   | ≥ 26.10.0 |
| nf-schema  | 3.1.0     |
