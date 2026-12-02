# Parameter and publishing spike: findings

Branch `feature/params-spike` (DESIGN §11 step 1). It is a throwaway branch: pushed for the
record, **never merged**. Its findings update `DESIGN.md` §5 / §8 on `feature/scaffold`, with the
maintainer's approval. The code (modules, utils copies, `sync_params.py`, `check_nextflow.sh`)
may be reused there.

Tested on 2026-12-02 with Nextflow 26.10.3, nf-core tools 4.1.0, nf-test 0.9.5 and nf-schema
3.1.0, on macOS arm64. Docker was not running; real runs used `-profile conda`.

## What was built

A minimal two-stage pipeline:
- `qc_clustering`: samplesheet → `SPIKE_ECHO` with per-sample overrides → MultiQC;
- `downstream`: h5ad → `SPIKE_ECHO`;
- `annotate`: stops with "not yet ported".

It contains:
- **The parameter mechanism of DESIGN §5.1:**
  - `nextflow_schema.json` (union) plus `assets/param_stages.yml`;
  - `scripts/sync_params.py --write/--check`, which generates the per-stage schemas,
    `param_stages.json`, `conf/stage_params.config` and the typed `params {}` block;
  - rejection of other stages' parameters via `workflow.session.cliParams`.
- **Publishing:** workflow outputs (`output {}` block), the versions collation
  (`CUSTOM_COLLATEVERSIONS`), the params dump (`CUSTOM_WRITEFILE`), and the `subscribe`-based
  completion email.
- **Utils and checks:** local copies of the nf-core utils subworkflows, and
  `scripts/check_nextflow.sh`.
- **Tests:** module tests for all four modules (real and stub), and pipeline and parameter tests.

Checks: `check_nextflow.sh` gives 0 errors, 0 warnings and no grep hits; `sync_params.py --check`
passes; nf-test runs 20 tests, all passing.

## Answers

1. **`--stage` from a `-params-file` selects the per-stage schema: yes.** It also works from a
   profile. nf-test passes `params {}` as a params file, so every pipeline test exercises this.
2. **Precedence: CLI > `-params-file` > config default, as expected.**
3. **Numbers.**
   - Typed number params are `Float` (single precision: `1234567.891` → `1234567.9`; small
     values render as `1.0E-5`).
   - `Double` / `BigDecimal` cannot be declared. Use `String` where precision matters.
   - An integer-literal config default (`25`) becomes `25.0`, which works.
   - **Schema number defaults need a decimal point** (`25.0`, `1.0`). Otherwise nf-schema's
     summary lists them as "differ from defaults". `sync_params.py --check` enforces this.
   - `--memory_scale 1.5` works (9 GB instead of 6 GB in a closure).
   - Outside closures, a CLI value takes the type of its config default. Only a null default
     leaves a String, and `-params-file` values keep their YAML type, so explicit coercion
     there stays right.
4. **Help.**
   - `help` must be **`String?` with config default `null`**. `Boolean` breaks
     `--help <param>`, and a `false` default breaks plain runs.
   - Per-stage `--help` lists only that stage's groups.
   - `--help <param>` of another stage fails: "does not exist in JSON schema".
5. **`nf-core pipelines lint` (tools 4.1.0)** works with a params block, an `output {}` block and
   no installed nf-core components, after these ignores / fixes in `.nf-core.yml`:
   - `nextflow_config: [params.name]`: nf-core forbids `params.name`. Rename `--name`, or keep
     the ignore;
   - `nextflow_config: [custom_config]`: no institutional configs;
   - `nf_test_content` for the parameter tests and `tests/nextflow.config`;
   - `files_exist` for `conf/test_full.config` and `tests/default.nf.test`;
   - `files_unchanged` for the email / sendmail templates;
   - the CI Nextflow version and the README badge, fixed rather than ignored.

   Result: 191 passed, 0 failed. Without `modules.json`, lint recreates it, so **commit an empty
   `modules.json`**. The params block and the output block lint clean.
6. **Workflow outputs with nf-test snapshots work.**
   - `getAllFilesFromDir` and `removeNextflowVersion` give stable snapshots.
   - MultiQC (real and stub) and the collated `pipeline_info/<stage>_software_mqc_versions.yml`
     are published.
   - The completion email:
     - attaches the report on success;
     - with `--email_on_fail` and an upstream failure, it is sent without an attachment and
       nothing hangs;
     - stages without MultiQC have no report and no warning.
7. **`nextflow lint -format -harshil-alignment` is not usable as a CI format check.**
   - It rewrites much of the agreed layout: banners, `=` and `emit:` alignment, `path(x)` →
     `path (x)`, catch clauses, config lists.
   - It is not idempotent.
8. **The mechanism works end to end.**
   - A parameter of another stage fails, naming the stage, from the CLI or a params file.
   - Missing and unknown stages fail clearly.
   - Per-stage validation works: input patterns, bounds, samplesheet types.
   - `defaultIgnoreParams` suppresses other stages' defaults.
   - `sync_params.py --check` catches drift, hand edits, integer number defaults and undeclared
     `params.*` uses.

## Changes for DESIGN.md (proposed, for approval on `feature/scaffold`)

1. **nf-schema 3.1.0** (released 2026-11-18, needs Nextflow ≥ 26.04) instead of 2.7.3.
   - It fixes the `showHidden` cast under the v2 parser.
   - API changes: `paramsSummaryMap()` / `paramsSummaryLog()` take no workflow argument, and
     `paramsHelp(parameter: …)`.
2. **§5.1:**
   - `help` is `String?` with default null;
   - number params are `Float`, with schema defaults written with a decimal point;
   - `validation.parametersSchema` and `defaultIgnoreParams` live in the generated
     `conf/stage_params.config` as a map lookup with the union schema as fallback;
   - `--check` uses `nextflow config -o json` (`-flat` is deprecated in 26.10);
   - replace the config-time typing statement with the tested rule (Answer 3);
   - an empty samplesheet cell arrives as `[]`, so `sampleOrGlobal` treats `null`, `''` and `[]`
     as unset.
3. **`assets/param_stages.yml`** gets three new sections:
   - `stages`, which includes not-yet-ported stages;
   - `stage_overrides`, because `input` is a `.csv` with a samplesheet schema in qc_clustering
     and an `.h5ad` elsewhere, and the union schema must not carry `"schema"`;
   - `config_only` with types.
4. **`--name` vs nf-core lint:** `params.name` is forbidden by nf-core's config lint. Either
   rename it (e.g. `--run_name`) or keep the `.nf-core.yml` ignore. **Decision needed.**
5. **§4 / §10:** commit an empty `modules.json`; list the `.nf-core.yml` lint ignores above.
6. **§8:**
   - `check_nextflow.sh` also greps every `nextflow.enable.*`
     (`configProcessNamesValidation` is deprecated, and template 4.1 still sets it);
   - drop the "spike checks whether the formatter becomes a CI check" sentence (Answer 7);
   - nf-test's YAML reader turns an unquoted `1.30` into `1.3`, so the MultiQC heredoc quotes
     versions.
7. **Scaffold notes (nf-core tools 4.1 template):**
   - it targets Nextflow ≥ 25.10.4 with nf-schema 2.5.1 and `defaultBranch = 'master'`;
   - versions go through topic channels and an `eval` tuple;
   - it has per-architecture container configs (`conf/containers_*`) and conda lock files;
   - its `--plaintext_email` never took effect (the exception was created but not thrown), and
     its sendmail logo block produced an empty mail (both fixed in the local copy);
   - `--help` without `--outdir` writes `null/pipeline_info/…` through the trace config, so
     guard it;
   - `-stub` puts `true` into `args`, so every stub run warns about a positional argument.
8. **Stub rule exception:** `CUSTOM_COLLATEVERSIONS`'s stub runs the real template, so stub
   pipeline tests catch a missing `ch_versions.mix(...)` as a missing key. This conflicts with
   DESIGN §8 / `module-developer.md` ("the stub writes the collated file with placeholder
   versions"; "a stub never calls the template"), which need to name the exception. Its merge
   of differing versions of one tool (`"a, b"` plus a warning, where the fork wrote duplicate
   YAML keys) goes into §9.
9. **`--hook_url`** must stay in the common group (DESIGN §2); the 4.1 template dropped
   `imNotification`, and the spike restores it.
10. **Trace guard vs nf-core lint. Decision needed.** `--help` / `--version` without `--outdir`
    used to write `null/pipeline_info/…`. The spike guards the trace, report, timeline and DAG
    blocks with `enabled = params.outdir != null`. nf-core lint wants them `true`, so the spike
    ignores those four checks in `.nf-core.yml`. The alternative is to drop the guard and live with
    `null/` after `--help`.
11. **`--hook_url` is shown in the parameter summary. Decision needed.** The URL therefore ends
    up in the Teams/Slack card, the email and MultiQC, as in the nf-core template.
    `validation.summary.hideParams = ['hook_url']` would hide it everywhere; it is not set in the
    spike.
12. **MultiQC config:** a user `--multiqc_config` is added to the pipeline's default config
    (`--config default --config custom`), as in the fork, not used instead of it.
13. **Template fixes in the local utils copies:**
    - `checkProfileProvided` drops the `true` that Nextflow 26.10.3 puts into `args` under
      `-stub`;
    - `imNotification` comes from the fork's copy (template 4.1 has none), with the doubled
      "vv" version fixed.
14. **Stub runs need Python.** The `CUSTOM_COLLATEVERSIONS` stub runs its Python template, so a
    `-stub` run needs a container or `python3` with PyYAML. The CI selector check (DESIGN §10)
    uses `-profile test,docker -stub`. The MultiQC stub creates `multiqc_plots/` whenever the
    config sets `export_plots: true`; real MultiQC skips it when there is nothing to plot, so
    stub and real snapshots differ there.
15. **Running nf-test in parallel:** use a separate `NFT_WORKDIR` per agent. nf-test still writes
    `.nf-test/`, `.nf-test.log` and `.nf-test-*.nf` into the launch directory; the gates skip
    those files and `.gitignore` covers them.
16. **MultiQC title:** a `multiqc_title` parameter can't reach the module via `ext.*` (parameters
   are process inputs). It needs a generated MultiQC config through `CUSTOM_WRITEFILE`.
   **Decision when porting stage 1.**

## Not tested

- Docker / Singularity (Docker not running; the images are amd64).
- CI workflows (no `.github` in the spike).
- Real email delivery (fake `sendmail`).
- Nextflow versions other than 26.10.3.

## Decisions (maintainer, 2026-12-02)

1. **`--name` → `--project_name`** in every stage: the output prefix `[<project_name>_]<stage>…`,
   report and MultiQC titles, and the marker JSONs' `project_name` (stage name when unset).
   nf-core lint forbids only `params.name`, so no ignore is needed.
2. **`train_models` model name → `--train_model_name`** (default `reference`). It names the
   CellTypist / scANVI models and annotate's `celltypist:<name>` / `scanvi:<name>` columns. It
   replaces DESIGN §5.3's "`--train_name` → `--name`".
3. **MultiQC title = a prefix input plus meta:** a 7th `MULTIQC` input `val(title_prefix)` (e.g.
   "QC and clustering"); the module passes `--title "<title_prefix>: <meta.id>"`, with `meta.id`
   = `--project_name` or the stage name. No `ext.*`, no `params`.
4. **Help / version mode writes nothing:**
   `timeline/report/trace/dag.enabled = !(params.help || params.help_full || params.version)`
   instead of the `outdir != null` guard. The defaults evaluate to `true`, so nf-core lint should
   need no `*.enabled` ignores (to be verified on `feature/scaffold`).
5. **`--hook_url` is hidden from the parameter summary**
   (`validation.summary.hideParams = ['hook_url']`).
6. **nf-core tools updated to 4.2.2.** Its template, compared with 4.1.0, has these differences:
   - nf-schema 2.7.3 (we use 3.1.0);
   - `help` defaults to `null`;
   - the completion email reads the MultiQC report with `isBound() ? getVal() : []` (we use
     `subscribe`, tested);
   - nf-test files are git-ignored, and nft-utils is 1.2.1 (the spike uses 1.3.0);
   - `ext.use_gpu` is removed from `process_gpu` in favour of `task.accelerator`. This matters when
     porting the scVI GPU switch;
   - a commented-out `manifest.diagram`;
   - `fix-linting.yml`, and updated CI action versions.
