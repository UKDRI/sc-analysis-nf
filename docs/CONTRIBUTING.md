---
title: Contributing
markdownPlugin: checklist
---

# `ukdri/sc-analysis-nf`: Contributing guidelines

Thanks for taking an interest in improving ukdri/sc-analysis-nf. The design and the rules every
change follows are in [`DESIGN.md`](../DESIGN.md); read the sections your change touches first.

## Contribution quick start

- [ ] Install Nextflow ≥ 26.10.3, nf-core tools ≥ 4.2.2 and nf-test ≥ 0.9.4.
- [ ] Check whether a GitHub [issue](https://github.com/UKDRI/sc-analysis-nf/issues) about your
      idea already exists; if not, create one.
- [ ] Create a branch off `main` named `feature/<topic>` or `fix/<topic>`. Never commit to `main`.
- [ ] Make your changes following [the conventions](#pipeline-conventions).
- [ ] Run the [checks](#checks) and update the tests.
- [ ] Update `docs/usage.md`, `docs/output.md`, `CHANGELOG.md` and, for new tools, `CITATIONS.md`.
- [ ] Open a pull request into `main`.

## Pipeline conventions

- Nextflow ≥ 26.10.3 with the strict syntax; nothing deprecated or discouraged (core channel
  operators only, workflow outputs instead of `publishDir`, `params` read only in `main.nf` and the
  config files). [`DESIGN.md`](../DESIGN.md) §8 has the full list.
- Modules live in `modules/local/<tool>/<subtool>/`, with the logic in one Python or R template,
  a stub, a `meta.yml` and an nf-test.
- Parameters: add a parameter to `nextflow.config` and `nextflow_schema.json`, map its group to
  its stages in `assets/param_stages.yml`, then regenerate the derived files with
  `scripts/sync_params.py --write`. Never edit the generated files by hand.
- Every h5ad step uses the pipeline's anndata/pandas generation (`DESIGN.md` §7).

## Checks

Run these before opening a pull request; CI runs them too:

```bash
scripts/check_nextflow.sh        # nextflow lint (no errors, no warnings) + discouraged constructs
scripts/sync_params.py --check   # generated parameter files in sync
nf-core pipelines lint           # nf-core template checks (ignores in .nf-core.yml)
nf-test test --profile +docker   # module, subworkflow and pipeline tests
```

Update snapshots with `--update-snapshots` only when a change is expected, and say why in the pull
request. When nf-test runs in parallel with another run, give each its own `NFT_WORKDIR`.

## Resource labels

Processes use the standard labels (`process_single`, `process_low`, `process_medium`,
`process_high`, `process_long`, `process_high_memory`, `process_low_memory`, `process_gpu`) defined in
`conf/base.config`. Pass resources to tools through `task.cpus` and `task.memory`.
