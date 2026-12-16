# sc-analysis-nf

UK DRI Nextflow pipeline for single-cell RNA-seq analysis: a cleaned-up port of the UK DRI
scdownstream fork (https://github.com/UKDRI/scdownstream, branch `dev_ukdri`, commit `794a37e`,
which is the code of `bb5dd9f` plus the fork's `PLAN.md` / `PLAN_DONE.md`; always read at that
commit). The fork's plan is background; `DESIGN.md` is the revised plan. **[DESIGN.md](DESIGN.md)
is the authority** on what is ported, how, and the target design. Changes to `DESIGN.md` need
the user's approval.

## Git

- **Never commit or push to `main`.** Every change goes on its own branch off `main`, named
  `feature/<topic>` or `fix/<topic>`.
- Commit on the branch and push the branch. **The user opens the pull requests**; never open,
  merge or close one.
- Commit messages end with the `Co-Authored-By` line.

## Use the repo agents for code changes

Implement pipeline changes through the two agents in `.claude/agents/`, not directly. This holds
for small changes too, and for follow-up fixes to code an agent wrote.

- **`module-developer`**: `modules/local/**` (process bodies, Python/R templates,
  `environment.yml`, `meta.yml`, module tests), the Quarto report templates, `containers/**`, the
  container check script, and the `withName:` entries in `conf/modules.config`.
- **`nextflow-dsl2`**: everything else in the pipeline: `main.nf`, `workflows/*.nf`,
  `subworkflows/local/**`, `nextflow.config`, the parameter schemas and generated parameter files,
  `assets/schema_*.json`, `conf/*.config` (except the `withName:` entries of `conf/modules.config`),
  pipeline and subworkflow tests, CI workflows, `nf-test.config`, `.nf-core.yml`, `modules.json`
  (committed empty), `scripts/` and the local copies of the nf-core utils subworkflows. No nf-core
  components are installed (`DESIGN.md` §4); `modules/local/multiqc` belongs to `module-developer`.

Documentation (`README.md`, `docs/`, `CHANGELOG.md`, `DESIGN.md`) is written in the main session.

When a change touches both, fix the interface first (process name, input order, emit names,
`task.ext.*` keys) and run the two agents in parallel.

An agent that is resumed with a follow-up message keeps the instructions it started with. If its
definition file changed in the meantime, include the new rule in the message.

## Review loop (after every feature or fix)

1. When an implementation is complete, run **both agents in review mode** on the branch, in
   parallel: `module-developer` reviews its scope, `nextflow-dsl2` reviews its scope, and each
   also checks the interface to the other's scope (process names, input order, emit names,
   `task.ext.*` keys, `withName:` selectors).
2. Send the findings to the owning agent in implementation mode to fix.
3. Repeat until there are no `blocking` or `should-fix` findings left (or the user accepts them).
4. Run the checks (`scripts/sync_params.py --check`, `scripts/check_nextflow.sh`,
   `prek run --all-files` (the CI pre-commit hooks), a stub run with `-profile test,docker` or
   `test,conda`, and the nf-test tests of what changed, all with `NXF_AGENT_MODE=false`) and
   update `README.md`, `docs/usage.md`, `docs/output.md` and `CHANGELOG.md`. Check them after every
   step, including the stage flowchart in `docs/usage.md` ("Workflow overview"): new or changed
   steps, tools, optional steps (dashed) and parameters, and remove "not ported yet" boxes once
   ported. A newly ported stage gets its own flowchart.
   **Local nf-test runs cover only what changed**: the real and stub tests of the changed modules
   and subworkflows, plus the pipeline tests' stub variants; the real pipeline test only when the
   workflow wiring changed. CI runs the full suite on the push (7 shards, about 10 min). Local runs
   are slow (conda, Rosetta for decontX, the 2-CPU cap), so don't rerun whole suites to confirm a
   small change; a change to shared test config (`conf/test.config`, `nf-test.config`) is the
   exception.
5. Commit on the branch, push the branch, and tell the user it is ready for a PR, with the review
   outcome and anything not tested.

## Development gotchas

- **Nextflow ≥ 26.10, strict syntax, nothing deprecated or discouraged**: core operators only
  (no `branch`, `groupTuple`, `collectFile`, `multiMap`, `toList`, … ; `DESIGN.md` §8 has the
  replacement table), no `publishDir` (workflow outputs in `main.nf`), no `when:`, no
  `PROC.out.x` in pipeline code, no `params.*` outside the entry workflow, the `output {}` block
  and the config files. `nextflow lint` exits 0 on warnings and misses the discouraged constructs
  (it doesn't flag any legacy operator), so the gate is `scripts/check_nextflow.sh`. Fork code is
  older and is brought up to these rules when ported.
- **One anndata/pandas generation for every container.** Processes hand h5ad files to each other,
  so every image that reads or writes an h5ad uses the pipeline's versions: the base image
  `docker.io/gcfntnu/scanpy:1.11.4` (python 3.11, scanpy 1.11.4, anndata 0.12.2, pandas 2.3.x,
  numpy 2.2) or an image built `FROM` it. **pandas ≥ 3 / anndata ≥ 0.13 are not compatible**:
  they write string indices as nullable string arrays, which anndata 0.12.2 refuses to write back
  (`allow_write_nullable_strings is False`). Older anndata (0.10, 0.11) cannot read the `null`
  elements anndata ≥ 0.12 writes for `None` (scanpy itself stores some, e.g.
  `uns["log1p"]["base"]`). Upgrading means updating all images together, then testing every stage
  end to end.
- **Don't store `None` in an h5ad** in our templates; leave the key out.
- **Command-line values can be strings at config time.** The typed `params {}` block converts
  them for workflow code, and config closures (`ext.*`) see the typed values too. Config code
  outside closures in `nextflow.config` and `conf/*.config` gets a command-line value converted to
  the type of its config default; with a null default it stays a String. Coerce explicitly there
  (`DESIGN.md` §5.1).
- **Tools**: Nextflow ≥ 26.10.3, nf-core tools ≥ 4.2.2, nf-test ≥ 0.9.4, nf-schema 3.1.0. When
  agents run nf-test in parallel, each uses its own `NFT_WORKDIR`, and leftovers (`.nf-test*`,
  `work/`, `.nextflow*`) are removed from the repo root.
- **Run Nextflow and nf-test with `NXF_AGENT_MODE=false`.** Nextflow detects AI agents (e.g.
  Claude Code's `CLAUDECODE`) and switches to an agent output mode that prints errors, warnings
  and `log.info` to stdout; normally (CI, users) they go to stderr. Tests check messages in
  `stderr`, never `stdout`. Without the variable a test can pass locally and fail on CI. A
  failure test asserts its error message, not only that the run failed: a refused task fails
  too.
- **CI runners have 2 CPUs and 7.7 GB of memory** (GitHub-hosted, private repository);
  `conf/test.config` caps the test profile at 2 CPUs / 7 GB.
- The images are `linux/amd64` only. On Apple Silicon, running them needs a full x86_64 VM for
  Quarto and numba (see the fork's PLAN.md, Appendix A); with `-profile conda`, Quarto from
  conda-forge renders natively (osx-arm64), so the report tests run locally.
