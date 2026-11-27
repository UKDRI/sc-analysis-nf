# sc-analysis-nf

UK DRI Nextflow pipeline for single-cell RNA-seq analysis: a cleaned-up port of the UK DRI
scdownstream fork (`/Users/nikolaihecker/ukdri/git/scdownstream`, branch `dev_ukdri`, commit
`bb5dd9f`). **[DESIGN.md](DESIGN.md) is the authority** on what is ported, how, and the target
design. Changes to `DESIGN.md` need the user's approval.

## Git

- **Never commit or push to `main`.** Every change goes on its own branch off `main`, named
  `feature/<topic>` or `fix/<topic>`.
- Commit on the branch and push the branch. **The user opens the pull requests**; never open,
  merge or close one.
- Commit messages end with the `Co-Authored-By` line.

## Use the repo agents for code changes

Implement pipeline changes through the two agents in `.claude/agents/`, not directly. This holds
for small changes too, and for follow-up fixes to code an agent wrote.

- **`pipeline-developer`**: `modules/local/**` (process bodies, Python/R templates,
  `environment.yml`, `meta.yml`, module tests), the Quarto report templates, `containers/**`, the
  container check script, and the `withName:` entries in `conf/modules.config`.
- **`nextflow-dsl2`**: everything else in the pipeline: `main.nf`, `workflows/*.nf`,
  `subworkflows/local/**`, `nextflow.config`, the parameter schemas, generated parameter files and
  `scripts/sync_params.py`, `assets/schema_*.json`, `conf/*.config` (except `withName:` entries),
  pipeline and subworkflow tests, CI workflows, `nf-test.config`, `.nf-core.yml`, `modules.json` and
  the nf-core components.

Documentation (`README.md`, `docs/`, `CHANGELOG.md`, `DESIGN.md`) is written in the main session.

When a change touches both, fix the interface first (process name, input order, emit names,
`task.ext.*` keys) and run the two agents in parallel.

An agent that is resumed with a follow-up message keeps the instructions it started with. If its
definition file changed in the meantime, include the new rule in the message.

## Review loop (after every feature or fix)

1. When an implementation is complete, run **both agents in review mode** on the branch, in
   parallel: `pipeline-developer` reviews its scope, `nextflow-dsl2` reviews its scope, and each
   also checks the interface to the other's scope (process names, input order, emit names,
   `task.ext.*` keys, `withName:` selectors).
2. Send the findings to the owning agent in implementation mode to fix.
3. Repeat until there are no `blocking` or `should-fix` findings left (or the user accepts them).
4. Run the checks (`scripts/sync_params.py --check`, `nextflow lint`, stub run, nf-test as far as
   the machine allows) and update `README.md`, `docs/usage.md`, `docs/output.md` and
   `CHANGELOG.md`.
5. Commit on the branch, push the branch, and tell the user it is ready for a PR, with the review
   outcome and anything not tested.

## Development gotchas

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
- **Command-line values are strings at config time.** The typed `params {}` block converts them
  for workflow code, but `nextflow.config` and `conf/*.config` see raw values; coerce explicitly
  there.
- The images are `linux/amd64` only. On Apple Silicon, Quarto and numba need a full x86_64 VM (see
  the fork's PLAN.md, Appendix A).
