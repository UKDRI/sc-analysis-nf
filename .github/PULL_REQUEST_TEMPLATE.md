<!--
# ukdri/sc-analysis-nf pull request

Fill in the checklist below (delete whatever is not relevant).
Pull requests go into `main` from a `feature/<topic>` or `fix/<topic>` branch.
DESIGN.md is binding: a change that conflicts with it needs a DESIGN.md update first.
-->

## PR checklist

- [ ] This comment contains a description of changes (with reason), and every deviation from the fork.
- [ ] If you've fixed a bug or added code that should be tested, add tests!
- [ ] `scripts/sync_params.py --check` and `scripts/check_nextflow.sh` pass.
- [ ] Make sure your code lints (`nf-core pipelines lint`).
- [ ] Ensure the test suite passes (`nf-test test --profile +docker`).
- [ ] Check for unexpected warnings in debug mode (`nextflow run . -profile debug,test,docker --outdir <OUTDIR>`).
- [ ] Usage Documentation in `docs/usage.md` is updated.
- [ ] Output Documentation in `docs/output.md` is updated.
- [ ] `CHANGELOG.md` is updated.
- [ ] `README.md` is updated (including new tool citations and authors/contributors).
