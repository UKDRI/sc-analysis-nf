# sc-analysis-nf: design and porting rules

This document sets the rules for building `ukdri/sc-analysis-nf` from the UK DRI scdownstream
fork, and the target design. It is binding for every port and change; the agents in
`.claude/agents/` check their work against it. Changes to it need the maintainer's approval.

Status: updated after the parameter spike (2026-12-02; findings in `SPIKE.md` on
`feature/params-spike`).

## Contents

1. [Purpose and relation to the fork](#1-purpose-and-relation-to-the-fork)
2. [Stages](#2-stages)
3. [Tool set](#3-tool-set)
4. [Porting rules](#4-porting-rules)
5. [Parameters](#5-parameters)
6. [Data hand-off between processes](#6-data-hand-off-between-processes)
7. [Containers](#7-containers)
8. [Nextflow, module and subworkflow standards](#8-nextflow-module-and-subworkflow-standards)
9. [Fixes applied during the port](#9-fixes-applied-during-the-port)
10. [Tests and CI](#10-tests-and-ci)
11. [Workflow and port order](#11-workflow-and-port-order)
12. [Out of scope for now](#12-out-of-scope-for-now)

---

## 1. Purpose and relation to the fork

- **Source.** The fork at https://github.com/UKDRI/scdownstream, branch `dev_ukdri`, commit
  `794a37e` (`794a37e239ab9904ab8a3b30647d45441f87cfac`). Its code is that of `bb5dd9f`, the commit
  synced to the UK DRI cluster on 2026-11-23; `794a37e` only adds the fork's `PLAN.md` and
  `PLAN_DONE.md`. The fork is always read at that commit, never at a branch head. Its `PLAN.md` and
  `PLAN_DONE.md` hold the history, the findings (`#n` below) and the reasons behind past choices.
  They are background: the port does not follow the fork's plan directly. This document is the
  revised plan, written after reading it, and wins where they differ.
- **A port, not a rewrite.** Kept code is copied and then changed only where this document says
  so. On the kept path, a run of this pipeline must give the same results as the fork at
  `bb5dd9f`, except for the intentional changes in §5.3, §8 and §9. Any other difference is a
  porting bug.
- **Not an nf-core pipeline.** No pull requests to nf-core pipelines or modules from this repo.
  The nf-core template is followed where it fits: scaffold with `nf-core pipelines create`
  (`is_nfcore: false`, org `ukdri`, name `sc-analysis-nf`, skip `fastqc` and `igenomes`),
  `manifest.name = 'ukdri/sc-analysis-nf'`, version `1.0.0dev`, `nf-core pipelines lint` under the
  non-nf-core ruleset, with nf-core tools ≥ 4.2.2 (its template fixes the completion-email hang
  and drops `ext.use_gpu` for `task.accelerator`) and nf-schema 3.1.0 (needs Nextflow ≥ 26.04).
  No `manifest.defaultBranch` (deprecated in Nextflow 26.04; Nextflow uses the repository's
  default branch, `main`). Where the template and §8's language rules disagree
  (e.g. `publishDir`, `when:`), §8 wins.
- **Nextflow ≥ 26.10.3** (`manifest.nextflowVersion = '!>=26.10.3'`; 26.10.0 breaks on a workflow
  variable named `published`, nextflow-io/nextflow#7814), strict syntax, nothing
  deprecated and nothing discouraged, the legacy operators included: core operators only (§8).
- **Containers are ours** (§7): `docker.io/nhecker/*` images and the public scanpy base image.
- **Nothing dead is ported.** No unreachable module, no dead parameter, no commented-out call, no
  stale test, no unused include, channel or config selector.
- **No "scdownstream"** in names, titles, defaults, logos or report text, except the attribution.
- Upstream attribution: keep `CITATIONS.md` and `ACKNOWLEDGEMENTS.md` (nf-core/scdownstream and its
  authors, the tools); the reports' citation sections credit nf-core/scdownstream (and the UK DRI
  fork it was ported from) too (user decision 2026-12-15).

## 2. Stages

One `main.nf`; `--stage` selects the stage. Three sequential stages plus special stages; more
special stages may be added.

| Stage | `--stage` | `--input` | Main output |
|---|---|---|---|
| 1 | `qc_clustering` | samplesheet (`.csv`) | `[<project_name>_]qc_clustering.h5ad`, QC report, MultiQC |
| 2 | `downstream` | stage 1 h5ad | `[<project_name>_]downstream.h5ad`, markers JSON, report |
| 3 | `differential_genes` | stage 2 h5ad + `--diffgenes_contrasts` | per-contrast DE tables, markers JSON, report |
| — | `train_models` | annotated reference h5ad | CellTypist / scVI / scANVI models named `--train_model_name` (default `reference`), the reference h5ad, evaluation, `report/<train_model_name>_train_models_report.html` |
| — | `annotate` | processed h5ad + `--celltypist_model` and/or `--scanvi_model` | `[<project_name>_]annotate.h5ad`, report |

- `--project_name` is optional (pattern `^[A-Za-z0-9_\-]+$`, because it becomes file names and
  titles). When set, the main outputs (h5ad, reports) are `<project_name>_<stage>…`; when unset,
  `<stage>…`. Exceptions: the MultiQC report (`<project_name or stage>_multiqc_report.html`, §8)
  and the versions file (`pipeline_info/<stage>_software_mqc_versions.yml`). It also names
  the reports and the MultiQC title, and is the marker JSONs' `project_name` (the stage name when
  unset). (`--name` is forbidden by nf-core lint, and "run" means a sequencing run in omics.)
- In `train_models`, the model name is `--train_model_name` (default `reference`, as the fork's
  `--train_name`; same pattern), which annotate's prediction columns carry (`celltypist:<name>`,
  `scanvi:<name>`).
- Every stage runs between `PIPELINE_INITIALISATION` (parameter checks, §5) and
  `PIPELINE_COMPLETION` (summary, `--email`, `--hook_url`). Both are called by the `main.nf` entry
  workflow around the stage workflow (it hands them the supplied parameter names and the summary
  map, §5.1), as in the nf-core template. Every stage publishes
  `pipeline_info/<stage>_software_mqc_versions.yml` (the `_mqc_versions` suffix lets MultiQC pick
  it up) from the versions of every process it ran.
- `PIPELINE_INITIALISATION` parses `--input` as a samplesheet only in `qc_clustering`; the other
  stages pass it on as a path.
- **AnnData contract between the sequential stages.** A stage output h5ad has the raw counts in
  `layers["counts"]`, log-normalised values in `X` (sparse CSR, gzip-compressed), and these keys
  (from the fork's writers; the qc_clustering port confirms the list on a fork output and
  records it here):
  - always: obs `sample`, `batch`, `label`, `leiden` (copy of the first resolution); obsm
    `X_pca`, `X_umap_pca`, and `X_umap`, a copy of the UMAP of the graph Leiden clustered on
    (read by the reports; user decision 2026-12-11, the fork always copied the PCA UMAP);
    neighbour graph `neighbors_pca` (uns, plus obsp `<key>_connectivities` /
    `<key>_distances`);
  - with more than one resolution: obs `leiden_<resolution>`;
  - when scVI ran: obsm `X_scvi`, `X_umap_scvi`; graph `neighbors_scvi` (the fork's duplicate
    `X_emb` is dropped, user decision 2026-12-11);
  - with `--scanvi_model` (scANVI label transfer): obsm `X_scanvi`; obs `scanvi:<model>`,
    `scanvi:<model>:conf`, `label_input` (the query's own labels); no scANVI graph or UMAP, as
    in the fork;
  - when Harmony ran: obsm `X_pca_harmony`, `X_umap_harmony`; graph `neighbors_harmony`;
  - when Seurat ran: obsm `X_seurat_<method>`, `X_umap_seurat_<method>`; graph
    `neighbors_seurat_<method>`, with `<method>` = `rpca` or `cca` from
    `--seurat_integration_method` (one per run; user decision 2026-12-14);
  - when CellTypist ran: obs `celltypist:<model>`, `celltypist:<model>:conf`;
  - when scrublet ran: obs `doublet_score`, `predicted_doublet` (kept by `ADATA_MERGE` only as
    columns common to all samples).
  Each later stage checks at the start that the keys it needs are present, with a clear error if
  not.
- **`downstream` adds** (step 6; user decisions 2026-12-16), to the stage 1 object:
  - uns `rank_genes_groups_presto` (presto: AUC, p-values, logFC, pts) and
    `rank_genes_groups_cosg` (COSG scores, logFC, pts), one per method that ran, each with its own
    `params`;
  - uns `rank_genes_groups`: the combined table built once from them (`MARKERS_COMBINE`),
    ordered by `--markers_rank_by`, its `params` naming the sources and the ranking;
  - uns `enrich_gprofiler` (`params`, `results` per group) from the entry named by
    `--markers_key`;
  - uns `liana_res` (empty, with a warning, when LIANA finds no interaction);
  - the markers JSON `[<project_name>_]downstream_markers.json.gz`, from the `--markers_key`
    entry.
- **`differential_genes` writes** (step 7; user decisions 2026-12-16), from a stage 2 object with
  `layers["counts"]` and a contrasts TSV: one DESeq2 result table per group of
  `--diffgenes_group_col` and contrast,
  `differential_genes/deseq2/<group>/<id><group_sep><group><contrast_sep><contrast>.tsv`
  (`feature, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj`; `<group>` and `<contrast>` are
  the group value and contrast id made file-safe: other characters than letters, digits and `_`
  become `_`, runs of `_` one (user decision 2026-12-17); the separators are `--diffgenes_group_sep`,
  default `___`, and `--diffgenes_contrast_sep`, default `---`, so names from different groups and
  contrasts cannot collide; a separator found in a file-safe group or contrast name stops the run,
  user decision 2026-12-17; `--diffgenes_group_sep` also joins the group-column values in the
  pseudobulk profile labels and names, and a value that makes two labels or names equal stops the
  pseudobulk step, user decision 2026-12-17), the markers JSON `[<project_name>_]differential_genes_markers.json.gz` (set ids and
  descriptions with the original group values) and the report; the pseudobulk objects are
  intermediates. A fit that cannot run is skipped with a recorded reason (§9); no combined table.
- **`train_models` writes** (step 8; user decisions 2026-12-17), from an annotated reference:
  `models/celltypist/<name>.pkl`, `models/scvi/<name>/model.pt`, `models/scanvi/<name>/model.pt`
  (the folder name is the model name `annotate` uses), `models/<name>_reference.h5ad` (with
  scANVI: the cells the published scANVI model was trained on, as prepared, all genes, raw counts in `X` and `layers["counts"]`, obs `label` and
  `batch`, with the scANVI latent space and predictions added), `models/evaluation/<name>/` (label
  counts; per method metrics, per-label table and confusion matrix) and
  `report/<name>_train_models_report.html` (named after the model, so trainings in one outdir
  don't overwrite each other's reports or evaluation tables); `<name>` is `--train_model_name`. The counts are
  `layers["counts"]` when the reference has that layer, else `X`, unless `--train_counts_layer`
  names one.
- **`annotate` writes** (step 9; user decisions 2026-12-18), from a processed h5ad and
  `--celltypist_model` and/or `--scanvi_model`: `[<project_name>_]annotate.h5ad`, the input object
  with the new predictions added: obs `celltypist:<model>`, `celltypist:<model>:conf` (`<model>`
  the built-in name or the `.pkl` file name without the extension), `scanvi:<model>`,
  `scanvi:<model>:conf` and `label_input` (the input's own `label`, when it has one), obsm
  `X_scanvi_<model>` (`<model>` the name of the folder holding `model.pt`, so that a second model
  does not replace qc_clustering's `X_scanvi`). Same-named columns of an earlier annotation are
  replaced, other models' columns kept. With `--annotate_subset_col` / `--annotate_subset_values`,
  the object holds only the selected cells and its categories without cells are removed (as in
  the fork). Also `annotate/[<project_name>_]annotate_predictions.tsv` (cells × the added obs
  columns) and `report/[<project_name>_]annotate_report.html`.
- **Adding a special stage**: a `workflows/<stage>.nf`, a branch in `main.nf`, its parameter
  group(s) mapped in `assets/param_stages.yml` (§5), its pipeline test, docs. It reads and writes
  the same AnnData contract where it consumes or produces stage objects.

## 3. Tool set

Only tools that were tested extensively on UK DRI data are ported. Others come later, each with a
test, through a normal feature branch.

| Step | Tool | Modules (fork path) | Notes |
|---|---|---|---|
| Input | h5ad, 10x `.h5`, **Matrix Market** (new), `.rds`, `.csv` | `scanpy/readh5`, new `scanpy/readmtx`, `adata/readrds`, `adata/readcsv` | chosen by file type; see below |
| Per-sample prep | sample id, sample metadata | `adata/addsample`, `adata/addmetadata` (`--metadata`) | |
| QC metrics and plots | scanpy | `scanpy/plotqc` → `scanpy/qc` (`QC_RAW`), `anndata/getsize` → local, `custom/collectsizes` | |
| Doublet detection | **scrublet** | nf-core `scanpy/scrublet` → local; `doublet_detection/doublet_removal` → `adata/removedoublets` | `--doublet_detection none\|scrublet`; `--doublet_removal` |
| Ambient RNA | **none** (default) or **decontX** | `celda/decontx` | `unfiltered` used as background when given |
| Filtering | scanpy thresholds, optional automatic thresholds | `scanpy/filter` | global params with per-sample overrides |
| Gene harmonisation | symbols, duplicates, isoforms | `adata/unify`, `adata/upsetgenes` | no MyGene, no HUGO |
| Merge | | `adata/merge` | |
| Normalisation, HVGs, PCA, neighbours, UMAP | scanpy | `scanpy/{normalization,hvgs,pca,neighbors,umap}` | |
| Integration | **scVI** (incl. reference mapping with `--scvi_model`), **Harmony** (user decision 2026-12-11), **Seurat RPCA / CCA** (Seurat v5 `IntegrateLayers`; user decisions 2026-12-11 / 2026-12-14) | `scvitools/scvi`, `scanpy/harmony`, `anndata/to_seurat` + `seurat/normalize` + `seurat/integratelayers` | scVI is the default; Harmony and Seurat branch off the stage's PCA object; Seurat normalises with SCTransform (default, used only inside the integration, not stored) or reuses the stage's log-normalisation; Seurat suits small to medium datasets (R's sparse-matrix limit, dense residuals) |
| Clustering | **Leiden** | `scanpy/leiden` | |
| Cell type annotation | **CellTypist**, **scANVI** | `celltypes/celltypist`, `scvitools/scanvi` | scANVI is label transfer with a pre-trained model (`--scanvi_model`) only, not an integration method (user decision 2026-12-11) |
| Downstream input check | | new `adata/checkinput` | the stage 1 object's keys, before any analysis |
| Marker genes | **presto**, **COSG** | `markers/{presto,cosg}`, new `markers/combine`, `scanpy/export_markers` | one uns entry per method plus a combined table (§2) |
| Enrichment | g:Profiler via scanpy | `scanpy/enrich` | needs internet; decoupler (ORA, GSEA) planned (§12) |
| Cell–cell communication | **LIANA+** rank aggregate | `liana/rankaggregate` | HCOP orthologs for non-human |
| Pseudobulk DE | decoupler + **PyDESeq2** | `adata/checkcontrasts` (new: input and contrasts check), `decoupler/{pseudobulk,filter_pseudobulk}`, `adata/splitcol`, `pydeseq2/{differential_genes,export_markers}`, `report/differential_genes` | no lfc shrinkage (as in the fork; backlog) |
| Model training | CellTypist, scANVI | `adata/trainsplit`, `celltypes/{celltypist_train,celltypist,evaluate}`, `scanpy/hvgs`, `scvitools/{scvi,scanvi}` | |
| Annotation stage | CellTypist, scANVI | `adata/prepannotate`, `celltypes/celltypist`, `scvitools/scanvi`, `adata/add_obs_obsm`, `report/annotate` | |
| Results merge | h5ad fragments | `adata/add_obs_obsm` | the one merge module (§6) |
| Publishing | sparse + gzip | `adata/publish` | |
| Reports | Quarto, MultiQC (stage 1) | `scanpy/report`, nf-core `multiqc` → local | |
| Versions | collated per stage | new `custom/collateversions` | replaces `softwareVersionsToYAML` + `collectFile` (§8) |
| Small text files | MultiQC yaml, size list, DE manifests, contrasts, params JSON | new `custom/writefile` (`exec:`) | replaces `collectFile` (§8) |

**Input files.** Each samplesheet row needs a `filtered` matrix (cells already called); the
`unfiltered` matrix is optional and only used as the decontX background. A `filtered` / `unfiltered`
entry is an `.h5ad`, a 10x `.h5`, an `.rds`, a `.csv`, or a **Matrix Market directory** holding
`matrix.mtx[.gz]`, `barcodes.tsv[.gz]` and `features.tsv[.gz]` (or, older 10x, `genes.tsv[.gz]`),
with `.csv` accepted in place of `.tsv`. The Matrix Market reader (`SCANPY_READMTX`):
- uses `sc.read_10x_mtx(dir, var_names='gene_symbols', make_unique=False)` only for exactly
  {`matrix.mtx.gz`, `features.tsv.gz` (≥ 3 columns), `barcodes.tsv.gz`} or {`matrix.mtx`,
  `genes.tsv`, `barcodes.tsv`}, the two layouts scanpy 1.11.4 accepts;
- reads anything else (uncompressed v3, gzipped legacy, mixed compression, `.csv`, 1- or
  2-column features) with `anndata.io.read_mtx(...).T` (float32, as scanpy does) plus pandas,
  separator from the extension, header only if detected;
- checks the matrix shape against the feature and barcode counts, keeps only Gene Expression
  features when `feature_types` exists (as scanpy does), and gives the same `var` layout as
  `SCANPY_READH5` (index = symbols, `gene_ids`, `feature_types`), `X` as CSR;
- never makes names unique, like the other readers. As in the fork, `QC_RAW` (`scanpy/qc`)
  then makes the gene names unique (`var_names_make_unique`, `GENE-1`, …) before passing the object
  on, so reader duplicates reach `ADATA_UNIFY` already renamed and `--duplicate_var_resolution`
  does not see them (the open decision in the fork's PLAN feature "gene symbols from a GTF";
  revisited with unify in step 4a). `--duplicate_var_resolution` acts on the duplicates that
  appear in `ADATA_UNIFY`: when it sets the gene index from a `symbol_col` column, or when
  `--aggregate_isoforms` strips the isoform suffixes.

The samplesheet schema and the reader branch in `LOAD_H5AD` accept a directory for
`filtered` / `unfiltered`.

**Not ported** (each comes back only with an implementation, a test and a `DESIGN.md` update):

| Item | Reason |
|---|---|
| solo, scds, doubletdetection | not in the tested set; solo's placement is wrong (fork PLAN #40/#41) |
| SoupX, scAR, CellBender (ambient) | not in the tested set |
| CellBender empty-droplet removal (unfiltered-only rows) | a `filtered` matrix is required instead; `DropletUtils::emptyDrops` in the R image is the candidate if ever needed |
| BBKNN, ComBat | not in the tested set; their outputs never reached clustering in the fork (Harmony and Seurat integration are ported, §3) |
| HUGO unifier (`--unify_gene_symbols`), `adata/setindex`, `UPSET_GENES_RAW` | retired in the fork |
| MyGene (`symbol_col = none`) | online, human only, runs too late (fork #49/#50); a GTF route is planned (fork PLAN "gene symbols from a GTF") |
| `--base_adata` extension in qc_clustering, `adata/mergeembeddings` | broken in the fork (#31), output never used |
| `QC_FILTERED` (post-filtering QC plots) | commented out in the fork; not wanted (fork #22) |
| nf-core `cellbender/{removebackground,merge}`, `anndata/barcodes`, subworkflow `h5ad_removebackground_barcodes_cellbender_anndata` | CellBender not ported |
| `adata/entropy`, `scanpy/paga`, `adata/splitembeddings`, `DIFFERENTIAL_GENES_PER_CLUSTER` | dead in the fork |
| `ADATA_EXTEND` and every `.pkl` hand-off | replaced by h5ad fragments (§6) |

## 4. Porting rules

- **Copied as is**: the computation in the templates of kept modules, report templates, schemas
  of kept samplesheet/contrast columns, docs text that still applies.
- **Changed on the way** (only these, plus the renames and `ADATA_REMOVEDOUBLETS` below, the
  merge-module change in §6, and §9):
  - `.pkl` outputs → h5ad fragments (§6);
  - stubs write a real `versions.yml`; every module gets a `stub:`, a `meta.yml` and an nf-test;
  - `params.*` inside modules → process inputs (e.g. `ADATA_MERGE` reads
    `params.force_obs_cols`); `task.ext.*` only for per-call settings (§8);
  - `params.*` inside subworkflows and stage workflows (`workflows/*.nf`) → `take:` arguments
    from `main.nf`;
  - branches, includes, channels and config selectors for not-ported tools removed;
  - parameter names per §5;
  - container references per §7;
  - Nextflow code brought up to §8's language rules (the fork is older Nextflow code), and
    `publishDir` replaced by workflow outputs (§8);
  - legacy operators replaced by core operators (§8). This changes two interfaces:
    - per-sample values that the fork fanned out with `multiMap` into separate `val` inputs
      become extra elements of the sample's input tuple (`SCANPY_FILTER`, `ADATA_UNIFY`,
      `CELDA_DECONTX`, `SCANPY_SCRUBLET`);
    - files written with `collectFile` come from `custom/collateversions` and
      `custom/writefile`.
- **nf-core components are not installed** (decision 2026-11-27): none of the template's components
  meets §8 unchanged (the `multiqc` module has `when:`; `utils_nfcore_pipeline` and
  `utils_nextflow_pipeline` read `params` in helper functions; `utils_nfschema_plugin` has an unused
  `take:`, a lint warning). All four become local copies, fixed and maintained here:
  `modules/local/multiqc` (`module-developer`; writes a `versions.yml` like the other modules
  instead of nf-core's `eval` versions tuple) and `subworkflows/local/utils_nextflow_pipeline`,
  `utils_nfcore_pipeline` (without `softwareVersionsToYAML`, replaced by
  `custom/collateversions`), `utils_nfschema_plugin` (`nextflow-dsl2`). `modules.json` is committed
  empty (`"repos": {}`; without it, lint recreates it), and `.nf-core.yml` ignores the lint checks
  that expect template files or components we don't have (§10). Fork
  components that needed changes anyway: `scanpy/scrublet` (edited in place in the fork, wrote
  `.pkl`, Wave image) → `modules/local/scanpy/scrublet`; `anndata/getsize` (anndata 0.10.9 image) →
  `modules/local/adata/getsize`. A component taken from nf-core later is copied and fixed the same
  way.
- **Naming**: one process per module; process name = module path uppercased and
  underscore-joined; the local utils subworkflow is
  `subworkflows/local/utils_sc_analysis_pipeline`; the unused `.ipynb` report templates are not
  ported. Fork modules whose names or layout don't follow the rule:

  | Fork | Port |
  |---|---|
  | `scanpy/report` (4 processes: `SCANPY_GENERATE_REPORT`, `_QC`, `_TRAINING`, `_ANNOTATION`; `.qmd` passed in from the workflow) | one module per report: `report/qc_clustering`, `report/downstream`, `report/train_models`, `report/annotate` (`REPORT_<STAGE>`), each with its `<stage>.qmd` in the module's `templates/`, staged as a `path(qmd)` input (the stage workflow passes `file("${projectDir}/modules/local/report/<stage>/templates/<stage>.qmd", checkIfExists: true)`) and rendered in the work directory, never in place |
  | `pydeseq2/report` (`PYDESEQ2_GENERATE_REPORT`) | `report/differential_genes` (`REPORT_DIFFERENTIAL_GENES`) |
  | `doublet_detection/doublet_removal` (`DOUBLET_REMOVAL`) | `adata/removedoublets` (`ADATA_REMOVEDOUBLETS`) |
  | `celltypes/celltypist_train` (`CELLTYPIST_TRAIN`) | `CELLTYPES_CELLTYPIST_TRAIN` |
  | `celltypes/evaluate` (`MODEL_EVALUATE`) | `CELLTYPES_EVALUATE` |
  | `decoupler/filter_pseudobulk` (`FILTER_PSEUDOBULK`) | `DECOUPLER_FILTER_PSEUDOBULK` |
  | `pydeseq2/differential_genes` (`DIFFERENTIAL_GENES_PER_CONTRAST`) | `PYDESEQ2_DIFFERENTIAL_GENES` |
  | `scanpy/normalization` (`SCANPY_LOG_NORMALIZE`) | `scanpy/lognormalize` (`SCANPY_LOGNORMALIZE`) |
  | nf-core `anndata/getsize` (`ANNDATA_GETSIZE`) | `adata/getsize` (`ADATA_GETSIZE`) |

  Workflow-level aliases (`QC_RAW`, `GET_FILTERED_SIZE`, …) stay where they describe the call.
- **`ADATA_REMOVEDOUBLETS`** takes `tuple val(meta), path(h5ad)` and removes the cells with
  `obs["predicted_doublet"]` (scrublet's output, NaN already counted as not a doublet). The fork's
  predictions input, threshold (always 1 with one method), multi-method concat and UpSet branch
  are dropped; the MultiQC summary JSON stays. The removal mask is identical to the fork's. Without
  upsetplot it runs on the base image.
- **Every deviation** from the fork is listed in the summary of the agent that made it, and in the
  commit message.

## 5. Parameters

Goals (fork #16, #53, A3): each stage accepts and validates only its own parameters, a parameter
of another stage is an error, command-line values get real types, and there is one place to edit
each fact.

### 5.1 Mechanism

Confirmed by the parameter spike (`feature/params-spike`, `SPIKE.md`; Nextflow 26.10.3, nf-schema
3.1.0, nf-core tools 4.1.0, nf-test 0.9.5; tools 4.2.2 was adopted afterwards, and the
help-mode report rule below was confirmed with it). The spike's `scripts/sync_params.py`,
`scripts/check_nextflow.sh`, utils copies and tests are the starting code.

- **Hand-edited sources**
  - `nextflow_schema.json`: the union of all parameters, in `$defs` groups (valid for
    `nf-core pipelines lint`). Each group belongs to exactly one set of stages; the groups follow
    the parameter → stages table in §5.4, so the fork's mixed groups are split. Number defaults are
    written with a decimal point (`25.0`, `1.0`): nf-schema's summary compares values as text, so
    `25` against the typed `25.0` would be listed as "differs from default".
  - `assets/param_stages.yml`:
    - `stages`: every stage `--stage` accepts (a stage not ported yet would get a common-only
      schema);
    - groups: each schema group → `common` or a list of stages;
    - `stage_overrides`: per-stage property overrides, e.g. `input` is a `.csv` with
      `"schema": "assets/schema_input.json"` in `qc_clustering` and an `.h5ad` elsewhere (the union
      schema must not carry `"schema"`, or nf-schema validates an h5ad as a samplesheet);
    - `config_only`: `help` (`String?`), `help_full`, `show_hidden`, with their types; they are not
      in the schema (`validation.help.fullParameter` / `showHiddenParameter` name them).
  - `nextflow.config` `params { }`: the defaults (config-time users such as `memory_scale`,
    `outdir` and `workflow.output.*` need them there, and lint keeps checking config against
    schema).
- **Generated** by `scripts/sync_params.py --write` (never edited by hand; `--check` fails CI on
  drift):
  - `assets/schema_params_<stage>.json`: self-contained per-stage schema (common + the stage's
    groups + its overrides);
  - `assets/param_stages.json`: `{stages, params: {name: [stages]}}`, for the foreign-parameter
    check;
  - `conf/stage_params.config`: `validation.parametersSchema` and `validation.defaultIgnoreParams`
    as a map lookup on `params.stage`, with the union schema and the template's ignore list as
    fallback (no stage, an unknown stage, `nf-core pipelines lint`);
  - the typed `params {}` block in `main.nf` between `// BEGIN GENERATED PARAMS` and
    `// END GENERATED PARAMS`: names and types only (`Type?` where the default is null, `String`
    for paths, because a `Path` must exist at launch; `Integer`, `Float`, `Boolean`), including the
    `config_only` parameters.
  - `--check` also:
    - compares every `nextflow config -o json` value (`-flat` is deprecated in 26.10; run from a
      temporary directory) with the schema default (an omitted default counts as `false` / `null`;
      `trace_report_suffix` is skipped), and validates the defaults against the schema;
    - rejects integer-literal number defaults in the schema;
    - checks every `params.<name>` use in `*.nf` / `conf/*.config` against the schema and
      `config_only`, skipping `work/`, `.nf-test/`, `results/`, `null/` and nf-test's `.nf-test-*.nf`
      wrappers;
    - checks each `conf/test*.config` profile (with `tests/nextflow.config`) against the schema of
      the stage it sets, and reports parameters of other stages.

    `~/.nextflow/config` takes part in `nextflow config`, so a user-level `params` setting can make
    `--check` fail locally.
- **Validation per stage**: `--stage downstream --help` lists only the downstream groups; a
  parameter of another stage in `--help <param>` fails ("does not exist in JSON schema"); `--stage`
  from a `-params-file` or a profile selects the schema too.
- **Help and version**: `help` is `String?` with config default `null` (a `Boolean` rejects
  `--help <param>`, a `false` default rejects plain runs). Help and version print and exit before
  any task runs, and Nextflow's own reports are switched off in that mode:
  `timeline/report/trace/dag.enabled = !(params.help || params.help_full || params.version)`, so
  `--help` without `--outdir` writes nothing (no `null/pipeline_info`). The defaults evaluate to
  `true`, as `nf-core pipelines lint` requires (confirmed: no `*.enabled` lint ignores needed). A
  normal run without `--outdir` fails validation but still leaves `null/pipeline_info/`; that is
  accepted.
- **Foreign parameters**: `PIPELINE_INITIALISATION` compares the parameters the user supplied
  (command line and `-params-file`: the entry workflow reads `workflow.session.cliParams` once, a
  bare `session` is not defined under strict syntax, and passes the names in as a `take:`) with
  `assets/param_stages.json`, and fails once, listing every parameter that belongs to another stage
  and the stage(s) it belongs to. A missing or unknown `--stage` fails with its own message. Typos
  need no check of ours: Nextflow already fails at launch on a parameter that is declared nowhere.
  Parameters set in a `-c` config file are not caught (documented limitation). Kebab-case needs no
  handling either: `--min-genes` becomes `minGenes`, which is declared nowhere, so Nextflow fails
  at launch; the docs say that parameters are given in snake_case.
- **Where `params` are read**: as Nextflow recommends ("Typed parameters should only be
  referenced in the entry workflow or the `output` block"; elsewhere a discouraged construct),
  only the entry workflow and the `output {}` block in `main.nf` and the config files read
  `params.*`. The stage workflows, all subworkflows (the utils subworkflows included) and the
  modules get the values as inputs from `main.nf`; config closures set only per-call `ext.*`
  settings (§8). `params` is never passed whole: `main.nf` passes individual values, and for the
  cross-parameter checks of `PIPELINE_INITIALISATION` a map of exactly the values that stage's
  checks read. nf-schema functions that read the parameter map themselves (`validateParameters`,
  `paramsSummaryMap`, `paramsSummaryLog`, `paramsHelp`; in nf-schema 3.x the summary functions take
  no workflow argument and help is `paramsHelp(parameter: …)`) are called only in the entry
  workflow, `PIPELINE_INITIALISATION` / `PIPELINE_COMPLETION` and the utils subworkflows they call.
  The entry workflow computes the summary map with the stage's schema and passes it as a plain
  `take:` argument to the stage workflow and `PIPELINE_COMPLETION`: a value emitted by a workflow
  arrives as a value channel, not a Map (tested), so plain values never travel through an `emit:`.
  `--hook_url` is hidden from the summary (`validation.summary.hideParams = ['hook_url']`), since
  the summary goes into the email, MultiQC and the webhook card itself.
- **Parameter dump**: the entry workflow turns `params` into JSON, writes it with
  `CUSTOM_WRITEFILE` and publishes it under `pipeline_info/` through the `output {}` block. This
  is the one place where `params` is used whole, and only inside the entry workflow (the
  template's `dumpParametersToJSON` copied `params` whole into `outdir`; the local
  `UTILS_NEXTFLOW_PIPELINE` drops it). `params.json` changes on every run (`trace_report_suffix`),
  so this task reruns on `-resume`; it is cheap. The completion reports
  `pipeline_info/pipeline_report.{html,txt}` written by `completionEmail` are the only direct
  write from pipeline code; Nextflow's own trace, timeline, report and DAG files (set in
  `nextflow.config`) also go to `pipeline_info/`.
- **Types**: in workflow code and config closures, params have their declared type. Number
  params are `Float` (single precision: `1234567.891` → `1234567.9`; small values render as
  `1.0E-5`); `Double` / `BigDecimal` cannot be declared, so a value that needs more precision is a
  `String`. An integer-literal config default for a `Float` (`25`) arrives as `25.0`. Config code
  outside closures sees a command-line value converted to the type of its config default; only a
  null default leaves a String, and `-params-file` values keep their YAML type. Config code
  outside closures therefore coerces explicitly (`params.memory_scale as BigDecimal`,
  `.toString() == 'true'`). A parameter that takes text but whose values may be numbers
  (`annotate_subset_values`, e.g. Leiden clusters `3,7`) has the schema type
  `["string", "number"]`, which `sync_params.py` declares as `Object?`: nf-schema turns a
  command-line `3` into a number (a `string` type would reject it), and a `String?` declaration
  refuses a params-file `3`. The workflow uses the value as text; YAML still reads an unquoted
  `007` as `7` and `1.10` as `1.1`, so such values are quoted (user decision 2026-12-18). No other
  union type is accepted by the generator.
- **Samplesheet values**: nf-schema gives an empty samplesheet cell as `[]`, so `sampleOrGlobal`
  treats `null`, `''` and `[]` as unset.
- **Confirmed from the Nextflow source** (review 2026-11-27): `cliParams` exists (Nextflow's
  own `ParamsDsl.apply()` reads it); a null value on a non-nullable declaration fails with "is
  required", so `Type?` is right for null defaults; a Boolean without a default is `false`
  (26.04+).
- **Confirmed on Nextflow 26.10.3** (reviews 2026-11-27 and the spike):
  `workflow.session.cliParams` holds both command-line and `-params-file` values; precedence is
  command line > `-params-file` > config default; one `output {}` block serves several stages
  (every published channel starts as `channel.empty()` and is assigned in its stage's branch);
  `enabled params.save_intermediates` and `mode params.publish_dir_mode` work in the output block,
  and `outputDir = params.outdir` follows `--outdir`; nf-test snapshots of the output directory
  are stable (`getAllFilesFromDir`, `removeNextflowVersion`); `nextflow lint` exits 0 on warnings
  and does not report discouraged constructs nor all deprecations (§8). `nextflow lint -format`
  (also with `-harshil-alignment`) rewrites much of our layout and is not idempotent, so it is
  **not** a CI check.
- **Core operators, confirmed on Nextflow 26.10.3** (2026-12-02, scratch pipeline):
  - `join` on positional tuples (untyped code) still takes `by: 0`, `failOnMismatch: true`,
    `failOnDuplicate: true` and `remainder: true`; a remainder row carries `null` for the missing
    side;
  - `collect()` **flattens** `[meta, file]` tuples (3 tuples → 6 items) and returns a list-like
    `ArrayBag`; `collect(flat: false)` keeps the tuples;
  - `groupBy` on `(key, value)` emits `(key, HashBag)`; the bag stages as a `path(files)` input,
    in arbitrary order; grouping `[key, [id, file]]` pairs and unzipping them (after `toSorted`)
    keeps ids and files aligned;
  - `filter` + `map` per case replace `branch`; a catch-all `filter` + `subscribe { … error(…) }`
    stops the run (exit code 1) on unsupported input;
  - a 3-element tuple given to `groupBy` is read as `(key, size, value)`: `[key, id, file]` fails
    (`For input string: "s1"`), and a numeric id would silently be taken as a group size;
  - `join` pairs only one item per key on each side: 4 results over 2 contrasts give 2 rows with
    `join` and 4 with `combine` + `filter`, so `combine(by:)` is replaced by `combine` + `filter`,
    not `join`;
  - `collect(flat: false)` on an empty channel emits nothing (a later `getVal()` gets a gpars
    `PoisonPill`); `reduce([]) { acc, v -> acc + [v] }` emits `[]`, the `toList` equivalent on a
    **queue** channel. `reduce` fails at launch on a value channel ("Operator `reduce` cannot be
    applied to a value channel"; e.g. the report of a process whose inputs are all value
    channels, such as MultiQC); `flatMap { v -> [v] }` before `reduce` turns it into a queue
    channel. `reduce` without a seed emits `null` on empty input;
  - `getVal()` in `workflow.onComplete` blocks forever when a failure upstream stops the
    producing process (the nf-core 4.1 template's `toList()` + `getVal()` too; 4.2.2 uses
    `isBound() ? getVal() : []`; we keep the tested `subscribe`), so the completion email
    gets the MultiQC report via `subscribe` into a list (tested: success, upstream failure,
    MultiQC failure, a later unrelated failure, `channel.empty()`);
  - a single file from a `path('*.h5ad')` output arrives as a `Path`, not a list, and a `Path`
    iterates over its name components; `path('*.h5ad', arity: '1..*')` always gives a list;
  - all collected `versions.yml` files clash on staging ("input file name collision");
    `path(versions, stageAs: 'versions/versions_*.yml')` works;
  - a `null` **inside** an input tuple does not fail; it renders as the text `null`;
  - `collect()` and `groupBy` bags keep their cache on `-resume` when the arrival order changes;
  - nf-test 0.9.5 runs an `exec:` process in a real and a `-stub` test;
  - `nextflow lint` does not warn on any legacy operator (`groupTuple`, `branch`, `collectFile`,
    `toList`, `flatten`, `first` lint clean), so `scripts/check_nextflow.sh` greps for them;
  - an `exec:` process writes `task.workDir.resolve(name).text = text`, is published by the
    `output {}` block and cached on `-resume`. With no `stub:` block, `-stub` runs the same
    `exec:` code; a `stub:` block in an `exec:` process fails (`task.workDir` is null there).

### 5.2 Naming rules

- One concept has one name across stages and the samplesheet.
- **`--input` is every stage's main input**: the samplesheet for `qc_clustering`, the starting h5ad
  for `downstream`, `differential_genes` and `annotate`, the annotated reference for
  `train_models`. Each per-stage schema sets the format; the union schema allows `.csv` and
  `.h5ad`.
- Stage-specific parameters of the special stages keep their prefix (`train_*`, `annotate_*`);
  `diffgenes_*` stays the prefix of `differential_genes`. This is an explicit exception to "one
  concept, one name": `train_batch_col` / `annotate_batch_col` vs the samplesheet `batch_col`,
  `train_symbol_col` / `annotate_symbol_col`, `train_counts_layer`, `train_hvg_*` vs `hvg_*`
  configure a different stage's input and keep their names.
- A samplesheet column that overrides a global parameter has the same name and meaning as the
  parameter; an empty cell falls back to the global value.
- No name means a method in one place and a switch in another.
- Enums list only the values of kept tools; numbers have `minimum`/`maximum` where they have
  bounds.

### 5.3 Changes from the fork

Removed (dead or for not-ported tools):

| Parameter / column | Reason |
|---|---|
| `base_embeddings`, `base_label_col`, `cluster_per_label`, `cluster_global`, `skip_liana`, `skip_rankgenesgroups`, `use_gpu` | read nowhere (GPU is the `gpu` profile) |
| `unify_gene_symbols` | HUGO unifier not ported |
| `cellbender_epochs`; samplesheet `expected_cells` | CellBender not ported |
| `doublet_detection_threshold` | one doublet method; `--doublet_removal` removes scrublet's calls |
| `base_adata` in `qc_clustering` | extension not ported |
| samplesheet `n_hvgs`, `unified` | read nowhere |
| samplesheet `geneid_col` | only used by MyGene (not ported) |
| samplesheet `symbol_col` value `none` | triggers MyGene (not ported); rejected by the pattern `^(?!none$)[a-zA-Z][a-zA-Z0-9_-]*$` |
| duplicate `outdir`, `email` | defined twice (#14) |

Renamed or changed:

| Fork | Port | Why |
|---|---|---|
| `--base_adata` (downstream, differential_genes, annotate) | `--input` | one name for a stage's main input |
| `--train_adata` | `--input` | same |
| `--diffgenes_group_col`, `--diffgenes_sample_col` (default `''`, unchecked) | required in `differential_genes` | the stage cannot run without them |
| DE result names `<id>_<group>_<contrast>.tsv` (ambiguous: group `T` + contrast `cell_x` = group `T cell` + contrast `x`) | `<id><group_sep><group><contrast_sep><contrast>.tsv` with `--diffgenes_group_sep` (`___`) and `--diffgenes_contrast_sep` (`---`) | unambiguous names; adjustable when a label contains a separator (user decision 2026-12-17) |
| the DE report's hard-coded rule (padj < 0.05, \|log2FC\| > 1) | `--diffgenes_report_padj` (0.05), `--diffgenes_report_min_logfc` (1.0) | configurable, same defaults; the report states the rule (user decision 2026-12-16) |
| `--name` | `--project_name` | `params.name` is forbidden by nf-core lint; "run" would be ambiguous (§2) |
| `--train_name` | `--train_model_name` | the model name, separate from the project name (§2) |
| `--multiqc_title` | MultiQC title `<title_prefix>: <project_name or stage>` | parameters reach modules only as inputs; the MULTIQC module builds the title from a `title_prefix` input and `meta.id` (§8) |
| samplesheet `ambient_correction` (true/false, schema default `true`) | samplesheet `ambient_correction` = method (`none\|decontx`), no schema default, empty → `--ambient_correction` | same name, same meaning as the parameter. Resolved per sample (`sampleOrGlobal`) and branched on per sample: a `decontx` row runs decontX even when the global is `none`, which the fork could not do |
| `--ambient_corrected_integration` and its samplesheet column | kept (names unchanged), column without schema default | live: when true, the corrected counts replace `X` (and the counts used later); otherwise they go to layer `ambient_corrected_decontx`, which now survives `ADATA_UNIFY` (§9) |
| samplesheet `filtered` / `unfiltered`: `format: file-path`, pattern `\.(h5ad\|h5\|rds\|RDS\|csv)$`, `anyOf` | `format: path` (file or Matrix Market directory), pattern extended, `filtered` required | Matrix Market input; `filtered` required (§3) |
| samplesheet `min_counts_cell` | `min_counts` | override column has the parameter's name |
| samplesheet `max_mito_percentage` integer | number | same type as the parameter |
| `memory_scale` integer | number (≥ 1) | allow e.g. 1.5 |
| `--doublet_detection` loose pattern | enum `none`, `scrublet` | kept tools only |
| `--ambient_correction` enum with 5 methods | enum `none`, `decontx` | kept tools only |
| `--integration_methods` pattern with 6 methods | values `scvi`, `harmony`, `seurat` (user decision 2026-12-14; the Seurat method is chosen with `--seurat_integration_method` `rpca` (default) or `cca`), or `none` = PCA only (user decisions 2026-12-11: `scanvi` is not an integration method, scANVI runs when `--scanvi_model` is given; `none` because `--integration_methods ''` on the command line arrives as `true`); empty in a params file also = PCA only | kept tools only; allowed combinations checked as in the fork |
| `--cluster_neighbors` default `neighbors_scvi` | enum `neighbors_scvi`, `neighbors_harmony`, `neighbors_seurat_rpca`, `neighbors_seurat_cca`, `neighbors_pca`; unset = the first graph built in that order (Seurat after Harmony, so adding seurat to a run never changes the clustered graph); a graph that is not built is an error | #3 |
| `--umap_for_plots` default `X_umap_scvi`, `--umap_color_by_embeddings` default `X_umap_pca,X_umap_scvi` | no defaults: unset `--umap_for_plots` = `X_umap` (the UMAP of the clustered graph), unset `--umap_color_by_embeddings` = every UMAP built (`X_umap_pca`, then scVI, Harmony, Seurat in the order of the graphs); a given UMAP that is not built stops the run at start-up (user decision 2026-12-15) | same scVI dependency as #3 |
| `--name` fallbacks (`stage`, `scdownstream`, `markers`, `reference`) | as in §2: no prefix when unset; `project_name` = stage name; model name `reference` | no "scdownstream"; no doubled names |
| `help` boolean | `help` `String?`, default null, config-only | `--help <param>` must work (§5.1) |
| number params (integer or number in the schema, BigDecimal in Groovy) | `Float`, schema defaults with a decimal point | the typed params block; `Double` / `BigDecimal` can't be declared (§5.1) |
| `--markers_uns_key` (read only by the marker export; presto, COSG and enrichment hard-coded `rank_genes_groups`) | `--markers_key`: enum `rank_genes_groups` (default, the combined table), `rank_genes_groups_presto`, `rank_genes_groups_cosg`; names the entry enrichment, the markers JSON and the report tables read | one uns entry per method plus the combined table (§2; user decision 2026-12-16) |
| `markers_sep` in the downstream group | common to `downstream` and `differential_genes` | used by both |
| `species` documented for qc_clustering | `downstream` only | only read there |
| `pca_n_comps` / `neighbors_n_pcs` checked in every stage | `qc_clustering` only | only used there |
| `scvi_*` architecture params in `annotate` (`n_hidden`, `n_layers`, `n_latent`, `dispersion`, `gene_likelihood`, `max_epochs`, covariates) | not in the `annotate` schema; **`scvi_query_max_epochs` stays** | query mode takes the architecture from the model, but uses the query epochs |
| missing schema bounds | `hvg_span` / `train_hvg_span` minimum, `train_test_fraction` exclusive 0–1, `scvi_n_*` minimums (`integration_hvgs` keeps no minimum: 0 = automatic, negative = all genes, as `n_hvgs`; user decision 2026-12-11) | checked by the schema instead of Groovy |
| automatic-filtering N-MAD multipliers hard-coded in `scanpy/filter` (2.5 below / 5 above the median for genes, counts and mito %) | `--filtering_nmads_{genes,counts}_{lower,upper}`, `--filtering_nmads_mito_upper` (defaults as in the fork); no mito lower multiplier, since the mito lower bound was never applied | user decision 2026-12-04 |
| figure size, DPI and font size hard-coded per template | common `--figure_width` / `--figure_height` (unset: each plot keeps its own size), `--figure_dpi` (120), `--figure_fontsize` (18), passed to every process that saves a matplotlib plot | user decision 2026-12-04; one setting for all plots |

**Checks ported from the fork** (with typed params, the `paramAsBoolean` / `as Integer` helpers
go):
- `validateInputParameters` (qc_clustering): `--scvi_model` needs `scvi` (the `base_adata`
  checks go; `--scanvi_model` needs `scanvi` and `scanvi` needs `scvi` go with `scanvi` as an
  integration method, user decision 2026-12-11);
- `validatePcaParameters` (`neighbors_n_pcs ≤ pca_n_comps`): qc_clustering only; new with 4d:
  `seurat_dims ≤ pca_n_comps` with `seurat` and `--seurat_normalization_method lognormalize`
  (Seurat then integrates the stage's PCA; `SEURAT_NORMALIZE` checks it again);
- `validateTrainParameters` (step 8: `checkTrainModelsParameters`): `train_test_fraction` in
  (0, 1), min/max cells per label ≥ 1 (both by the schema), `train_celltypist_mini_batch` needs
  `train_celltypist_use_sgd`, `--train_label_col` required; warnings: `--train_final_on_all false`
  and `--train_test_split_by` are ignored without `--train_evaluate`;
- `validateAnnotateParameters` (step 9: `checkAnnotateParameters`): `--celltypist_model` or
  `--scanvi_model` required; the scANVI model is an existing file named `model.pt`;
  `annotate_subset_col` and `annotate_subset_values` go together (at least one non-empty value);
  the annotate parameters are the `annotate_options` group (`annotate_batch_col` `batch`,
  `annotate_symbol_col` `index`, `annotate_subset_col`, `annotate_subset_values`, defaults as in
  the fork);
- `validateMarkersParameters` (downstream): `--markers_method` names presto and/or COSG,
  `--markers_rank_by auc` needs presto, `cosg` needs COSG, `--markers_min_cosg_score` needs COSG;
  new with step 6: `--markers_key` must be an entry the run writes (`rank_genes_groups_presto`
  needs presto, `rank_genes_groups_cosg` needs COSG), and `--species mouse` needs
  `--ortholog_hcop_directory`;
- `validateInputSamplesheet`: replaced by `filtered` being required in the samplesheet schema.

**New checks** (deviation from the fork, which had none): `--input` and `--outdir` in every
stage; `--diffgenes_contrasts`, `--diffgenes_group_col` and `--diffgenes_sample_col` in
`differential_genes`. The contrasts file is read by column name, not by position; contrast ids
are unique, and `exclude_samples_col` / `exclude_samples_values` are set together. Its first step
(`ADATA_CHECKCONTRASTS`) checks the object against the contrasts: `layers["counts"]`, the group,
sample, variable, blocking and exclude columns, target and reference present in the variable
column and different, the exclude column constant per sample, the variable and blocking columns
constant within each sample × group (otherwise decoupler splits a sample into several profiles
that DESeq2 would treat as replicates; user decision 2026-12-17), no separator in a file-safe group
or contrast name and no two contrast ids with the same file-safe name; it warns on numeric blocking
columns, which DESeq2 models as continuous covariates (user decision 2026-12-16; §9).
`--doublet_removal` with `--doublet_detection none` fails at start-up in `qc_clustering` (the fork
ran without removing anything). `--figure_width` and `--figure_height` are set together or not at all.

The docs get a **migration note** from the fork: `--base_adata` / `--train_adata` → `--input`,
`--name` → `--project_name`, `--train_name` → `--train_model_name`, `--multiqc_title` → the title
from `--project_name`, the samplesheet `ambient_correction` and `min_counts_cell` changes, the
removed parameters, and that one `params.yml` per stage is now required (other stages'
parameters fail).

### 5.4 Parameter → stages

The schema groups follow this table (where the fork reads each parameter, at `794a37e`).
Stages: QC = `qc_clustering`, DS = `downstream`, DG = `differential_genes`, TR = `train_models`,
AN = `annotate`.

| Parameters | Stages |
|---|---|
| `stage`, `input`, `outdir`, `project_name`, `save_intermediates`, `publish_dir_mode`, `memory_scale`, `email`, `email_on_fail`, `plaintext_email`, `hook_url`, `max_multiqc_email_size` (completion email), `monochrome_logs`, `validate_params`, `version`, `figure_width`, `figure_height`, `figure_dpi`, `figure_fontsize`, `pipelines_testdata_base_path`, `trace_report_suffix`, institutional config params (`help`, `help_full`, `show_hidden` are `config_only`, §5.1) | common |
| `metadata`, `metadata_sample_col`, `force_obs_cols`, `duplicate_var_resolution`, `aggregate_isoforms`, QC options, doublet/ambient options, `n_hvgs`, `hvg_flavor`, `hvg_span`, `pca_n_comps`, `neighbors_n_pcs`, `integration_methods`, `integration_hvgs`, `scvi_model`, `seurat_integration_method`, `seurat_normalization_method`, `seurat_dims`, `seurat_k_weight`, `seurat_seed` (user request 2026-12-14), `clustering_resolutions`, `cluster_neighbors`, `multiqc_config`, `multiqc_logo`, `multiqc_methods_description` | QC |
| `celltypist_model`, `scanvi_model` | QC, AN |
| `scvi_n_latent`, `scvi_n_hidden`, `scvi_n_layers`, `scvi_dispersion`, `scvi_gene_likelihood`, `scvi_max_epochs`, `scvi_categorical_covariates`, `scvi_continuous_covariates` | QC, TR |
| `scvi_query_max_epochs` | QC, TR, AN |
| `report_max_celltype_labels`, `umap_for_plots` | QC, DS, AN |
| `umap_color_by`, `umap_color_by_embeddings` | QC, DS |
| `report_table_row_limit`, `markers_sep` | DS, DG |
| `selected_clustering`, `species`, `enrich_*`, `ortholog_hcop_directory`, `markers_*` (except `markers_sep`) | DS |
| `diffgenes_*` | DG |
| `train_*` | TR |
| `annotate_*` | AN |

## 6. Data hand-off between processes

- **h5ad only.** Processes pass AnnData as `.h5ad`. No `.pkl`, `.npy` or pickled pandas objects
  between processes.
- **The CellTypist model is the only `.pkl`** anywhere in the pipeline, as input, output,
  intermediate or published file: produced by `celltypes/celltypist_train` and accepted by
  `--celltypist_model`, because `.pkl` is CellTypist's own model format. No other tool's model or
  result is stored as a pickle (scVI/scANVI models stay `model.pt` files, scvi-tools' format); a
  new exception needs a `DESIGN.md` change.
- **The RDS hand-offs inside `SEURAT_INTEGRATION`** (user decisions 2026-12-14):
  `ANNDATA_TO_SEURAT` passes the Seurat object it built from the h5ad (HVG counts and log
  data, `pca`, batch, per-cell totals) to `SEURAT_NORMALIZE`, which passes the split, normalised
  object (SCT assay with its models and residuals, or the scaled data, plus the PCA) to
  `SEURAT_INTEGRATELAYERS`, each as an `.rds`. SCTransform's models cannot go through an h5ad,
  and splitting the conversion from the normalisation keeps the steps separate (user decision
  for modularity). The RDS files stay in the work directory and are never published, not even
  with `--save_intermediates` (SCTransform is not stored, §12); no process outside this
  subworkflow reads or writes an RDS between processes. A new exception needs a `DESIGN.md`
  change.
- **Fragments.** A module that adds results to an object writes either the full object (when the
  next step needs it) or a slim **fragment** h5ad holding its new obs columns and obsm entries,
  with empty `X`. A fragment may cover a subset of the base's cells and genes (e.g. scVI runs on
  the HVGs after zero-count cells are removed). var/obsp/uns fragments are added only when a
  consumer needs one, with a change to the merge module. **uns fragments** (step 6, user
  decision 2026-12-16): downstream's marker, enrichment and LIANA steps write fragments holding
  their top-level uns entry and the input's full obs index (they remove no cells);
  `ADATA_ADD_OBS_OBSM` copies their uns entries, with `ext.overwrite` applying to uns too.
- **Parity rule for fragments**: a fragment carries every obs/obsm entry the fork's merge copied
  into the output (the fork merges the tool's full output without key filters). Dropping one
  (e.g. the unused `X_emb`, scvi-tools' `_scvi_batch` / `_scvi_labels`) is a listed change in §9.
- **`.pkl` side outputs nothing reads** (pca, umap, leiden, hvgs, merge, scvi/scanvi in the fork)
  are dropped, not converted.
- **One merge module**: `ADATA_ADD_OBS_OBSM` (already h5ad-based in the fork) adds fragments to the
  base object by cell name. As in the fork, the base is reduced to the cells that every fragment
  has, with a warning giving the count (INTEGRATE and annotate's subset depend on this); with
  `ext.overwrite` false, entries the base already has are kept. With no fragments (a sample for
  which no tool produced one) it passes the base through unchanged; the module test covers this.
  Change on the way: it reads fragments with `anndata.io.read_elem` (obs, obsm) instead of
  `read_h5ad`. It replaces `ADATA_EXTEND`; CellTypist results are merged once. Two more
  per-alias options from the fork, used by `annotate` (step 9): `ext.remove_unused_categories`
  (drop the categories without cells after the base is cut to the fragments' cells) and
  `ext.added_obs_tsv` (also write `<prefix>_added_obs.tsv`, the cells × the obs columns copied
  from the fragments). The fork's `ext.obs_prefixes` / `ext.obsm_keys` filters are not ported:
  they depended on parameters, and the fragments hold only the keys to add.
- Read only what is needed from large inputs (`backed="r"`, `anndata.io.read_elem`).
- **One anndata generation** for every h5ad step (§7). No `None` values in an h5ad written by our
  templates.

## 7. Containers

- **Base image**: `docker.io/gcfntnu/scanpy:1.11.4`
  (`@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44`, amd64, pushed
  2025-08-26; confirm with `docker buildx imagetools inspect`): python 3.11, scanpy 1.11.4,
  anndata 0.12.2, pandas 2.3.2, numpy 2.2.6. Every h5ad step runs on it or on an image built
  `FROM` it, except the listed exceptions.
- **Own images** (`docker.io/nhecker/*`, Dockerfiles in `containers/`, rules in
  `containers/README.md`, ported from the fork):
  - `scanpy-ukdri-suite:1.11.4-1` (FROM the base): CellTypist, COSG, LIANA+, g:Profiler,
    PyDESeq2, Quarto with papermill and nbconvert (needed by `quarto render -P`), upsetplot.
  - `scanpy-ukdri-suite:1.11.4-2` (FROM the base, pinned by digest): `1.11.4-1` plus
    `scikit-image==0.25.2` for scrublet (see below); used by scrublet from step 3 on, and by
    every module on the suite image from step 4a on (user decision 2026-12-07: one suite image;
    celltypist 1.6.3 and upsetplot 0.9.0 are the same in both tags, and the `pip list` diff
    shows only scikit-image with its dependencies and httpx 0.28.1 → 0.29.0).
  - The existing tags are used unchanged where possible (parity with the fork).
    Removing the packages of not-ported tools (mygene, hugo-unifier; scds, SoupX) is a later
    rebuild with a new tag. harmonypy (Harmony, 4c) and Seurat / glmGamPoi (Seurat integration,
    4d) are used again.
- **Exceptions** to "built FROM the base":
  - `docker.io/nhecker/seurat-ukdri-suite:5.5.1-1` for decontX and the Seurat integration
    (`anndata/to_seurat`, `seurat/normalize`, `seurat/integratelayers`; Seurat, sctransform and glmGamPoi therefore
    stay in it): a micromamba image with R 4.5,
    because anndataR needs R ≥ 4.5 and the base has R 4.4.1; anndataR pinned to 1.2.1 so it
    writes no nullable strings. R modules pin their `environment.yml` from
    `containers/seurat-ukdri-suite/environment.yml`.
  - scVI/scANVI (checked 2026-12-11): CPU `community.wave.seqera.io/library/scvi-tools:1.3.3--df115aabdccb7d6b`
    (docker) and `scvi-tools:1.3.3--5f405cffe4bb52f5` (its Singularity build), python 3.13; GPU
    under `-profile gpu` `ghcr.io/scverse/scvi-tools:py3.12-cu12-1.3.3-` (the trailing dash is
    part of the tag), python 3.12. Both: scvi-tools 1.3.3, anndata 0.12.1, pandas 2.3.1, numpy
    2.2.6, lightning 2.5.2, no scanpy (the templates must not import it). The container is
    chosen by `task.accelerator`. The conda env pins pandas explicitly: anndata 0.12.x on
    conda-forge sets no upper bound on pandas.
  - Harmony runs on `scanpy-ukdri-suite:1.11.4-2` with `harmonypy==0.0.10` (bioconda; not on
    conda-forge). harmonypy ≥ 0.1.0 returns the corrected matrix as cells × PCs, and scanpy
    1.11.4's `harmony_integrate` transposes it again, so the pin must stay with scanpy 1.11.x.
  - MultiQC on its BioContainer (`multiqc:1.30`, no h5ad).
- **Moving off Wave images**: `scanpy/scrublet` and `anndata/getsize` (h5ad steps) and
  `custom/collectsizes` (TSV, Wave pandas 2.2.3) move to the base or the suite image.
  `sc.pp.scrublet` without a threshold imports `skimage.filters.threshold_minimum` (scanpy 1.11.4
  `_scrublet/core.py`), and the base has no scikit-image as far as its build history shows:
  the base has none, so scrublet runs on `scanpy-ukdri-suite:1.11.4-2`, which adds
  `scikit-image==0.25.2` (the fork's Wave pin).
- **Rules**: pin every tool version; pin images by digest, written digest-only
  (`<image>@sha256:<digest>`) with the tag in a `// <image>:<tag>` comment directly above, because
  Singularity/Apptainer reject a reference with both a tag and a digest; a changed image gets a
  new tag; each module's `environment.yml` matches its image; images are `linux/amd64`.
- **Accepted differences between images and conda** (user decision 2026-12-04): a version the
  image has but neither conda nor PyPI provides (or a build conda cannot provide on every
  platform, such as MKL) is not hidden: the module's `environment.yml` pins
  the nearest release with the same code and says so in a comment, the difference is listed in
  `containers/README.md`, and test snapshots leave that version out. Current cases: anndata2ri
  `2.1.dev4` (image, pip from git) vs `2.0` (conda) in `adata/readrds`; MKL (images) vs OpenBLAS
  (conda), which can change scrublet's doublet calls and the last digits of CellTypist's confidence
  scores, so tests do not assert on them.
- **Container check** (fork A7.5): `tests/containers/check_containers.sh` resolves every
  `container` reference against its registry and fails on any miss, on
  `CONTAINER_REGISTRY_MISSING`, on Docker Hub references pinned by a mutable tag only, and on a
  reference with both a tag and a digest or without a matching tag comment; a tag that no longer
  points at the pinned digest is a warning. Run per PR and nightly.

## 8. Nextflow, module and subworkflow standards

The agent files hold the details; these are the rules a review checks.

- **Nextflow ≥ 26.10, strict syntax** (default parser since 26.04; `NXF_SYNTAX_PARSER=v1` is
  never used). Nothing listed as deprecated or removed on
  https://docs.seqera.io/nextflow/deprecations is used, and nothing discouraged either: core
  operators only (below). The gate is `scripts/check_nextflow.sh`, run by CI:
  `nextflow lint` on the whole repo with no errors **and no warnings** (lint itself exits 0 on
  warnings, so the script reads its JSON summary), plus a grep for every construct below that
  lint does not report. Lint reports the strict-syntax errors and only some deprecations
  (`Channel.`, implicit `it`, `shell:`, `when:`, `echo`, workflow handlers in config); tested
  lint-clean on 26.10.3: `file` qualifiers, `storeDir`, `baseDir`, `Channel.from`,
  `nextflow.enable.dsl` / `.strict`, `listFiles()`, `manifest.defaultBranch` / `.author`,
  `process.when` / `ext.when`, `publishDir`, `.out`, `|` / `&`, `set` / `tap`, `params.*` outside
  `main.nf` and config, legacy `params.x = ...` declarations, Groovy-typed locals, every legacy
  operator (none of them is reported by lint); the grep also
  covers the project rules (`nextflow.enable.types` and any other `nextflow.enable.*`, e.g. the
  template's deprecated `configProcessNamesValidation`; `channel.topic`). A `withName:` selector
  that matches no process only gives a warning at run time, so a CI stub run fails on that
  warning (§10). In detail:
  - **strict-syntax errors**: `import` and `class` in scripts, `for` / `while` / `switch`,
    `x++` / `x--` (also as statements), spread `*list`, assignments inside expressions,
    interpolated, multi-line and dollar-slashy strings (plain regex literals are fine), implicit
    environment variables in Groovy (`${PWD}` → `env('PWD')`, but not in a process, where
    `env()` gives the launch directory: there `\$PWD` in the shell text),
    soft casts `(Map) x` (→ `x as Map`), `final` and multiple declarations, top-level statements
    mixed with declarations, `workflow.onComplete {}` at the top level of a script (inside a
    workflow, as in `PIPELINE_COMPLETION`, it is fine), `include ... addParams(...)`, unquoted
    `env FOO`, config files with functions or statements outside closures;
  - **deprecated or removed**: `Channel.` (→ `channel.`), `Channel.from`, implicit `it`, the
    `file` qualifier (→ `path`), `baseDir` (→ `projectDir`), process `shell:` and `when:`,
    `storeDir`, `echo` (→ `debug`), `-entry`,
    `nextflow.enable.dsl` / `.strict`, `manifest.defaultBranch`, `manifest.author` (→
    `manifest.contributors`), workflow handlers in config files, `Path.listFiles()` (→
    `listDirectory()`);
  - **discouraged, also not used**: `PROC.out.x` in pipeline code (→ assign the call:
    `hvgs = SCANPY_HVGS(...)`, `hvgs.versions`; nf-test's `process.out` is not affected), the
    `|` and `&` workflow operators, `set` / `tap`, `params.*` outside the entry workflow, the
    `output {}` block and the config files (§5.1), legacy `params.x = ...` declarations in
    scripts, `publishDir` (→ workflow outputs, below), global variables in a process;
  - **project rule**: no `process.when` config setting and no `ext.when`, although the
    deprecation notes suggest `process.when` as the replacement for `when:`; optional steps are
    skipped in the workflow;
  - **core operators only** (decision 2026-12-01): `collect`, `combine`, `filter`, `flatMap`,
    `groupBy`, `join`, `map`, `mix`, `reduce`, `subscribe`, `unique`, `until`, `view`. Every
    other operator is legacy and not used. Replacements:

    | Legacy | Core replacement |
    |---|---|
    | `branch` | one `filter` (+ `map`) per case, plus a catch-all `filter` + `subscribe { … error(…) }` |
    | `multiMap` | per-sample values as extra elements of one input tuple (one `map`) |
    | `groupTuple` | `groupBy` on `(key, value)` (never a 3-element tuple: it means `(key, size, value)`); paired values grouped as `[key, [id, file]]` and unzipped after `toSorted` |
    | `collectFile` | `custom/collateversions` (versions) or `custom/writefile` (other text), fed by `collect(flat: false)` + `map` + `toSorted` |
    | `toList` | `reduce([]) { acc, v -> acc + [v] }` (emits `[]` on empty input; `collect` emits nothing); queue channels only, so a possible value channel goes through `flatMap { v -> [v] }` first; optional files as plain values (`x ? file(x) : []`) |
    | `ifEmpty` | decide in Groovy from the typed values which channel to pass (e.g. `channel.value([])`), or `reduce` with a seed (queue channels only) |
    | `flatten`, `transpose` | `flatMap` over a guaranteed list: the module declares `path('*.x', arity: '1..*')`, or the closure wraps a single `Path` |
    | `concat` | `mix` (order is not defined) |
    | `first` | a value channel from the start (`channel.value`) |
    | `combine(by:)`, `cross` | `combine` + `filter` on the key (one-to-many); `join` only when each key occurs once on each side |
    | `merge` | carry both values in one tuple upstream |
    | `set`, `tap` | assignment |
    | `count`, `min`, `max`, `sum`, `toSortedList` | `reduce` with a seed (emits the seed on empty input; queue channels only) or `collect` + `size()`, `toSorted()`, `inject` |

    `groupBy` returns an unordered `HashBag`, and `collect` an `ArrayBag` that flattens tuples
    unless `flat: false` (§5.1). A module that takes a list of files sorts it by staged name in
    its template where order matters (as the fork's merge and `ADATA_ADD_OBS_OBSM` templates
    do); a list paired with another list (e.g. sample ids) is grouped and sorted as pairs, never
    one list alone. `collect(flat: false)` and
    `join(by: 0, failOnMismatch:, failOnDuplicate:)` are options of untyped code; they are
    allowed until static typing is adopted. The grep for legacy operator
    names would also hit Groovy collection methods of the same name, so Groovy code avoids
    them too: `[0]` / `[-1]` instead of `first()` / `last()`, `as List` instead of `toList()`,
    `inject` instead of `sum()`, `size()` instead of `count()`, `toSorted()` instead of
    `min()` / `max()`, `+` instead of `String.concat()`, `[i] = x` instead of `List.set()`, and no
    `flatten()`, `transpose()`, `take()`, `collate()` or `tap()`;
  - **not used yet**: static typing (typed processes and workflows, records,
    `nextflow.enable.types`, out of preview in 26.10). Adopting it is a later `DESIGN.md` change.
  - **versions**: every process writes `versions.yml`, except the two utility modules
    (`custom/collateversions`, `custom/writefile`); callers mix the `versions` emits (no topic
    channels for now). Each stage collates them with `CUSTOM_COLLATEVERSIONS`:
    - signature: `path(versions, stageAs: 'versions/versions_*.yml')` (the `collect()`ed files;
      they are all called `versions.yml`), `val(stage)`; `emit: yml`
      (`<stage>_software_mqc_versions.yml`); not called `versions`, so it is never mixed into
      `ch_versions`;
    - content, as the fork's `softwareVersionsToYAML`: a map keyed on the short process name (the
      last `:` token), identical entries merged, differing versions of one tool joined as `"a, b"`
      (sorted, so channel order can't change it) with a warning (§9), plus
      `Workflow: {<manifest.name>: v<version>[-g<sha7>], Nextflow: <version>}` read from the `workflow`
      built-in in the template (part of the task hash), plus its own entry under its short process
      name (e.g. `COLLATE_REPORT_VERSIONS` for the alias). MultiQC reads `{group: {tool: version}}`,
      and nft-utils' `removeNextflowVersion` removes `Workflow.Nextflow`, so the key names stay;
    - **one published collation per stage**, at the end. A stage whose report or MultiQC lists
      the versions adds an earlier call through an alias (e.g. `COLLATE_REPORT_VERSIONS`) as
      the report's input, as the fork does in differential_genes, annotate and train_models;
      the report's own versions are only in the published file. (The ported differential_genes,
      train_models and annotate reports list no versions; they are in `pipeline_info/`.) qc_clustering gets the same
      earlier collation for MultiQC (a change: the fork collated once and never collected
      MultiQC's own versions, so the published file now also lists MultiQC).
- **Publishing**: workflow outputs (stable since 25.10), no `publishDir` anywhere. Stage
  workflows emit every channel that is published; the entry workflow's `publish:` section and
  the `output {}` block in `main.nf` give each a `path` (the layout in `docs/output.md`);
  intermediates are published only with `--save_intermediates` (`enabled` in their output
  entry); of the versions files only the collated `<stage>_software_mqc_versions.yml` is
  published, under
  `pipeline_info/`, written by `CUSTOM_COLLATEVERSIONS` (replacing the template's
  `collectFile(storeDir: ...)`). `nextflow.config` keeps
  `outputDir = params.outdir` and sets `workflow.output.mode = params.publish_dir_mode`. Confirmed
  on 26.10.3 with nf-test snapshots, MultiQC and the versions file (§5.1).
- **MultiQC** (`modules/local/multiqc`): starts from the spike's module (MultiQC 1.30
  BioContainer pinned by digest, `environment.yml` `bioconda::multiqc=1.30`, §7), not from the
  Wave 1.35 image of the nf-core 4.2.2 template. Its one input is:

  ```groovy
  tuple val(meta), path(multiqc_files, stageAs: "?/*"), path(multiqc_config, stageAs: "?/*"),
        path(multiqc_logo), path(replace_names), path(sample_names), val(title_prefix)
  ```

  That is the nf-core module's six tuple elements plus a 7th, `title_prefix` (e.g. "QC and
  clustering"). It passes `--title "<title_prefix>: <meta.id>"`, where the workflow sets `meta.id`
  to `--project_name` or the stage name (so an unset project gives "QC and clustering:
  qc_clustering"), and its `withName:` entry sets `ext.prefix = { "${meta.id}_multiqc_report" }`
  (`<project_name or stage>_multiqc_report.html`; a per-call setting from `meta`, not a parameter).
  Its stub creates the `<prefix>_plots/` directory when the last staged config that sets
  `export_plots` sets it to `true` (a later config overrides an earlier one), where real MultiQC skips it if nothing is plotted, so stub and real
  snapshots differ there. A user
  `--multiqc_config` is added after the pipeline's default config, as in the fork
  (`--config default --config custom`), not used instead of it.
- **Versions in heredocs and `writeLines` are quoted** (`multiqc: "1.30"`) in every module that
  writes `versions.yml` that way (MultiQC, the report modules, R templates): nf-test's YAML reader
  turns an unquoted `1.30` into `1.3`.
- **Modules** (`modules/local/<tool>/<subtool>/`): one template call in `script:` (exceptions: the
  report modules call `quarto render`, `modules/local/multiqc` the `multiqc` command line); `stub:`
  that touches every output and writes a real `versions.yml`; `environment.yml` pinned; `meta.yml`;
  `tests/main.nf.test` with a real and a stub test; no `params.*`; no `when:`; no `.pkl`; values
  that affect results come from process inputs or a named, commented constant at the top of the
  template (a port keeps the fork's value, e.g. Leiden's `n_iterations`); values that come from
  parameters arrive as process inputs; an unset optional one arrives as `''` for a `val` input
  (`x != null ? x : ''`; a null process input fails at launch), which the template treats as
  unset, and as `[]` in the `path` input's slot (`[[], []]` for a separate
  `tuple val(meta2), path(x)` input such as scVI's reference model, `[meta, h5ad, []]` inside
  the sample tuple such as decontX's `unfiltered`); an optional `path` input declares no
  `arity`; `task.ext.*` carries only per-call settings (prefixes, fixed per-alias options such
  as `ADATA_ADD_OBS_OBSM`'s `ext.overwrite`); per-sample values are extra elements of the
  sample's input tuple (`tuple val(meta), path(h5ad), val(min_genes), …`) at every call site,
  never separate `val` inputs fed by parallel channels. A `null` inside a tuple does not fail
  but renders as the text `null`, so the tuple-building `map` turns null into `''` (after
  `sampleOrGlobal`). The fork's `"false"` sentinel for an unset upper threshold (`max_genes`,
  `max_counts`) becomes `''`, a listed port change (§9). Both utility modules are exempt from the
  `versions.yml` rule; `custom/writefile` is also exempt from the template, stub, container and
  `environment.yml` rules (below). `custom/collateversions`' stub runs its template (an exception
  to "a stub never calls the template"), so stub pipeline tests show a missing
  `ch_versions.mix(...)` as a missing key; stub runs therefore need `python3` with PyYAML: a
  container or conda profile, or installed on the runner (CI's selector check runs
  `-profile test -stub` without containers, since the images would fill the runner's disk).
- **`exec:` exception, `custom/writefile` only**: input `tuple val(name), val(text)`, output
  `path(name), emit: file`; the `exec:` block writes `task.workDir.resolve(name).text = text`, with
  `executor 'local'` (otherwise grid executors log a fallback warning for every process) and fixed
  `cpus 1`, `memory 100.MB` (otherwise the generic resources, scaled by `--memory_scale`, are
  checked against the launch host and can fail the run). It runs
  inside Nextflow, so it has no template, container, `environment.yml`, `versions.yml` or
  `withName:` entry, and **no `stub:` block** (`-stub` runs the `exec:` code; a stub block fails,
  §5.1). It keeps a `meta.yml` (`tools: nextflow`) and an nf-test whose real and stub tests assert
  the same text. A workflow that writes several files includes it once per use with an alias
  (a process can be called only once per workflow). Any other `exec:` module needs a `DESIGN.md`
  change.
- **Subworkflows** (`subworkflows/local/<name>/main.nf`, the utils subworkflows included): values
  as `take:` arguments, no `params.*`; `versions` from every module mixed and emitted; a test in
  `tests/main.nf.test`; an option that cannot run fails clearly instead of producing nothing.
- **Workflows**: one per stage, values as `take:` arguments from `main.nf` (no `params.*`); the
  `main.nf` entry workflow calls `PIPELINE_INITIALISATION` before and `PIPELINE_COMPLETION` after
  every stage workflow; versions from every process are collated; no unused imports, channels or
  `take:` inputs; the parameter summary (`paramsSummaryMap`, computed in the entry workflow and
  passed to the stage workflow and `PIPELINE_COMPLETION`) uses the stage's schema, never a
  hard-coded `nextflow_schema.json`.
- **Config**: every `withName:` selector matches a process; `withName:` entries hold `ext.*` and
  resource settings only (no `publishDir`); params used outside config closures coerced
  explicitly (§5.1).
- **Reports**: one Quarto report per stage; MultiQC in `qc_clustering` (QC metrics, scrublet,
  cell counts per step). The docs say that the Quarto reports are the view for the other stages.

## 9. Fixes applied during the port

Fork findings on kept code that are fixed as the code is ported; each fix gets a test.

| Fork finding | Fix |
|---|---|
| #3 clustering silently depends on the scVI graph | `--cluster_neighbors` follows the graph that was built; clear error otherwise |
| #3a bare `except:` in `enrich.py` | catch only g:Profiler's network/HTTP errors; anything else fails the task |
| #4c unpinned `pip:` envs (`decoupler/*`; `pydeseq2/differential_genes` is already pinned at `bb5dd9f`) | pinned conda dependencies matching the images (decoupler 2.1.1, as in the base image) |
| #14, #16, #17a, #18 | duplicate, dead and inconsistent params and dead code not ported (§3, §5) |
| #19 no completion in downstream / differential_genes | every stage runs `PIPELINE_COMPLETION` (called by `main.nf`) |
| #20 incomplete versions | versions from every process, `<stage>_software_mqc_versions.yml` per stage |
| #22 no post-filter QC / MultiQC in later stages | `QC_FILTERED` not ported; reports documented as the view |
| #23 `.pkl` hand-offs | h5ad fragments (§6) |
| #25 `GET_.*_SIZE` publishDir without path | no `publishDir`; every workflow output has a `path` in the `output {}` block (§8) |
| #26 empty `versions.yml` in stubs, `ADATA_EXTEND` without stub | real versions in every stub; `-profile test -stub` runs end to end |
| #53 command-line params are Strings | typed params block; explicit coercion in config code outside closures |
| #12 scrublet edited in place | local module (§4); `${prefix}_distributions.png` declared as an output and the stub touches the same name |
| scrublet, getsize, collectsizes leave their Wave images | run on the base/suite image (§7); scrublet scores may differ slightly from the fork (scanpy 1.11.2/python 3.12 → 1.11.4/python 3.11), so doublet calls and cell counts with `--doublet_removal` are compared with a tolerance in the parity check |
| decontX layer dropped by `ADATA_UNIFY` unless `counts_layer` points at it | the `ambient_corrected_decontx` layer survives unify. This changes the output object only: corrected counts reach `X` only with `ambient_corrected_integration`, as in the fork |
| `AMBIENT_RNA_REMOVAL` selectors match nothing | config selectors match the real names |
| automatic cell filtering removes every cell when `pct_counts_mt` has median and MAD 0 (no `MT-` genes, or mostly zero MT counts as in single-nucleus data): the N-MAD upper bound is 0 and the test is `pct < 0` (fork PLAN #48 says it removes nothing) | `SCANPY_FILTER`: without MT genes, the mito criterion is skipped with a warning (recorded in `uns` and the MultiQC text); in automatic mode an N-MAD mito upper bound ≤ 0 falls back to `--max_mito_percentage`. Changes results only for samples the fork emptied (bookkeeping aside: without MT genes, zero-count cells no longer fail the mito test but are still removed as empty cells, so `n_outliers` / `obs["outlier"]` can differ) |
| `SCANPY_FILTER` read `max_mito_percentage` with `int()` (a decimal crashed) | read with `float()`; the parameter is a `Float` |
| unused process inputs (`SCANPY_FILTER` `symbol_col`, `ANNDATA_GETSIZE` `size_type`, always `"cells"`) | dropped |
| `CELDA_DECONTX`: an `unfiltered` file named like the QC'd input (e.g. `<id>_raw.h5ad` with `--doublet_detection none`) collides when staged | the background is staged as `background/*`. No effect on results |
| unsupported samplesheet file types: rejected by the schema pattern (no directories possible); duplicated sample ids: not checked | file type checked when the run starts (a directory is Matrix Market); duplicated sample ids rejected by the samplesheet schema |
| `SCANPY_EXPORT_MARKERS` emits no versions; finalize subworkflows emit none | all emit versions |
| contrasts unpacked by position | read by column name |
| legacy operators on the kept path (`collectFile` ×13, `toList` ×5, `multiMap` ×4, `groupTuple` ×3 (plus the six in `FINALIZE_QC_ANNDATAS`, replaced by the fragment merge, §6), `branch` ×2 (the third, in quality_control, goes with CellBender), `transpose`, `ifEmpty`, `set`, `combine(by:)`) | core operators (§8); `collectFile` → `custom/collateversions` / `custom/writefile`; `multiMap` → extra tuple elements in 4 module signatures, with `''` instead of the `"false"` sentinel for unset upper thresholds; `combine(by:)` → `combine` + `filter`; `ADATA_SPLITCOL` output `arity: '1..*'`. No effect on results |
| collated versions read with SnakeYAML turned `1.10` into `1.1` | `CUSTOM_COLLATEVERSIONS` loads the files as strings (`yaml.BaseLoader`), so versions stay as written |
| one short process name with differing versions of a tool: duplicate YAML keys (the last wins) | `CUSTOM_COLLATEVERSIONS` writes `"a, b"` (sorted) and prints a warning |
| nf-core template: `--plaintext_email` never took effect (the exception was created, not thrown); the sendmail logo block produced an empty mail; `-stub` puts `true` into `args` (a "positional argument" warning on every stub run); the template has no `imNotification` for `--hook_url` | fixed in the local utils copies; `imNotification` taken from the fork's copy, with its doubled "vv" version fixed |
| `ADATA_UNIFY` with a `symbol_col` column (not `index`): `--duplicate_var_resolution make_unique` fails on duplicate symbols (the symbol column read from an h5ad is categorical, and a categorical index cannot take `var_names_make_unique`'s new names); `--aggregate_isoforms` fails when writing (the index keeps the column's name but no longer equals it, which anndata refuses) | before `var_names_make_unique`, an index with duplicates becomes plain strings; before writing, the index name is dropped when anndata's own equality test with that column fails. Both steps do nothing on inputs that worked in the fork (checked against the fork's template on the test fixtures) |
| `ADATA_UNIFY`: the check that a label column holds no `unknown` values before a custom `unknown_label` is mapped to `unknown` tested the cell names (`"unknown" in adata.obs["label"]`), so it never fired (fork PLAN #37); the replace used `inplace=True` on a column taken from `obs`, which stops working under pandas copy-on-write | the values are checked; when the column already holds `unknown`, both values become `unknown` as in the fork, now with a warning (user decision 2026-12-07). The replace is an assignment (same result with pandas 2.3). No effect on results. #37's label collisions (`to_Florent_case` turns "CD4+ T cells" and "CD4- T cells" both into `Cd4_t_cell`) are kept for parity |
| `counts_layer` other than `X` with `ambient_corrected_integration` and decontX: decontX writes the corrected counts to `X`, and `ADATA_UNIFY` then sets `X = layers[counts_layer]`, silently replacing them with the raw counts | `AMBIENT_CORRECTION` sets `meta.counts_layer = 'X'` for the samples whose corrected counts replace `X`, so unify keeps them; samples without decontX, or with the corrected counts in the `ambient_corrected_decontx` layer, are unchanged (user decision 2026-12-07). Changes results only for samples with both settings (the fork silently ignored the correction there) |
| `ADATA_MERGE` with the `ambient_corrected_decontx` layer kept by `ADATA_UNIFY` (row above): anndata's outer join fills a layer that some samples lack with zeros for the others (decontX off, or writing to `X`, for single samples) | a layer is kept only when every sample has it; otherwise it is dropped with a warning naming the samples without it (user decision 2026-12-07). Does not arise in the fork (its unify removed every layer) |
| `SCANPY_LOG_NORMALIZE`: scanpy's `log1p` stores `uns["log1p"]["base"] = None`, written as an HDF5 `null` element that anndata < 0.12 cannot read (CLAUDE.md); `SCANPY_PCA` stores `None` in `uns["pca"]["params"]` with `mask_var` and no `highly_variable` | the `None` entries are left out (`uns["log1p"]` stays, empty; scanpy reads `.get("base")`, so natural-log behaviour is unchanged). No effect on results |
| `SCANPY_LEIDEN` `plot_umap` input with its plot and MultiQC outputs: the only call passes `false` | not ported (dead) |
| `scanpy/hvgs` conda env without scikit-misc (the default `seurat_v3` failed under conda); `scanpy/leiden` env pinned python-igraph 0.11.8, the image has 0.11.6 | conda envs pin the image's versions (scikit-misc 0.5.1, python-igraph 0.11.6, leidenalg 0.10.2, umap-learn 0.5.9.post2) |
| `ADATA_MERGE` writes an outer-join object (all genes) and a gene-intersection `.pkl` that nothing reads, and an `integrate` output that, without `--base_adata` (not ported), is a symlink to the inner object, read by `INTEGRATE` | only the inner (gene intersection) merge is written; `INTEGRATE` (step 4c) reads it directly. No effect on results |
| scVI/scANVI findings #28–#39 | re-checked at `794a37e` (step 4c): #28–#36 are fixed in the fork code (PR #30) and ported as they are; #37 (unify labels) stays as in the row above; #38 see the next rows; #39 belongs to the reports (step 5) |
| #38 the scVI `model.pt` is published only with `--save_intermediates` (the docs say always) | `combine/integrate/scvi/model.pt` and `combine/integrate/scanvi/model.pt` are always published. The paths drop the fork's extra folder (`combine/integrate/scvi/scvi_model/model.pt`, `…/scanvi/scanvi_model/model.pt`); a published scANVI model reused as `--scanvi_model` therefore gives columns `scanvi:scanvi` (the name is the model's folder) |
| the fork's `INTEGRATE` subworkflow runs scVI/scANVI and four other methods whose results never reach the output | scVI is the `SCVI_INTEGRATION` subworkflow (HVG subset → scVI, trained or a query on `--scvi_model`); Harmony is one module call in `qc_clustering`; Seurat is the `SEURAT_INTEGRATION` subworkflow (4d); BBKNN and ComBat are not ported |
| `scanvi` in `--integration_methods` trains scANVI from this run's scVI model (needs ≥ 2 known labels) or maps onto `--scanvi_model` | scANVI is label transfer only: it runs when `--scanvi_model` is given, onto the merged object (all genes), independent of scVI; training scANVI (`from_scvi` / `scratch`, kept in the module) belongs to `train_models` (user decision 2026-12-11) |
| `SCANPY_HARMONY` applies `log1p` (and its own PCA) to the already log-normalised HVG matrix (a double log), writes only `X_emb`, and its result never reaches the output | Harmony corrects the stage's `X_pca` (`basis X_pca`, `adjusted_basis X_pca_harmony`), and gets its own graph and UMAP (`neighbors_harmony`, `X_umap_harmony`); user decision 2026-12-11. Changes results (the fork's Harmony output was unused) |
| cells removed before scVI by a separate `SCANPY_FILTER` call (`min_counts` 1 on the summed log-normalised HVG `X`, and `pct_counts_mt < 100`); none removed in query mode | removed inside the scVI/scANVI templates: cells with no raw counts on the genes the model reads, with a warning giving the count; `ADATA_ADD_OBS_OBSM` cuts the base to those cells as before. This also applies in query mode (`--scvi_model`, and scANVI label transfer with `--scanvi_model`), where the fork removed none, so label transfer alone can now remove cells from the output. Nearly the same cells as the fork (the fork also dropped cells with counts whose log-normalised HVG sum was below 1, and cells whose log-normalised HVG signal was all mitochondrial); the same cells on the test data |
| `SEURAT_INTEGRATION` (one module): Seurat v4 anchors (`FindIntegrationAnchors` / `IntegrateData`), always CCA, SCTransform on all genes of the whole object read into R, the whole object written back with `obsm["X_emb"]`, which never reaches the output | the `SEURAT_INTEGRATION` subworkflow (user decisions 2026-12-11 / 2026-12-14): `ANNDATA_TO_SEURAT` (reads the stage HVGs' counts and log data, `X_pca`, the batch and the per-cell totals over all genes into a Seurat object, independent of the normalisation) → RDS (§6) → `SEURAT_NORMALIZE` (split by batch; SCTransform v2 on the HVG counts with the all-gene totals as its covariate, or the stage's log-normalised HVGs and `X_pca` with `--seurat_normalization_method lognormalize`; `--seurat_seed`) → RDS → `SEURAT_INTEGRATELAYERS` (Seurat v5 `IntegrateLayers`, `--seurat_integration_method rpca` (default) or `cca`). R reads only the elements it needs; the result is a fragment with `X_seurat_<method>`, with its own graph and UMAP. With SCTransform, cells without counts on the HVGs are removed (as for scVI); a batch of 30 cells or fewer (Seurat's `k.score`) or too small for `--seurat_k_weight` / `--seurat_dims`, or counts beyond R's sparse-matrix limit (checked by `ANNDATA_TO_SEURAT` before loading), stop the run before normalisation with a clear message; too few anchor cells for `k.weight` stop the integration step with one. Changes results (the fork's Seurat output was unused) |
| QC report (`scanpy/report` `SCANPY_GENERATE_REPORT_QC`, `scdownstream_qc_clustering_report.qmd`): plot cells use QC and doublet columns, `X_pca` and `uns` entries without checking them (`--doublet_detection none` fails the render); the Clusters section is hard-wired to `X_umap_scvi`; only PCA and scVI UMAPs are known; "scdownstream" in the title and citation | `REPORT_QC_CLUSTERING` (`report/qc_clustering`, step 5; user decisions 2026-12-15): a missing key skips its plot or section with a note; Clusters on `--umap_for_plots`; the comparison UMAPs are every UMAP built (Harmony and Seurat included); CellTypist and scANVI labels in their own sections (#39 is already fixed in the fork's QC report: it selects `celltypist:` and `scanvi:`); no scANVI UMAP; tools cited from the run's tool list, the same list as the MultiQC methods description (incl. decontX from the per-sample runs). Computation unchanged |
| MultiQC: `report_section_order` keys that match no section (`QC plots`, `merged`, `scvi`, …) while the real sections (scrublet, doublet removal, upset) are unordered; MultiQC's own versions never collected | the section order keyed on the ids the modules write; MultiQC gets the versions collated so far (`COLLATE_MULTIQC_VERSIONS`), and the published versions file also lists MultiQC and the report (§8) |
| downstream runs silently empty: presto writes no h5ad with fewer than 2 groups, LIANA writes none with one group or when it finds no interaction (its error is swallowed), and the run exits 0; nothing checks `--base_adata` | `ADATA_CHECKINPUT` checks the input first (`X`, the `--selected_clustering` column with at least 2 groups, unique gene names, the given UMAP keys) and fails clearly; presto and COSG fail clearly with fewer than 2 groups; LIANA with no interaction writes an empty `liana_res` with a warning and the report says so (user decision 2026-12-16) |
| COSG merges its scores into presto's `uns["rank_genes_groups"]` and re-sorts it (COSG runs after presto and depends on it); enrichment and LIANA run in a chain of full-object writes | presto and COSG run independently, in parallel, each writing its own entry (`rank_genes_groups_presto`, `rank_genes_groups_cosg`) as an uns fragment; `MARKERS_COMBINE` builds the fork's combined table once as `rank_genes_groups` (same merge and ordering); enrichment and LIANA write fragments too (the marker export writes the JSON); one merge and one publish (user decisions 2026-12-16). The combined table equals the fork's |
| g:Profiler results nested in `uns["rank_genes_groups"]["enrich"]`, always from `rank_genes_groups`; LIANA also written as `.pkl` | `uns["enrich_gprofiler"]` (`params`, `results` per group) from the `--markers_key` entry; no LIANA `.pkl` (§6) |
| downstream report (`scdownstream_analysis_report.qmd`): reads the LIANA object instead of the published one; hard-wired to `X_umap_scvi`; unguarded keys (an enrichment `KeyError` for a NaN group); unquoted `CLUSTERING_NAME` (breaks on `:`); "scdownstream" naming | `REPORT_DOWNSTREAM` (`report/downstream`) on the published object, with the QC report's fixes (guards with notes, UMAP defaults from the object, label sections, citations from the run's tool list, quoted `-P` values); marker tables from `--markers_key`. Computation unchanged |
| `SCANPY_ENRICH` and `SCANPY_EXPORT_MARKERS` without stubs; export without versions; "scdownstream" in the export's method summaries | stubs and versions everywhere; neutral method summaries |
| differential_genes skips silently: a group × contrast with too few samples or an absent level writes nothing, a level typo is skipped in every group, and with no result at all the report and JSON don't run while the run succeeds; a rank-deficient design in one group (e.g. a blocking variable confounded with the contrast) crashes the run; no checks at start | configuration errors stop the run at its first step (`ADATA_CHECKCONTRASTS`, §5.3); a fit that cannot run (too few samples per side, a level absent from the group, a rank-deficient design) is skipped with a warning and a status row with the reason, which the report shows; if no fit runs, the run fails with the reasons (user decision 2026-12-16). Fitted results unchanged |
| DE outputs carry the file-safe group names (`T cell` → `T_cell`) in the report and the JSON; two `collectFile` manifests map files to groups and contrasts; contrast values pasted into Python string literals | each fit writes a status row with the original group value, contrast and outcome, which the export and the report read (no manifests); contrast values reach the template as data, not code. File names stay file-safe |
| decoupler modules on unpinned `pip:` envs (#4c); empty stub versions (#26); a filter that removes every profile writes an empty object and the split then fails on missing output; NaN groups split into an empty `nan.h5ad`; "scdownstream" in the JSON's method summary and the report | conda envs pinned to the images (decoupler 2.1.1); real stub versions; a clear error when no profile passes the filter; NaN groups skipped with a warning; neutral naming, nf-core/scdownstream attributed in the report's citations |
| a numeric blocking column (e.g. an integer `batch`) crashes the DE fit: decoupler's pseudobulk turns every obs column into a category and formulaic then fails to encode it; decontX-corrected (non-integer) counts crash decoupler's sum and PyDESeq2 | the pseudobulk restores numeric dtypes, so a numeric blocking column is a continuous covariate, with a warning from the check (user decision 2026-12-16: keep the dtype, warn); non-integer counts are summed and then rounded for DESeq2, each with a warning; negative counts stop the run |
| DE report: hard-coded significance rule (padj < 0.05, \|log2FC\| > 1) unlike the JSON's parameters; gene names `NA` read as missing | the rule from `--diffgenes_report_padj` / `--diffgenes_report_min_logfc`, stated in the report; genes read as strings |
| scVI writes `obsm["X_emb"]` (a copy of `X_scvi`) and scvi-tools' `_scvi_batch` / `_scvi_labels` obs columns reach the output | not written (user decision 2026-12-11). No effect on results |
| `X_umap` is always a copy of the PCA UMAP (`ext.alias_key`), also when Leiden clusters on scVI | `X_umap` copies the UMAP of the clustering graph (user decision 2026-12-11); `SCANPY_UMAP` takes the alias as an input instead of `ext.alias_key`, because it now depends on parameters (§8) |
| integration ran first (log-normalisation, HVG subset, scVI, merge), and the stage's log-normalisation, HVGs and PCA then ran on the cells scVI kept | one log-normalisation for both; HVGs and PCA run on all merged cells, the fragments are added (which cuts the base to the cells scVI kept), and all neighbour graphs and UMAPs are computed after that, so every graph covers the same cells. Differs from the fork only when scVI drops cells (zero counts on the integration HVGs); the pipeline test drops none |
| `train_models`: `--train_counts_layer` defaults to `X`, so a reference written by this pipeline (log values in `X`, counts in `layers["counts"]`) is trained on log values with only a warning | unset = `layers["counts"]` when present, else `X`; `X` or a layer name still forces one (user decision 2026-12-17) |
| `train_models`: settings passed as `ext.*` read from `params` (`paramAsBoolean` for booleans), the evaluate/final-on-all logic repeated in three `publishDir` closures, `collectFile` for the versions | typed parameters passed as module inputs; the workflow decides which models are final and `main.nf`'s `output {}` publishes them |
| `train_models`: the evaluation scored the predict outputs, which were full objects with the true labels | `CELLTYPES_CELLTYPIST` and `SCVITOOLS_SCANVI` write slim fragments, so the test predictions are first added to the test split (`ADATA_ADD_CELLTYPIST_TEST`, `ADATA_ADD_SCANVI_TEST`); the report lists no software versions (they are in `pipeline_info/`) |
| `SCVITOOLS_SCANVI` (`scratch`, `from_scvi`) crashes in torch BatchNorm when the last training mini-batch holds one cell (scANVI passes `train_size=0.9`, so scvi-tools only warns), e.g. 570 cells (513 training cells = 4 × 128 + 1) | the mini-batch size grows from 128 to the next size that leaves at least 3 cells in the last batch, only when needed (with a message); other cell counts and query mode train exactly as before |
| `MODEL_EVALUATE` wrote `n_cells` as a float (`85.0`) | an integer (`85`); the other metrics unchanged |
| `train_models` evaluation tables `models/evaluation/<method>/` and `models/evaluation/<name>_label_counts.tsv`: a second training in the same outdir overwrites them | everything under `models/evaluation/<name>/` (review 2026-12-17, same reason as the report name) |
| `train_models` report `report/<name>_training_report.html`; the reference h5ad came from scANVI's input (the HVG subset) | `report/<name>_train_models_report.html` (user decision 2026-12-17); `models/<name>_reference.h5ad` is the prepared reference with all genes, the scANVI fragment added (`ADATA_ADD_OBS_OBSM`) |
| `annotate`: `ADATA_PREPANNOTATE` dropped this run's earlier prediction columns from the working copy (input `prediction_cols`), because the tools returned full objects; the merge copied only the columns named by `ext.obs_prefixes` / `ext.obsm_keys`, built from parameters | `CELLTYPES_CELLTYPIST` and `SCVITOOLS_SCANVI` write slim fragments, which the merge copies whole with `ext.overwrite`: same predictions, no `prediction_cols` input, no filters. The one extra key is scANVI's `label_input` (the query's own `label`, as in qc_clustering's scANVI output), which is also in the predictions TSV |
| `annotate`: the scANVI latent key `X_scanvi_<model>` came from `ext.latent_key`; the scVI architecture was passed as `ext.*` from `params` | `SCVITOOLS_SCANVI` takes the obsm key as an input (`latent_key`; qc_clustering and train_models pass `X_scanvi`, unchanged; user decision 2026-12-18); query mode takes the architecture from the model, as before |
| `annotate` report: the UMAP fallback was `X_umap_scvi`, `X_umap_pca`, `X_umap`; a `--umap_for_plots` missing from the input was replaced by the fallback with a note | unset: `X_umap` (the clustering graph's UMAP, §2), then `X_umap_scvi`, `X_umap_pca`, the UMAP plots skipped with a note when there is none; a given `--umap_for_plots` missing from the input stops the run at its first step (`ADATA_PREPANNOTATE`), as qc_clustering and downstream check it at start-up |
| `annotate`: the result went through `FINALIZE_H5AD_SIMPLE`, which emitted no versions; the report read the merge output and listed the software versions (a `collectFile` collation); the versions file was `nf_core_scdownstream_annotate_software_mqc_versions.yml` | `ADATA_PUBLISH` directly, and the report reads the published object (as in downstream); the report lists no versions; `pipeline_info/annotate_software_mqc_versions.yml` (§2) |
| `downstream` / `annotate`: an `--input` that is the h5ad the run publishes (`<outdir>/[<project_name>_]<stage>.h5ad`, e.g. annotating a result again in the same outdir) was silently overwritten, with a subset by the subset | stops at start-up with a message (review 2026-12-18) |

## 10. Tests and CI

- **Module tests**: every local module, real + stub, small inputs committed under `tests/` or from
  the pipeline test data.
- **Subworkflow tests**: every local subworkflow.
- **Pipeline tests**, one per stage, each with its own `--stage` and only that stage's parameters,
  each also with `-stub`:
  - `qc_clustering` from a small samplesheet: h5ad, `.h5` and Matrix Market rows, a decontX row
    with `unfiltered`, one per-sample override row, `--doublet_removal`, scVI + Harmony, CellTypist
    (built-in models need internet);
  - `qc_clustering` reference mapping with a small committed scVI/scANVI model (the fork has
    `tests/main_pipeline_reference_mapping.nf.test`);
  - `downstream`, `differential_genes` and `annotate` from small committed fixture h5ads; the
    differential_genes fixture has at least 2 pseudobulk samples per side (+ `contrasts.tsv`);
    the annotate fixtures include a CellTypist `.pkl` and a scANVI `model.pt` (committed, or from
    the train_models test);
  - `train_models` from a small annotated h5ad.
- **Small fixtures** (decision 2026-12-07): from step 4a on, new module and subworkflow tests use
  small committed fixtures (a few hundred cells, made by a committed script from the pinned
  nf-core test files), not full samples. The step-3 tests are cut down later on their own fix
  branch.
- **Parameter tests**: `--stage downstream --min_genes 200` fails naming `qc_clustering`; the same
  with the foreign param in a `-params-file`; `--flag false` on the command line is `false`;
  `--input x.h5ad` in downstream is not parsed as a samplesheet; `scripts/sync_params.py --check`
  passes.
- **Parity** (before `1.0.0`): the port and the fork at `bb5dd9f` on the same real dataset give
  the same cell counts per QC step, cluster assignments, marker tables and DE tables, apart from
  the changes in §5.3, §8 and §9 (scrublet compared with a tolerance; run once with
  `--doublet_detection none` for an exact comparison of everything downstream).
- **CI** (GitHub Actions, kept from the template): `nf-test.yml` (nf-test ≥ 0.9.4, the first release
  with strict-syntax support; `nf-test.config` sets `requires`) and `linting.yml` (incl.
  `sync_params.py --check` and `scripts/check_nextflow.sh`) on pushes to `feature/**` and `fix/**`
  and on PRs into `main`; nf-test with `-profile test,docker` (also conda and singularity on PRs
  into `main`), the selector check without containers (a push plus a PR runs CI twice; accepted);
  the container check per PR and nightly. The nf-core-only workflows are removed (`awstest.yml`,
  `awsfulltest.yml`, `branch.yml`, `release-announcements.yml`, `template-version-comment.yml`,
  `fix_linting.yml` / `fix-linting.yml`, `pr-comment.yml` (the template's PR-comment poster with
  a write token; its artifact steps in the kept `linting.yml` / `nf-test.yml` go too;
  `linting_comment.yml` was its nf-core 3.x name), `clean-up.yml`, `download_pipeline.yml`), with
  the matching lint ignores in `.nf-core.yml`. The other ignores (scaffold, nf-core tools 4.2.2;
  each is commented in `.nf-core.yml`):
  - `nextflow_config: [custom_config]` (no institutional configs; needed even with the
    `nf_core_configs` template feature skipped);
  - `nf_test_content` for the parameter tests and `tests/nextflow.config`;
  - `files_exist` for `branch.yml` and `pr-comment.yml` (removed CI workflows),
    `conf/test_full.config`, `tests/default.nf.test`, the three nf-core logos,
    `CODE_OF_CONDUCT.md` and `.github/ISSUE_TEMPLATE/config.yml` (only nf-core links); the other
    missing template files (`awstest.yml`, `awsfulltest.yml`, the igenomes configs) only warn;
  - `files_unchanged` for `linting.yml`, the issue / PR templates (`bug_report.yml`,
    `PULL_REQUEST_TEMPLATE.md`) and the adapted email / sendmail templates (`email_template.html`,
    `sendmail_template.txt`); `.prettierignore` keeps the template's block verbatim (lint checks
    it) with our entries after it;
  - `multiqc_config: [report_comment]`: lint accepts only a comment linking to
    `nf-co.re/<pipeline>/…/docs/output`, which does not exist for this pipeline (the whole check
    was ignored until the MultiQC step, §11 step 5).

  No `params.name` ignore (`--project_name`) and no `*.enabled` ignores (help-mode rule, §5.1).
- **nf-test in parallel** (two agents, or CI shards): each run uses its own `NFT_WORKDIR`; nf-test
  still writes `.nf-test/`, `.nf-test.log` and `.nf-test-*.nf` wrappers into the launch directory,
  which `.gitignore`, `check_nextflow.sh` and `sync_params.py` skip.
- **Selector check** (in `linting.yml`, from §11 step 3 on, when the first stage runs): a
  `-profile test -stub` run of one stage, without containers, fails if
  `.nextflow.log` contains "There's no process matching config selector". `main.nf` includes
  every stage's workflows, and selectors of included processes that a stage doesn't call do not
  warn, so one stage's run checks all selectors. nf-test does not surface this warning. The check
  depends on the template's `nextflow.enable.configProcessNamesValidation = false` (top level, and
  `true` in its `debug` profile) being removed, which turns the warning back on; the
  `nextflow.enable.*` grep enforces that.

## 11. Workflow and port order

- **Agents**: all code through `module-developer` (modules, templates, report templates,
  `containers/`, the container check script, the `withName:` entries of `conf/modules.config`)
  and `nextflow-dsl2` (everything else: `main.nf`, workflows, subworkflows, params, schemas and
  generated files, `nextflow.config`, `conf/*.config` except the `withName:` entries of
  `conf/modules.config`, test configs and pipeline tests, CI workflows, `nf-test.config`,
  `.nf-core.yml`, `modules.json`, `scripts/` and the local copies of the nf-core utils
  subworkflows).
- **Review loop**: after each implementation both agents review the branch in their own scope plus
  the interface; findings go back to the owning agent until no `blocking` or `should-fix` findings
  are left (or the maintainer accepts them); then docs, CHANGELOG, commit, push. See `CLAUDE.md`.
- **Git**: one `feature/<topic>` or `fix/<topic>` branch per step, off `main`; never commit to
  `main`; the maintainer opens the PRs.
- **Port order** (one branch each; each ends with the review loop, a stub run and the test
  profile where the machine allows):
  1. `feature/params-spike` (done, 2026-12-02): the parameter mechanism and the workflow-output
     questions on a minimal throwaway pipeline. Not merged; its findings are in §5.1, §8 and §10,
     and its code (modules, utils copies, `sync_params.py`, `check_nextflow.sh`, tests) is the
     starting point for step 2.
  2. `feature/scaffold` (steps 2 and 3 of the original order, merged 2026-12-02): the nf-core
     4.2.2 template (§1), CI trimmed, identity, licence/credits; the template code brought up to
     §8 (`manifest.nextflowVersion`, no `manifest.defaultBranch`, workflow outputs instead of
     `publishDir`, the template's named pipeline workflow folded into the `main.nf` entry
     workflow, the four nf-core components turned into local copies, §4); the parameter
     mechanism (`sync_params.py`, the common parameter group, typed params), the utils
     subworkflows, stage dispatch (every stage stops with "not yet ported"), completion, the
     params dump; `scripts/check_nextflow.sh` passing. Each later step adds the parameters,
     modules and checks it consumes (to the group of their stage set), so nothing exists before
     its consumer: `custom/collateversions`, the container check and the CI selector check come
     with step 3, MultiQC with step 5.
  3. `feature/load-and-qc`: readers (incl. Matrix Market), sample prep, QC metrics, scrublet,
     decontX, filtering, sizes. Until step 4, `qc_clustering` stops after QC: it publishes the
     per-sample filtered h5ads, the QC plots and the cell-count table, logs that integration and
     clustering are not ported yet, and succeeds.
  4. Integration and clustering, split into branches (decision 2026-12-07; 4d added 2026-12-11); together they
     fill in the AnnData contract (§2):
     - 4a `feature/unify-and-merge`: CellTypist (QC), `ADATA_ADD_OBS_OBSM`, unify, the gene
       upset plot, merge. Until 4b the stage ends after merging and publishes the merged h5ad.
     - 4b `feature/cluster-and-publish`: log-normalisation, HVGs, PCA, neighbours, UMAP, Leiden,
       publish (`[<project_name>_]qc_clustering.h5ad`); the PCA-only contract is complete.
     - 4c `feature/scvi-scanvi`: the `SCVI_INTEGRATION` subworkflow (scVI, reference mapping,
       GPU), Harmony, and scANVI label transfer with `--scanvi_model` (user decisions
       2026-12-11); clustering on `neighbors_scvi` by default, as in the fork.
     - 4d `feature/seurat-integration`: the `SEURAT_INTEGRATION` subworkflow (Seurat v5 RPCA or
       CCA, SCTransform or LogNormalize; user decisions 2026-12-11 / 2026-12-14).
  5. `feature/qc-clustering-report`: Quarto report (`REPORT_QC_CLUSTERING`) and MultiQC;
     stage 1 pipeline test. The report's amd64 image does not run on Apple Silicon, but Quarto
     from conda-forge renders natively there, so the real report tests also run locally with
     conda.
  6. `feature/downstream`.
  7. `feature/differential-genes`.
  8. `feature/train-models`.
  9. `feature/annotate`.
  10. `feature/docs`: README, usage, output, migration note; parity run.

## 12. Out of scope for now

Planned in the fork's `PLAN.md` and not part of the port: normalisation methods (Pearson
residuals, SCTransform as the stage normalisation; SCTransform is used only inside the Seurat
integration and is not stored, §9), gene symbols from a GTF, the doublet-detection stage split and further
doublet methods, the pandas 3 / anndata 0.13 migration, marker genes at large scale, custom
mitochondrial gene lists, a skip option for enrichment. Each comes as its own feature branch with a
`DESIGN.md` update.

Planned after step 6 (user decision 2026-12-16): **enrichment with decoupler** instead of
g:Profiler: ORA on each group's marker genes and GSEA on each group's ranked genes, with the
leading-edge genes of each significant gene set; gene sets from MSigDB via decoupler (needs
internet, as g:Profiler) plus optional user GMT files; results as their own uns entries
(`enrich_decoupler_*`), next to the marker entries.

Candidate (step 7 plan, 2026-12-16): **shrunken log fold changes** in `differential_genes`
(PyDESeq2 `lfc_shrink`) as an extra column, for ranking and the volcano plots; the fork reports
unshrunken log2FC only.

Later candidate (user, 2026-12-11): a `map_to_atlas` special stage. It maps a smaller, processed
dataset (a stage output) onto a large annotated atlas with scArches-style surgery, i.e. scvi-tools
query training on the atlas's scVI/scANVI model. It produces the query in the atlas latent space and
label transfer, and optionally a joint object with a joint graph and UMAP. It is not part of
`qc_clustering`, and it replaces the fork's `--base_adata` extension (not ported, §3).
