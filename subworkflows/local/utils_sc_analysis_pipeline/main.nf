//
// Subworkflow with functionality specific to the ukdri/sc-analysis-nf pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN   } from '../utils_nfschema_plugin'
include { completionEmail         } from '../utils_nfcore_pipeline'
include { completionSummary       } from '../utils_nfcore_pipeline'
include { imNotification          } from '../utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE   } from '../utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE } from '../utils_nextflow_pipeline'
include { samplesheetToList       } from 'plugin/nf-schema'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: display version and exit
    validate_params   // boolean: validate the parameters against the stage's schema
    nextflow_cli_args //    list: positional nextflow CLI args
    help              //  string: 'true' or a parameter name to display the help; null for none
    help_full         // boolean: display the full help message
    show_hidden       // boolean: show hidden parameters in the help message
    stage             //  string: the stage to run, or null
    supplied_params   //    list: names of the parameters given on the command line or in -params-file
    input             //  string: --input (the samplesheet in qc_clustering), or null
    stage_checks      //     map: the values the cross-parameter checks of every stage and of the selected stage read

    main:

    //
    // Print version and exit if required
    //
    UTILS_NEXTFLOW_PIPELINE(
        version,
        workflow.profile.tokenize(',').contains('conda'),
    )

    //
    // Reject a missing or unknown stage and the parameters of other stages
    // (not with --help, which works without a stage)
    //
    if (!help && !help_full) {
        def param_stages = new groovy.json.JsonSlurper().parseText(file("${projectDir}/assets/param_stages.json", checkIfExists: true).text)
        checkStageParameters(stage, supplied_params, param_stages)
    }

    //
    // Print the help or the parameter summary, and validate the parameters
    //
    def command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/apptainer/conda> --stage <stage> --input <input> --outdir <OUTDIR>"
    UTILS_NFSCHEMA_PLUGIN(
        validate_params,
        help,
        help_full,
        show_hidden,
        command,
    )

    //
    // Check parameter combinations the schema cannot express
    //
    checkFigureParameters(stage_checks)
    if (stage == 'qc_clustering') {
        checkQcClusteringParameters(stage_checks)
    }

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE(
        nextflow_cli_args
    )

    //
    // The samplesheet (qc_clustering only; the other stages pass --input on as a path)
    //
    ch_samplesheet = channel.empty()
    if (stage == 'qc_clustering') {
        // the schema requires --input, but not with --validate_params false
        if (!input) {
            error("--stage qc_clustering needs --input, the samplesheet (.csv)")
        }
        ch_samplesheet = channel.fromList(samplesheetToList(input, "${projectDir}/assets/schema_input.json"))
    }

    emit:
    samplesheet = ch_samplesheet // channel: [ val(meta), path(filtered), path(unfiltered) or [] ]; empty outside qc_clustering
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email                  //  string: email address, or null
    email_on_fail          //  string: email address sent on pipeline failure, or null
    plaintext_email        // boolean: send a plain-text email instead of HTML
    outdir                 //  string: output directory
    monochrome_logs        // boolean: disable ANSI colour codes in log output
    max_multiqc_email_size //  string: largest MultiQC report attached to the email
    hook_url               //  string: incoming hook URL for messaging service, or null
    summary_params         //     map: parameter summary (paramsSummaryMap with the stage's schema)
    multiqc_report         // channel: path(report.html); empty in stages without MultiQC

    main:
    // subscribe, never getVal(): a report that is never produced (failure upstream) must not
    // block the completion handler
    def multiqc_reports = []
    multiqc_report.subscribe { report -> multiqc_reports.add(report) }

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports,
                max_multiqc_email_size,
            )
        }

        completionSummary(monochrome_logs)

        if (hook_url) {
            imNotification(summary_params, hook_url)
        }
    }

    workflow.onError {
        log.error("Pipeline failed. See the error message above and the .nextflow.log file.")
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Cross-parameter checks of every stage: the plot size is given in full or not at all
// (checks: a map of the values they read)
//
def checkFigureParameters(checks) {
    if ((checks.figure_width == null) != (checks.figure_height == null)) {
        error("--figure_width and --figure_height go together: set both, or neither to keep each plot's own size")
    }
}

//
// Cross-parameter checks of --stage qc_clustering (checks: a map of the values they read:
// doublet_detection, doublet_removal, pca_n_comps, neighbors_n_pcs, cluster_neighbors,
// integration_methods, scvi_model, seurat_integration_method, seurat_normalization_method,
// seurat_dims)
//
def checkQcClusteringParameters(checks) {
    if (checks.doublet_removal && checks.doublet_detection == 'none') {
        error("--doublet_removal needs a doublet detection method: set --doublet_detection scrublet, or leave out --doublet_removal")
    }
    if (checks.neighbors_n_pcs != null && checks.neighbors_n_pcs > checks.pca_n_comps) {
        error("--neighbors_n_pcs (${checks.neighbors_n_pcs}) cannot be larger than --pca_n_comps (${checks.pca_n_comps}): the PCA graph can only use PCs that were computed.")
    }
    def methods = integrationMethods(checks.integration_methods)
    if (checks.scvi_model && !methods.contains('scvi')) {
        error("--scvi_model requires scvi in --integration_methods.")
    }
    if (methods.contains('seurat') && checks.seurat_normalization_method == 'lognormalize' && checks.seurat_dims > checks.pca_n_comps) {
        error("--seurat_dims (${checks.seurat_dims}) cannot be larger than --pca_n_comps (${checks.pca_n_comps}) with --seurat_normalization_method lognormalize: Seurat integrates the stage's PCA.")
    }
    clusteringGraph(checks.cluster_neighbors, qcClusteringGraphs(methods, checks.seurat_integration_method))
}

//
// The integration methods of --integration_methods (comma-separated): trimmed, lower case,
// unique, in the given order; [] for 'none', null or ''. 'none' cannot be combined with methods
//
def integrationMethods(value) {
    def methods = (value ?: '').toString()
        .tokenize(',')
        .collect { method -> method.trim().toLowerCase() }
        .findAll { method -> method }
        .unique()
    if (methods.contains('none')) {
        if (methods.size() > 1) {
            error("--integration_methods none cannot be combined with integration methods: give none alone, or the methods without none")
        }
        return []
    }
    return methods
}

//
// The neighbour graphs --stage qc_clustering builds with the integration methods (their uns
// keys), the default clustering graph first: neighbors_scvi (scvi), neighbors_harmony (harmony),
// neighbors_seurat_<seurat_method> (seurat; seurat_method: --seurat_integration_method, rpca or
// cca), neighbors_pca (always). Seurat comes after Harmony, so adding seurat to a run does not
// change the default graph
//
def qcClusteringGraphs(methods, seurat_method) {
    def graphs = []
    if (methods.contains('scvi')) {
        graphs += ['neighbors_scvi']
    }
    if (methods.contains('harmony')) {
        graphs += ['neighbors_harmony']
    }
    if (methods.contains('seurat')) {
        graphs += ["neighbors_seurat_${seurat_method}".toString()]
    }
    return graphs + ['neighbors_pca']
}

//
// The neighbour graph Leiden clusters on: --cluster_neighbors when set (null or '' is unset),
// which must be one of the graphs that are built, otherwise the first of built_graphs (the
// default). Fails, listing the built graphs, on a graph that is not built.
//
def clusteringGraph(cluster_neighbors, built_graphs) {
    if (cluster_neighbors == null || cluster_neighbors == '') {
        return built_graphs[0]
    }
    if (!(cluster_neighbors in built_graphs)) {
        error("--cluster_neighbors '${cluster_neighbors}' is not a neighbour graph this run builds; the built graphs are: ${built_graphs.join(', ')}. Leave out --cluster_neighbors to cluster on ${built_graphs[0]}.")
    }
    return cluster_neighbors
}

//
// The per-sample value meta[key] from the samplesheet, or `global` where the samplesheet cell
// was left empty (null, '' or []). Explicit 0 and false are kept.
//
def sampleOrGlobal(meta, key, global) {
    def value = meta[key]
    if (value == null || value == '' || value == []) {
        return global
    }
    return value
}

//
// '' for an unset (null) value, which a process input renders as the text 'null' otherwise.
// Only null: 0 and false are kept (unlike `?:`).
//
def orEmpty(value) {
    return value != null ? value : ''
}

//
// The CellTypist models of --celltypist_model (comma-separated): an entry that ends in .pkl or
// contains a '/' is a local model file (it must exist), any other entry the name of a built-in
// model. Returns [names: [built-in names], files: [model files]]; both empty for null or ''.
//
def splitCelltypistModels(value) {
    def entries = value
        ? value.toString().tokenize(',').collect { entry -> entry.trim() }.findAll { entry -> entry }
        : []
    def names = entries.findAll { entry -> !(entry.endsWith('.pkl') || entry.contains('/')) }
    def files = entries
        .findAll { entry -> entry.endsWith('.pkl') || entry.contains('/') }
        .collect { entry -> file(entry, checkIfExists: true) }
    return [names: names, files: files]
}

//
// The obs columns ADATA_MERGE keeps even if not every sample has them, comma-separated:
// --force_obs_cols, 'sample', and the columns of the --metadata file (tab-separated, header
// row, read as ADATA_ADDMETADATA reads it: byte order mark removed, names trimmed) except its
// sample column. Unique, in that order; '' never occurs as a column.
// (force_obs_cols: string or null; metadata: path string or null)
//
def mergeForceObsCols(force_obs_cols, metadata, metadata_sample_col) {
    def metadata_cols = []
    if (metadata) {
        def header = file(metadata, checkIfExists: true).withReader { reader -> reader.readLine() } ?: ''
        metadata_cols = header
            .replace('\uFEFF', '')
            .split('\t')
            .collect { col -> col.trim() }
            .findAll { col -> col != metadata_sample_col }
    }
    def cols = (force_obs_cols ?: '').tokenize(',').collect { col -> col.trim() } + ['sample'] + metadata_cols
    return cols.findAll { col -> col }.unique().join(',')
}

//
// Fail on a missing or unknown stage, and on parameters that belong to other stages
// (param_stages: the parsed assets/param_stages.json)
//
def checkStageParameters(stage, supplied_params, param_stages) {
    def stages = param_stages.stages
    if (!stage) {
        error("Missing --stage: give one of ${stages.join(', ')}")
    }
    if (!(stage in stages)) {
        error("Unknown --stage '${stage}': give one of ${stages.join(', ')}")
    }
    def foreign = supplied_params
        .findAll { name -> param_stages.params.containsKey(name) && !(stage in param_stages.params[name]) }
        .toSorted()
    if (foreign) {
        def lines = foreign.collect { name -> "  --${name} (stage: ${param_stages.params[name].join(', ')})" }
        error(
            "Parameters of other stages are not accepted by --stage ${stage}:\n" + lines.join('\n') + "\nRemove them from the command line or the -params-file."
        )
    }
}
