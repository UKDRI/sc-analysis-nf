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
    input             //  string: --input (the samplesheet in qc_clustering, an h5ad in downstream), or null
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
    if (stage == 'downstream') {
        checkH5adInput(stage, input)
        checkDownstreamParameters(stage_checks)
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
// seurat_dims, umap_for_plots, umap_color_by_embeddings)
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
    def built_umaps = qcClusteringUmaps(methods, checks.seurat_integration_method)
    umapForPlots(checks.umap_for_plots, built_umaps)
    umapColorByEmbeddings(checks.umap_color_by_embeddings, built_umaps)
}

//
// The main input of a stage that starts from an h5ad: --input is set and names an .h5ad file.
// The stage's schema checks the same, but not with --validate_params false
//
def checkH5adInput(stage, input) {
    if (!input) {
        error("--stage ${stage} needs --input, an h5ad file (.h5ad)")
    }
    if (!input.toString().endsWith('.h5ad')) {
        error("--stage ${stage} needs an h5ad file (.h5ad) as --input, not ${input}")
    }
}

//
// Cross-parameter checks of --stage downstream (checks: a map of the values they read:
// markers_method, markers_rank_by, markers_min_cosg_score, markers_key, species,
// ortholog_hcop_directory). The marker methods to run, the score that orders the combined table
// and the table the consumers read must be computed by one of them, and a COSG score filter needs
// COSG scores in that table; a species other than human needs the HCOP ortholog tables for
// LIANA+ (with human they are not used, with a warning)
//
def checkDownstreamParameters(checks) {
    def supported_methods = ['presto', 'cosg']
    def methods = markersMethods(checks.markers_method)
    if (!methods) {
        error("--markers_method must name at least one method (${supported_methods.join(', ')}).")
    }
    def unsupported_methods = methods.findAll { method -> !(method in supported_methods) }
    if (unsupported_methods) {
        error("--markers_method: unsupported method(s) ${unsupported_methods.join(', ')}. Supported: ${supported_methods.join(', ')}.")
    }
    if (checks.markers_rank_by == 'auc' && !methods.contains('presto')) {
        error("--markers_rank_by auc requires presto in --markers_method (got ${checks.markers_method}): only presto computes the AUC.")
    }
    if (checks.markers_rank_by == 'cosg' && !methods.contains('cosg')) {
        error("--markers_rank_by cosg requires cosg in --markers_method (got ${checks.markers_method}).")
    }
    if (checks.markers_min_cosg_score != null && !methods.contains('cosg')) {
        error("--markers_min_cosg_score requires cosg in --markers_method (got ${checks.markers_method}).")
    }
    def key_method = [rank_genes_groups_presto: 'presto', rank_genes_groups_cosg: 'cosg'][checks.markers_key]
    if (key_method && !methods.contains(key_method)) {
        error("--markers_key ${checks.markers_key} requires ${key_method} in --markers_method (got ${checks.markers_method}): only the methods that run write their table. Leave out --markers_key to use rank_genes_groups, the combined table.")
    }
    if (checks.markers_min_cosg_score != null && key_method == 'presto') {
        error("--markers_min_cosg_score needs COSG scores in the --markers_key table: rank_genes_groups_presto has none. Use rank_genes_groups or rank_genes_groups_cosg, or unset --markers_min_cosg_score.")
    }
    if (checks.species != 'human' && !checks.ortholog_hcop_directory) {
        error("--species ${checks.species} requires --ortholog_hcop_directory: LIANA+ maps its human ligand-receptor resource onto ${checks.species} genes with the HCOP ortholog table human_${checks.species}_hcop_fifteen_column.txt.gz in that directory.")
    }
    if (checks.species == 'human' && checks.ortholog_hcop_directory) {
        log.warn("--ortholog_hcop_directory is not used with --species human: LIANA+ uses its human ligand-receptor resource as it is.")
    }
}

//
// The marker gene methods of --markers_method (comma-separated): trimmed, lower case, unique,
// in the given order; [] for null or ''
//
def markersMethods(value) {
    return (value ?: '').toString()
        .tokenize(',')
        .collect { method -> method.trim().toLowerCase() }
        .findAll { method -> method }
        .unique()
}

//
// The score that orders the combined marker table: --markers_rank_by when set (null or '' is
// unset), otherwise auc when presto runs, else cosg (methods: markersMethods)
//
def markersRankBy(markers_rank_by, methods) {
    if (markers_rank_by) {
        return markers_rank_by
    }
    return methods.contains('presto') ? 'auc' : 'cosg'
}

//
// The tools --stage downstream cites in its report: Scanpy, the marker methods that run
// (presto, COSG; methods: markersMethods), g:Profiler and LIANA+, which always run
//
def downstreamTools(methods) {
    return ['scanpy'] + ['presto', 'cosg'].findAll { method -> methods.contains(method) } + ['gprofiler', 'liana']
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
// The UMAPs (obsm keys) --stage qc_clustering builds with the integration methods: X_umap (a
// copy of the UMAP of the graph Leiden clusters on), X_umap_pca, then the UMAP of each
// integration graph in the order of qcClusteringGraphs: X_umap_scvi, X_umap_harmony,
// X_umap_seurat_<seurat_method>
//
def qcClusteringUmaps(methods, seurat_method) {
    def integrated = qcClusteringGraphs(methods, seurat_method)
        .findAll { graph -> graph != 'neighbors_pca' }
        .collect { graph -> graph.replaceFirst('^neighbors_', 'X_umap_') }
    return ['X_umap', 'X_umap_pca'] + integrated
}

//
// The UMAP of the report's default plots and clusters: --umap_for_plots when set (null or ''
// is unset), which must be one of built_umaps, otherwise X_umap. Fails, listing the built
// UMAPs, on a UMAP that is not built.
//
def umapForPlots(umap_for_plots, built_umaps) {
    if (umap_for_plots == null || umap_for_plots == '') {
        return 'X_umap'
    }
    if (!(umap_for_plots in built_umaps)) {
        error("--umap_for_plots '${umap_for_plots}' is not a UMAP this run builds; the built UMAPs are: ${built_umaps.join(', ')}. Leave out --umap_for_plots to use X_umap, the UMAP of the clustered graph.")
    }
    return umap_for_plots
}

//
// The UMAPs the report plots the --umap_color_by columns on: the entries of
// --umap_color_by_embeddings (comma-separated; trimmed, unique, in the given order) when set
// (null or '' is unset), each of which must be one of built_umaps, otherwise every built UMAP
// but X_umap (a copy of one of the others). Fails, listing the built UMAPs, on UMAPs that are
// not built.
//
def umapColorByEmbeddings(umap_color_by_embeddings, built_umaps) {
    def umaps = (umap_color_by_embeddings ?: '').toString()
        .tokenize(',')
        .collect { umap -> umap.trim() }
        .findAll { umap -> umap }
        .unique()
    if (!umaps) {
        return built_umaps.findAll { umap -> umap != 'X_umap' }
    }
    def missing = umaps.findAll { umap -> !(umap in built_umaps) }
    if (missing) {
        error("--umap_color_by_embeddings: ${missing.join(', ')} ${missing.size() == 1 ? 'is not a UMAP' : 'are not UMAPs'} this run builds; the built UMAPs are: ${built_umaps.join(', ')}. Leave out --umap_color_by_embeddings to use every UMAP built.")
    }
    return umaps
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

//
// The tools --stage qc_clustering cites in the MultiQC methods description, from its
// parameters: Scanpy, Leiden and MultiQC always; scrublet (doublet_detection 'scrublet'),
// CellTypist (celltypist_model set), scVI, Harmony, Seurat (methods: the integration methods),
// scANVI (scanvi_model set). decontX runs per sample (samplesheet override), so the stage
// workflow adds it when a sample ran it.
//
def qcClusteringTools(doublet_detection, celltypist_model, methods, scanvi_model) {
    def tools = ['scanpy']
    if (doublet_detection == 'scrublet') {
        tools += ['scrublet']
    }
    if (celltypist_model) {
        tools += ['celltypist']
    }
    tools += ['scvi', 'harmony', 'seurat'].findAll { method -> methods.contains(method) }
    if (scanvi_model) {
        tools += ['scanvi']
    }
    return tools + ['leiden', 'multiqc']
}

//
// In-text citation and reference of each tool the methods description can cite, in the order
// they are listed
//
def toolReferences() {
    return [
        scanpy: [
            citation: 'Scanpy (Wolf et al. 2018)',
            reference: 'Wolf, F. A., Angerer, P., & Theis, F. J. (2018). SCANPY: large-scale single-cell gene expression data analysis. Genome Biology, 19(1), 15. doi: <a href="https://doi.org/10.1186/s13059-017-1382-0">10.1186/s13059-017-1382-0</a>',
        ],
        scrublet: [
            citation: 'Scrublet (Wolock et al. 2019)',
            reference: 'Wolock, S. L., Lopez, R., & Klein, A. M. (2019). Scrublet: computational identification of cell doublets in single-cell transcriptomic data. Cell Systems, 8(4), 281-291.e9. doi: <a href="https://doi.org/10.1016/j.cels.2018.11.005">10.1016/j.cels.2018.11.005</a>',
        ],
        decontx: [
            citation: 'decontX (Yang et al. 2020)',
            reference: 'Yang, S., Corbett, S. E., Koga, Y., Wang, Z., Johnson, W. E., Yajima, M., & Campbell, J. D. (2020). Decontamination of ambient RNA in single-cell RNA-seq with DecontX. Genome Biology, 21(1), 57. doi: <a href="https://doi.org/10.1186/s13059-020-1950-6">10.1186/s13059-020-1950-6</a>',
        ],
        celltypist: [
            citation: 'CellTypist (Domínguez Conde et al. 2022)',
            reference: 'Domínguez Conde, C., Xu, C., Jarvis, L. B., Rainbow, D. B., Wells, S. B., Gomes, T., et al. (2022). Cross-tissue immune cell analysis reveals tissue-specific features in humans. Science, 376(6594), eabl5197. doi: <a href="https://doi.org/10.1126/science.abl5197">10.1126/science.abl5197</a>',
        ],
        scvi: [
            citation: 'scVI (Lopez et al. 2018)',
            reference: 'Lopez, R., Regier, J., Cole, M. B., Jordan, M. I., & Yosef, N. (2018). Deep generative modeling for single-cell transcriptomics. Nature Methods, 15(12), 1053-1058. doi: <a href="https://doi.org/10.1038/s41592-018-0229-2">10.1038/s41592-018-0229-2</a>',
        ],
        harmony: [
            citation: 'Harmony (Korsunsky et al. 2019)',
            reference: 'Korsunsky, I., Millard, N., Fan, J., Slowikowski, K., Zhang, F., Wei, K., Baglaenko, Y., Brenner, M., Loh, P., & Raychaudhuri, S. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. Nature Methods, 16(12), 1289-1296. doi: <a href="https://doi.org/10.1038/s41592-019-0619-0">10.1038/s41592-019-0619-0</a>',
        ],
        seurat: [
            citation: 'Seurat v5 (Hao et al. 2024)',
            reference: 'Hao, Y., Stuart, T., Kowalski, M. H., Choudhary, S., Hoffman, P., Hartman, A., et al. (2024). Dictionary learning for integrative, multimodal and scalable single-cell analysis. Nature Biotechnology, 42(2), 293-304. doi: <a href="https://doi.org/10.1038/s41587-023-01767-y">10.1038/s41587-023-01767-y</a>',
        ],
        scanvi: [
            citation: 'scANVI (Xu et al. 2021)',
            reference: 'Xu, C., Lopez, R., Mehlman, E., Regier, J., Jordan, M. I., & Yosef, N. (2021). Probabilistic harmonization and annotation of single-cell transcriptomics data with deep generative models. Molecular Systems Biology, 17(1), e9620. doi: <a href="https://doi.org/10.15252/msb.20209620">10.15252/msb.20209620</a>',
        ],
        leiden: [
            citation: 'Leiden (Traag et al. 2019)',
            reference: 'Traag, V. A., Waltman, L., & van Eck, N. J. (2019). From Louvain to Leiden: guaranteeing well-connected communities. Scientific Reports, 9(1), 5233. doi: <a href="https://doi.org/10.1038/s41598-019-41695-z">10.1038/s41598-019-41695-z</a>',
        ],
        multiqc: [
            citation: 'MultiQC (Ewels et al. 2016)',
            reference: 'Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics, 32(19), 3047-3048. doi: <a href="https://doi.org/10.1093/bioinformatics/btw354">10.1093/bioinformatics/btw354</a>',
        ],
    ]
}

//
// The in-text citations of the tools (keys of toolReferences; any order, unknown keys fail)
// as one sentence, '' for none. One line: it is inserted into a YAML block scalar
//
def toolCitationText(tools) {
    def citations = selectToolReferences(tools).collect { reference -> reference.citation }
    if (!citations) {
        return ''
    }
    def listed = citations.size() == 1 ? citations[0] : citations[0..-2].join(', ') + ' and ' + citations[-1]
    return "Tools used in the workflow included: ${listed}.".toString()
}

//
// The references of the tools (keys of toolReferences; any order, unknown keys fail) as HTML
// list items, '' for none. One line: it is inserted into a YAML block scalar
//
def toolBibliographyText(tools) {
    return selectToolReferences(tools).collect { reference -> "<li>${reference.reference}</li>" }.join(' ')
}

//
// The references of the given tools, in the order of toolReferences
//
def selectToolReferences(tools) {
    def references = toolReferences()
    def unknown = tools.findAll { tool -> !references.containsKey(tool) }
    if (unknown) {
        error("No citation for the tools ${unknown.join(', ')}")
    }
    return references.findAll { tool, _reference -> tool in tools }.collect { _tool, reference -> reference }
}

//
// The MultiQC methods description: the template mqc_methods_yaml (a path; the pipeline's
// assets/methods_description_template.yml or --multiqc_methods_description) filled in with the
// workflow metadata, the pipeline DOI, and the tool citations and bibliography of the run
//
def methodsDescriptionText(mqc_methods_yaml, tool_citations, tool_bibliography) {
    // Convert to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    meta["doi_text"] = ""
    if (meta.manifest_map.doi) {
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        def doi_refs = meta.manifest_map.doi.tokenize(",").collect { doi_ref ->
            def doi = doi_ref.replace("https://doi.org/", "").replace(" ", "")
            "(doi: <a href=\'https://doi.org/${doi}\'>${doi}</a>)"
        }
        meta["doi_text"] = doi_refs.join(", ")
    }
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = tool_citations
    meta["tool_bibliography"] = tool_bibliography

    def methods_text = mqc_methods_yaml.text

    def engine = new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
