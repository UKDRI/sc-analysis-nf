//
// Subworkflow with functionality specific to the ukdri/sc-analysis-nf pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN   } from '../utils_nfschema_plugin'
include { samplesheetToList       } from 'plugin/nf-schema'
include { completionEmail         } from '../utils_nfcore_pipeline'
include { completionSummary       } from '../utils_nfcore_pipeline'
include { imNotification          } from '../utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE   } from '../utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE } from '../utils_nextflow_pipeline'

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
    input             //  string: path to the stage's main input
    supplied_params   //    list: names of the parameters given on the command line or in -params-file

    main:

    //
    // Print version and exit if required
    //
    UTILS_NEXTFLOW_PIPELINE(
        version,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1,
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
    def command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --stage <stage> --input <input> --outdir <OUTDIR>"
    UTILS_NFSCHEMA_PLUGIN(
        validate_params,
        help,
        help_full,
        show_hidden,
        "",
        "",
        command,
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE(
        nextflow_cli_args
    )

    //
    // Parse the samplesheet (qc_clustering only; other stages pass --input on as a path)
    //
    ch_samplesheet = channel.empty()
    if (stage == 'qc_clustering') {
        ch_samplesheet = channel.fromList(samplesheetToList(input, "${projectDir}/assets/schema_input.json"))
    }

    emit:
    samplesheet = ch_samplesheet // channel: [ val(meta), path(h5ad) ], empty unless qc_clustering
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
// Per-sample value: the samplesheet cell if set, otherwise the global parameter.
// nf-schema gives an empty cell as [] (or null when the column is missing).
//
def sampleOrGlobal(meta, key, global) {
    def value = meta[key]
    return (value == null || value == '' || value == []) ? global : value
}

//
// An unset value as '' for a process input (a null in a tuple renders as the text 'null')
//
def orEmpty(value) {
    return value != null ? value : ''
}

//
// Generate methods description for MultiQC
//
def methodsDescriptionText(mqc_methods_yaml) {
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
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    def methods_text = mqc_methods_yaml.text

    def engine = new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
