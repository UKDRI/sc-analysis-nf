/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { SPIKE_ECHO                                        } from '../modules/local/spike/echo'
include { CUSTOM_COLLATEVERSIONS as COLLATE_REPORT_VERSIONS } from '../modules/local/custom/collateversions'
include { CUSTOM_COLLATEVERSIONS                            } from '../modules/local/custom/collateversions'
include { CUSTOM_WRITEFILE as WRITE_WORKFLOW_SUMMARY        } from '../modules/local/custom/writefile'
include { CUSTOM_WRITEFILE as WRITE_METHODS_DESCRIPTION     } from '../modules/local/custom/writefile'
include { MULTIQC                                           } from '../modules/local/multiqc'
include { paramsSummaryMultiqc                              } from '../subworkflows/local/utils_nfcore_pipeline'
include { methodsDescriptionText                            } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { sampleOrGlobal                                    } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { orEmpty                                           } from '../subworkflows/local/utils_sc_analysis_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow QC_CLUSTERING {

    take:
    ch_samplesheet              // channel: [ val(meta), path(h5ad) ]
    min_genes                   // integer, or null
    max_mito_percentage         // float
    multiqc_config              // string: path, or null
    multiqc_logo                // string: path, or null
    multiqc_methods_description // string: path, or null
    summary_params              // map: parameter summary of the stage

    main:
    ch_versions = channel.empty()

    //
    // MODULE: per-sample values (samplesheet override or global) as tuple elements
    //
    echo = SPIKE_ECHO(
        ch_samplesheet.map { meta, h5ad ->
            [
                meta,
                h5ad,
                orEmpty(sampleOrGlobal(meta, 'min_genes', min_genes)),
                orEmpty(sampleOrGlobal(meta, 'max_mito_percentage', max_mito_percentage)),
            ]
        }
    )
    ch_versions = ch_versions.mix(echo.versions)

    //
    // MODULE: versions listed in MultiQC (the published collation below adds MultiQC's own)
    //
    report_versions = COLLATE_REPORT_VERSIONS(ch_versions.collect(), 'qc_clustering')

    //
    // MODULE: MultiQC workflow summary and methods description
    //
    workflow_summary = WRITE_WORKFLOW_SUMMARY(
        channel.value(['workflow_summary_mqc.yaml', paramsSummaryMultiqc(summary_params)])
    )
    def methods_yaml = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    methods_description = WRITE_METHODS_DESCRIPTION(
        channel.value(['methods_description_mqc.yaml', methodsDescriptionText(methods_yaml)])
    )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = channel.empty()
        .mix(echo.txt.map { _meta, txt -> txt })
        .mix(report_versions.yml)
        .mix(workflow_summary.file)
        .mix(methods_description.file)
    // --multiqc_config is added to the pipeline's config, not a replacement (fork parity:
    // `--config default --config custom`; the module passes the list in this order)
    def multiqc_configs = [file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true)]
    if (multiqc_config) {
        multiqc_configs += [file(multiqc_config, checkIfExists: true)]
    }
    def multiqc_logo_file = multiqc_logo ? file(multiqc_logo, checkIfExists: true) : []
    multiqc = MULTIQC(
        ch_multiqc_files.collect().map { files ->
            [[id: 'qc_clustering'], files, multiqc_configs, multiqc_logo_file, [], []]
        }
    )
    ch_versions = ch_versions.mix(multiqc.versions)

    //
    // MODULE: versions of every process of the stage (published)
    //
    versions = CUSTOM_COLLATEVERSIONS(ch_versions.collect(), 'qc_clustering')

    emit:
    echo           = echo.txt                                       // channel: [ val(meta), path(txt) ]
    multiqc_report = multiqc.report.map { _meta, report -> report } // channel: path(html)
    multiqc_data   = multiqc.data.map { _meta, data -> data }       // channel: path(dir)
    multiqc_plots  = multiqc.plots.map { _meta, plots -> plots }    // channel: path(dir)
    versions_yml   = versions.yml                                   // channel: path(qc_clustering_software_mqc_versions.yml)
}
