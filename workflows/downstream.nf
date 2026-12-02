/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { SPIKE_ECHO             } from '../modules/local/spike/echo'
include { CUSTOM_COLLATEVERSIONS } from '../modules/local/custom/collateversions'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow DOWNSTREAM {

    take:
    h5ad            // string: path to the qc_clustering h5ad
    markers_n_genes // integer

    main:
    ch_versions = channel.empty()

    //
    // MODULE: one call with global values (the spike module's second value is unused here)
    //
    echo = SPIKE_ECHO(
        channel.value([[id: 'downstream'], file(h5ad, checkIfExists: true), markers_n_genes, ''])
    )
    ch_versions = ch_versions.mix(echo.versions)

    //
    // MODULE: versions of every process of the stage (published)
    //
    versions = CUSTOM_COLLATEVERSIONS(ch_versions.collect(), 'downstream')

    emit:
    echo         = echo.txt     // channel: [ val(meta), path(txt) ]
    versions_yml = versions.yml // channel: path(downstream_software_mqc_versions.yml)
}
