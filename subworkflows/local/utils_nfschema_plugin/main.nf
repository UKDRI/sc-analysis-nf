//
// Subworkflow that uses the nf-schema plugin to print the help, validate the parameters and
// render the parameter summary (local copy of nf-core utils_nfschema_plugin, for nf-schema 3:
// the schema is the stage's schema from `validation.parametersSchema`, set in
// conf/stage_params.config)
//

include { paramsSummaryLog   } from 'plugin/nf-schema'
include { validateParameters } from 'plugin/nf-schema'
include { paramsHelp         } from 'plugin/nf-schema'

workflow UTILS_NFSCHEMA_PLUGIN {

    take:
    validate_params // boolean: validate the parameters
    help            // string:  'true' for the help message, or a parameter name; null for none
    help_full       // boolean: show the full help message
    show_hidden     // boolean: show hidden parameters in the help message
    command         // string:  an example command of the pipeline

    main:

    if (help || help_full) {
        log.info(
            paramsHelp(
                parameter: help && help != 'true' ? help : null,
                command: command,
                showHidden: show_hidden,
                fullHelp: help_full,
            )
        )
        System.exit(0)
    }

    //
    // Print parameter summary to stdout. This will display the parameters
    // that differ from the default given in the JSON schema
    //
    log.info(paramsSummaryLog())

    //
    // Validate the parameters against the schema of `validation.parametersSchema`
    //
    if (validate_params) {
        validateParameters()
    }
}
