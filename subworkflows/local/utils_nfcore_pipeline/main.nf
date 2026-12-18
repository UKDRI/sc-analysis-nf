//
// Subworkflow with utility functions specific to the nf-core pipeline template
// (local copy of nf-core utils_nfcore_pipeline, tools 4.2.2 template: no params read in
// functions; no softwareVersionsToYAML, which custom/collateversions replaces; the MultiQC
// report list collected with subscribe in PIPELINE_COMPLETION; --plaintext_email sends plain
// text; the reports written straight into pipeline_info/; imNotification for --hook_url
// from the fork's copy; getWorkflowVersion from utils_nextflow_pipeline;
// paramsSummaryMultiqc shows false and 0, and closes its N/A span correctly)
//

include { getWorkflowVersion } from '../utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW DEFINITION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow UTILS_NFCORE_PIPELINE {
    take:
    nextflow_cli_args // list: positional nextflow CLI args

    main:
    checkConfigProvided()
    checkProfileProvided(nextflow_cli_args)
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
//  Warn if a -profile or Nextflow config has not been provided to run the pipeline
//
def checkConfigProvided() {
    if (workflow.profile == 'standard' && workflow.configFiles.size() <= 1) {
        log.warn(
            "[${workflow.manifest.name}] You are attempting to run the pipeline without any custom configuration!\n\n" + "This will be dependent on your local compute environment but can be achieved via one or more of the following:\n" + "   (1) Using an existing pipeline profile e.g. `-profile docker` or `-profile singularity`\n" + "   (2) Using your own local custom config e.g. `-c /path/to/your/custom.config`\n\n" + "Please refer to the quick start section and usage docs for the pipeline.\n "
        )
    }
}

//
// Exit pipeline if --profile contains spaces
//
def checkProfileProvided(nextflow_cli_args) {
    if (workflow.profile.endsWith(',')) {
        error(
            "The `-profile` option cannot end with a trailing comma, please remove it and re-run the pipeline!\n" + "HINT: A common mistake is to provide multiple values separated by spaces e.g. `-profile test, docker`.\n"
        )
    }
    // Nextflow 26.10.3 adds the positional argument `true` for -stub / -stub-run
    def positional_args = workflow.stubRun ? nextflow_cli_args.findAll { arg -> arg != 'true' } : nextflow_cli_args
    if (positional_args) {
        log.warn(
            "The pipeline does not accept positional arguments. The positional argument `${positional_args[0]}` has been detected.\n" + "HINT: A common mistake is to provide multiple values separated by spaces e.g. `-profile test, docker`.\n"
        )
    }
}

//
// Get workflow summary for MultiQC (summary_params: paramsSummaryMap with the stage's schema)
//
def paramsSummaryMultiqc(summary_params) {
    def summary_section = ''
    summary_params
        .keySet()
        .each { group ->
            def group_params = summary_params.get(group)
            // This gets the parameters of that particular group
            if (group_params) {
                summary_section += "    <p style=\"font-size:110%\"><b>${group}</b></p>\n"
                summary_section += "    <dl class=\"dl-horizontal\">\n"
                group_params
                    .keySet()
                    .toSorted()
                    .each { param ->
                        // a changed false or 0 is shown; only an unset (null) value is N/A
                        def value = group_params.get(param)
                        summary_section += "        <dt>${param}</dt><dd><samp>${value != null ? value : '<span style=\"color:#999999;\">N/A</span>'}</samp></dd>\n"
                    }
                summary_section += "    </dl>\n"
            }
        }

    def yaml_file_text = "id: '${workflow.manifest.name.replace('/', '-')}-summary'\n"
    yaml_file_text += "description: ' - this information is collected when the pipeline is started.'\n"
    yaml_file_text += "section_name: '${workflow.manifest.name} Workflow Summary'\n"
    yaml_file_text += "section_href: 'https://github.com/${workflow.manifest.name}'\n"
    yaml_file_text += "plot_type: 'html'\n"
    yaml_file_text += "data: |\n"
    yaml_file_text += "${summary_section}"

    return yaml_file_text
}

//
// ANSII colours used for terminal logging
//
def logColours(monochrome_logs) {
    def colorcodes = [:]

    // Reset / Meta
    colorcodes['reset']      = monochrome_logs ? '' : "\033[0m"
    colorcodes['bold']       = monochrome_logs ? '' : "\033[1m"
    colorcodes['dim']        = monochrome_logs ? '' : "\033[2m"

    // Regular Colors
    colorcodes['red']    = monochrome_logs ? '' : "\033[0;31m"
    colorcodes['green']  = monochrome_logs ? '' : "\033[0;32m"
    colorcodes['yellow'] = monochrome_logs ? '' : "\033[0;33m"
    colorcodes['blue']   = monochrome_logs ? '' : "\033[0;34m"
    colorcodes['purple'] = monochrome_logs ? '' : "\033[0;35m"
    colorcodes['cyan']   = monochrome_logs ? '' : "\033[0;36m"

    return colorcodes
}

//
// Return a single report from a list of reports (none in stages without MultiQC, or when
// MultiQC did not run)
//
def getSingleReport(multiqc_reports) {
    if (multiqc_reports.size() == 0) {
        return null
    }
    if (multiqc_reports.size() > 1) {
        log.warn("[${workflow.manifest.name}] Found multiple reports from process 'MULTIQC', will use only one")
    }
    return multiqc_reports[0]
}

//
// Construct and send completion email
//
def completionEmail(summary_params, email, email_on_fail, plaintext_email, outdir, monochrome_logs, multiqc_reports, max_multiqc_email_size) {

    // Set up the e-mail variables
    def subject = "[${workflow.manifest.name}] Successful: ${workflow.runName}"
    if (!workflow.success) {
        subject = "[${workflow.manifest.name}] FAILED: ${workflow.runName}"
    }

    def summary = [:]
    summary_params
        .keySet()
        .toSorted()
        .each { group ->
            summary << summary_params[group]
        }

    def misc_fields = [:]
    misc_fields['Date Started']              = workflow.start
    misc_fields['Date Completed']            = workflow.complete
    misc_fields['Pipeline script file path'] = workflow.scriptFile
    misc_fields['Pipeline script hash ID']   = workflow.scriptId
    if (workflow.repository) {
        misc_fields['Pipeline repository Git URL']    = workflow.repository
    }
    if (workflow.commitId) {
        misc_fields['Pipeline repository Git Commit'] = workflow.commitId
    }
    if (workflow.revision) {
        misc_fields['Pipeline Git branch/tag']        = workflow.revision
    }
    misc_fields['Nextflow Version']           = workflow.nextflow.version
    misc_fields['Nextflow Build']             = workflow.nextflow.build
    misc_fields['Nextflow Compile Timestamp'] = workflow.nextflow.timestamp

    def email_fields = [:]
    email_fields['version']      = getWorkflowVersion()
    email_fields['runName']      = workflow.runName
    email_fields['success']      = workflow.success
    email_fields['dateComplete'] = workflow.complete
    email_fields['duration']     = workflow.duration
    email_fields['exitStatus']   = workflow.exitStatus
    email_fields['errorMessage'] = (workflow.errorMessage ?: 'None')
    email_fields['errorReport']  = (workflow.errorReport ?: 'None')
    email_fields['commandLine']  = workflow.commandLine
    email_fields['projectDir']   = workflow.projectDir
    email_fields['summary']      = summary << misc_fields

    // On success try attach the multiqc report
    def mqc_report = getSingleReport(multiqc_reports)

    // Check if we are only sending emails on failure
    def email_address = email
    if (!email && email_on_fail && !workflow.success) {
        email_address = email_on_fail
    }

    // Render the TXT template
    def engine       = new groovy.text.GStringTemplateEngine()
    def tf           = new File("${workflow.projectDir}/assets/email_template.txt")
    def txt_template = engine.createTemplate(tf).make(email_fields)
    def email_txt    = txt_template.toString()

    // Render the HTML template
    def hf            = new File("${workflow.projectDir}/assets/email_template.html")
    def html_template = engine.createTemplate(hf).make(email_fields)
    def email_html    = html_template.toString()

    // Render the sendmail template
    def max_size          = max_multiqc_email_size as MemoryUnit
    def smail_fields      = [email: email_address, subject: subject, email_txt: email_txt, email_html: email_html, projectDir: "${workflow.projectDir}", mqcFile: mqc_report, mqcMaxSize: max_size.toBytes()]
    def sf                = new File("${workflow.projectDir}/assets/sendmail_template.txt")
    def sendmail_template = engine.createTemplate(sf).make(smail_fields)
    def sendmail_html     = sendmail_template.toString()

    // Send the e-mail: plain text with mail, or HTML with sendmail (mail as the fallback).
    // Each command gets mail_timeout seconds, so a hanging mail setup cannot block the end of
    // the run; after a sendmail timeout, mail is not tried
    def mail_timeout = 120
    def colors = logColours(monochrome_logs)
    if (email_address && plaintext_email) {
        try {
            runMailCommand(['mail', '-s', subject, '--', email_address], email_txt, mail_timeout)
            log.info("-${colors.purple}[${workflow.manifest.name}]${colors.green} Sent summary e-mail to ${email_address} (mail, plain text)-")
        }
        catch (Exception e) {
            log.warn("[${workflow.manifest.name}] Could not send the summary e-mail to ${email_address}: ${e.message}")
        }
    }
    else if (email_address) {
        try {
            runMailCommand(['sendmail', '-t'], sendmail_html, mail_timeout)
            log.info("-${colors.purple}[${workflow.manifest.name}]${colors.green} Sent summary e-mail to ${email_address} (sendmail)-")
        }
        catch (java.util.concurrent.TimeoutException e) {
            // no mail fallback after a timeout: the end of the run waits at most mail_timeout
            log.warn("[${workflow.manifest.name}] Could not send the summary e-mail to ${email_address}: ${e.message}")
        }
        catch (Exception sendmail_error) {
            log.debug(sendmail_error.toString())
            log.debug("Trying with mail instead of sendmail")
            try {
                runMailCommand(['mail', '-s', subject, '--content-type=text/html', '--', email_address], email_html, mail_timeout)
                log.info("-${colors.purple}[${workflow.manifest.name}]${colors.green} Sent summary e-mail to ${email_address} (mail)-")
            }
            catch (Exception e) {
                log.warn("[${workflow.manifest.name}] Could not send the summary e-mail to ${email_address}: ${e.message}")
            }
        }
    }

    // Write the summary e-mail as HTML and text into pipeline_info/
    def pipeline_info = file("${outdir}/pipeline_info", glob: false)
    pipeline_info.mkdirs()
    pipeline_info.resolve('pipeline_report.html').text = email_html
    pipeline_info.resolve('pipeline_report.txt').text = email_txt
}

//
// Run a mail command with the message on its standard input; fail if the command fails, and
// kill it (and its child processes) with a TimeoutException if it does not finish within
// timeout_seconds. No pipes: stdin comes from a temporary file and stderr goes to one, so
// nothing can block on a command (or a child of it) that never reads its input.
//
def runMailCommand(command, message, timeout_seconds) {
    def input = java.nio.file.Files.createTempFile('mail_message', '.txt').toFile()
    def errors = java.nio.file.Files.createTempFile('mail_stderr', '.txt').toFile()
    input.deleteOnExit()
    errors.deleteOnExit()
    input.setText(message, 'UTF-8')
    def proc = new ProcessBuilder(command.collect { arg -> arg.toString() })
        .redirectInput(input)
        .redirectOutput(ProcessBuilder.Redirect.DISCARD)
        .redirectError(errors)
        .start()
    def finished = proc.waitFor(timeout_seconds, java.util.concurrent.TimeUnit.SECONDS)
    if (!finished) {
        proc.descendants().each { h -> h.destroyForcibly() }
        proc.destroyForcibly()
    }
    def stderr_text = errors.getText('UTF-8')
    input.delete()
    errors.delete()
    if (!finished) {
        throw new java.util.concurrent.TimeoutException("`${command[0]}` did not finish within ${timeout_seconds} s")
    }
    if (proc.exitValue() != 0) {
        throw new org.codehaus.groovy.GroovyException("`${command[0]}` exited with status ${proc.exitValue()}: ${stderr_text}")
    }
}

//
// Print pipeline summary on completion
//
def completionSummary(monochrome_logs) {
    def colors = logColours(monochrome_logs)
    if (workflow.success) {
        if (workflow.stats.ignoredCount == 0) {
            log.info("-${colors.purple}[${workflow.manifest.name}]${colors.green} Pipeline completed successfully${colors.reset}-")
        }
        else {
            log.info("-${colors.purple}[${workflow.manifest.name}]${colors.yellow} Pipeline completed successfully, but with errored process(es) ${colors.reset}-")
        }
    }
    else {
        log.info("-${colors.purple}[${workflow.manifest.name}]${colors.red} Pipeline completed with errors${colors.reset}-")
    }
}

//
// Construct and send a notification to a web server as JSON, e.g. Microsoft Teams and Slack
//
def imNotification(summary_params, hook_url) {
    def summary = [:]
    summary_params
        .keySet()
        .toSorted()
        .each { group ->
            summary << summary_params[group]
        }

    def misc_fields = [:]
    misc_fields['start']          = workflow.start
    misc_fields['complete']       = workflow.complete
    misc_fields['scriptfile']     = workflow.scriptFile
    misc_fields['scriptid']       = workflow.scriptId
    if (workflow.repository) {
        misc_fields['repository'] = workflow.repository
    }
    if (workflow.commitId) {
        misc_fields['commitid']   = workflow.commitId
    }
    if (workflow.revision) {
        misc_fields['revision']   = workflow.revision
    }
    misc_fields['nxf_version']    = workflow.nextflow.version
    misc_fields['nxf_build']      = workflow.nextflow.build
    misc_fields['nxf_timestamp']  = workflow.nextflow.timestamp

    def msg_fields = [:]
    msg_fields['version']      = getWorkflowVersion()
    msg_fields['runName']      = workflow.runName
    msg_fields['success']      = workflow.success
    msg_fields['dateComplete'] = workflow.complete
    msg_fields['duration']     = workflow.duration
    msg_fields['exitStatus']   = workflow.exitStatus
    msg_fields['errorMessage'] = (workflow.errorMessage ?: 'None')
    msg_fields['errorReport']  = (workflow.errorReport ?: 'None')
    msg_fields['commandLine']  = workflow.commandLine.replaceFirst(/ +--hook_url +[^ ]+/, "")
    msg_fields['projectDir']   = workflow.projectDir
    msg_fields['summary']      = summary << misc_fields

    // Render the JSON template
    def engine        = new groovy.text.GStringTemplateEngine()
    // Different JSON depending on the service provider
    // Defaults to "Adaptive Cards" (https://adaptivecards.io), except Slack which has its own format
    def json_path     = hook_url.contains("hooks.slack.com") ? "slackreport.json" : "adaptivecard.json"
    def hf            = new File("${workflow.projectDir}/assets/${json_path}")
    def json_template = engine.createTemplate(hf).make(msg_fields)
    def json_message  = json_template.toString()

    // POST
    def post = new URL(hook_url).openConnection()
    post.setRequestMethod("POST")
    post.setDoOutput(true)
    post.setRequestProperty("Content-Type", "application/json")
    post.getOutputStream().write(json_message.getBytes("UTF-8"))
    def postRC = post.getResponseCode()
    if (!postRC.equals(200)) {
        log.warn(post.getErrorStream().getText())
    }
}
