process MULTIQC {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/multiqc:1.30--pyhdfd78af_0'
        : 'quay.io/biocontainers/multiqc:1.30--pyhdfd78af_0@sha256:705b850db50035fd8a6973cf8c8280f0c2a1869930a14f0184a087b13f6596da'}"

    input:
    tuple val(meta), path(multiqc_files, stageAs: "?/*"), path(multiqc_config, stageAs: "?/*"), path(multiqc_logo), path(replace_names), path(sample_names)

    output:
    tuple val(meta), path("*.html"), emit: report
    tuple val(meta), path("*_data"), emit: data
    tuple val(meta), path("*_plots"), emit: plots, optional: true
    path "versions.yml"             , emit: versions

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ? "--filename ${task.ext.prefix}.html" : ''
    def config = multiqc_config ? multiqc_config instanceof List ? "--config ${multiqc_config.join(' --config ')}" : "--config ${multiqc_config}" : ""
    def logo = multiqc_logo ? "--cl-config 'custom_logo: \"${multiqc_logo}\"'" : ''
    def replace = replace_names ? "--replace-names ${replace_names}" : ''
    def samples = sample_names ? "--sample-names ${sample_names}" : ''
    """
    multiqc \\
        --force \\
        ${args} \\
        ${config} \\
        ${prefix} \\
        ${logo} \\
        ${replace} \\
        ${samples} \\
        .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: "\$(multiqc --version | sed "s/.* //g")"
    END_VERSIONS
    """

    stub:
    def args = task.ext.args ?: ''
    def report = task.ext.prefix ? "${task.ext.prefix}.html" : 'multiqc_report.html'
    def data = task.ext.prefix ? "${task.ext.prefix}_data" : 'multiqc_data'
    def plots = task.ext.prefix ? "${task.ext.prefix}_plots" : 'multiqc_plots'
    // MultiQC writes the plots directory only when asked to export plots:
    // -p / --export in ext.args, or export_plots: true in a staged config file
    def export_plots = args.tokenize().any { arg -> arg in ['-p', '--export'] }
    def configs = multiqc_config ? (multiqc_config instanceof List ? multiqc_config : [multiqc_config]) : []
    def grep_configs = configs ? "|| grep -qE '^export_plots:[[:space:]]*true' ${configs.join(' ')}" : ''
    """
    mkdir "${data}"
    touch "${data}/.stub"
    if ${export_plots} ${grep_configs}; then
        mkdir "${plots}"
        touch "${plots}/.stub"
    fi
    touch "${report}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: stub
    END_VERSIONS
    """
}
