process MULTIQC {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    // The MultiQC BioContainer (no h5ad); Singularity/Apptainer: its Galaxy depot build
    // quay.io/biocontainers/multiqc:1.30--pyhdfd78af_0
    container "${workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://depot.galaxyproject.org/singularity/multiqc:1.30--pyhdfd78af_0'
        : 'quay.io/biocontainers/multiqc@sha256:705b850db50035fd8a6973cf8c8280f0c2a1869930a14f0184a087b13f6596da'}"

    input:
    // multiqc_files: the files MultiQC reads (*_mqc.json, *_mqc.yaml, *_mqc_versions.yml, ...);
    // multiqc_config: one config file or a list, applied in this order (later files override
    // earlier ones: the pipeline's default first, a user's --multiqc_config last), or []; the
    // logo, replace_names and sample_names files, or [] each; title_prefix: the report title is
    // '<title_prefix>: <meta.id>'
    tuple val(meta), path(multiqc_files, stageAs: "?/*"), path(multiqc_config, stageAs: "?/*"), path(multiqc_logo), path(replace_names), path(sample_names), val(title_prefix)

    output:
    tuple val(meta), path("${prefix}.html") , emit: report
    tuple val(meta), path("${prefix}_data") , emit: data
    // only with export_plots (and something plotted)
    tuple val(meta), path("${prefix}_plots"), emit: plots, optional: true
    path "versions.yml"                     , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_multiqc_report"
    // in input order, never sorted: a later config overrides an earlier one
    def configs = multiqc_config instanceof List ? multiqc_config : [multiqc_config]
    def config = configs.collect { cfg -> "--config ${cfg}" }.join(' ')
    def logo = multiqc_logo ? "--cl-config 'custom_logo: \"${multiqc_logo}\"'" : ''
    def replace = replace_names ? "--replace-names ${replace_names}" : ''
    def samples = sample_names ? "--sample-names ${sample_names}" : ''
    """
    multiqc \\
        --force \\
        --title "${title_prefix}: ${meta.id}" \\
        ${config} \\
        --filename ${prefix}.html \\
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
    prefix = task.ext.prefix ?: "${meta.id}_multiqc_report"
    // MultiQC writes the plots directory only with export_plots: true in the last staged config
    // that sets it (real MultiQC also skips it when nothing is plotted)
    def configs = multiqc_config instanceof List ? multiqc_config : [multiqc_config]
    def export_plots = configs
        ? "grep -hE '^export_plots:' ${configs.join(' ')} | tail -n 1 | grep -qE ':[[:space:]]*true'"
        : 'false'
    """
    mkdir "${prefix}_data"
    touch "${prefix}_data/.stub"
    if ${export_plots}; then
        mkdir "${prefix}_plots"
        touch "${prefix}_plots/.stub"
    fi
    touch "${prefix}.html"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: stub
    END_VERSIONS
    """
}
