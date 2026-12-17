process REPORT_TRAIN_MODELS {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    // Built from containers/scanpy-ukdri-suite/Dockerfile (the base plus Quarto, papermill and nbconvert)
    // docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2
    container "docker.io/nhecker/scanpy-ukdri-suite@sha256:4516240c15d5e8bf434497904741a6587d8327846f70ca7481843258abeab248"

    input:
    // The label counts of ADATA_TRAINSPLIT; meta.name (the model name) names the report
    tuple val(meta), path(label_counts, arity: 1)
    // The evaluation tables of every evaluated method (CELLTYPES_EVALUATE: <method>_metrics.tsv,
    // _per_label.tsv, _confusion.tsv); [] without the evaluation
    path(evaluation, stageAs: 'evaluation/*')
    // The report template, templates/train_models.qmd, staged so that Quarto renders it in the work
    // directory (never in place)
    path(qmd)
    // The name of the models (--train_model_name)
    val(model_name)
    // The methods trained, comma-separated or a list (celltypist, scanvi)
    val(methods)
    // Whether a test set was evaluated (--train_evaluate), and whether the published models were refit
    // on all cells (--train_final_on_all)
    val(evaluate)
    val(final_on_all)
    // HVG flavour of the scVI/scANVI genes (--train_hvg_flavor); '' if unknown
    val(hvg_flavor)
    // Tools of this run cited by the report, comma-separated keys (scanpy, celltypist, scvi-tools,
    // scikit-learn); unknown keys are ignored
    val(citation_tools)

    output:
    tuple val(meta), path("${prefix}.html"), emit: html
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.name}_train_models_report"
    // quarto reads a -P value as YAML: every value is passed as a single-quoted YAML string, so that
    // commas and colons stay text (the report converts the booleans); line breaks become spaces, and
    // inside the shell's double quotes, \ " $ and ` are escaped
    def quoted = { value ->
        def yaml = "'" + value.toString().replace('\r', ' ').replace('\n', ' ').replace("'", "''") + "'"
        yaml.replace('\\', '\\\\').replace('"', '\\"').replace('$', '\\$').replace('`', '\\`')
    }
    def label_counts_param = quoted.call(label_counts.name)
    def model_name_param = quoted.call(model_name)
    def methods_param = quoted.call(methods instanceof List ? methods.join(',') : methods)
    def evaluate_param = quoted.call(evaluate)
    def final_on_all_param = quoted.call(final_on_all)
    def hvg_flavor_param = quoted.call(hvg_flavor)
    def citation_tools_param = quoted.call(citation_tools)
    """
    export NUMBA_CACHE_DIR=./tmp/numba
    export MPLCONFIGDIR=./tmp/matplotlib
    export XDG_CACHE_HOME=./tmp/matplotlib/cache

    export HOME=\$(readlink -f .)

    # The directory the evaluation tables are staged in (it exists even when empty)
    mkdir -p evaluation

    quarto render ${qmd} \\
        --output ${prefix}.html \\
        -P "LABEL_COUNTS:${label_counts_param}" \\
        -P "EVALUATION_DIR:'evaluation'" \\
        -P "MODEL_NAME:${model_name_param}" \\
        -P "METHODS:${methods_param}" \\
        -P "EVALUATE:${evaluate_param}" \\
        -P "FINAL_ON_ALL:${final_on_all_param}" \\
        -P "HVG_FLAVOR:${hvg_flavor_param}" \\
        -P "CITATION_TOOLS:${citation_tools_param}" \\
        --to html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quarto: "\$(quarto --version)"
        python: "\$(python3 -c 'import platform; print(platform.python_version())')"
        matplotlib: "\$(python3 -c 'import matplotlib; print(matplotlib.__version__)')"
        numpy: "\$(python3 -c 'import numpy; print(numpy.__version__)')"
        pandas: "\$(python3 -c 'import pandas; print(pandas.__version__)')"
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.name}_train_models_report"
    """
    touch "${prefix}.html"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quarto: stub
        python: stub
        matplotlib: stub
        numpy: stub
        pandas: stub
    END_VERSIONS
    """
}
