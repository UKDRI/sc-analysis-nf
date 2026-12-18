process REPORT_ANNOTATE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // Built from containers/scanpy-ukdri-suite/Dockerfile (the base plus Quarto, papermill and nbconvert)
    // docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2
    container "docker.io/nhecker/scanpy-ukdri-suite@sha256:4516240c15d5e8bf434497904741a6587d8327846f70ca7481843258abeab248"

    input:
    // The published annotated object ([<project_name>_]annotate.h5ad), opened backed
    tuple val(meta), path(h5ad, arity: 1)
    // The report template, templates/annotate.qmd, staged so that Quarto renders it in the work
    // directory (never in place)
    path(qmd)
    // The prediction columns added by this run, comma-separated (celltypist:<model>, scanvi:<model>)
    val(prediction_cols)
    // Description of the cell subset ("<column>: <value>, <value>"), or '' for all cells
    val(subset_description)
    // obsm key of the UMAP the plots use (--umap_for_plots); '' for X_umap, then X_umap_scvi, X_umap_pca
    val(umap_for_plots)
    // Labels shown per prediction column (--report_max_celltype_labels); the others are grouped as 'other'
    val(max_celltype_labels)
    // Tools of this run cited by the report, comma-separated keys (scanpy, celltypist, scvi-tools,
    // scarches); unknown keys are ignored
    val(citation_tools)

    output:
    tuple val(meta), path("${prefix}.html"), emit: html
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_report"
    // quarto reads a -P value as YAML: every value is passed as a single-quoted YAML string, so that
    // commas and colons stay text (the report converts the numbers); line breaks become spaces, and
    // inside the shell's double quotes, \ " $ and ` are escaped
    def quoted = { value ->
        def yaml = "'" + value.toString().replace('\r', ' ').replace('\n', ' ').replace("'", "''") + "'"
        yaml.replace('\\', '\\\\').replace('"', '\\"').replace('$', '\\$').replace('`', '\\`')
    }
    def file_param = quoted.call(h5ad.name)
    def prediction_cols_param = quoted.call(prediction_cols instanceof List ? prediction_cols.join(',') : prediction_cols)
    def subset_param = quoted.call(subset_description)
    def umap_for_plots_param = quoted.call(umap_for_plots)
    def max_celltype_labels_param = quoted.call(max_celltype_labels)
    def citation_tools_param = quoted.call(citation_tools)
    """
    export NUMBA_CACHE_DIR=./tmp/numba
    export MPLCONFIGDIR=./tmp/matplotlib
    export XDG_CACHE_HOME=./tmp/matplotlib/cache

    export HOME=\$(readlink -f .)

    quarto render ${qmd} \\
        --output ${prefix}.html \\
        -P "FILE:${file_param}" \\
        -P "PREDICTION_COLS:${prediction_cols_param}" \\
        -P "SUBSET:${subset_param}" \\
        -P "UMAP_FOR_PLOTS:${umap_for_plots_param}" \\
        -P "MAX_CELLTYPE_LABELS:${max_celltype_labels_param}" \\
        -P "CITATION_TOOLS:${citation_tools_param}" \\
        --to html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quarto: "\$(quarto --version)"
        python: "\$(python3 -c 'import platform; print(platform.python_version())')"
        scanpy: "\$(python3 -c 'import scanpy; print(scanpy.__version__)')"
        anndata: "\$(python3 -c 'import anndata; print(anndata.__version__)')"
        matplotlib: "\$(python3 -c 'import matplotlib; print(matplotlib.__version__)')"
        pandas: "\$(python3 -c 'import pandas; print(pandas.__version__)')"
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_report"
    """
    touch "${prefix}.html"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quarto: stub
        python: stub
        scanpy: stub
        anndata: stub
        matplotlib: stub
        pandas: stub
    END_VERSIONS
    """
}
