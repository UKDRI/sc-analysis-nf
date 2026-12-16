process REPORT_QC_CLUSTERING {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // Built from containers/scanpy-ukdri-suite/Dockerfile (the base plus Quarto, papermill and nbconvert)
    // docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2
    container "docker.io/nhecker/scanpy-ukdri-suite@sha256:4516240c15d5e8bf434497904741a6587d8327846f70ca7481843258abeab248"

    input:
    // The published stage object ([<project_name>_]qc_clustering.h5ad), opened backed
    tuple val(meta), path(h5ad, arity: 1)
    // The report template, templates/qc_clustering.qmd, staged so that Quarto renders it in the work
    // directory (never in place)
    path(qmd)
    // obsm key of the UMAP the plots use (resolved by the workflow; unset --umap_for_plots: X_umap)
    val(umap_for_plots)
    // obs columns to colour the requested UMAPs by, comma-separated, or '' for none
    val(umap_color_by)
    // obsm keys of the UMAPs to compare, comma-separated (resolved by the workflow; unset
    // --umap_color_by_embeddings: every UMAP built)
    val(umap_color_by_embeddings)
    // Predicted labels coloured per column; the others are grouped as 'other'
    val(max_celltype_labels)
    // Tools cited by the report, comma-separated keys (the list the MultiQC methods text cites:
    // scanpy, scrublet, decontx, celltypist, scvi, harmony, seurat, scanvi, leiden, multiqc);
    // 'multiqc' and unknown keys are ignored
    val(citation_tools)

    output:
    tuple val(meta), path("${prefix}.html"), emit: html
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_report"
    // quarto reads a -P value as YAML: the values are passed as single-quoted YAML strings, so that
    // commas and colons stay text; line breaks become spaces, and inside the shell's double quotes,
    // \ " $ and ` are escaped
    def quoted = { value ->
        def yaml = "'" + value.toString().replace('\r', ' ').replace('\n', ' ').replace("'", "''") + "'"
        yaml.replace('\\', '\\\\').replace('"', '\\"').replace('$', '\\$').replace('`', '\\`')
    }
    def file_param = quoted.call(h5ad.name)
    def umap_for_plots_param = quoted.call(umap_for_plots)
    def umap_color_by_param = quoted.call(umap_color_by)
    def umap_color_by_embeddings_param = quoted.call(umap_color_by_embeddings)
    def citation_tools_param = quoted.call(citation_tools)
    """
    export NUMBA_CACHE_DIR=./tmp/numba
    export MPLCONFIGDIR=./tmp/matplotlib
    export XDG_CACHE_HOME=./tmp/matplotlib/cache

    export HOME=\$(readlink -f .)

    quarto render ${qmd} \\
        --output ${prefix}.html \\
        -P "FILE:${file_param}" \\
        -P "UMAP_FOR_PLOTS:${umap_for_plots_param}" \\
        -P "UMAP_COLOR_BY:${umap_color_by_param}" \\
        -P "UMAP_COLOR_BY_EMBEDDINGS:${umap_color_by_embeddings_param}" \\
        -P "MAX_CELLTYPE_LABELS:${max_celltype_labels}" \\
        -P "CITATION_TOOLS:${citation_tools_param}" \\
        --to html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quarto: "\$(quarto --version)"
        python: "\$(python3 -c 'import platform; print(platform.python_version())')"
        scanpy: "\$(python3 -c 'import scanpy; print(scanpy.__version__)')"
        anndata: "\$(python3 -c 'import anndata; print(anndata.__version__)')"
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
    END_VERSIONS
    """
}
