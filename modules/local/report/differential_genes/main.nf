process REPORT_DIFFERENTIAL_GENES {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // Built from containers/scanpy-ukdri-suite/Dockerfile (the base plus Quarto, papermill and nbconvert)
    // docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2
    container "docker.io/nhecker/scanpy-ukdri-suite@sha256:4516240c15d5e8bf434497904741a6587d8327846f70ca7481843258abeab248"

    input:
    // The filtered pseudobulk profiles (DECOUPLER_FILTER_PSEUDOBULK), opened backed
    tuple val(meta), path(h5ad, arity: 1)
    // The DESeq2 result tables of the fitted group and contrast pairs (PYDESEQ2_DIFFERENTIAL_GENES tsv)
    path(tsvs, stageAs: 'results/*')
    // The status files of every fit (PYDESEQ2_DIFFERENTIAL_GENES status): fitted, or skipped with the reason
    path(statuses, stageAs: 'status/*')
    // The contrasts (TSV with a header; id, variable, reference, target, blocking, exclude_samples_col,
    // exclude_samples_values)
    path(contrasts)
    // The report template, templates/differential_genes.qmd, staged so that Quarto renders it in the
    // work directory (never in place)
    path(qmd)
    // obs column with the biological samples (--diffgenes_sample_col)
    val(sample_col)
    // The pseudobulk's group columns, comma-separated: the group column first, then every contrast's
    // variable and blocking columns
    val(group_cols)
    // Rows per gene table (--report_table_row_limit)
    val(table_row_limit)
    // The report's significance rule: padj < padj and |log2FoldChange| > min_logfc
    // (--diffgenes_report_padj, --diffgenes_report_min_logfc)
    val(padj)
    val(min_logfc)
    // Tools of this run cited by the report, comma-separated keys (scanpy, decoupler, pydeseq2);
    // unknown keys are ignored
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
    def contrasts_param = quoted.call(contrasts.name)
    def sample_col_param = quoted.call(sample_col)
    def group_cols_param = quoted.call(group_cols)
    def table_row_limit_param = quoted.call(table_row_limit)
    def padj_param = quoted.call(padj)
    def min_logfc_param = quoted.call(min_logfc)
    def citation_tools_param = quoted.call(citation_tools)
    """
    export NUMBA_CACHE_DIR=./tmp/numba
    export MPLCONFIGDIR=./tmp/matplotlib
    export XDG_CACHE_HOME=./tmp/matplotlib/cache

    export HOME=\$(readlink -f .)

    # The directories the result tables and status files are staged in (they exist even when empty)
    mkdir -p results status

    quarto render ${qmd} \\
        --output ${prefix}.html \\
        -P "PSEUDOBULK_FILE:${file_param}" \\
        -P "RESULTS_DIR:'results'" \\
        -P "STATUS_DIR:'status'" \\
        -P "CONTRASTS_FILE:${contrasts_param}" \\
        -P "SAMPLE_COLUMN:${sample_col_param}" \\
        -P "GROUP_COLUMNS:${group_cols_param}" \\
        -P "NTOP:${table_row_limit_param}" \\
        -P "PADJ_THRESHOLD:${padj_param}" \\
        -P "LFC_THRESHOLD:${min_logfc_param}" \\
        -P "CITATION_TOOLS:${citation_tools_param}" \\
        --to html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quarto: "\$(quarto --version)"
        python: "\$(python3 -c 'import platform; print(platform.python_version())')"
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
        anndata: stub
        matplotlib: stub
        pandas: stub
    END_VERSIONS
    """
}
