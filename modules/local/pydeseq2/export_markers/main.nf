process PYDESEQ2_EXPORT_MARKERS {
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    // The DESeq2 result tables of the fitted group and contrast pairs (PYDESEQ2_DIFFERENTIAL_GENES tsv)
    path(tsvs, stageAs: 'results/*')
    // The status files of every fit (PYDESEQ2_DIFFERENTIAL_GENES status); the 'ok' rows name the result
    // tables, with the group, contrast, variable, target and reference
    path(statuses, stageAs: 'status/*')
    // The JSON's project_name (--project_name, or the stage name when unset)
    val(project_name)
    // obs column of the groups (--diffgenes_group_col), named in the descriptions
    val(group_col)
    // Filters and size of each set (--diffgenes_markers_thr_adj_pvalue, --diffgenes_markers_n_top,
    // --diffgenes_markers_min_logfc)
    val(thr_adj_pvalue)
    val(n_top)
    val(min_logfc)
    // Separator of the parts of a set id, genes<sep><contrast><sep><group><sep><up|down> (--markers_sep)
    val(sep)

    output:
    path "${prefix}.json.gz", emit: json
    path "versions.yml"     , emit: versions

    script:
    prefix = task.ext.prefix ?: "differential_genes_markers"
    template('export_markers.py')

    stub:
    prefix = task.ext.prefix ?: "differential_genes_markers"
    """
    # an empty but valid gzip file (nf-test reads .gz outputs decompressed)
    gzip -n < /dev/null > "${prefix}.json.gz"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        numpy: stub
        pandas: stub
    END_VERSIONS
    """
}
