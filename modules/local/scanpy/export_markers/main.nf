process SCANPY_EXPORT_MARKERS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    // The uns fragment holding the marker entry named by markers_key (only that entry is read)
    tuple val(meta), path(h5ad, arity: 1)
    // The JSON's project_name (--project_name, or the stage name when unset)
    val(project_name)
    // The marker entry to export (--markers_key): rank_genes_groups, rank_genes_groups_presto or
    // rank_genes_groups_cosg
    val(markers_key)
    // Filters and size of each cluster's set (--markers_min_auc, --markers_n_top, --markers_pct_nz,
    // --markers_min_logfc, --markers_min_cosg_score ('' = not used))
    val(min_auc)
    val(n_top)
    val(pct_nz)
    val(min_logfc)
    val(min_cosg_score)
    // Separator of the parts of a set id, genes<sep>cluster<sep><cluster> (--markers_sep)
    val(sep)

    output:
    tuple val(meta), path("${prefix}.json.gz"), emit: json
    path "versions.yml"                       , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_markers"
    template('export_markers.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_markers"
    """
    # an empty but valid gzip file (nf-test reads .gz outputs decompressed)
    gzip -n < /dev/null > "${prefix}.json.gz"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        anndata: stub
        numpy: stub
        pandas: stub
    END_VERSIONS
    """
}
