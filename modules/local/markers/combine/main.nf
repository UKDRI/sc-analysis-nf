process MARKERS_COMBINE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    // The uns fragments of MARKERS_PRESTO and/or MARKERS_COSG (1 or 2 files)
    tuple val(meta), path(fragments, stageAs: 'markers/*')
    // Ranking of the combined table, 'auc' or 'cosg' (--markers_rank_by); '' = auc when presto ran,
    // else cosg
    val(rank_by)

    output:
    // uns fragment: the inputs' obs index, no X, uns['rank_genes_groups']
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_markers"
    template('combine.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_markers"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        anndata: stub
        numpy: stub
        pandas: stub
    END_VERSIONS
    """
}
