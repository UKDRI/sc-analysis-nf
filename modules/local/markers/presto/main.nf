process MARKERS_PRESTO {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    // Log-normalised values in X; only X, obs and var are read
    tuple val(meta), path(h5ad, arity: 1)
    // obs column to group by (--selected_clustering); at least 2 groups with cells
    val(obs_key)

    output:
    // uns fragment: the input's obs index, no X, uns['rank_genes_groups_presto']
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_markers_presto"
    template('presto.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_markers_presto"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        scanpy: stub
        anndata: stub
        numpy: stub
        scipy: stub
        pandas: stub
    END_VERSIONS
    """
}
