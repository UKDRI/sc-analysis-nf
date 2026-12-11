process SCANPY_LEIDEN {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    tuple val(meta), path(h5ad, arity: 1)
    // One or more resolutions, comma-separated (e.g. '0.5,1.0')
    val(resolutions)
    // obs column of the clustering: with several resolutions '<key_added>_<resolution>' each,
    // and key_added a copy of the first
    val(key_added)
    // Neighbour graph to cluster on (its uns key), e.g. 'neighbors_pca'
    val(neighbors_key)

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_leiden"
    template('leiden.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_leiden"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        scanpy: stub
        python-igraph: stub
    END_VERSIONS
    """
}
