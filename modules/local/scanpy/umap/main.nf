process SCANPY_UMAP {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    tuple val(meta), path(h5ad, arity: 1)
    // Neighbour graph the UMAP is computed on (its uns key), e.g. 'neighbors_pca'
    val(neighbors_key)
    // obsm key of the embedding, e.g. 'X_umap_pca'
    val(key_added)

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_umap"
    // The template reads task.ext.alias_key: a second obsm key for a copy of the embedding
    // (e.g. 'X_umap', which sc.pl.umap expects); unset for none
    template('umap.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_umap"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        scanpy: stub
        umap-learn: stub
        numpy: stub
    END_VERSIONS
    """
}
