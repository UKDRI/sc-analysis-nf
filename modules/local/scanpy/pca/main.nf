process SCANPY_PCA {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    // Log-normalised X; the PCA runs on var['highly_variable'] when it is set
    tuple val(meta), path(h5ad)
    // Number of components, capped at min(cells, genes used) - 1; '' for scanpy's default
    val(n_comps)

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_pca"
    template('pca.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_pca"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        scanpy: stub
        numpy: stub
    END_VERSIONS
    """
}
