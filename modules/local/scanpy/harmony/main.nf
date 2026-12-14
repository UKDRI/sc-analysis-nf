process SCANPY_HARMONY {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // Built from containers/scanpy-ukdri-suite/Dockerfile (the base plus harmonypy 0.0.10 and other tools)
    // docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2
    container "docker.io/nhecker/scanpy-ukdri-suite@sha256:4516240c15d5e8bf434497904741a6587d8327846f70ca7481843258abeab248"

    input:
    // Needs obsm['X_pca']; only obs and X_pca are read
    tuple val(meta), path(h5ad)
    // obs column with the batches
    val(batch_col)

    output:
    // Fragment: obsm X_pca_harmony on the input's cells, no genes and no X
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_harmony"
    template('harmony.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_harmony"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        scanpy: stub
        harmonypy: stub
        anndata: stub
    END_VERSIONS
    """
}
