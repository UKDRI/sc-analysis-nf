process SCANPY_SCRUBLET {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // Built from containers/scanpy-ukdri-suite/Dockerfile (the base plus scikit-image)
    // TODO: pin the digest once docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2 is pushed
    container "docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2"

    input:
    tuple val(meta), path(h5ad), val(batch_col)

    output:
    tuple val(meta), path("${prefix}.h5ad")              , emit: h5ad
    tuple val(meta), path("${prefix}_distributions.png") , emit: plots
    path "${prefix}_mqc.json"                            , emit: multiqc_files
    path "versions.yml"                                  , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_scrublet"
    template('scrublet.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_scrublet"
    """
    touch "${prefix}.h5ad"
    touch "${prefix}_distributions.png"
    touch "${prefix}_mqc.json"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        scanpy: stub
        scikit-image: stub
    END_VERSIONS
    """
}
