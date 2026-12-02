process SPIKE_ECHO {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "docker.io/gcfntnu/scanpy:1.11.4@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    tuple val(meta), path(h5ad, arity: 1), val(min_genes), val(max_mito_percentage)

    output:
    tuple val(meta), path("${prefix}.txt"), emit: txt
    path "versions.yml"                   , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_echo"
    template('echo.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_echo"
    """
    touch "${prefix}.txt"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        pyyaml: stub
    END_VERSIONS
    """
}
