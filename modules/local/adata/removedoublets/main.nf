process ADATA_REMOVEDOUBLETS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    tuple val(meta), path(h5ad)

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "${prefix}_mqc.json"              , emit: multiqc_files
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_dedoubleted"
    template('removedoublets.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_dedoubleted"
    """
    touch "${prefix}.h5ad"
    touch "${prefix}_mqc.json"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        anndata: stub
        pandas: stub
    END_VERSIONS
    """
}
