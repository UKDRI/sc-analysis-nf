process ADATA_READRDS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    // The base image ships rpy2, anndata2ri (git main, >= 2.0), r-seurat and bioconductor-singlecellexperiment
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    tuple val(meta), path(rds)

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_converted_${meta.type}"
    template('readrds.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_converted_${meta.type}"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        anndata: stub
        anndata2ri: stub
        rpy2: stub
        pandas: stub
        seurat: stub
    END_VERSIONS
    """
}
