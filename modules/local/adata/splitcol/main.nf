process ADATA_SPLITCOL {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    tuple val(meta), path(h5ad, arity: 1)
    // obs column to split by; one object per value
    val(column)

    output:
    // One object per value, '<value>.h5ad' with the value made file-safe (always a list)
    tuple val(meta), path('*.h5ad', arity: '1..*'), emit: h5ad
    path "versions.yml"                           , emit: versions

    script:
    template('split_column.py')

    stub:
    """
    touch A.h5ad
    touch B.h5ad
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        anndata: stub
        pandas: stub
    END_VERSIONS
    """
}
