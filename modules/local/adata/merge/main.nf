process ADATA_MERGE {
    tag "${meta.id}"
    label 'process_medium'
    label 'process_high_memory'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    // The unified sample objects; merged in the order of their staged names
    tuple val(meta), path(h5ads)
    // Comma-separated obs columns kept although not every object has them (the others get
    // 'unknown', or NaN for numbers); '' for none
    val(force_obs_cols)

    output:
    // The genes common to all objects (the fork's inner merge)
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('merge.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        scanpy: stub
        anndata: stub
        scipy: stub
    END_VERSIONS
    """
}
