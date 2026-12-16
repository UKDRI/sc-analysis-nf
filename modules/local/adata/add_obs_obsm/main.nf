process ADATA_ADD_OBS_OBSM {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    // fragments: zero or more h5ad files whose obs columns, obsm keys and top-level uns entries are
    // added to base; with none ([]), the base is passed through unchanged
    tuple val(meta), path(base), path(fragments, stageAs: 'add/*')

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_added"
    // The template reads the per-call setting task.ext.overwrite (default false): replace the obs
    // columns, obsm keys and uns entries the base already has
    template('add_obs_obsm.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_added"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        anndata: stub
        pandas: stub
        numpy: stub
    END_VERSIONS
    """
}
