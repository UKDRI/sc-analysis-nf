process MARKERS_COSG {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // Built from containers/scanpy-ukdri-suite/Dockerfile (the base plus COSG and other tools)
    // docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2
    container "docker.io/nhecker/scanpy-ukdri-suite@sha256:4516240c15d5e8bf434497904741a6587d8327846f70ca7481843258abeab248"

    input:
    // Log-normalised values in X; only X, obs and var are read
    tuple val(meta), path(h5ad, arity: 1)
    // obs column to group by (--selected_clustering); at least 2 groups with cells
    val(obs_key)
    // COSG's penalty on similarity to the other groups (--markers_cosg_mu)
    val(mu)

    output:
    // uns fragment: the input's obs index, no X, uns['rank_genes_groups_cosg']
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_markers_cosg"
    template('cosg.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_markers_cosg"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        scanpy: stub
        anndata: stub
        numpy: stub
        pandas: stub
        cosg: stub
    END_VERSIONS
    """
}
