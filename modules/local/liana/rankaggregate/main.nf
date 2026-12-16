process LIANA_RANKAGGREGATE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // Built from containers/scanpy-ukdri-suite/Dockerfile (the base plus LIANA+ and other tools)
    // docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2
    container "docker.io/nhecker/scanpy-ukdri-suite@sha256:4516240c15d5e8bf434497904741a6587d8327846f70ca7481843258abeab248"

    input:
    // Log-normalised values in X; only X, obs and var are read
    tuple val(meta), path(h5ad, arity: 1)
    // obs column to group by (--selected_clustering); at least 2 groups
    val(obs_key)
    // human or mouse (--species)
    val(species)
    // Directory with human_<species>_hcop_fifteen_column.txt.gz (--ortholog_hcop_directory); [] for human
    path(hcop_dir)

    output:
    // uns fragment: the input's obs index, no X, uns['liana_res'] (empty, with a warning, when LIANA+
    // finds no interaction)
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_liana"
    template('rank_aggregate.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_liana"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        scanpy: stub
        anndata: stub
        pandas: stub
        liana: stub
    END_VERSIONS
    """
}
