process SCANPY_ENRICH {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // Built from containers/scanpy-ukdri-suite/Dockerfile (the base plus gprofiler-official, which
    // sc.queries.enrich needs, and other tools)
    // docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2
    container "docker.io/nhecker/scanpy-ukdri-suite@sha256:4516240c15d5e8bf434497904741a6587d8327846f70ca7481843258abeab248"

    input:
    // The uns fragment holding the marker entry named by markers_key (only its obs index and that
    // entry are read)
    tuple val(meta), path(h5ad, arity: 1)
    // The marker entry to enrich (--markers_key): rank_genes_groups, rank_genes_groups_presto or
    // rank_genes_groups_cosg
    val(markers_key)
    // human or mouse (--species), g:Profiler's hsapiens / mmusculus
    val(species)
    // Gene filters of sc.tl.filter_rank_genes_groups (--enrich_min_in_group_fraction,
    // --enrich_min_fold_change, --enrich_max_out_group_fraction)
    val(min_in_group_fraction)
    val(min_fold_change)
    val(max_out_group_fraction)

    output:
    // uns fragment: the input's obs index, no X, uns['enrich_gprofiler'] (params, results per group)
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_enrich"
    template('enrich.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_enrich"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        scanpy: stub
        anndata: stub
        pandas: stub
        gprofiler-official: stub
    END_VERSIONS
    """
}
