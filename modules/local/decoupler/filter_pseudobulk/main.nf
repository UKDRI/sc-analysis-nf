process DECOUPLER_FILTER_PSEUDOBULK {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    // The pseudobulk profiles (DECOUPLER_PSEUDOBULK)
    tuple val(meta), path(h5ad, arity: 1)
    // Smallest total count of a profile (--diffgenes_min_counts)
    val(min_counts)
    // Smallest number of cells of a profile (--diffgenes_min_cells)
    val(min_cells)

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_pseudobulk_filtered"
    template('filter_pseudobulk.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_pseudobulk_filtered"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        anndata: stub
        decoupler: stub
    END_VERSIONS
    """
}
