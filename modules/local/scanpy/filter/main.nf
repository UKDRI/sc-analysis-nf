process SCANPY_FILTER {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    // Per-sample thresholds; an unset max_genes / max_counts is '' (no upper limit)
    tuple val(meta), path(h5ad), val(min_cells), val(min_genes), val(max_genes), val(min_counts), val(max_counts), val(min_counts_gene), val(max_mito_percentage), val(automatic_cell_filtering)
    // true: outlier cells are kept and marked in obs['outlier'] instead of removed
    val(keep_outliers)
    // Number of MADs of the automatic thresholds: [genes_lower:, genes_upper:, counts_lower:,
    // counts_upper:, mito_upper:] (Floats)
    val(nmads)
    // Figure settings: [width: inches or '', height: inches or '', dpi: Integer, fontsize: Integer];
    // width and height '' keep each plot's own size
    val(figure)

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "${prefix}_mqc.json"              , emit: multiqc_files
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_filtered"
    template('filter.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_filtered"
    """
    touch "${prefix}.h5ad"
    touch "${prefix}_mqc.json"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        scanpy: stub
    END_VERSIONS
    """
}
