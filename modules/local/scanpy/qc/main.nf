process SCANPY_QC {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    tuple val(meta), path(h5ad)
    // Figure settings: [width: inches or '', height: inches or '', dpi: Integer, fontsize: Integer];
    // width and height '' keep each plot's own size
    val(figure)

    output:
    tuple val(meta), path("${prefix}.h5ad")   , emit: h5ad
    tuple val(meta), path("${prefix}_*.png")  , emit: plots
    path "${prefix}_mqc.json"                 , emit: multiqc_files
    path "versions.yml"                       , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_raw"
    // The template reads task.ext.section_name, the MultiQC section of this call (per alias, e.g. QC_RAW)
    template('qc.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_raw"
    """
    touch "${prefix}.h5ad"
    touch "${prefix}_qc_violin_plots.png"
    touch "${prefix}_total_counts_vs_n_genes_by_counts.png"
    touch "${prefix}_mqc.json"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        scanpy: stub
        matplotlib: stub
    END_VERSIONS
    """
}
