process SCANPY_HVGS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    // Log-normalised X; the count-based flavours read layers['counts'] (X when it is missing)
    tuple val(meta), path(h5ad)
    // Number of HVGs: > 0 that many, 0 automatic (flavor 'seurat' only), < 0 every gene
    val(n_hvgs)
    // 'seurat', 'seurat_v3' or 'pearson_residuals'
    val(flavor)
    // Loess span of flavor 'seurat_v3' (ignored by the other flavours)
    val(span)
    // obs column to select the HVGs per batch, or '' for none
    val(batch_key)
    // true: keep only the HVGs in the output
    val(subset)

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_hvg"
    template('hvgs.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_hvg"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        scanpy: stub
    END_VERSIONS
    """
}
