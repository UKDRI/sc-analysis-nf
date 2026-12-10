process ADATA_UNIFY {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    // Per sample (the workflow passes the fork's fallbacks for unset values): batch_col ('batch'),
    // label_col ('' for none), unknown_label ('unknown'), symbol_col ('index'), counts_layer ('X')
    tuple val(meta), path(h5ad), val(batch_col), val(label_col), val(unknown_label), val(symbol_col), val(counts_layer)
    // 'mean', 'sum', 'max' or 'make_unique'
    val(duplicate_var_resolution)
    // true: remove numeric '.<n>' suffixes from the gene names first
    val(aggregate_isoforms)

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_unified"
    template('unify.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_unified"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        anndata: stub
        scipy: stub
        numpy: stub
    END_VERSIONS
    """
}
