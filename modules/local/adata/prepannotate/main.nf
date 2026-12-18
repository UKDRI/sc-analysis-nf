process ADATA_PREPANNOTATE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    // The processed object to annotate (raw counts in layers['counts'], or in X)
    tuple val(meta), path(h5ad, arity: 1)
    // obs column with the query batches (--annotate_batch_col); missing or '': one batch for all cells
    val(batch_col)
    // var column with the gene symbols (--annotate_symbol_col); 'index' or '' for the var_names
    val(symbol_col)
    // obs column to select cells by (--annotate_subset_col); '' for all cells
    val(subset_col)
    // Comma-separated values of subset_col to keep (--annotate_subset_values); '' for all cells
    val(subset_values)
    // obsm key of the report's UMAP (--umap_for_plots), checked here so that a missing key stops the
    // run at its first step; '' when unset
    val(umap_key)

    output:
    // Working copy for CELLTYPES_CELLTYPIST and SCVITOOLS_SCANVI: the cells of the subset, raw counts
    // in layers['counts'], obs batch, gene symbols as var_names; X as in the input
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_input"
    template('prepannotate.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_input"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        anndata: stub
        numpy: stub
        pandas: stub
        scipy: stub
    END_VERSIONS
    """
}
