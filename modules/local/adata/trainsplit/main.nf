process ADATA_TRAINSPLIT {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    // The annotated reference
    tuple val(meta), path(h5ad, arity: 1)
    // obs column with the labels (--train_label_col); '' fails with a clear message
    val(label_col)
    // Label of unlabelled cells (--train_unknown_label); missing and empty values are unlabelled too
    val(unknown_label)
    // obs column with the batches (--train_batch_col); missing or '': one batch for all cells
    val(batch_col)
    // The raw counts (--train_counts_layer): '' = layers['counts'] when the input has it, else X;
    // 'X' or a layer name forces that matrix
    val(counts_layer)
    // var column with the gene symbols (--train_symbol_col); 'index' or '' for the var_names
    val(symbol_col)
    // Map: min_cells_per_label, max_cells_per_label (0 or null: no cap), test_fraction, split_by
    // (obs column of a group split, '' for a split per cell), evaluate (true: write train and test)
    val(split)

    output:
    // Every kept cell (capped per label with max_cells_per_label): raw counts in X and
    // layers['counts'], obs label and batch
    tuple val(meta), path("${prefix}_all.h5ad")         , emit: all
    // With split.evaluate: the training split (capped per label) and the test split (obs label
    // 'unknown', the hidden labels in label_true)
    tuple val(meta), path("${prefix}_train.h5ad")       , emit: train, optional: true
    tuple val(meta), path("${prefix}_test.h5ad")        , emit: test, optional: true
    // Cells per label: label, n_total, n_train, n_test, dropped, n_train_used, n_all_used
    tuple val(meta), path("${prefix}_label_counts.tsv"), emit: label_counts
    path "versions.yml"                                 , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('trainsplit.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}_all.h5ad"
    touch "${prefix}_label_counts.tsv"
    if [ "${split.evaluate}" = "true" ]; then
        touch "${prefix}_train.h5ad"
        touch "${prefix}_test.h5ad"
    fi
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        anndata: stub
        numpy: stub
        pandas: stub
        scipy: stub
        scikit-learn: stub
    END_VERSIONS
    """
}
