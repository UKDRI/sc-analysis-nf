process CELLTYPES_EVALUATE {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    // Cells with both the predicted and the true labels in obs (only obs is read, backed);
    // meta.method names the outputs
    tuple val(meta), path(h5ad, arity: 1)
    // obs column with the predictions (e.g. celltypist:<model>, scanvi:<model>)
    val(pred_col)
    // obs column with the true labels (label_true of ADATA_TRAINSPLIT's test split); 'unknown' and
    // missing values are not evaluated
    val(true_col)

    output:
    // metric, value: n_cells, accuracy, balanced_accuracy, macro_f1, weighted_f1
    tuple val(meta), path("${prefix}_metrics.tsv")  , emit: metrics
    // label, precision, recall, f1, support, n_predicted
    tuple val(meta), path("${prefix}_per_label.tsv"), emit: per_label
    // Counts, rows the true labels (true_label), columns the predicted labels
    tuple val(meta), path("${prefix}_confusion.tsv"), emit: confusion
    path "versions.yml"                             , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.method}"
    template('evaluate.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.method}"
    """
    touch "${prefix}_metrics.tsv"
    touch "${prefix}_per_label.tsv"
    touch "${prefix}_confusion.tsv"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        anndata: stub
        numpy: stub
        pandas: stub
        scikit-learn: stub
    END_VERSIONS
    """
}
