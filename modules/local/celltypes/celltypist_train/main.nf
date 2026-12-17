process CELLTYPES_CELLTYPIST_TRAIN {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // Built from containers/scanpy-ukdri-suite/Dockerfile. Same image as CELLTYPES_CELLTYPIST, so a model
    // is trained and applied with the same versions
    // docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2
    container "docker.io/nhecker/scanpy-ukdri-suite@sha256:4516240c15d5e8bf434497904741a6587d8327846f70ca7481843258abeab248"

    input:
    // A split of ADATA_TRAINSPLIT: raw counts in layers['counts'] (else X), obs label ('unknown' for
    // unlabelled cells, which are left out)
    tuple val(meta), path(h5ad, arity: 1)
    // Map: feature_selection, use_sgd, mini_batch (needs use_sgd), batch_size
    // (--train_celltypist_*)
    val(celltypist)

    output:
    // The CellTypist model; CELLTYPES_CELLTYPIST names its prediction column after the file stem
    tuple val(meta), path("${prefix}.pkl"), emit: model
    path "versions.yml"                   , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('celltypist_train.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.pkl"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        pandas: stub
        scanpy: stub
        celltypist: stub
        scikit-learn: stub
    END_VERSIONS
    """
}
