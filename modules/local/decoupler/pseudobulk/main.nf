process DECOUPLER_PSEUDOBULK {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    // The checked stage input, opened backed: X stays on disk and is not read; obs, var and the
    // layers (the sums come from layers['counts']), obsm, obsp and uns are loaded into memory
    tuple val(meta), path(h5ad, arity: 1)
    // obs column with the biological samples (--diffgenes_sample_col)
    val(sample_col)
    // obs columns the counts are summed within, comma-separated: the group column and every
    // contrast's variable and blocking columns
    val(group_cols)
    // Separator of the group values in the pseudobulk labels and of the sample and label in the
    // profile names (--diffgenes_group_sep)
    val(separator)

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_pseudobulk"
    template('pseudobulk.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_pseudobulk"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        anndata: stub
        decoupler: stub
        pandas: stub
    END_VERSIONS
    """
}
