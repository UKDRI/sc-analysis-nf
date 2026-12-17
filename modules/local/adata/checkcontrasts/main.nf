process ADATA_CHECKCONTRASTS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    // The stage input (a downstream h5ad); only obs, the var names and whether layers['counts']
    // exists are read
    tuple val(meta), path(h5ad, arity: 1)
    // The contrasts (TSV with a header; columns id, variable, reference, target and the optional
    // blocking, exclude_samples_col, exclude_samples_values), read by column name
    path(contrasts)
    // obs column with the groups each contrast is tested within (--diffgenes_group_col)
    val(group_col)
    // obs column with the biological samples (--diffgenes_sample_col)
    val(sample_col)
    // Separators of the result file names '<meta.id><group_sep><group><contrast_sep><contrast>'
    // (--diffgenes_group_sep, --diffgenes_contrast_sep); no file-safe group name or contrast id may contain them
    val(group_sep)
    val(contrast_sep)

    output:
    // The input itself, passed through once it is checked, so that the analysis waits for the check
    tuple val(meta), path(h5ad, includeInputs: true), emit: h5ad
    // The warnings, one per line (empty when there is none), for the workflow to log
    path "warnings.txt"                              , emit: warnings
    path "versions.yml"                              , emit: versions

    script:
    template('checkcontrasts.py')

    stub:
    """
    touch warnings.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        anndata: stub
        h5py: stub
        pandas: stub
    END_VERSIONS
    """
}
