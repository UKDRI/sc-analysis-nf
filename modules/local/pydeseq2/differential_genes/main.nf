process PYDESEQ2_DIFFERENTIAL_GENES {
    tag "${meta.group_file}: ${contrast.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // Built from containers/scanpy-ukdri-suite/Dockerfile (the base plus PyDESeq2)
    // docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2
    container "docker.io/nhecker/scanpy-ukdri-suite@sha256:4516240c15d5e8bf434497904741a6587d8327846f70ca7481843258abeab248"

    input:
    // The pseudobulk profiles of one group (ADATA_SPLITCOL; meta.group_file is the file's base name,
    // meta.contrast_file the file-safe contrast id) and one contrast: a map with id, variable, reference,
    // target, blocking (comma-separated), exclude_samples_col and exclude_samples_values
    // (comma-separated), '' when not set
    tuple val(meta), path(h5ad, arity: 1), val(contrast)
    // obs column with the groups (--diffgenes_group_col); its value is the group named in the status
    val(group_col)
    // Smallest number of pseudobulk samples on each side of the contrast (--diffgenes_min_samples)
    val(min_samples)

    output:
    // The DESeq2 results, when the contrast could be fitted in this group
    tuple val(meta), path("${prefix}.tsv")       , emit: tsv, optional: true
    // One status row: fitted ('ok') or 'skipped', with the reason
    tuple val(meta), path("${prefix}.status.tsv"), emit: status
    path "versions.yml"                          , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_${meta.group_file}_${meta.contrast_file}"
    // The contrast map as base64-encoded JSON: base64 holds only letters, digits, '+', '/' and '=', so
    // no contrast value is pasted into the script's text. Only the template reads it; nextflow lint
    // does not report a variable whose name starts with '_' as unused
    _contrast_b64 = groovy.json.JsonOutput.toJson(contrast).getBytes('UTF-8').encodeBase64().toString()
    template('deseq2_differential_genes.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_${meta.group_file}_${meta.contrast_file}"
    """
    touch "${prefix}.tsv"
    printf 'file\\tgroup\\tcontrast\\tvariable\\ttarget\\treference\\tstatus\\treason\\tn_target\\tn_reference\\tnote\\n' > "${prefix}.status.tsv"
    printf '%s\\tstub\\tstub\\tstub\\tstub\\tstub\\tok\\t\\t0\\t0\\t\\n' "${prefix}.tsv" >> "${prefix}.status.tsv"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        anndata: stub
        numpy: stub
        pandas: stub
        pydeseq2: stub
    END_VERSIONS
    """
}
