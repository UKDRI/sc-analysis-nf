process SCANPY_SCRUBLET {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // Built from containers/scanpy-ukdri-suite/Dockerfile (the base plus scikit-image)
    // docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2
    container "docker.io/nhecker/scanpy-ukdri-suite@sha256:4516240c15d5e8bf434497904741a6587d8327846f70ca7481843258abeab248"

    input:
    tuple val(meta), path(h5ad), val(batch_col)
    // Figure settings: [width: inches or '', height: inches or '', dpi: Integer, fontsize: Integer];
    // width and height '' keep each plot's own size
    val(figure)

    output:
    tuple val(meta), path("${prefix}.h5ad")              , emit: h5ad
    tuple val(meta), path("${prefix}_distributions.png") , emit: plots
    path "${prefix}_mqc.json"                            , emit: multiqc_files
    path "versions.yml"                                  , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_scrublet"
    template('scrublet.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_scrublet"
    """
    touch "${prefix}.h5ad"
    touch "${prefix}_distributions.png"
    touch "${prefix}_mqc.json"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        scanpy: stub
        scikit-image: stub
    END_VERSIONS
    """
}
