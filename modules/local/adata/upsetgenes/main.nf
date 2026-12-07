process ADATA_UPSETGENES {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // Built from containers/scanpy-ukdri-suite/Dockerfile (the base plus upsetplot and other tools)
    // docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2
    container "docker.io/nhecker/scanpy-ukdri-suite@sha256:4516240c15d5e8bf434497904741a6587d8327846f70ca7481843258abeab248"

    input:
    // names[i] is the sample id of h5ads[i] (the workflow passes the pairs sorted by id)
    tuple val(meta), val(names), path(h5ads)
    // Figure settings: [width: inches or '', height: inches or '', dpi: Integer, fontsize: Integer];
    // width and height '' keep upsetplot's own size
    val(figure)

    output:
    // Both only with at least two samples
    tuple val(meta), path("${prefix}_genes.png"), emit: plot, optional: true
    path "${prefix}_mqc.json"                   , emit: multiqc_files, optional: true
    path "versions.yml"                         , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template('upsetplot.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    // as the template: no plot with fewer than two (distinct) sample names
    def n_samples = (names instanceof List ? names as Set : [names] as Set).size()
    def touch_plot = n_samples >= 2 ? "touch \"${prefix}_genes.png\" \"${prefix}_mqc.json\"" : ''
    """
    ${touch_plot}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        scanpy: stub
        matplotlib: stub
        upsetplot: stub
    END_VERSIONS
    """
}
