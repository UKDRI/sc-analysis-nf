process CELDA_DECONTX {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // Built from containers/seurat-ukdri-suite/Dockerfile (R 4.5 for anndataR 1.2.1, see containers/README.md)
    // docker.io/nhecker/seurat-ukdri-suite:5.5.1-1
    container "docker.io/nhecker/seurat-ukdri-suite@sha256:3c60267acff7e270b9eb579f7c92aebbb55743b28608425efd3a16d0d6683eca"

    input:
    // raw: the unfiltered matrix as background, or [] for none; staged in its own directory, so its
    // name can never clash with the filtered h5ad's
    tuple val(meta), path(h5ad), path(raw, stageAs: 'background/*'), val(batch_col), val(input_layer), val(output_layer)

    output:
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_decontx"
    template('decontx.R')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_decontx"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r: stub
        anndataR: stub
        celda: stub
    END_VERSIONS
    """
}
