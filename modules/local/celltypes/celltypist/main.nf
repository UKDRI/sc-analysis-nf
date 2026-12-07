process CELLTYPES_CELLTYPIST {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // Built from containers/scanpy-ukdri-suite/Dockerfile (the base plus CellTypist and other tools)
    // docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2
    container "docker.io/nhecker/scanpy-ukdri-suite@sha256:4516240c15d5e8bf434497904741a6587d8327846f70ca7481843258abeab248"

    input:
    tuple val(meta), path(h5ad), val(symbol_col)
    // Built-in model names (downloaded at run time); may be empty ([])
    val(models)
    // Local model files (.pkl, e.g. from --stage train_models); [] when none
    path(model_files, stageAs: 'celltypist_models/*')

    output:
    // Fragment: obs celltypist:<model> and celltypist:<model>:conf per model, the input's cells, no genes
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_celltypist"
    template('celltypist.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_celltypist"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        pandas: stub
        scanpy: stub
        anndata: stub
        celltypist: stub
    END_VERSIONS
    """
}
