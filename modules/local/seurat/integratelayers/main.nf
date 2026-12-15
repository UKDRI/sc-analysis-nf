process SEURAT_INTEGRATELAYERS {
    tag "${meta.id}"
    // process_high for the memory; its CPUs are mostly idle (single-threaded R)
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    // Built from containers/seurat-ukdri-suite/Dockerfile (R 4.5 for anndataR 1.2.1, see containers/README.md)
    // docker.io/nhecker/seurat-ukdri-suite:5.5.1-1
    container "docker.io/nhecker/seurat-ukdri-suite@sha256:3c60267acff7e270b9eb579f7c92aebbb55743b28608425efd3a16d0d6683eca"

    input:
    // The Seurat object of SEURAT_NORMALIZE
    tuple val(meta), path(rds, arity: 1)
    // 'rpca' (RPCAIntegration) or 'cca' (CCAIntegration)
    val(method)
    // The normalisation SEURAT_NORMALIZE used ('sct' or 'lognormalize'); checked against the object
    val(normalization)
    // Dimensions integrated (1:dims) and IntegrateLayers' k.weight
    val(dims)
    val(k_weight)
    // Random seed (--seurat_seed): set.seed; IntegrateLayers' own random steps keep fixed seeds
    val(seed)

    output:
    // Fragment: obsm X_seurat_<method> on the object's cells, no genes and no X
    tuple val(meta), path("${prefix}.h5ad"), emit: h5ad
    path "versions.yml"                    , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_seurat"
    template('integratelayers.R')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_seurat"
    """
    touch "${prefix}.h5ad"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r: stub
        Seurat: stub
        SeuratObject: stub
        anndataR: stub
        rhdf5: stub
    END_VERSIONS
    """
}
