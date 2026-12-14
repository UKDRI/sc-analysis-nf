process SEURAT_NORMALIZE {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    // Built from containers/seurat-ukdri-suite/Dockerfile (R 4.5 for anndataR 1.2.1, see containers/README.md)
    // docker.io/nhecker/seurat-ukdri-suite:5.5.1-1
    container "docker.io/nhecker/seurat-ukdri-suite@sha256:3c60267acff7e270b9eb579f7c92aebbb55743b28608425efd3a16d0d6683eca"

    input:
    // The stage's PCA object: obs (the batch column), var['highly_variable'], and layers['counts']
    // (sct) or X and obsm['X_pca'] (lognormalize); only these elements are read
    tuple val(meta), path(h5ad, arity: 1)
    // obs column with the batches
    val(batch_col)
    // 'sct' (SCTransform v2 on the HVG counts) or 'lognormalize' (the stage's log-normalised X and PCA)
    val(normalization)
    // Integrated dimensions and k.weight of SEURAT_INTEGRATELAYERS: the PCA gets dims components,
    // and both are checked against the batch sizes before normalising
    val(dims)
    val(k_weight)

    output:
    // The split, normalised and slimmed Seurat object (DESIGN.md §6: the one RDS hand-off; never published)
    tuple val(meta), path("${prefix}.rds"), emit: rds
    path "versions.yml"                   , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_seurat_norm"
    template('normalize.R')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_seurat_norm"
    """
    touch "${prefix}.rds"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r: stub
        Seurat: stub
        SeuratObject: stub
        sctransform: stub
        glmGamPoi: stub
        rhdf5: stub
    END_VERSIONS
    """
}
