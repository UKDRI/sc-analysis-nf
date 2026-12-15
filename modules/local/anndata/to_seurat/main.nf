process ANNDATA_TO_SEURAT {
    tag "${meta.id}"
    // Holds two sparse matrices of the HVGs (counts and log data, each up to 2^31 - 1 non-zero
    // values, about 26 GB as a dgCMatrix) plus the copy CreateSeuratObject makes. process_high for
    // the memory; its CPUs are mostly idle (single-threaded R)
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    // Built from containers/seurat-ukdri-suite/Dockerfile (R 4.5 for anndataR 1.2.1, see containers/README.md)
    // docker.io/nhecker/seurat-ukdri-suite:5.5.1-1
    container "docker.io/nhecker/seurat-ukdri-suite@sha256:3c60267acff7e270b9eb579f7c92aebbb55743b28608425efd3a16d0d6683eca"

    input:
    // The stage's PCA object: obs (the batch column), var['highly_variable'], layers['counts'], X
    // and obsm['X_pca']; only these elements are read
    tuple val(meta), path(h5ad, arity: 1)
    // obs column with the batches
    val(batch_col)

    output:
    // Seurat object of the HVGs: RNA counts and data layers, the pca reduction, meta.data batch and
    // total_counts (DESIGN.md §6: an RDS hand-off; never published)
    tuple val(meta), path("${prefix}.rds"), emit: rds
    path "versions.yml"                   , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_seurat_object"
    template('to_seurat.R')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_seurat_object"
    """
    touch "${prefix}.rds"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r: stub
        Seurat: stub
        SeuratObject: stub
        rhdf5: stub
    END_VERSIONS
    """
}
