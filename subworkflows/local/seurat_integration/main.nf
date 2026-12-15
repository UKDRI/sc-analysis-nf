include { ANNDATA_TO_SEURAT      } from '../../../modules/local/anndata/to_seurat'
include { SEURAT_NORMALIZE       } from '../../../modules/local/seurat/normalize'
include { SEURAT_INTEGRATELAYERS } from '../../../modules/local/seurat/integratelayers'

workflow SEURAT_INTEGRATION {

    take:
    ch_h5ad       // channel: [ val(meta), path(h5ad) ], log-normalised with var['highly_variable'], obsm['X_pca'], the raw counts in layers['counts'] and the batch column
    batch_col     //  string: obs column with the batches
    method        //  string: 'rpca' or 'cca'
    normalization //  string: 'sct' or 'lognormalize'
    dims          // integer: number of dimensions of the integration
    k_weight      // integer: Seurat's k.weight; every batch needs more cells
    seed          // integer: random seed of the normalisation (sct: SCTransform's sampling and the PCA)

    main:
    ch_versions = channel.empty()

    //
    // MODULE: the Seurat object of the HVGs (counts and log-normalised values), X_pca, the batch
    // and the per-cell totals over all genes, handed on as an RDS (never published)
    //
    converted = ANNDATA_TO_SEURAT(ch_h5ad, batch_col)
    ch_versions = ch_versions.mix(converted.versions)

    //
    // MODULE: the cells split by batch and normalised (SCTransform v2 on the counts of the HVGs,
    // or the log-normalised HVGs and X_pca), with a PCA, handed on as an RDS (never published)
    //
    normalized = SEURAT_NORMALIZE(converted.rds, normalization, dims, k_weight, seed)
    ch_versions = ch_versions.mix(normalized.versions)

    //
    // MODULE: Seurat v5 IntegrateLayers with RPCA or CCA (slim fragment with
    // obsm['X_seurat_<method>'])
    //
    integrated = SEURAT_INTEGRATELAYERS(normalized.rds, method, normalization, dims, k_weight, seed)
    ch_versions = ch_versions.mix(integrated.versions)

    emit:
    fragment = integrated.h5ad // channel: [ val(meta), path(h5ad) ], fragment with obsm['X_seurat_<method>'] (the cells Seurat integrated)
    versions = ch_versions     // channel: [ path(versions.yml) ]
}
