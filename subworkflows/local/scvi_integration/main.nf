include { SCANPY_HVGS    } from '../../../modules/local/scanpy/hvgs'
include { SCVITOOLS_SCVI } from '../../../modules/local/scvitools/scvi'
include { orEmpty        } from '../utils_sc_analysis_pipeline'

workflow SCVI_INTEGRATION {

    take:
    ch_h5ad                //  channel: [ val(meta), path(h5ad) ], log-normalised, the raw counts in layers['counts'], obs 'batch'
    integration_hvgs       //  integer: number of HVGs selected per batch for scVI (0 automatic, negative all genes); not used with scvi_model
    hvg_flavor             //   string: 'seurat_v3', 'seurat' or 'pearson_residuals'
    hvg_span               //    float: loess span of the seurat_v3 HVG method
    scvi                   //      map: [n_latent:, n_hidden:, n_layers:, dispersion:, gene_likelihood:, max_epochs: integer or null, query_max_epochs:]
    categorical_covariates //   string: obs columns, comma-separated, or null
    continuous_covariates  //   string: obs columns, comma-separated, or null
    scvi_model             //   string: pre-trained scVI model (.pt) to map the cells onto, or null to train one

    main:
    ch_versions = channel.empty()

    //
    // MODULE: the highly variable genes per batch, subset, as scVI's input. A query onto
    // --scvi_model keeps all genes: the reference model defines them
    //
    ch_scvi_in  = ch_h5ad
    ch_hvg_h5ad = channel.empty()
    if (!scvi_model) {
        hvgs = SCANPY_HVGS(ch_h5ad, integration_hvgs, hvg_flavor, hvg_span, 'batch', true)
        ch_versions = ch_versions.mix(hvgs.versions)
        ch_scvi_in  = hvgs.h5ad
        ch_hvg_h5ad = hvgs.h5ad
    }

    //
    // MODULE: scVI, trained from scratch, or the cells mapped onto --scvi_model (slim fragment
    // with obsm['X_scvi'])
    //
    scvi_out = SCVITOOLS_SCVI(
        ch_scvi_in,
        scvi_model ? file(scvi_model, checkIfExists: true, glob: false) : [],
        'batch',
        orEmpty(categorical_covariates),
        orEmpty(continuous_covariates),
        scvi,
    )
    ch_versions = ch_versions.mix(scvi_out.versions)

    emit:
    scvi_h5ad  = scvi_out.h5ad  // channel: [ val(meta), path(h5ad) ], fragment with obsm['X_scvi'] (the cells with counts)
    scvi_model = scvi_out.model // channel: [ val(meta), path(model.pt) ]
    hvg_h5ad   = ch_hvg_h5ad    // channel: [ val(meta), path(h5ad) ], scVI's input, subset to the HVGs (intermediate); empty with scvi_model
    versions   = ch_versions    // channel: [ path(versions.yml) ]
}
