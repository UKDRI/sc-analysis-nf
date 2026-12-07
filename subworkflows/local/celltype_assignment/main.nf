include { CELLTYPES_CELLTYPIST  } from '../../../modules/local/celltypes/celltypist'
include { ADATA_ADD_OBS_OBSM    } from '../../../modules/local/adata/add_obs_obsm'
include { sampleOrGlobal        } from '../utils_sc_analysis_pipeline'
include { splitCelltypistModels } from '../utils_sc_analysis_pipeline'

workflow CELLTYPE_ASSIGNMENT {

    take:
    ch_h5ad          // channel: [ val(meta), path(h5ad) ]; meta.symbol_col: var column with the gene symbols ('index' where unset)
    celltypist_model //  string: --celltypist_model (built-in model names and/or .pkl files, comma-separated), or null

    main:
    ch_versions  = channel.empty()
    ch_annotated = channel.empty()
    ch_out       = ch_h5ad

    if (celltypist_model) {
        // Built-in model names and local model files (e.g. from --stage train_models)
        def models = splitCelltypistModels(celltypist_model)

        //
        // MODULE: CellTypist predictions per sample, as a slim obs fragment
        //
        celltypist = CELLTYPES_CELLTYPIST(
            ch_h5ad.map { meta, h5ad -> [meta, h5ad, sampleOrGlobal(meta, 'symbol_col', 'index')] },
            models.names,
            models.files,
        )
        ch_versions = ch_versions.mix(celltypist.versions)

        //
        // MODULE: the predictions added to the sample's object (keyed on meta.id)
        //
        annotated = ADATA_ADD_OBS_OBSM(
            ch_h5ad
                .map { meta, h5ad -> [meta.id, meta, h5ad] }
                .join(
                    celltypist.h5ad.map { meta, fragment -> [meta.id, fragment] },
                    by: 0,
                    failOnMismatch: true,
                    failOnDuplicate: true,
                )
                .map { _id, meta, h5ad, fragment -> [meta, h5ad, fragment] }
        )
        ch_versions  = ch_versions.mix(annotated.versions)
        ch_annotated = annotated.h5ad
        ch_out       = annotated.h5ad
    }

    emit:
    h5ad      = ch_out       // channel: [ val(meta), path(h5ad) ]; the input without --celltypist_model
    annotated = ch_annotated // channel: [ val(meta), path(h5ad) ], with the predictions; empty without --celltypist_model
    versions  = ch_versions  // channel: [ path(versions.yml) ]
}
