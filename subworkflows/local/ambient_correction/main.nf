include { CELDA_DECONTX  } from '../../../modules/local/celda/decontx'
include { sampleOrGlobal } from '../utils_sc_analysis_pipeline'

workflow AMBIENT_CORRECTION {

    take:
    ch_pairing                    // channel: [ val(meta), path(h5ad), path(unfiltered) or [] ]
    method                        //  string: 'none' or 'decontx'; meta.ambient_correction overrides it per sample
    ambient_corrected_integration // boolean: the corrected counts replace X; meta.ambient_corrected_integration overrides it per sample

    main:
    ch_versions = channel.empty()

    if (!(method in ['none', 'decontx'])) {
        error("AMBIENT_CORRECTION: Unexpected method for ambient RNA correction: '${method}'.")
    }

    //
    // The method of each sample: the samplesheet column, or the global method
    //
    ch_method = ch_pairing.map { meta, h5ad, unfiltered ->
        [meta, h5ad, unfiltered, sampleOrGlobal(meta, 'ambient_correction', method)]
    }

    ch_none = ch_method
        .filter { _meta, _h5ad, _unfiltered, sample_method -> sample_method == 'none' }
        .map { meta, h5ad, _unfiltered, _sample_method -> [meta, h5ad] }

    // batch_col 'batch' and counts_layer 'X' where unset, as in the fork. The corrected counts
    // replace X with ambient_corrected_integration, else they go to their own layer. Where they
    // replace X, X holds the sample's counts from here on: meta.counts_layer becomes 'X', or
    // ADATA_UNIFY would take the raw counts back from the samplesheet's counts_layer (a fork
    // bug). The decontX input layer is still the samplesheet's
    ch_decontx = ch_method
        .filter { _meta, _h5ad, _unfiltered, sample_method -> sample_method == 'decontx' }
        .map { meta, h5ad, unfiltered, _sample_method ->
            def output_layer = sampleOrGlobal(meta, 'ambient_corrected_integration', ambient_corrected_integration) ? 'X' : 'ambient_corrected_decontx'
            [
                output_layer == 'X' ? meta + [counts_layer: 'X'] : meta,
                h5ad,
                unfiltered,
                sampleOrGlobal(meta, 'batch_col', 'batch'),
                sampleOrGlobal(meta, 'counts_layer', 'X'),
                output_layer,
            ]
        }

    ch_method
        .filter { _meta, _h5ad, _unfiltered, sample_method -> !(sample_method in ['none', 'decontx']) }
        .subscribe { meta, _h5ad, _unfiltered, sample_method ->
            error("AMBIENT_CORRECTION: Unexpected method for ambient RNA correction of sample ${meta.id}: '${sample_method}'.")
        }

    corrected = CELDA_DECONTX(ch_decontx)
    ch_versions = ch_versions.mix(corrected.versions)

    emit:
    h5ad     = ch_none.mix(corrected.h5ad) // channel: [ val(meta), path(h5ad) ]; meta.counts_layer 'X' where the corrected counts replaced X
    decontx  = corrected.h5ad              // channel: [ val(meta), path(h5ad) ]; the decontX samples only
    versions = ch_versions                 // channel: [ path(versions.yml) ]
}
