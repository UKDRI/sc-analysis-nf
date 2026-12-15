include { SCANPY_SCRUBLET      } from '../../../modules/local/scanpy/scrublet'
include { ADATA_REMOVEDOUBLETS } from '../../../modules/local/adata/removedoublets'
include { sampleOrGlobal       } from '../utils_sc_analysis_pipeline'

workflow DOUBLET_DETECTION {

    take:
    ch_h5ad         // channel: [ val(meta), path(h5ad) ]
    method          //  string: 'none' or 'scrublet'
    doublet_removal // boolean: remove the cells called doublets
    figure          //     map: plot settings [width: float or '', height: float or '', dpi:, fontsize:]

    main:
    ch_versions    = channel.empty()
    ch_out         = ch_h5ad
    ch_scrublet    = channel.empty()
    ch_plots       = channel.empty()
    ch_dedoubleted = channel.empty()
    ch_multiqc     = channel.empty()

    if (method == 'none') {
        if (doublet_removal) {
            error("DOUBLET_DETECTION: doublet removal needs a doublet detection method, not 'none'.")
        }
        log.info("DOUBLET_DETECTION: Not performed since 'none' selected.")
    }
    else if (method == 'scrublet') {
        // batch_col: the samplesheet column, '' (no batches) where unset
        scrublet = SCANPY_SCRUBLET(
            ch_h5ad.map { meta, h5ad -> [meta, h5ad, sampleOrGlobal(meta, 'batch_col', '')] },
            figure,
        )
        ch_out      = scrublet.h5ad
        ch_scrublet = scrublet.h5ad
        ch_plots    = scrublet.plots
        ch_multiqc  = scrublet.multiqc_files
        ch_versions = ch_versions.mix(scrublet.versions)

        // Remove the cells in obs['predicted_doublet'] (--doublet_removal); otherwise no cells
        // are removed and the call stays in obs
        if (doublet_removal) {
            removed = ADATA_REMOVEDOUBLETS(ch_scrublet)
            ch_out         = removed.h5ad
            ch_dedoubleted = removed.h5ad
            ch_multiqc     = ch_multiqc.mix(removed.multiqc_files)
            ch_versions    = ch_versions.mix(removed.versions)
        }
    }
    else {
        error("DOUBLET_DETECTION: Unexpected method for doublet detection: '${method}'.")
    }

    emit:
    h5ad          = ch_out         // channel: [ val(meta), path(h5ad) ]; the input with 'none'
    scrublet      = ch_scrublet    // channel: [ val(meta), path(h5ad) ]; empty with 'none'
    plots         = ch_plots       // channel: [ val(meta), path(png) ]; empty with 'none'
    dedoubleted   = ch_dedoubleted // channel: [ val(meta), path(h5ad) ]; empty without doublet_removal
    multiqc_files = ch_multiqc     // channel: path(*_mqc.json), scrublet's and doublet removal's per sample; empty with 'none'
    versions      = ch_versions    // channel: [ path(versions.yml) ]
}
