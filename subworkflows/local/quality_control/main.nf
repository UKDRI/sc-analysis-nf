include { ADATA_GETSIZE as GET_UNFILTERED_SIZE  } from '../../../modules/local/adata/getsize'
include { ADATA_GETSIZE as GET_FILTERED_SIZE    } from '../../../modules/local/adata/getsize'
include { ADATA_GETSIZE as GET_DEDOUBLETED_SIZE } from '../../../modules/local/adata/getsize'
include { ADATA_GETSIZE as GET_THRESHOLDED_SIZE } from '../../../modules/local/adata/getsize'
include { SCANPY_QC as QC_RAW                   } from '../../../modules/local/scanpy/qc'
include { SCANPY_FILTER                         } from '../../../modules/local/scanpy/filter'
include { CUSTOM_WRITEFILE as WRITE_SIZE_LIST   } from '../../../modules/local/custom/writefile'
include { CUSTOM_COLLECTSIZES as COLLECT_SIZES  } from '../../../modules/local/custom/collectsizes'
include { DOUBLET_DETECTION                     } from '../doublet_detection'
include { AMBIENT_CORRECTION                    } from '../ambient_correction'
include { sampleOrGlobal                        } from '../utils_sc_analysis_pipeline'
include { orEmpty                               } from '../utils_sc_analysis_pipeline'

workflow QUALITY_CONTROL {

    take:
    ch_h5ad                       // channel: [ val(meta), path(filtered h5ad), path(unfiltered h5ad) or [] ]
    doublet_detection             //  string: 'none' or 'scrublet'
    doublet_removal               // boolean: remove the cells called doublets
    ambient_correction            //  string: 'none' or 'decontx'; meta.ambient_correction overrides it per sample
    ambient_corrected_integration // boolean: the corrected counts replace X; per-sample override in meta
    min_cells                     // integer: per-sample override in meta
    min_genes                     // integer: per-sample override in meta
    max_genes                     // integer or null (no upper limit): per-sample override in meta
    min_counts                    // integer: per-sample override in meta
    max_counts                    // integer or null (no upper limit): per-sample override in meta
    min_counts_gene               // integer: per-sample override in meta
    max_mito_percentage           //   float: per-sample override in meta
    automatic_cell_filtering      // boolean: per-sample override in meta
    filtering_keep_outliers       // boolean: mark the cells that fail the thresholds instead of removing them
    nmads                         //     map: N-MAD bounds of automatic cell filtering [genes_lower:, genes_upper:, counts_lower:, counts_upper:, mito_upper:]
    figure                        //     map: plot settings [width: float or '', height: float or '', dpi:, fontsize:]

    main:
    ch_versions = channel.empty()
    ch_sizes    = channel.empty()
    ch_multiqc  = channel.empty()

    //
    // MODULE: cells before any filtering (the unfiltered matrix where given) and in the
    // filtered matrix
    //
    unfiltered_size = GET_UNFILTERED_SIZE(ch_h5ad.map { meta, filtered, unfiltered -> [meta, unfiltered ?: filtered] })
    ch_versions = ch_versions.mix(unfiltered_size.versions)
    ch_sizes = ch_sizes.mix(unfiltered_size.size.map { meta, size -> [meta.id, 'unfiltered', readSize(size)] })

    filtered_size = GET_FILTERED_SIZE(ch_h5ad.map { meta, filtered, _unfiltered -> [meta, filtered] })
    ch_versions = ch_versions.mix(filtered_size.versions)
    ch_sizes = ch_sizes.mix(filtered_size.size.map { meta, size -> [meta.id, 'filtered', readSize(size)] })

    //
    // MODULE: QC metrics and plots
    //
    qc_raw = QC_RAW(ch_h5ad.map { meta, filtered, _unfiltered -> [meta, filtered] }, figure)
    ch_versions = ch_versions.mix(qc_raw.versions)
    ch_multiqc = ch_multiqc.mix(qc_raw.multiqc_files)

    //
    // SUBWORKFLOW: doublet detection (and removal)
    //
    doublets = DOUBLET_DETECTION(qc_raw.h5ad, doublet_detection, doublet_removal, figure)
    ch_versions = ch_versions.mix(doublets.versions)
    ch_multiqc = ch_multiqc.mix(doublets.multiqc_files)

    if (doublet_removal && doublet_detection != 'none') {
        dedoubleted_size = GET_DEDOUBLETED_SIZE(doublets.h5ad)
        ch_versions = ch_versions.mix(dedoubleted_size.versions)
        ch_sizes = ch_sizes.mix(dedoubleted_size.size.map { meta, size -> [meta.id, 'dedoubleted', readSize(size)] })
    }

    //
    // SUBWORKFLOW: ambient RNA correction, with the unfiltered matrix as background (keyed
    // on meta.id)
    //
    ambient = AMBIENT_CORRECTION(
        doublets.h5ad
            .map { meta, h5ad -> [meta.id, meta, h5ad] }
            .join(
                ch_h5ad.map { meta, _filtered, unfiltered -> [meta.id, unfiltered] },
                by: 0,
                failOnMismatch: true,
                failOnDuplicate: true,
            )
            .map { _id, meta, h5ad, unfiltered -> [meta, h5ad, unfiltered] },
        ambient_correction,
        ambient_corrected_integration,
    )
    ch_versions = ch_versions.mix(ambient.versions)

    //
    // MODULE: cell and gene filtering. Thresholds per sample: the samplesheet value if set,
    // otherwise the global one; an unset maximum is '' (no upper limit)
    //
    filtered = SCANPY_FILTER(
        ambient.h5ad.map { meta, h5ad ->
            [
                meta,
                h5ad,
                orEmpty(sampleOrGlobal(meta, 'min_cells', min_cells)),
                orEmpty(sampleOrGlobal(meta, 'min_genes', min_genes)),
                orEmpty(sampleOrGlobal(meta, 'max_genes', max_genes)),
                orEmpty(sampleOrGlobal(meta, 'min_counts', min_counts)),
                orEmpty(sampleOrGlobal(meta, 'max_counts', max_counts)),
                orEmpty(sampleOrGlobal(meta, 'min_counts_gene', min_counts_gene)),
                orEmpty(sampleOrGlobal(meta, 'max_mito_percentage', max_mito_percentage)),
                orEmpty(sampleOrGlobal(meta, 'automatic_cell_filtering', automatic_cell_filtering)),
            ]
        },
        filtering_keep_outliers,
        nmads,
        figure,
    )
    ch_versions = ch_versions.mix(filtered.versions)
    ch_multiqc = ch_multiqc.mix(filtered.multiqc_files)

    thresholded_size = GET_THRESHOLDED_SIZE(filtered.h5ad)
    ch_versions = ch_versions.mix(thresholded_size.versions)
    ch_sizes = ch_sizes.mix(thresholded_size.size.map { meta, size -> [meta.id, 'thresholded', readSize(size)] })

    //
    // MODULE: cells per sample and QC step, as a table (size_list.tsv: sample, state, size)
    //
    size_list = WRITE_SIZE_LIST(
        ch_sizes.collect(flat: false).map { rows ->
            def lines = rows.collect { sample, state, size -> "${sample}\t${state}\t${size}" }.toSorted()
            ['size_list.tsv', (['sample\tstate\tsize'] + lines).join('\n') + '\n']
        }
    )

    collect_sizes = COLLECT_SIZES(size_list.file.map { size_file -> [[id: 'sizes'], size_file] })
    ch_versions = ch_versions.mix(collect_sizes.versions)
    ch_multiqc = ch_multiqc.mix(collect_sizes.multiqc_files)

    emit:
    h5ad             = filtered.h5ad        // channel: [ val(meta), path(h5ad) ], after all QC steps
    qc_raw_h5ad      = qc_raw.h5ad          // channel: [ val(meta), path(h5ad) ], with the QC metrics
    qc_raw_plots     = qc_raw.plots         // channel: [ val(meta), path(png) ], QC_RAW's plots
    scrublet_h5ad    = doublets.scrublet    // channel: [ val(meta), path(h5ad) ]; empty without scrublet
    scrublet_plots   = doublets.plots       // channel: [ val(meta), path(png) ]; empty without scrublet
    dedoubleted_h5ad = doublets.dedoubleted // channel: [ val(meta), path(h5ad) ]; empty without doublet removal
    decontx_h5ad     = ambient.decontx      // channel: [ val(meta), path(h5ad) ]; the decontX samples only
    sizes            = collect_sizes.tsv    // channel: [ val(meta), path(tsv) ], cells per sample and QC step
    multiqc_files    = ch_multiqc           // channel: path(*_mqc.json), of QC_RAW, scrublet, doublet removal and filtering per sample, and of the cell counts
    versions         = ch_versions          // channel: [ path(versions.yml) ]
}

//
// The number in a size file of ADATA_GETSIZE (0 for an empty file, as in a stub run)
//
def readSize(size_file) {
    def text = size_file.text.trim()
    return text ? text.toInteger() : 0
}
