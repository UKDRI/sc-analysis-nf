include { ADATA_UNIFY      } from '../../../modules/local/adata/unify'
include { ADATA_UPSETGENES } from '../../../modules/local/adata/upsetgenes'
include { sampleOrGlobal   } from '../utils_sc_analysis_pipeline'

workflow UNIFY {

    take:
    ch_h5ad                  // channel: [ val(meta), path(h5ad) ]; meta: batch_col, label_col, unknown_label, symbol_col, counts_layer (samplesheet)
    duplicate_var_resolution //  string: 'mean', 'sum', 'max' or 'make_unique'
    aggregate_isoforms       // boolean: remove numeric '.<n>' suffixes from the gene symbols first
    figure                   //     map: plot settings [width: float or '', height: float or '', dpi:, fontsize:]

    main:
    ch_versions = channel.empty()

    //
    // MODULE: gene symbols as the index, duplicate genes resolved, obs sample / batch / label.
    // The samplesheet values per sample, with the fork's fallbacks where a cell is empty
    //
    unified = ADATA_UNIFY(
        ch_h5ad.map { meta, h5ad ->
            [
                meta,
                h5ad,
                sampleOrGlobal(meta, 'batch_col', 'batch'),
                sampleOrGlobal(meta, 'label_col', ''),
                sampleOrGlobal(meta, 'unknown_label', 'unknown'),
                sampleOrGlobal(meta, 'symbol_col', 'index'),
                sampleOrGlobal(meta, 'counts_layer', 'X'),
            ]
        },
        duplicate_var_resolution,
        aggregate_isoforms,
    )
    ch_versions = ch_versions.mix(unified.versions)

    //
    // MODULE: UpSet plot of the genes of the samples, over all samples. Sample ids and files
    // as pairs sorted by id, so that names[i] belongs to h5ads[i]
    //
    upset = ADATA_UPSETGENES(
        unified.h5ad.collect(flat: false).map { rows ->
            def sorted = rows.toSorted { row -> row[0].id }
            [[id: 'upset'], sorted.collect { row -> row[0].id }, sorted.collect { row -> row[1] }]
        },
        figure,
    )
    ch_versions = ch_versions.mix(upset.versions)

    emit:
    h5ad          = unified.h5ad        // channel: [ val(meta), path(h5ad) ]
    plots         = upset.plot          // channel: [ val(meta), path(png) ]; empty when the module draws no plot
    multiqc_files = upset.multiqc_files // channel: path(upset_mqc.json); empty when the module draws no plot
    versions      = ch_versions         // channel: [ path(versions.yml) ]
}
