/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { LOAD_H5AD              } from '../subworkflows/local/load_h5ad'
include { ADATA_ADDSAMPLE        } from '../modules/local/adata/addsample'
include { ADATA_ADDMETADATA      } from '../modules/local/adata/addmetadata'
include { QUALITY_CONTROL        } from '../subworkflows/local/quality_control'
include { CUSTOM_COLLATEVERSIONS } from '../modules/local/custom/collateversions'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow QC_CLUSTERING {

    take:
    ch_samplesheet                // channel: [ val(meta), path(filtered), path(unfiltered) or [] ] from --input
    metadata                      //  string: --metadata (per-sample metadata TSV), or null
    metadata_sample_col           //  string: column of --metadata with the sample ids
    doublet_detection             //  string: 'none' or 'scrublet'
    doublet_removal               // boolean: remove the cells called doublets
    ambient_correction            //  string: 'none' or 'decontx'; per-sample override in the samplesheet
    ambient_corrected_integration // boolean: the corrected counts replace X; per-sample override
    min_cells                     // integer: per-sample override
    min_genes                     // integer: per-sample override
    max_genes                     // integer or null: per-sample override
    min_counts                    // integer: per-sample override
    max_counts                    // integer or null: per-sample override
    min_counts_gene               // integer: per-sample override
    max_mito_percentage           //   float: per-sample override
    automatic_cell_filtering      // boolean: per-sample override
    filtering_keep_outliers       // boolean: mark the cells that fail the thresholds instead of removing them
    nmads                         //     map: N-MAD bounds of automatic cell filtering [genes_lower:, genes_upper:, counts_lower:, counts_upper:, mito_upper:]
    figure                        //     map: plot settings [width: float or '', height: float or '', dpi:, fontsize:]

    main:
    ch_versions = channel.empty()

    //
    // SUBWORKFLOW: load and convert the inputs to h5ad
    //
    load = LOAD_H5AD(ch_samplesheet)
    ch_versions = ch_versions.mix(load.versions)

    //
    // MODULE: record the sample in obs and add the per-sample metadata from --metadata, on the
    // filtered object only (the unfiltered one is only the ambient RNA background)
    //
    sample = ADATA_ADDSAMPLE(load.h5ad.map { meta, filtered, _unfiltered -> [meta, filtered] })
    ch_versions = ch_versions.mix(sample.versions)
    ch_cells = sample.h5ad

    ch_metadata_h5ad = channel.empty()
    if (metadata) {
        sample_metadata = ADATA_ADDMETADATA(ch_cells, file(metadata, checkIfExists: true), metadata_sample_col)
        ch_versions = ch_versions.mix(sample_metadata.versions)
        ch_cells = sample_metadata.h5ad
        ch_metadata_h5ad = sample_metadata.h5ad
    }

    // Back with the sample's unfiltered object, keyed on meta.id
    ch_h5ad = load.h5ad
        .map { meta, _filtered, unfiltered -> [meta.id, meta, unfiltered] }
        .join(ch_cells.map { meta, h5ad -> [meta.id, h5ad] }, by: 0, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, meta, unfiltered, h5ad -> [meta, h5ad, unfiltered] }

    //
    // SUBWORKFLOW: quality control per sample
    //
    qc = QUALITY_CONTROL(
        ch_h5ad,
        doublet_detection,
        doublet_removal,
        ambient_correction,
        ambient_corrected_integration,
        min_cells,
        min_genes,
        max_genes,
        min_counts,
        max_counts,
        min_counts_gene,
        max_mito_percentage,
        automatic_cell_filtering,
        filtering_keep_outliers,
        nmads,
        figure,
    )
    ch_versions = ch_versions.mix(qc.versions)

    //
    // MODULE: collate the software versions of every process of the stage
    //
    collated = CUSTOM_COLLATEVERSIONS(ch_versions.collect(), 'qc_clustering')

    emit:
    converted_h5ad   = load.converted       // channel: [ val(meta), path(h5ad) ], converted inputs (intermediate)
    sample_h5ad      = sample.h5ad          // channel: [ val(meta), path(h5ad) ], with obs['sample'] (intermediate)
    metadata_h5ad    = ch_metadata_h5ad     // channel: [ val(meta), path(h5ad) ], with --metadata (intermediate)
    qc_raw_h5ad      = qc.qc_raw_h5ad       // channel: [ val(meta), path(h5ad) ], with the QC metrics (intermediate)
    qc_raw_plots     = qc.qc_raw_plots      // channel: [ val(meta), path(png) ], QC plots per sample
    scrublet_h5ad    = qc.scrublet_h5ad     // channel: [ val(meta), path(h5ad) ] (intermediate)
    scrublet_plots   = qc.scrublet_plots    // channel: [ val(meta), path(png) ], scrublet's plot per sample
    dedoubleted_h5ad = qc.dedoubleted_h5ad  // channel: [ val(meta), path(h5ad) ] (intermediate)
    decontx_h5ad     = qc.decontx_h5ad      // channel: [ val(meta), path(h5ad) ] (intermediate)
    qc_h5ad          = qc.h5ad              // channel: [ val(meta), path(h5ad) ], after all QC steps
    sizes            = qc.sizes             // channel: [ val(meta), path(tsv) ], cells per sample and QC step
    versions         = collated.yml         // channel: path(qc_clustering_software_mqc_versions.yml)
}
