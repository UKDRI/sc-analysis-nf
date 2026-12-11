/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { LOAD_H5AD              } from '../subworkflows/local/load_h5ad'
include { ADATA_ADDSAMPLE        } from '../modules/local/adata/addsample'
include { ADATA_ADDMETADATA      } from '../modules/local/adata/addmetadata'
include { QUALITY_CONTROL        } from '../subworkflows/local/quality_control'
include { CELLTYPE_ASSIGNMENT    } from '../subworkflows/local/celltype_assignment'
include { UNIFY                  } from '../subworkflows/local/unify'
include { ADATA_MERGE            } from '../modules/local/adata/merge'
include { SCANPY_LOGNORMALIZE    } from '../modules/local/scanpy/lognormalize'
include { SCANPY_HVGS            } from '../modules/local/scanpy/hvgs'
include { SCANPY_PCA             } from '../modules/local/scanpy/pca'
include { SCANPY_NEIGHBORS       } from '../modules/local/scanpy/neighbors'
include { SCANPY_UMAP            } from '../modules/local/scanpy/umap'
include { SCANPY_LEIDEN          } from '../modules/local/scanpy/leiden'
include { ADATA_PUBLISH          } from '../modules/local/adata/publish'
include { CUSTOM_COLLATEVERSIONS } from '../modules/local/custom/collateversions'
include { mergeForceObsCols      } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { orEmpty                } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { clusteringGraph        } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { qcClusteringGraphs     } from '../subworkflows/local/utils_sc_analysis_pipeline'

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
    celltypist_model              //  string: built-in CellTypist model names and/or .pkl files, comma-separated, or null
    duplicate_var_resolution      //  string: 'mean', 'sum', 'max' or 'make_unique'
    aggregate_isoforms            // boolean: remove numeric '.<n>' suffixes from the gene symbols first
    force_obs_cols                //  string: obs columns the merge keeps even if not every sample has them, comma-separated, or null
    n_hvgs                        // integer: number of highly variable genes for the PCA (0 automatic, negative all genes)
    hvg_flavor                    //  string: 'seurat_v3', 'seurat' or 'pearson_residuals'
    hvg_span                      //   float: loess span of the seurat_v3 HVG method
    pca_n_comps                   // integer: number of principal components
    neighbors_n_pcs               // integer or null: principal components of the PCA neighbour graph; null for all
    clustering_resolutions        //  string: Leiden resolutions, comma-separated
    cluster_neighbors             //  string: neighbour graph Leiden clusters on, or null for the default graph
    project_name                  //  string: prefix of the stage's result file name, or null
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
    // SUBWORKFLOW: cell type predictions per sample (CellTypist)
    //
    celltypes = CELLTYPE_ASSIGNMENT(qc.h5ad, celltypist_model)
    ch_versions = ch_versions.mix(celltypes.versions)

    //
    // SUBWORKFLOW: gene symbols, duplicate genes and obs sample / batch / label made the same
    // in every sample, and the UpSet plot of their genes
    //
    unify = UNIFY(celltypes.h5ad, duplicate_var_resolution, aggregate_isoforms, figure)
    ch_versions = ch_versions.mix(unify.versions)

    //
    // MODULE: the samples merged on the genes they share. The obs columns kept besides those
    // every sample has: --force_obs_cols, 'sample' and the --metadata columns
    //
    merged = ADATA_MERGE(
        unify.h5ad.collect(flat: false).map { rows ->
            [[id: 'merged'], rows.collect { _meta, h5ad -> h5ad }.toSorted { h5ad -> h5ad.name }]
        },
        mergeForceObsCols(force_obs_cols, metadata, metadata_sample_col),
    )
    ch_versions = ch_versions.mix(merged.versions)

    //
    // MODULE: log-normalised values in X (the raw counts stay in layers['counts'])
    //
    normalized = SCANPY_LOGNORMALIZE(merged.h5ad)
    ch_versions = ch_versions.mix(normalized.versions)

    //
    // MODULE: highly variable genes for the PCA and UMAP, selected over all cells without a
    // batch key (the view before integration), flagged in var without subsetting
    //
    hvgs = SCANPY_HVGS(normalized.h5ad, n_hvgs, hvg_flavor, hvg_span, '', false)
    ch_versions = ch_versions.mix(hvgs.versions)

    //
    // MODULE: PCA on the highly variable genes (obsm['X_pca'])
    //
    pca = SCANPY_PCA(hvgs.h5ad, pca_n_comps)
    ch_versions = ch_versions.mix(pca.versions)

    //
    // MODULE: the PCA neighbour graph (uns['neighbors_pca'] and its obsp matrices)
    //
    neighbors = SCANPY_NEIGHBORS(pca.h5ad, 'X_pca', 'neighbors_pca', orEmpty(neighbors_n_pcs))
    ch_versions = ch_versions.mix(neighbors.versions)

    //
    // MODULE: UMAP on the PCA graph (obsm['X_umap_pca'], and its alias X_umap)
    //
    umap = SCANPY_UMAP(neighbors.h5ad, 'neighbors_pca', 'X_umap_pca')
    ch_versions = ch_versions.mix(umap.versions)

    //
    // MODULE: Leiden clustering on --cluster_neighbors, or on the default graph (obs
    // 'leiden_<resolution>', and 'leiden' for the first resolution)
    //
    leiden = SCANPY_LEIDEN(
        umap.h5ad,
        clustering_resolutions,
        'leiden',
        clusteringGraph(cluster_neighbors, qcClusteringGraphs()),
    )
    ch_versions = ch_versions.mix(leiden.versions)

    //
    // MODULE: the stage's result, written sparse and compressed, named after meta.id:
    // '[<project_name>_]qc_clustering'
    //
    def result_id = project_name ? "${project_name}_qc_clustering" : 'qc_clustering'
    published = ADATA_PUBLISH(leiden.h5ad.map { _meta, h5ad -> [[id: result_id], h5ad] })
    ch_versions = ch_versions.mix(published.versions)

    //
    // MODULE: collate the software versions of every process of the stage
    //
    collated = CUSTOM_COLLATEVERSIONS(ch_versions.collect(), 'qc_clustering')

    emit:
    converted_h5ad     = load.converted       // channel: [ val(meta), path(h5ad) ], converted inputs (intermediate)
    sample_h5ad        = sample.h5ad          // channel: [ val(meta), path(h5ad) ], with obs['sample'] (intermediate)
    metadata_h5ad      = ch_metadata_h5ad     // channel: [ val(meta), path(h5ad) ], with --metadata (intermediate)
    qc_raw_h5ad        = qc.qc_raw_h5ad       // channel: [ val(meta), path(h5ad) ], with the QC metrics (intermediate)
    qc_raw_plots       = qc.qc_raw_plots      // channel: [ val(meta), path(png) ], QC plots per sample
    scrublet_h5ad      = qc.scrublet_h5ad     // channel: [ val(meta), path(h5ad) ] (intermediate)
    scrublet_plots     = qc.scrublet_plots    // channel: [ val(meta), path(png) ], scrublet's plot per sample
    dedoubleted_h5ad   = qc.dedoubleted_h5ad  // channel: [ val(meta), path(h5ad) ] (intermediate)
    decontx_h5ad       = qc.decontx_h5ad      // channel: [ val(meta), path(h5ad) ] (intermediate)
    qc_h5ad            = qc.h5ad              // channel: [ val(meta), path(h5ad) ], after all QC steps (intermediate)
    sizes              = qc.sizes             // channel: [ val(meta), path(tsv) ], cells per sample and QC step
    celltypist_h5ad    = celltypes.annotated  // channel: [ val(meta), path(h5ad) ], with the CellTypist predictions (intermediate); empty without --celltypist_model
    unified_h5ad       = unify.h5ad           // channel: [ val(meta), path(h5ad) ], unified per sample (intermediate)
    upset_plots        = unify.plots          // channel: [ val(meta), path(png) ], UpSet plot of the genes of the samples
    merged_h5ad        = merged.h5ad          // channel: [ val(meta), path(h5ad) ], all samples on their shared genes (intermediate)
    normalized_h5ad    = normalized.h5ad      // channel: [ val(meta), path(h5ad) ], log-normalised (intermediate)
    hvg_h5ad           = hvgs.h5ad            // channel: [ val(meta), path(h5ad) ], with var['highly_variable'] (intermediate)
    pca_h5ad           = pca.h5ad             // channel: [ val(meta), path(h5ad) ], with obsm['X_pca'] (intermediate)
    neighbors_h5ad     = neighbors.h5ad       // channel: [ val(meta), path(h5ad) ], with the graph neighbors_pca (intermediate)
    umap_h5ad          = umap.h5ad            // channel: [ val(meta), path(h5ad) ], with obsm['X_umap_pca'] and ['X_umap'] (intermediate)
    leiden_h5ad        = leiden.h5ad          // channel: [ val(meta), path(h5ad) ], with the Leiden clusters in obs (intermediate)
    qc_clustering_h5ad = published.h5ad       // channel: [ val(meta), path(h5ad) ], the stage's result, [<project_name>_]qc_clustering.h5ad
    versions           = collated.yml         // channel: path(qc_clustering_software_mqc_versions.yml)
}
