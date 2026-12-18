/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { LOAD_H5AD                                          } from '../subworkflows/local/load_h5ad'
include { ADATA_ADDSAMPLE                                    } from '../modules/local/adata/addsample'
include { ADATA_ADDMETADATA                                  } from '../modules/local/adata/addmetadata'
include { QUALITY_CONTROL                                    } from '../subworkflows/local/quality_control'
include { CELLTYPE_ASSIGNMENT                                } from '../subworkflows/local/celltype_assignment'
include { UNIFY                                              } from '../subworkflows/local/unify'
include { ADATA_MERGE                                        } from '../modules/local/adata/merge'
include { SCANPY_LOGNORMALIZE                                } from '../modules/local/scanpy/lognormalize'
include { SCANPY_HVGS                                        } from '../modules/local/scanpy/hvgs'
include { SCANPY_PCA                                         } from '../modules/local/scanpy/pca'
include { SCANPY_HARMONY                                     } from '../modules/local/scanpy/harmony'
include { SEURAT_INTEGRATION                                 } from '../subworkflows/local/seurat_integration'
include { SCVI_INTEGRATION                                   } from '../subworkflows/local/scvi_integration'
include { SCVITOOLS_SCANVI                                   } from '../modules/local/scvitools/scanvi'
include { ADATA_ADD_OBS_OBSM                                 } from '../modules/local/adata/add_obs_obsm'
include { SCANPY_NEIGHBORS                                   } from '../modules/local/scanpy/neighbors'
include { SCANPY_UMAP                                        } from '../modules/local/scanpy/umap'
include { SCANPY_NEIGHBORS as SCANPY_NEIGHBORS_SCVI          } from '../modules/local/scanpy/neighbors'
include { SCANPY_UMAP as SCANPY_UMAP_SCVI                    } from '../modules/local/scanpy/umap'
include { SCANPY_NEIGHBORS as SCANPY_NEIGHBORS_HARMONY       } from '../modules/local/scanpy/neighbors'
include { SCANPY_UMAP as SCANPY_UMAP_HARMONY                 } from '../modules/local/scanpy/umap'
include { SCANPY_NEIGHBORS as SCANPY_NEIGHBORS_SEURAT        } from '../modules/local/scanpy/neighbors'
include { SCANPY_UMAP as SCANPY_UMAP_SEURAT                  } from '../modules/local/scanpy/umap'
include { SCANPY_LEIDEN                                      } from '../modules/local/scanpy/leiden'
include { ADATA_PUBLISH                                      } from '../modules/local/adata/publish'
include { REPORT_QC_CLUSTERING                               } from '../modules/local/report/qc_clustering'
include { CUSTOM_WRITEFILE as WRITE_WORKFLOW_SUMMARY         } from '../modules/local/custom/writefile'
include { CUSTOM_WRITEFILE as WRITE_METHODS_DESCRIPTION      } from '../modules/local/custom/writefile'
include { CUSTOM_COLLATEVERSIONS as COLLATE_MULTIQC_VERSIONS } from '../modules/local/custom/collateversions'
include { MULTIQC                                            } from '../modules/local/multiqc'
include { CUSTOM_COLLATEVERSIONS                             } from '../modules/local/custom/collateversions'
include { paramsSummaryMultiqc                               } from '../subworkflows/local/utils_nfcore_pipeline'
include { mergeForceObsCols                                  } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { orEmpty                                            } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { clusteringGraph                                    } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { qcClusteringGraphs                                 } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { qcClusteringUmaps                                  } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { umapForPlots                                       } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { umapColorByEmbeddings                              } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { integrationMethods                                 } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { qcClusteringTools                                  } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { methodsDescriptionText                             } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { toolCitationText                                   } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { toolBibliographyText                               } from '../subworkflows/local/utils_sc_analysis_pipeline'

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
    integration_methods           //  string: 'scvi', 'harmony' and/or 'seurat', comma-separated; 'none', '' or null for none
    integration_hvgs              // integer: number of HVGs selected per batch for scVI (0 automatic, negative all genes)
    scvi_model                    //  string: pre-trained scVI model (.pt) to map the cells onto, or null
    scvi_categorical_covariates   //  string: categorical covariates of scVI (ignored by the scANVI query; obs columns), comma-separated, or null
    scvi_continuous_covariates    //  string: continuous covariates of scVI (ignored by the scANVI query; obs columns), comma-separated, or null
    scvi                          //     map: scVI / scANVI settings [n_latent:, n_hidden:, n_layers:, dispersion:, gene_likelihood:, max_epochs: integer or null, query_max_epochs:]
    seurat_integration_method     //  string: 'rpca' or 'cca'; names the Seurat keys (X_seurat_<method>)
    seurat_normalization_method   //  string: 'sct' or 'lognormalize'
    seurat_dims                   // integer: number of dimensions of the Seurat integration
    seurat_k_weight               // integer: Seurat's k.weight; every batch needs more cells
    seurat_seed                   // integer: random seed of the Seurat normalisation (sct: SCTransform's sampling and the PCA)
    scanvi_model                  //  string: pre-trained scANVI model (.pt) for label transfer, or null for none
    project_name                  //  string: prefix of the stage's result file name and the report's, the MultiQC report's name, or null
    figure                        //     map: plot settings [width: float or '', height: float or '', dpi:, fontsize:]
    report_max_celltype_labels    // integer: predicted cell type labels shown per model in the report
    umap_for_plots                //  string: UMAP of the report's default plots and clusters, or null for X_umap
    umap_color_by                 //  string: obs columns the report colours the UMAPs by, comma-separated, or null
    umap_color_by_embeddings      //  string: the report's comparison UMAPs (the umap_color_by columns and the samples plotted on each), comma-separated, or null for every UMAP built
    multiqc_config                //  string: --multiqc_config (MultiQC config added to the pipeline's), or null
    multiqc_logo                  //  string: --multiqc_logo (logo of the MultiQC report), or null
    multiqc_methods_description   //  string: --multiqc_methods_description (replaces the methods description template), or null
    summary_params                //     map: parameter summary (paramsSummaryMap with the stage's schema)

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
        sample_metadata = ADATA_ADDMETADATA(ch_cells, file(metadata, checkIfExists: true, glob: false), metadata_sample_col)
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
    // The integration methods, the neighbour graphs they give and the graph Leiden clusters on
    // (PIPELINE_INITIALISATION has checked the combination)
    //
    def methods = integrationMethods(integration_methods)
    def cluster_graph = clusteringGraph(cluster_neighbors, qcClusteringGraphs(methods, seurat_integration_method))
    def seurat_key = "seurat_${seurat_integration_method}".toString()
    def built_umaps = qcClusteringUmaps(methods, seurat_integration_method)

    //
    // MODULE: Harmony on the PCA, per batch (slim fragment with obsm['X_pca_harmony'])
    //
    ch_fragments    = channel.empty()
    ch_harmony_h5ad = channel.empty()
    if (methods.contains('harmony')) {
        harmony = SCANPY_HARMONY(pca.h5ad, 'batch')
        ch_versions     = ch_versions.mix(harmony.versions)
        ch_fragments    = ch_fragments.mix(harmony.h5ad)
        ch_harmony_h5ad = harmony.h5ad
    }

    //
    // SUBWORKFLOW: Seurat v5 integration (RPCA or CCA) of the HVGs of the PCA object, per batch
    // (slim fragment with obsm['X_seurat_<method>'])
    //
    ch_seurat_h5ad = channel.empty()
    if (methods.contains('seurat')) {
        seurat_integration = SEURAT_INTEGRATION(
            pca.h5ad,
            'batch',
            seurat_integration_method,
            seurat_normalization_method,
            seurat_dims,
            seurat_k_weight,
            seurat_seed,
        )
        ch_versions    = ch_versions.mix(seurat_integration.versions)
        ch_fragments   = ch_fragments.mix(seurat_integration.fragment)
        ch_seurat_h5ad = seurat_integration.fragment
    }

    //
    // SUBWORKFLOW: scVI on the counts of the log-normalised object, trained or a query onto
    // --scvi_model (slim fragment with obsm['X_scvi'])
    //
    ch_integration_hvg_h5ad = channel.empty()
    ch_scvi_h5ad            = channel.empty()
    ch_scvi_model           = channel.empty()
    if (methods.contains('scvi')) {
        scvi_integration = SCVI_INTEGRATION(
            normalized.h5ad,
            integration_hvgs,
            hvg_flavor,
            hvg_span,
            scvi,
            scvi_categorical_covariates,
            scvi_continuous_covariates,
            scvi_model,
        )
        ch_versions             = ch_versions.mix(scvi_integration.versions)
        ch_fragments            = ch_fragments.mix(scvi_integration.scvi_h5ad)
        ch_integration_hvg_h5ad = scvi_integration.hvg_h5ad
        ch_scvi_h5ad            = scvi_integration.scvi_h5ad
        ch_scvi_model           = scvi_integration.scvi_model
    }

    //
    // MODULE: scANVI label transfer with --scanvi_model: the cells (all genes, their counts)
    // mapped onto the model, their labels predicted in obs 'scanvi:<model>' (model: the folder
    // of --scanvi_model), their own labels kept in 'label_input' (slim fragment, also with
    // obsm['X_scanvi']). Independent of the integration methods
    //
    ch_scanvi_h5ad  = channel.empty()
    ch_scanvi_model = channel.empty()
    if (scanvi_model) {
        scanvi = SCVITOOLS_SCANVI(
            normalized.h5ad,
            file(scanvi_model, checkIfExists: true, glob: false),
            'query',
            'batch',
            'label',
            'unknown',
            orEmpty(scvi_categorical_covariates),
            orEmpty(scvi_continuous_covariates),
            file(scanvi_model, glob: false).parent.name,
            scvi,
            'X_scanvi',
        )
        ch_versions     = ch_versions.mix(scanvi.versions)
        ch_fragments    = ch_fragments.mix(scanvi.h5ad)
        ch_scanvi_h5ad  = scanvi.h5ad
        ch_scanvi_model = scanvi.model
    }

    //
    // MODULE: the integration and scANVI fragments added to the PCA object (keyed on meta.id; cut
    // to the cells every fragment has, e.g. without the cells scVI dropped for having no
    // counts). Without integration methods and scANVI the PCA object goes on as it is
    //
    ch_integrated      = pca.h5ad
    ch_integrated_h5ad = channel.empty()
    if (methods || scanvi_model) {
        integrated = ADATA_ADD_OBS_OBSM(
            pca.h5ad
                .map { meta, h5ad -> [meta.id, [meta, h5ad]] }
                .join(ch_fragments.map { meta, fragment -> [meta.id, fragment] }.groupBy(), remainder: true)
                .map { id, base, fragments ->
                    if (base == null) {
                        error("Integration fragment for unknown object ${id}")
                    }
                    def (meta, h5ad) = base
                    [meta, h5ad, (fragments ?: []).toSorted { fragment -> fragment.name }]
                }
        )
        ch_versions        = ch_versions.mix(integrated.versions)
        ch_integrated      = integrated.h5ad
        ch_integrated_h5ad = integrated.h5ad
    }

    //
    // MODULE: the PCA neighbour graph (uns['neighbors_pca'] and its obsp matrices)
    //
    neighbors = SCANPY_NEIGHBORS(ch_integrated, 'X_pca', 'neighbors_pca', orEmpty(neighbors_n_pcs))
    ch_versions = ch_versions.mix(neighbors.versions)

    //
    // MODULE: UMAP on the PCA graph (obsm['X_umap_pca']; copied to X_umap when Leiden clusters
    // on this graph)
    //
    umap = SCANPY_UMAP(neighbors.h5ad, 'neighbors_pca', 'X_umap_pca', cluster_graph == 'neighbors_pca' ? 'X_umap' : '')
    ch_versions       = ch_versions.mix(umap.versions)
    ch_graphs         = umap.h5ad
    ch_neighbors_h5ad = neighbors.h5ad
    ch_umap_h5ad      = umap.h5ad

    //
    // MODULE: the scVI neighbour graph and its UMAP (neighbors_scvi, obsm['X_umap_scvi'])
    //
    if (methods.contains('scvi')) {
        neighbors_scvi = SCANPY_NEIGHBORS_SCVI(ch_graphs, 'X_scvi', 'neighbors_scvi', '')
        umap_scvi = SCANPY_UMAP_SCVI(neighbors_scvi.h5ad, 'neighbors_scvi', 'X_umap_scvi', cluster_graph == 'neighbors_scvi' ? 'X_umap' : '')
        ch_versions       = ch_versions.mix(neighbors_scvi.versions, umap_scvi.versions)
        ch_graphs         = umap_scvi.h5ad
        ch_neighbors_h5ad = ch_neighbors_h5ad.mix(neighbors_scvi.h5ad)
        ch_umap_h5ad      = ch_umap_h5ad.mix(umap_scvi.h5ad)
    }

    //
    // MODULE: the Harmony neighbour graph and its UMAP (neighbors_harmony, obsm['X_umap_harmony'])
    //
    if (methods.contains('harmony')) {
        neighbors_harmony = SCANPY_NEIGHBORS_HARMONY(ch_graphs, 'X_pca_harmony', 'neighbors_harmony', '')
        umap_harmony = SCANPY_UMAP_HARMONY(neighbors_harmony.h5ad, 'neighbors_harmony', 'X_umap_harmony', cluster_graph == 'neighbors_harmony' ? 'X_umap' : '')
        ch_versions       = ch_versions.mix(neighbors_harmony.versions, umap_harmony.versions)
        ch_graphs         = umap_harmony.h5ad
        ch_neighbors_h5ad = ch_neighbors_h5ad.mix(neighbors_harmony.h5ad)
        ch_umap_h5ad      = ch_umap_h5ad.mix(umap_harmony.h5ad)
    }

    //
    // MODULE: the Seurat neighbour graph and its UMAP (neighbors_seurat_<method>,
    // obsm['X_umap_seurat_<method>'])
    //
    if (methods.contains('seurat')) {
        neighbors_seurat = SCANPY_NEIGHBORS_SEURAT(ch_graphs, "X_${seurat_key}", "neighbors_${seurat_key}", '')
        umap_seurat = SCANPY_UMAP_SEURAT(neighbors_seurat.h5ad, "neighbors_${seurat_key}", "X_umap_${seurat_key}", cluster_graph == "neighbors_${seurat_key}" ? 'X_umap' : '')
        ch_versions       = ch_versions.mix(neighbors_seurat.versions, umap_seurat.versions)
        ch_graphs         = umap_seurat.h5ad
        ch_neighbors_h5ad = ch_neighbors_h5ad.mix(neighbors_seurat.h5ad)
        ch_umap_h5ad      = ch_umap_h5ad.mix(umap_seurat.h5ad)
    }

    //
    // MODULE: Leiden clustering on --cluster_neighbors, or on the default graph (obs
    // 'leiden_<resolution>', and 'leiden' for the first resolution)
    //
    leiden = SCANPY_LEIDEN(ch_graphs, clustering_resolutions, 'leiden', cluster_graph)
    ch_versions = ch_versions.mix(leiden.versions)

    //
    // MODULE: the stage's result, written sparse and compressed, named after meta.id:
    // '[<project_name>_]qc_clustering'
    //
    def result_id = project_name ? "${project_name}_qc_clustering" : 'qc_clustering'
    published = ADATA_PUBLISH(leiden.h5ad.map { _meta, h5ad -> [[id: result_id], h5ad] })
    ch_versions = ch_versions.mix(published.versions)

    //
    // MODULE: the software versions so far, for MultiQC (the published collation below also
    // lists MultiQC and the report)
    //
    multiqc_versions = COLLATE_MULTIQC_VERSIONS(ch_versions.collect(), 'qc_clustering')

    //
    // MODULE: MultiQC's workflow summary (the stage's parameters)
    //
    workflow_summary = WRITE_WORKFLOW_SUMMARY(
        channel.value(['workflow_summary_mqc.yaml', paramsSummaryMultiqc(summary_params)])
    )

    //
    // The tools that ran, cited by the MultiQC methods description and the report: those the
    // parameters select, and decontX once a sample ran it (a per-sample setting). A value
    // channel: the list with or without decontx
    //
    ch_citation_tools = qc.decontx_h5ad.reduce(qcClusteringTools(doublet_detection, celltypist_model, methods, scanvi_model)) { tools, _decontx ->
        tools.contains('decontx') ? tools : tools + ['decontx']
    }

    //
    // MODULE: MultiQC's methods description: the template, or --multiqc_methods_description,
    // with the citations of the tools that ran
    //
    def methods_yaml = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true, glob: false)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    methods_description = WRITE_METHODS_DESCRIPTION(
        ch_citation_tools.map { tools ->
            ['methods_description_mqc.yaml', methodsDescriptionText(methods_yaml, toolCitationText(tools), toolBibliographyText(tools))]
        }
    )

    //
    // MODULE: MultiQC over the QC steps, the UpSet plot, the versions so far, the workflow
    // summary and the methods description. The pipeline's config comes first and
    // --multiqc_config after it (as in the fork); the report is named and titled after
    // --project_name, or the stage
    //
    ch_multiqc_files = qc.multiqc_files
        .mix(unify.multiqc_files)
        .mix(multiqc_versions.yml)
        .mix(workflow_summary.file)
        .mix(methods_description.file)
    def multiqc_configs = [file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true)]
    if (multiqc_config) {
        multiqc_configs += [file(multiqc_config, checkIfExists: true, glob: false)]
    }
    def multiqc_logo_file = multiqc_logo ? file(multiqc_logo, checkIfExists: true, glob: false) : []
    multiqc = MULTIQC(
        ch_multiqc_files.collect().map { files ->
            [
                [id: project_name ?: 'qc_clustering'],
                files.toSorted { mqc_file -> mqc_file.name },
                multiqc_configs,
                multiqc_logo_file,
                [],
                [],
                'QC and clustering',
            ]
        }
    )
    ch_versions = ch_versions.mix(multiqc.versions)

    //
    // MODULE: the Quarto QC and clustering report on the stage's result,
    // '[<project_name>_]qc_clustering_report.html'. Clusters on --umap_for_plots (X_umap when
    // unset); the comparison UMAPs and the --umap_color_by columns on --umap_color_by_embeddings
    // (every UMAP built when unset); PIPELINE_INITIALISATION has checked that both are built.
    // Cites the tools that ran (the methods description's list, comma-separated)
    //
    report = REPORT_QC_CLUSTERING(
        published.h5ad,
        file("${projectDir}/modules/local/report/qc_clustering/templates/qc_clustering.qmd", checkIfExists: true),
        umapForPlots(umap_for_plots, built_umaps),
        orEmpty(umap_color_by),
        umapColorByEmbeddings(umap_color_by_embeddings, built_umaps).join(','),
        report_max_celltype_labels,
        ch_citation_tools.map { tools -> tools.join(',') },
    )
    ch_versions = ch_versions.mix(report.versions)

    //
    // MODULE: collate the software versions of every process of the stage
    //
    collated = CUSTOM_COLLATEVERSIONS(ch_versions.collect(), 'qc_clustering')

    emit:
    converted_h5ad       = load.converted          // channel: [ val(meta), path(h5ad) ], converted inputs (intermediate)
    sample_h5ad          = sample.h5ad             // channel: [ val(meta), path(h5ad) ], with obs['sample'] (intermediate)
    metadata_h5ad        = ch_metadata_h5ad        // channel: [ val(meta), path(h5ad) ], with --metadata (intermediate)
    qc_raw_h5ad          = qc.qc_raw_h5ad          // channel: [ val(meta), path(h5ad) ], with the QC metrics (intermediate)
    qc_raw_plots         = qc.qc_raw_plots         // channel: [ val(meta), path(png) ], QC plots per sample
    scrublet_h5ad        = qc.scrublet_h5ad        // channel: [ val(meta), path(h5ad) ] (intermediate)
    scrublet_plots       = qc.scrublet_plots       // channel: [ val(meta), path(png) ], scrublet's plot per sample
    dedoubleted_h5ad     = qc.dedoubleted_h5ad     // channel: [ val(meta), path(h5ad) ] (intermediate)
    decontx_h5ad         = qc.decontx_h5ad         // channel: [ val(meta), path(h5ad) ] (intermediate)
    qc_h5ad              = qc.h5ad                 // channel: [ val(meta), path(h5ad) ], after all QC steps (intermediate)
    sizes                = qc.sizes                // channel: [ val(meta), path(tsv) ], cells per sample and QC step
    celltypist_h5ad      = celltypes.annotated     // channel: [ val(meta), path(h5ad) ], with the CellTypist predictions (intermediate); empty without --celltypist_model
    unified_h5ad         = unify.h5ad              // channel: [ val(meta), path(h5ad) ], unified per sample (intermediate)
    upset_plots          = unify.plots             // channel: [ val(meta), path(png) ], UpSet plot of the genes of the samples
    merged_h5ad          = merged.h5ad             // channel: [ val(meta), path(h5ad) ], all samples on their shared genes (intermediate)
    normalized_h5ad      = normalized.h5ad         // channel: [ val(meta), path(h5ad) ], log-normalised (intermediate)
    hvg_h5ad             = hvgs.h5ad               // channel: [ val(meta), path(h5ad) ], with var['highly_variable'] (intermediate)
    pca_h5ad             = pca.h5ad                // channel: [ val(meta), path(h5ad) ], with obsm['X_pca'] (intermediate)
    integration_hvg_h5ad = ch_integration_hvg_h5ad // channel: [ val(meta), path(h5ad) ], scVI's input, subset to the HVGs per batch (intermediate); empty without scvi or with --scvi_model
    harmony_h5ad         = ch_harmony_h5ad         // channel: [ val(meta), path(h5ad) ], fragment with obsm['X_pca_harmony'] (intermediate); empty without harmony
    seurat_h5ad          = ch_seurat_h5ad          // channel: [ val(meta), path(h5ad) ], fragment with obsm['X_seurat_<method>'] (intermediate); empty without seurat
    scvi_h5ad            = ch_scvi_h5ad            // channel: [ val(meta), path(h5ad) ], fragment with obsm['X_scvi'] (intermediate); empty without scvi
    scanvi_h5ad          = ch_scanvi_h5ad          // channel: [ val(meta), path(h5ad) ], fragment with obsm['X_scanvi'] and the predictions (intermediate); empty without --scanvi_model
    scvi_model           = ch_scvi_model           // channel: [ val(meta), path(model.pt) ], the scVI model; empty without scvi
    scanvi_model         = ch_scanvi_model         // channel: [ val(meta), path(model.pt) ], the scANVI model after the query; empty without --scanvi_model
    integrated_h5ad      = ch_integrated_h5ad      // channel: [ val(meta), path(h5ad) ], the PCA object with the integration and scANVI results (intermediate); empty without both
    neighbors_h5ad       = ch_neighbors_h5ad       // channel: [ val(meta), path(h5ad) ], with the graph neighbors_pca, _scvi, _harmony or _seurat_<method>, one each (intermediate)
    umap_h5ad            = ch_umap_h5ad            // channel: [ val(meta), path(h5ad) ], with obsm['X_umap_pca'], _scvi, _harmony or _seurat_<method>, one each (intermediate)
    leiden_h5ad          = leiden.h5ad             // channel: [ val(meta), path(h5ad) ], with the Leiden clusters in obs (intermediate)
    qc_clustering_h5ad   = published.h5ad          // channel: [ val(meta), path(h5ad) ], the stage's result, [<project_name>_]qc_clustering.h5ad
    report               = report.html             // channel: [ val(meta), path(html) ], the QC and clustering report, [<project_name>_]qc_clustering_report.html
    multiqc_report       = multiqc.report          // channel: [ val(meta), path(html) ], <project_name or stage>_multiqc_report.html
    multiqc_data         = multiqc.data            // channel: [ val(meta), path(dir) ], MultiQC's data directory
    multiqc_plots        = multiqc.plots           // channel: [ val(meta), path(dir) ], MultiQC's exported plots; empty when MultiQC plots nothing
    versions             = collated.yml            // channel: path(qc_clustering_software_mqc_versions.yml)
}
