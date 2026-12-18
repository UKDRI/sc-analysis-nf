/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { ADATA_PREPANNOTATE        } from '../modules/local/adata/prepannotate'
include { CELLTYPES_CELLTYPIST      } from '../modules/local/celltypes/celltypist'
include { SCVITOOLS_SCANVI          } from '../modules/local/scvitools/scanvi'
include { ADATA_ADD_OBS_OBSM        } from '../modules/local/adata/add_obs_obsm'
include { ADATA_PUBLISH             } from '../modules/local/adata/publish'
include { REPORT_ANNOTATE           } from '../modules/local/report/annotate'
include { CUSTOM_COLLATEVERSIONS    } from '../modules/local/custom/collateversions'
include { orEmpty                   } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { splitCelltypistModels     } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { annotateSubsetValues      } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { annotateSubsetDescription } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { annotatePredictionCols    } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { annotateTools             } from '../subworkflows/local/utils_sc_analysis_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow ANNOTATE {

    take:
    input                      //  string: --input, the processed h5ad to annotate (raw counts in layers['counts'], or in X)
    celltypist_model           //  string: CellTypist models, comma-separated built-in names and/or local model files (.pkl), or null
    scanvi_model               //  string: the scANVI reference model, a file named model.pt, or null
    batch_col                  //  string: obs column with the scANVI query batches
    symbol_col                 //  string: var column with the gene symbols, or 'index'
    subset_col                 //  string: obs column to select the cells to annotate by, or null for all cells
    subset_values              //  string: the values of subset_col whose cells are annotated, comma-separated, or a number from a -params-file; or null
    scvi                       //     map: [n_latent:, n_hidden:, n_layers:, dispersion:, gene_likelihood:, max_epochs:, query_max_epochs:]; the query takes only query_max_epochs (the architecture is the model's)
    project_name               //  string: prefix of the result, the predictions table and the report, or null
    report_max_celltype_labels // integer: predicted cell type labels shown per model in the report
    umap_for_plots             //  string: UMAP of the report's plots, or null for the first of X_umap, X_umap_scvi, X_umap_pca in the input

    main:
    ch_versions = channel.empty()

    // Every file of the stage is named after the result, '[<project_name>_]annotate'
    def result_id = project_name ? "${project_name}_annotate" : 'annotate'
    // A method runs when its model is given (checkAnnotateParameters requires at least one)
    def celltypist = splitCelltypistModels(celltypist_model)
    def run_celltypist = celltypist.names || celltypist.files
    def run_scanvi = scanvi_model ? true : false
    // The scANVI prediction columns and latent space are named after the folder of model.pt
    def scanvi_model_name = run_scanvi ? file(scanvi_model, glob: false).parent.name : null
    // This run's prediction columns: celltypist:<model> and scanvi:<model>
    def prediction_cols = annotatePredictionCols(celltypist, scanvi_model_name)
    // The optional cell subset (checkAnnotateParameters requires the column and values together)
    def subset = annotateSubsetValues(subset_values)

    ch_input = channel.of([[id: result_id], file(input, checkIfExists: true, glob: false)])

    //
    // MODULE: the working copy for the tools: the cells of the subset, raw counts in
    // layers['counts'], obs['batch'] from batch_col, gene symbols as var_names. Checks that the
    // subset column, the symbol column and a given --umap_for_plots are in the input
    //
    prepared = ADATA_PREPANNOTATE(
        ch_input,
        batch_col,
        symbol_col,
        orEmpty(subset_col),
        subset.join(','),
        orEmpty(umap_for_plots),
    )
    ch_versions = ch_versions.mix(prepared.versions)

    ch_fragments = channel.empty()

    //
    // MODULE: CellTypist predictions with the built-in and local models (fragment with obs
    // celltypist:<model> and celltypist:<model>:conf); the working copy has the gene symbols as
    // var_names
    //
    ch_celltypist_h5ad = channel.empty()
    if (run_celltypist) {
        celltypist_run = CELLTYPES_CELLTYPIST(
            prepared.h5ad.map { meta, h5ad -> [meta, h5ad, 'index'] },
            celltypist.names,
            celltypist.files,
        )
        ch_versions        = ch_versions.mix(celltypist_run.versions)
        ch_fragments       = ch_fragments.mix(celltypist_run.h5ad)
        ch_celltypist_h5ad = celltypist_run.h5ad
    }

    //
    // MODULE: the cells mapped onto the scANVI reference model as a query, and its labels
    // transferred (fragment with obs scanvi:<model>, scanvi:<model>:conf and label_input, obsm
    // X_scanvi_<model>); the batches are the working copy's obs['batch'], the covariates and the
    // architecture come from the model. The query model is not kept
    //
    ch_scanvi_h5ad = channel.empty()
    if (run_scanvi) {
        scanvi = SCVITOOLS_SCANVI(
            prepared.h5ad,
            file(scanvi_model, checkIfExists: true, glob: false),
            'query',
            'batch',
            'label',
            'unknown',
            '',
            '',
            scanvi_model_name,
            scvi,
            "X_scanvi_${scanvi_model_name}".toString(),
        )
        ch_versions    = ch_versions.mix(scanvi.versions)
        ch_fragments   = ch_fragments.mix(scanvi.h5ad)
        ch_scanvi_h5ad = scanvi.h5ad
    }

    //
    // MODULE: the predictions added to the unchanged input (keyed on meta.id), '<id>_predictions':
    // cut to the cells of the fragments (the subset), same-named columns of an earlier annotation
    // replaced, categories without cells removed; the table of the added obs columns
    //
    merged = ADATA_ADD_OBS_OBSM(
        ch_input
            .map { meta, h5ad -> [meta.id, [meta, h5ad]] }
            .join(ch_fragments.map { meta, fragment -> [meta.id, fragment] }.groupBy(), remainder: true)
            .map { id, base, fragments ->
                if (base == null) {
                    error("Annotation fragment for unknown object ${id}")
                }
                def (meta, h5ad) = base
                [meta, h5ad, (fragments ?: []).toSorted { fragment -> fragment.name }]
            }
    )
    ch_versions = ch_versions.mix(merged.versions)

    //
    // MODULE: the stage's result, written sparse and compressed, named after meta.id:
    // '[<project_name>_]annotate'
    //
    published = ADATA_PUBLISH(merged.h5ad)
    ch_versions = ch_versions.mix(published.versions)

    //
    // MODULE: the Quarto annotation report on the stage's result,
    // '[<project_name>_]annotate_report.html': the new predictions, their agreement, the clusters
    // and the label composition. Cites the tools that ran
    //
    report = REPORT_ANNOTATE(
        published.h5ad,
        file("${projectDir}/modules/local/report/annotate/templates/annotate.qmd", checkIfExists: true),
        prediction_cols.join(','),
        annotateSubsetDescription(subset_col, subset),
        orEmpty(umap_for_plots),
        report_max_celltype_labels,
        annotateTools(run_celltypist, run_scanvi).join(','),
    )
    ch_versions = ch_versions.mix(report.versions)

    //
    // MODULE: collate the software versions of every process of the stage
    //
    collated = CUSTOM_COLLATEVERSIONS(ch_versions.collect(), 'annotate')

    emit:
    annotated_h5ad    = published.h5ad     // channel: [ val(meta), path(h5ad) ], the stage's result, [<project_name>_]annotate.h5ad
    predictions       = merged.added_obs   // channel: [ val(meta), path(tsv) ], the cells x the added obs columns, <id>_predictions_added_obs.tsv
    report            = report.html        // channel: [ val(meta), path(html) ], the annotation report, [<project_name>_]annotate_report.html
    prepannotate_h5ad = prepared.h5ad      // channel: [ val(meta), path(h5ad) ], the working copy of the tools (intermediate)
    celltypist_h5ad   = ch_celltypist_h5ad // channel: [ val(meta), path(h5ad) ], the CellTypist fragment (intermediate); empty without --celltypist_model
    scanvi_h5ad       = ch_scanvi_h5ad     // channel: [ val(meta), path(h5ad) ], the scANVI fragment (intermediate); empty without --scanvi_model
    versions          = collated.yml       // channel: path(annotate_software_mqc_versions.yml)
}
