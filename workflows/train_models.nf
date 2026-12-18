/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { ADATA_TRAINSPLIT                                     } from '../modules/local/adata/trainsplit'
include { CELLTYPES_CELLTYPIST_TRAIN as CELLTYPIST_TRAIN_EVAL  } from '../modules/local/celltypes/celltypist_train'
include { CELLTYPES_CELLTYPIST_TRAIN as CELLTYPIST_TRAIN_FINAL } from '../modules/local/celltypes/celltypist_train'
include { CELLTYPES_CELLTYPIST as CELLTYPIST_PREDICT_TEST      } from '../modules/local/celltypes/celltypist'
include { ADATA_ADD_OBS_OBSM as ADATA_ADD_CELLTYPIST_TEST      } from '../modules/local/adata/add_obs_obsm'
include { ADATA_ADD_OBS_OBSM as ADATA_ADD_SCANVI_TEST          } from '../modules/local/adata/add_obs_obsm'
include { ADATA_ADD_OBS_OBSM                                   } from '../modules/local/adata/add_obs_obsm'
include { CELLTYPES_EVALUATE as EVALUATE_CELLTYPIST            } from '../modules/local/celltypes/evaluate'
include { CELLTYPES_EVALUATE as EVALUATE_SCANVI                } from '../modules/local/celltypes/evaluate'
include { SCVI_INTEGRATION as SCVI_INTEGRATION_EVAL            } from '../subworkflows/local/scvi_integration'
include { SCVI_INTEGRATION as SCVI_INTEGRATION_FINAL           } from '../subworkflows/local/scvi_integration'
include { SCVITOOLS_SCANVI as SCANVI_EVAL                      } from '../modules/local/scvitools/scanvi'
include { SCVITOOLS_SCANVI as SCANVI_QUERY_TEST                } from '../modules/local/scvitools/scanvi'
include { SCVITOOLS_SCANVI as SCANVI_FINAL                     } from '../modules/local/scvitools/scanvi'
include { REPORT_TRAIN_MODELS                                  } from '../modules/local/report/train_models'
include { CUSTOM_COLLATEVERSIONS                               } from '../modules/local/custom/collateversions'
include { orEmpty                                              } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { trainMethods                                         } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { trainModelsTools                                     } from '../subworkflows/local/utils_sc_analysis_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow TRAIN_MODELS {

    take:
    input                  //  string: --input, the annotated reference h5ad
    model_name             //  string: name of the trained models (--train_model_name)
    methods                //  string: the methods to train, comma-separated: celltypist, scanvi
    label_col              //  string: obs column with the cell type labels
    unknown_label          //  string: label of the unlabelled cells
    batch_col              //  string: obs column with the batches
    counts_layer           //  string: layer with the raw counts, 'X' for X, or null for layers['counts'] if present, else X
    symbol_col             //  string: var column with the gene symbols, or 'index'
    split                  //     map: [min_cells_per_label: integer, max_cells_per_label: integer or null (no cap), test_fraction: float, split_by: obs column or null]
    evaluate               // boolean: hold out a test set and evaluate each method on it
    final_on_all           // boolean: refit the final models on all cells after the evaluation (ignored without evaluate)
    celltypist             //     map: [feature_selection: boolean, use_sgd: boolean, mini_batch: boolean, batch_size: integer]
    hvgs                   // integer: number of HVGs selected per batch for scVI/scANVI
    hvg_flavor             //  string: 'seurat_v3' or 'pearson_residuals'
    hvg_span               //   float: loess span of the seurat_v3 HVG method
    scvi                   //     map: [n_latent:, n_hidden:, n_layers:, dispersion:, gene_likelihood:, max_epochs: integer or null, query_max_epochs:]
    categorical_covariates //  string: obs columns, comma-separated, or null
    continuous_covariates  //  string: obs columns, comma-separated, or null

    main:
    ch_versions = channel.empty()

    def train_methods = trainMethods(methods)
    // Without the evaluation there is no training-split model to keep, so the final models are
    // always fitted on all cells (checkTrainModelsParameters warns about the ignored setting)
    def fit_on_all = !evaluate || final_on_all
    // The models trained on the training split are named <name>_eval, unless they are kept as
    // the final models (--train_final_on_all false): then they carry the model name itself
    def eval_name = fit_on_all ? model_name + '_eval' : model_name

    //
    // MODULE: prepare the reference (counts, labels, batch, gene symbols), drop the labels with
    // too few cells and split it: '_all' (every kept cell) and, with evaluate, '_train' and
    // '_test' (true labels in obs 'label_true', 'label' hidden); the label counts table. Every
    // derived meta keeps the model name (meta.name), which names the published files
    //
    trainsplit = ADATA_TRAINSPLIT(
        channel.of([[id: model_name, name: model_name], file(input, checkIfExists: true, glob: false)]),
        orEmpty(label_col),
        unknown_label,
        batch_col,
        orEmpty(counts_layer),
        symbol_col,
        [
            min_cells_per_label: split.min_cells_per_label,
            max_cells_per_label: split.max_cells_per_label != null ? split.max_cells_per_label : 0,
            test_fraction: split.test_fraction,
            split_by: evaluate ? orEmpty(split.split_by) : '',
            evaluate: evaluate,
        ],
    )
    ch_versions = ch_versions.mix(trainsplit.versions)

    // The evaluation branch: the training split and the test cells, named after the evaluation models
    ch_train = trainsplit.train.map { meta, h5ad -> [meta + [id: eval_name], h5ad] }
    ch_test  = trainsplit.test.map { meta, h5ad -> [meta + [id: eval_name], h5ad] }

    ch_evaluation              = channel.empty()
    ch_celltypist_model        = channel.empty()
    ch_celltypist_intermediate = channel.empty()
    ch_scvi_model              = channel.empty()
    ch_scanvi_model            = channel.empty()
    ch_scvi_eval_model         = channel.empty()
    ch_scanvi_eval_model       = channel.empty()
    ch_scanvi_eval_h5ad        = channel.empty()
    ch_hvg_h5ad                = channel.empty()
    ch_scvi_h5ad               = channel.empty()
    ch_scanvi_h5ad             = channel.empty()
    ch_reference_h5ad          = channel.empty()

    //
    // CellTypist
    //
    if (train_methods.contains('celltypist')) {
        ch_celltypist_eval_model = channel.empty()
        if (evaluate) {
            //
            // MODULE: CellTypist model trained on the training split
            //
            celltypist_eval = CELLTYPIST_TRAIN_EVAL(ch_train, celltypist)
            ch_versions = ch_versions.mix(celltypist_eval.versions)
            ch_celltypist_eval_model = celltypist_eval.model

            //
            // MODULE: predict the test cells with the training-split model (a local .pkl, no
            // built-in model); a fragment with the prediction columns
            //
            celltypist_test = CELLTYPIST_PREDICT_TEST(
                ch_test.map { meta, h5ad -> [meta, h5ad, 'index'] },
                [],
                celltypist_eval.model.map { _meta, pkl -> pkl },
            )
            ch_versions = ch_versions.mix(celltypist_test.versions)
            ch_celltypist_intermediate = ch_celltypist_intermediate.mix(celltypist_test.h5ad)

            //
            // MODULE: the predictions added to the test cells, next to their true labels
            //
            celltypist_test_added = ADATA_ADD_CELLTYPIST_TEST(
                ch_test
                    .map { meta, h5ad -> [meta.id, meta, h5ad] }
                    .join(celltypist_test.h5ad.map { meta, fragment -> [meta.id, fragment] }, by: 0, failOnMismatch: true)
                    .map { _id, meta, h5ad, fragment -> [meta, h5ad, [fragment]] }
            )
            ch_versions = ch_versions.mix(celltypist_test_added.versions)

            //
            // MODULE: compare the predictions with the true labels. CELLTYPES_CELLTYPIST names
            // the prediction column after the model file, so the column is taken from the file
            //
            celltypist_evaluated = EVALUATE_CELLTYPIST(
                celltypist_test_added.h5ad.map { meta, h5ad -> [meta + [method: 'celltypist'], h5ad] },
                celltypist_eval.model.map { _meta, pkl -> "celltypist:${pkl.baseName}".toString() },
                'label_true',
            )
            ch_versions = ch_versions.mix(celltypist_evaluated.versions)
            ch_evaluation = ch_evaluation.mix(celltypist_evaluated.metrics, celltypist_evaluated.per_label, celltypist_evaluated.confusion)
        }

        if (fit_on_all) {
            //
            // MODULE: the final CellTypist model, trained on all cells; the training-split model
            // is an intermediate
            //
            celltypist_final = CELLTYPIST_TRAIN_FINAL(trainsplit.all, celltypist)
            ch_versions = ch_versions.mix(celltypist_final.versions)
            ch_celltypist_model = celltypist_final.model
            ch_celltypist_intermediate = ch_celltypist_intermediate.mix(ch_celltypist_eval_model)
        }
        else {
            ch_celltypist_model = ch_celltypist_eval_model
        }
    }

    //
    // scVI -> scANVI
    //
    if (train_methods.contains('scanvi')) {
        // the split the published scANVI model is trained on, and its scANVI fragment
        ch_reference_base   = channel.empty()
        ch_reference_scanvi = channel.empty()
        if (evaluate) {
            //
            // SUBWORKFLOW: HVGs per batch on the raw counts of the training split, and the scVI
            // model trained on them
            //
            scvi_eval = SCVI_INTEGRATION_EVAL(ch_train, hvgs, hvg_flavor, hvg_span, scvi, categorical_covariates, continuous_covariates, null)
            ch_versions = ch_versions.mix(scvi_eval.versions)
            ch_hvg_h5ad  = ch_hvg_h5ad.mix(scvi_eval.hvg_h5ad)
            ch_scvi_h5ad = ch_scvi_h5ad.mix(scvi_eval.scvi_h5ad)
            ch_scvi_eval_model = scvi_eval.scvi_model

            //
            // MODULE: the scANVI model of the training split, initialised from its scVI model
            //
            scanvi_eval = SCANVI_EVAL(
                scvi_eval.hvg_h5ad,
                scvi_eval.scvi_model.map { _meta, model -> model },
                'from_scvi',
                'batch',
                'label',
                'unknown',
                '',
                '',
                eval_name,
                scvi,
                'X_scanvi',
            )
            ch_versions = ch_versions.mix(scanvi_eval.versions)
            ch_scanvi_h5ad = ch_scanvi_h5ad.mix(scanvi_eval.h5ad)
            ch_scanvi_eval_model = scanvi_eval.model
            ch_scanvi_eval_h5ad  = scanvi_eval.h5ad

            //
            // MODULE: map the test cells (all genes, labels hidden) onto the training-split
            // scANVI model, as a query
            //
            scanvi_test = SCANVI_QUERY_TEST(
                ch_test,
                scanvi_eval.model.map { _meta, model -> model },
                'query',
                'batch',
                'label',
                'unknown',
                '',
                '',
                eval_name,
                scvi,
                'X_scanvi',
            )
            ch_versions = ch_versions.mix(scanvi_test.versions)
            ch_scanvi_h5ad = ch_scanvi_h5ad.mix(scanvi_test.h5ad)

            //
            // MODULE: the transferred labels added to the test cells, next to their true labels
            //
            scanvi_test_added = ADATA_ADD_SCANVI_TEST(
                ch_test
                    .map { meta, h5ad -> [meta.id, meta, h5ad] }
                    .join(scanvi_test.h5ad.map { meta, fragment -> [meta.id, fragment] }, by: 0, failOnMismatch: true)
                    .map { _id, meta, h5ad, fragment -> [meta, h5ad, [fragment]] }
            )
            ch_versions = ch_versions.mix(scanvi_test_added.versions)

            //
            // MODULE: compare the transferred labels with the true labels
            //
            scanvi_evaluated = EVALUATE_SCANVI(
                scanvi_test_added.h5ad.map { meta, h5ad -> [meta + [method: 'scanvi'], h5ad] },
                'scanvi:' + eval_name,
                'label_true',
            )
            ch_versions = ch_versions.mix(scanvi_evaluated.versions)
            ch_evaluation = ch_evaluation.mix(scanvi_evaluated.metrics, scanvi_evaluated.per_label, scanvi_evaluated.confusion)
        }

        if (fit_on_all) {
            //
            // SUBWORKFLOW: HVGs per batch on the raw counts of all cells, and the final scVI model
            //
            scvi_final = SCVI_INTEGRATION_FINAL(trainsplit.all, hvgs, hvg_flavor, hvg_span, scvi, categorical_covariates, continuous_covariates, null)
            ch_versions = ch_versions.mix(scvi_final.versions)
            ch_hvg_h5ad  = ch_hvg_h5ad.mix(scvi_final.hvg_h5ad)
            ch_scvi_h5ad = ch_scvi_h5ad.mix(scvi_final.scvi_h5ad)

            //
            // MODULE: the final scANVI model, initialised from the final scVI model
            //
            scanvi_final = SCANVI_FINAL(
                scvi_final.hvg_h5ad,
                scvi_final.scvi_model.map { _meta, model -> model },
                'from_scvi',
                'batch',
                'label',
                'unknown',
                '',
                '',
                model_name,
                scvi,
                'X_scanvi',
            )
            ch_versions = ch_versions.mix(scanvi_final.versions)
            ch_scanvi_h5ad = ch_scanvi_h5ad.mix(scanvi_final.h5ad)

            ch_scvi_model       = scvi_final.scvi_model
            ch_scanvi_model     = scanvi_final.model
            ch_reference_base   = trainsplit.all
            ch_reference_scanvi = scanvi_final.h5ad
        }
        else {
            // the training-split models are the final models
            ch_scvi_model        = ch_scvi_eval_model
            ch_scanvi_model      = ch_scanvi_eval_model
            ch_scvi_eval_model   = channel.empty()
            ch_scanvi_eval_model = channel.empty()
            ch_reference_base    = trainsplit.train
            ch_reference_scanvi  = ch_scanvi_eval_h5ad
        }

        //
        // MODULE: the reference h5ad, '<name>_reference': the split the published scANVI model
        // was trained on (all genes), with the scANVI latent space and predictions added
        //
        reference = ADATA_ADD_OBS_OBSM(
            ch_reference_base
                .map { meta, h5ad -> [meta.name, meta, h5ad] }
                .join(ch_reference_scanvi.map { meta, fragment -> [meta.name, fragment] }, by: 0, failOnMismatch: true)
                .map { _name, meta, h5ad, fragment -> [meta, h5ad, [fragment]] }
        )
        ch_versions = ch_versions.mix(reference.versions)
        ch_reference_h5ad = reference.h5ad
    }

    // The evaluation tables of every method, sorted by name; [] without the evaluation
    ch_evaluation_tsvs = ch_evaluation
        .map { _meta, tsv -> tsv }
        .reduce([]) { acc, tsv -> acc + [tsv] }
        .map { tsvs -> tsvs.toSorted { tsv -> tsv.name } }

    //
    // MODULE: the Quarto report, '<name>_train_models_report.html': the labels, the evaluation
    // of every method and how to use the models. Cites the tools that ran
    //
    report = REPORT_TRAIN_MODELS(
        trainsplit.label_counts,
        ch_evaluation_tsvs,
        file("${projectDir}/modules/local/report/train_models/templates/train_models.qmd", checkIfExists: true),
        model_name,
        train_methods.join(','),
        evaluate,
        fit_on_all,
        hvg_flavor,
        trainModelsTools(train_methods).join(','),
    )
    ch_versions = ch_versions.mix(report.versions)

    //
    // MODULE: collate the software versions of every process of the stage
    //
    collated = CUSTOM_COLLATEVERSIONS(ch_versions.collect(), 'train_models')

    emit:
    celltypist_model        = ch_celltypist_model                                   // channel: [ val(meta), path(pkl) ], the final CellTypist model (meta.name: the model name)
    scvi_model              = ch_scvi_model                                         // channel: [ val(meta), path(model.pt) ], the final scVI model
    scanvi_model            = ch_scanvi_model                                       // channel: [ val(meta), path(model.pt) ], the final scANVI model
    reference_h5ad          = ch_reference_h5ad                                     // channel: [ val(meta), path(h5ad) ], the reference with the scANVI results, <name>_reference.h5ad; empty without scanvi
    label_counts            = trainsplit.label_counts                               // channel: [ val(meta), path(tsv) ], the label counts table
    evaluation              = ch_evaluation                                         // channel: [ val(meta), path(tsv) ], the metrics, per-label and confusion tables of each method (meta.method); empty without evaluate
    report                  = report.html                                           // channel: [ val(meta), path(html) ], <name>_train_models_report.html
    trainsplit_h5ad         = trainsplit.all.mix(trainsplit.train, trainsplit.test) // channel: [ val(meta), path(h5ad) ], the prepared reference and its splits (intermediate)
    celltypist_intermediate = ch_celltypist_intermediate                            // channel: [ val(meta), path(pkl or h5ad) ], the training-split model when it is not final and the test predictions (intermediate)
    hvg_h5ad                = ch_hvg_h5ad                                           // channel: [ val(meta), path(h5ad) ], scVI's inputs, subset to the HVGs (intermediate)
    scvi_h5ad               = ch_scvi_h5ad                                          // channel: [ val(meta), path(h5ad) ], the scVI fragments (intermediate)
    scvi_eval_model         = ch_scvi_eval_model                                    // channel: [ val(meta), path(model.pt) ], the training-split scVI model when it is not final (intermediate)
    scanvi_h5ad             = ch_scanvi_h5ad                                        // channel: [ val(meta), path(h5ad) ], the scANVI fragments, the test query's included (intermediate)
    scanvi_eval_model       = ch_scanvi_eval_model                                  // channel: [ val(meta), path(model.pt) ], the training-split scANVI model when it is not final (intermediate)
    versions                = collated.yml                                          // channel: path(train_models_software_mqc_versions.yml)
}
