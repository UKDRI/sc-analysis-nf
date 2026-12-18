/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { ADATA_CHECKINPUT       } from '../modules/local/adata/checkinput'
include { MARKERS_PRESTO         } from '../modules/local/markers/presto'
include { MARKERS_COSG           } from '../modules/local/markers/cosg'
include { MARKERS_COMBINE        } from '../modules/local/markers/combine'
include { SCANPY_ENRICH          } from '../modules/local/scanpy/enrich'
include { SCANPY_EXPORT_MARKERS  } from '../modules/local/scanpy/export_markers'
include { LIANA_RANKAGGREGATE    } from '../modules/local/liana/rankaggregate'
include { ADATA_ADD_OBS_OBSM     } from '../modules/local/adata/add_obs_obsm'
include { ADATA_PUBLISH          } from '../modules/local/adata/publish'
include { REPORT_DOWNSTREAM      } from '../modules/local/report/downstream'
include { CUSTOM_COLLATEVERSIONS } from '../modules/local/custom/collateversions'
include { orEmpty                } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { markersMethods         } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { markersRankBy          } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { downstreamTools        } from '../subworkflows/local/utils_sc_analysis_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow DOWNSTREAM {

    take:
    input                      //  string: --input, the h5ad written by qc_clustering
    selected_clustering        //  string: obs column with the groups of the marker genes, LIANA+ and the report
    species                    //  string: 'human' or 'mouse'
    ortholog_hcop_directory    //  string: directory with the HCOP ortholog tables (LIANA+ on non-human data), or null
    markers_method             //  string: 'presto' and/or 'cosg', comma-separated
    markers_rank_by            //  string: 'auc' or 'cosg', the order of the combined table; null for auc if presto runs, else cosg
    markers_key                //  string: the marker table the enrichment, the markers JSON and the report read: 'rank_genes_groups', 'rank_genes_groups_presto' or 'rank_genes_groups_cosg'
    markers_cosg_mu            //   float: COSG's mu
    markers_export             //     map: thresholds of the markers JSON [min_auc:, n_top:, pct_nz:, min_logfc:, min_cosg_score: float or null, sep:]
    enrich                     //     map: g:Profiler gene filters [min_in_group_fraction:, min_fold_change:, max_out_group_fraction:]
    project_name               //  string: prefix of the result, the markers JSON and the report, and the markers JSON's project name, or null
    report_table_row_limit     // integer: rows per table in the report
    report_max_celltype_labels // integer: predicted cell type labels shown per model in the report
    umap_for_plots             //  string: UMAP of the report's default plots, or null for X_umap
    umap_color_by              //  string: obs columns the report colours the UMAPs by, comma-separated, or null
    umap_color_by_embeddings   //  string: the report's comparison UMAPs, comma-separated, or null for every X_umap_* UMAP of the input

    main:
    ch_versions = channel.empty()

    // Every file of the stage is named after the result, '[<project_name>_]downstream'
    def result_id = project_name ? "${project_name}_downstream" : 'downstream'
    def methods = markersMethods(markers_method)

    //
    // MODULE: check the input before any analysis: X, the --selected_clustering column with at
    // least 2 groups, unique gene names, and the UMAPs the report is given. The input passes
    // through unchanged
    //
    def given_umaps = ([umap_for_plots ?: ''] + (umap_color_by_embeddings ?: '').tokenize(','))
        .collect { umap -> umap.trim() }
        .findAll { umap -> umap }
        .unique()
    checked = ADATA_CHECKINPUT(
        channel.of([[id: result_id], file(input, checkIfExists: true, glob: false)]),
        selected_clustering,
        given_umaps.join(','),
    )
    ch_versions = ch_versions.mix(checked.versions)

    //
    // MODULE: marker genes per group with presto (Wilcoxon rank-sum and AUC; uns fragment with
    // rank_genes_groups_presto)
    //
    ch_presto = channel.empty()
    if (methods.contains('presto')) {
        presto = MARKERS_PRESTO(checked.h5ad, selected_clustering)
        ch_versions = ch_versions.mix(presto.versions)
        ch_presto   = presto.h5ad
    }

    //
    // MODULE: marker genes per group with COSG, independent of presto (uns fragment with
    // rank_genes_groups_cosg)
    //
    ch_cosg = channel.empty()
    if (methods.contains('cosg')) {
        cosg = MARKERS_COSG(checked.h5ad, selected_clustering, markers_cosg_mu)
        ch_versions = ch_versions.mix(cosg.versions)
        ch_cosg     = cosg.h5ad
    }

    //
    // MODULE: the combined marker table of the methods that ran, ordered by --markers_rank_by
    // (uns fragment with rank_genes_groups); a copy of the one table with one method
    //
    ch_method_markers = ch_presto.mix(ch_cosg)
    combined = MARKERS_COMBINE(
        ch_method_markers
            .groupBy()
            .map { meta, fragments -> [meta, fragments.toSorted { fragment -> fragment.name }] },
        markersRankBy(markers_rank_by, methods),
    )
    ch_versions     = ch_versions.mix(combined.versions)
    ch_markers_h5ad = ch_method_markers.mix(combined.h5ad)

    //
    // The fragment with the --markers_key table, read by the enrichment and the markers JSON
    // (PIPELINE_INITIALISATION has checked that its method runs)
    //
    def key_method = [rank_genes_groups: 'combined', rank_genes_groups_presto: 'presto', rank_genes_groups_cosg: 'cosg'][markers_key]
    if (key_method == null || (key_method != 'combined' && !methods.contains(key_method))) {
        error("--markers_key '${markers_key}' is not a marker table this run writes")
    }
    ch_key_markers = key_method == 'presto' ? ch_presto : key_method == 'cosg' ? ch_cosg : combined.h5ad

    //
    // MODULE: g:Profiler enrichment of each group's marker genes (uns fragment with
    // enrich_gprofiler; needs internet access)
    //
    enrichment = SCANPY_ENRICH(
        ch_key_markers,
        markers_key,
        species,
        enrich.min_in_group_fraction,
        enrich.min_fold_change,
        enrich.max_out_group_fraction,
    )
    ch_versions = ch_versions.mix(enrichment.versions)

    //
    // MODULE: the markers JSON, '[<project_name>_]downstream_markers.json.gz', from the
    // --markers_key table; its project name is --project_name or the stage
    //
    exported = SCANPY_EXPORT_MARKERS(
        ch_key_markers,
        project_name ?: 'downstream',
        markers_key,
        markers_export.min_auc,
        markers_export.n_top,
        markers_export.pct_nz,
        markers_export.min_logfc,
        orEmpty(markers_export.min_cosg_score),
        markers_export.sep,
    )
    ch_versions = ch_versions.mix(exported.versions)

    //
    // MODULE: cell-cell communication with LIANA+ rank aggregate on the input, independent of the
    // marker genes (uns fragment with liana_res; empty, with a warning, without interactions).
    // Non-human data needs the HCOP ortholog tables; human data does not use them
    //
    liana = LIANA_RANKAGGREGATE(
        checked.h5ad,
        selected_clustering,
        species,
        species != 'human' && ortholog_hcop_directory ? file(ortholog_hcop_directory, checkIfExists: true, glob: false) : [],
    )
    ch_versions = ch_versions.mix(liana.versions)

    //
    // MODULE: the uns fragments added to the input (keyed on meta.id); the entries of an input
    // that already has them (a rerun on a downstream result) are replaced
    //
    ch_fragments = ch_markers_h5ad
        .mix(enrichment.h5ad)
        .mix(liana.h5ad)
    merged = ADATA_ADD_OBS_OBSM(
        checked.h5ad
            .map { meta, h5ad -> [meta.id, [meta, h5ad]] }
            .join(ch_fragments.map { meta, fragment -> [meta.id, fragment] }.groupBy(), remainder: true)
            .map { id, base, fragments ->
                if (base == null) {
                    error("Downstream fragment for unknown object ${id}")
                }
                def (meta, h5ad) = base
                [meta, h5ad, (fragments ?: []).toSorted { fragment -> fragment.name }]
            }
    )
    ch_versions = ch_versions.mix(merged.versions)

    //
    // MODULE: the stage's result, written sparse and compressed, named after meta.id:
    // '[<project_name>_]downstream'
    //
    published = ADATA_PUBLISH(merged.h5ad)
    ch_versions = ch_versions.mix(published.versions)

    //
    // MODULE: the Quarto downstream report on the stage's result,
    // '[<project_name>_]downstream_report.html': the UMAPs (--umap_for_plots, X_umap when unset;
    // --umap_color_by on --umap_color_by_embeddings, every X_umap_* UMAP of the object when
    // unset), the --markers_key tables, the enrichment and LIANA+. Cites the tools that ran
    //
    report = REPORT_DOWNSTREAM(
        published.h5ad,
        file("${projectDir}/modules/local/report/downstream/templates/downstream.qmd", checkIfExists: true),
        selected_clustering,
        markers_key,
        report_table_row_limit,
        umap_for_plots ?: 'X_umap',
        orEmpty(umap_color_by),
        orEmpty(umap_color_by_embeddings),
        report_max_celltype_labels,
        downstreamTools(methods).join(','),
    )
    ch_versions = ch_versions.mix(report.versions)

    //
    // MODULE: collate the software versions of every process of the stage
    //
    collated = CUSTOM_COLLATEVERSIONS(ch_versions.collect(), 'downstream')

    emit:
    markers_h5ad    = ch_markers_h5ad // channel: [ val(meta), path(h5ad) ], uns fragments with rank_genes_groups_presto, _cosg (the methods that ran) and rank_genes_groups (intermediate)
    enrichment_h5ad = enrichment.h5ad // channel: [ val(meta), path(h5ad) ], uns fragment with enrich_gprofiler (intermediate)
    liana_h5ad      = liana.h5ad      // channel: [ val(meta), path(h5ad) ], uns fragment with liana_res (intermediate)
    downstream_h5ad = published.h5ad  // channel: [ val(meta), path(h5ad) ], the stage's result, [<project_name>_]downstream.h5ad
    markers_json    = exported.json   // channel: [ val(meta), path(json.gz) ], [<project_name>_]downstream_markers.json.gz
    report          = report.html     // channel: [ val(meta), path(html) ], the downstream report, [<project_name>_]downstream_report.html
    versions        = collated.yml    // channel: path(downstream_software_mqc_versions.yml)
}
