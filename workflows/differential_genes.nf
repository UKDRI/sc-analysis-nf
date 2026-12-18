/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { CUSTOM_WRITEFILE                } from '../modules/local/custom/writefile'
include { ADATA_CHECKCONTRASTS            } from '../modules/local/adata/checkcontrasts'
include { DECOUPLER_PSEUDOBULK            } from '../modules/local/decoupler/pseudobulk'
include { DECOUPLER_FILTER_PSEUDOBULK     } from '../modules/local/decoupler/filter_pseudobulk'
include { ADATA_SPLITCOL                  } from '../modules/local/adata/splitcol'
include { PYDESEQ2_DIFFERENTIAL_GENES     } from '../modules/local/pydeseq2/differential_genes'
include { PYDESEQ2_EXPORT_MARKERS         } from '../modules/local/pydeseq2/export_markers'
include { REPORT_DIFFERENTIAL_GENES       } from '../modules/local/report/differential_genes'
include { CUSTOM_COLLATEVERSIONS          } from '../modules/local/custom/collateversions'
include { differentialGenesGroupCols      } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { differentialGenesContrastsTable } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { checkDifferentialGenesFits      } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { differentialGenesTools          } from '../subworkflows/local/utils_sc_analysis_pipeline'
include { fileSafeName                    } from '../subworkflows/local/utils_sc_analysis_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow DIFFERENTIAL_GENES {

    take:
    input                  //  string: --input, the h5ad written by downstream (with layers["counts"])
    contrasts              //    list: the contrasts, maps [id:, variable:, reference:, target:, blocking:, exclude_samples_col:, exclude_samples_values:] (differentialGenesContrasts), '' for an empty cell
    group_col              //  string: obs column with the groups each contrast is tested within
    sample_col             //  string: obs column with the biological samples
    group_sep              //  string: separator between the result name and the group in the DESeq2 file names and between the group-column values in the pseudobulk profile labels and names (--diffgenes_group_sep), checked against the file-safe group names and contrast ids; the names themselves are built from the same parameter in the ext.prefix of PYDESEQ2_DIFFERENTIAL_GENES
    contrast_sep           //  string: separator between the group and the contrast in the DESeq2 file names (--diffgenes_contrast_sep), checked against the file-safe group names and contrast ids; the names themselves are built from the same parameter in the ext.prefix of PYDESEQ2_DIFFERENTIAL_GENES
    min_counts             // integer: smallest number of counts of a pseudobulk profile
    min_cells              // integer: smallest number of cells of a pseudobulk profile
    min_samples            // integer: smallest number of pseudobulk samples on each side of a contrast
    markers_export         //     map: settings of the markers JSON [n_top:, thr_adj_pvalue:, min_logfc:, sep:]
    report_rule            //     map: the report's significance rule [padj:, min_logfc:]
    project_name           //  string: prefix of the markers JSON and the report, and the markers JSON's project name, or null
    report_table_row_limit // integer: rows per table in the report

    main:
    ch_versions = channel.empty()

    // Every file of the stage is named after the result, '[<project_name>_]differential_genes'
    def result_id = project_name ? "${project_name}_differential_genes" : 'differential_genes'

    // The obs columns the profiles are summed within: the group column and every contrast's
    // variable and blocking variables
    def group_cols = differentialGenesGroupCols(group_col, contrasts)

    //
    // MODULE: the contrasts as one table with every column, sorted by id, for the check and the
    // report
    //
    contrasts_table = CUSTOM_WRITEFILE(channel.value(['contrasts.tsv', differentialGenesContrastsTable(contrasts)]))

    //
    // MODULE: check the input against the contrasts before any analysis: layers["counts"], the
    // group, sample, variable, blocking and exclude columns, the target and reference levels, and
    // the file-safe group names against the separators. The input passes through unchanged; its
    // warnings (e.g. a numeric blocking column) are shown to the user
    //
    checked = ADATA_CHECKCONTRASTS(
        channel.of([[id: result_id], file(input, checkIfExists: true, glob: false)]),
        contrasts_table.file,
        group_col,
        sample_col,
        group_sep,
        contrast_sep,
    )
    ch_versions = ch_versions.mix(checked.versions)
    checked.warnings.subscribe { warnings ->
        warnings.text.readLines().findAll { line -> line.trim() }.each { line -> log.warn("differential_genes: ADATA_CHECKCONTRASTS: ${line}") }
    }

    //
    // MODULE: pseudobulk profiles, the counts summed per sample within each combination of the
    // group columns; group_sep joins the group-column values in the profile labels and names
    //
    pseudobulk = DECOUPLER_PSEUDOBULK(checked.h5ad, sample_col, group_cols, group_sep)
    ch_versions = ch_versions.mix(pseudobulk.versions)

    //
    // MODULE: remove the profiles with too few counts or cells
    //
    filtered = DECOUPLER_FILTER_PSEUDOBULK(pseudobulk.h5ad, min_counts, min_cells)
    ch_versions = ch_versions.mix(filtered.versions)

    //
    // MODULE: one object per group, '<group_file>.h5ad' after its file-safe group value (always
    // a list)
    //
    split = ADATA_SPLITCOL(filtered.h5ad, group_col)
    ch_versions = ch_versions.mix(split.versions)

    //
    // MODULE: DESeq2 for every group and contrast. Each fit writes a status row (ok, or skipped
    // with the reason) and, when fitted, its result table, named
    // '<meta.id><group_sep><group_file><contrast_sep><contrast_file>'
    //
    ch_de_input = split.h5ad
        .flatMap { meta, h5ads -> h5ads.collect { h5ad -> [meta + [group_file: h5ad.baseName], h5ad] } }
        .combine(channel.fromList(contrasts))
        .map { meta, h5ad, contrast -> [meta + [contrast: contrast.id, contrast_file: fileSafeName(contrast.id)], h5ad, contrast] }
    de = PYDESEQ2_DIFFERENTIAL_GENES(ch_de_input, group_col, min_samples)
    ch_versions = ch_versions.mix(de.versions)

    // The status files of every fit, sorted by name. The run stops here, listing the reasons,
    // when no fit could run; every skipped fit gets a warning
    ch_statuses = de.status
        .map { _meta, status -> status }
        .reduce([]) { acc, status -> acc + [status] }
        .map { statuses ->
            checkDifferentialGenesFits(statuses)
            statuses.toSorted { status -> status.name }
        }

    // The result tables of the fitted group and contrast pairs, sorted by name
    ch_tsvs = de.tsv
        .map { _meta, tsv -> tsv }
        .reduce([]) { acc, tsv -> acc + [tsv] }
        .map { tsvs -> tsvs.toSorted { tsv -> tsv.name } }

    //
    // MODULE: the markers JSON, '[<project_name>_]differential_genes_markers.json.gz': the top
    // genes up and down per group and contrast; its project name is --project_name or the stage
    //
    exported = PYDESEQ2_EXPORT_MARKERS(
        ch_tsvs,
        ch_statuses,
        project_name ?: 'differential_genes',
        group_col,
        markers_export.thr_adj_pvalue,
        markers_export.n_top,
        markers_export.min_logfc,
        markers_export.sep,
    )
    ch_versions = ch_versions.mix(exported.versions)

    //
    // MODULE: the Quarto differential genes report, '[<project_name>_]differential_genes_report.html',
    // on the filtered profiles and every fit, with the significance rule of report_rule and the
    // reason of every skipped fit. Cites the tools that ran
    //
    report = REPORT_DIFFERENTIAL_GENES(
        filtered.h5ad,
        ch_tsvs,
        ch_statuses,
        contrasts_table.file,
        file("${projectDir}/modules/local/report/differential_genes/templates/differential_genes.qmd", checkIfExists: true),
        sample_col,
        group_cols,
        report_table_row_limit,
        report_rule.padj,
        report_rule.min_logfc,
        differentialGenesTools().join(','),
    )
    ch_versions = ch_versions.mix(report.versions)

    //
    // MODULE: collate the software versions of every process of the stage
    //
    collated = CUSTOM_COLLATEVERSIONS(ch_versions.collect(), 'differential_genes')

    emit:
    pseudobulk_h5ad          = pseudobulk.h5ad // channel: [ val(meta), path(h5ad) ], the pseudobulk profiles (intermediate)
    pseudobulk_filtered_h5ad = filtered.h5ad   // channel: [ val(meta), path(h5ad) ], the profiles that pass the filter (intermediate)
    pseudobulk_group_h5ad    = split.h5ad      // channel: [ val(meta), [ path(h5ad), ... ] ], one object per group, <group_file>.h5ad (intermediate)
    deseq2_tsv               = de.tsv          // channel: [ val(meta), path(tsv) ], the DESeq2 result of a group (meta.group_file) and contrast (meta.contrast, file-safe meta.contrast_file)
    markers_json             = exported.json   // channel: path(json.gz), [<project_name>_]differential_genes_markers.json.gz
    report                   = report.html     // channel: [ val(meta), path(html) ], the differential genes report, [<project_name>_]differential_genes_report.html
    versions                 = collated.yml    // channel: path(differential_genes_software_mqc_versions.yml)
}
