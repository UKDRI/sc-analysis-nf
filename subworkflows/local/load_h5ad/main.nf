include { SCANPY_READH5  } from '../../../modules/local/scanpy/readh5'
include { SCANPY_READMTX } from '../../../modules/local/scanpy/readmtx'
include { ADATA_READRDS  } from '../../../modules/local/adata/readrds'
include { ADATA_READCSV  } from '../../../modules/local/adata/readcsv'

workflow LOAD_H5AD {

    take:
    ch_samples // channel: [ val(meta), path(filtered), path(unfiltered) or [] ]

    main:
    ch_versions = channel.empty()

    //
    // One item per input file; meta.type ('filtered' or 'unfiltered') keeps the two converted
    // files of a sample apart
    //
    ch_files = ch_samples
        .map { meta, filtered, _unfiltered -> [meta + [type: 'filtered'], filtered] }
        .mix(
            ch_samples
                .filter { _meta, _filtered, unfiltered -> unfiltered }
                .map { meta, _filtered, unfiltered -> [meta + [type: 'unfiltered'], unfiltered] }
        )
        .map { meta, input -> [meta, input, inputType(input)] }

    //
    // Route by input type: an h5ad is used as it is, every other type is converted
    //
    ch_h5ad_in = ch_files.filter { _meta, _input, type -> type == 'h5ad' }.map { meta, input, _type -> [meta, input] }
    ch_h5_in   = ch_files.filter { _meta, _input, type -> type == 'h5' }.map { meta, input, _type -> [meta, input] }
    ch_mtx_in  = ch_files.filter { _meta, _input, type -> type == 'mtx' }.map { meta, input, _type -> [meta, input] }
    ch_rds_in  = ch_files.filter { _meta, _input, type -> type == 'rds' }.map { meta, input, _type -> [meta, input] }
    ch_csv_in  = ch_files.filter { _meta, _input, type -> type == 'csv' }.map { meta, input, _type -> [meta, input] }
    ch_files
        .filter { _meta, _input, type -> type == null }
        .subscribe { meta, input, _type ->
            error("Unsupported ${meta.type} input for sample ${meta.id}: ${input.name} (an .h5ad, .h5, .rds or .csv file or a Matrix Market directory is expected)")
        }

    readh5 = SCANPY_READH5(ch_h5_in)
    ch_versions = ch_versions.mix(readh5.versions)

    readmtx = SCANPY_READMTX(ch_mtx_in)
    ch_versions = ch_versions.mix(readmtx.versions)

    readrds = ADATA_READRDS(ch_rds_in)
    ch_versions = ch_versions.mix(readrds.versions)

    readcsv = ADATA_READCSV(ch_csv_in)
    ch_versions = ch_versions.mix(readcsv.versions)

    ch_converted = readh5.h5ad.mix(readmtx.h5ad, readrds.h5ad, readcsv.h5ad)
    ch_h5ad = ch_h5ad_in.mix(ch_converted)

    //
    // Back to one item per sample, keyed on meta.id, with the sample's original meta
    //
    ch_output = ch_samples
        .map { meta, _filtered, _unfiltered -> [meta.id, meta] }
        .join(
            ch_h5ad.filter { meta, _h5ad -> meta.type == 'filtered' }.map { meta, h5ad -> [meta.id, h5ad] },
            by: 0,
            failOnMismatch: true,
            failOnDuplicate: true,
        )
        .map { id, meta, filtered -> [id, [meta, filtered]] }
        .join(
            ch_h5ad.filter { meta, _h5ad -> meta.type == 'unfiltered' }.map { meta, h5ad -> [meta.id, h5ad] },
            by: 0,
            remainder: true,
            failOnDuplicate: true,
        )
        .map { id, base, unfiltered ->
            if (base == null) {
                error("Unfiltered input for unknown sample ${id}")
            }
            def (meta, filtered) = base
            [meta, filtered, unfiltered ?: []]
        }

    emit:
    h5ad      = ch_output    // channel: [ val(meta), path(filtered h5ad), path(unfiltered h5ad) or [] ]
    converted = ch_converted // channel: [ val(meta + type), path(h5ad) ], the converted inputs only
    versions  = ch_versions  // channel: [ path(versions.yml) ]
}

//
// Input type of a samplesheet file: a directory is a Matrix Market directory, a file is typed
// by its extension; null for anything else
//
def inputType(input) {
    if (input.isDirectory()) {
        return 'mtx'
    }
    def extension = input.extension.toLowerCase()
    return extension in ['h5ad', 'h5', 'rds', 'csv'] ? extension : null
}
