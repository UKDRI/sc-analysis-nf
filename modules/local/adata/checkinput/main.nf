process ADATA_CHECKINPUT {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    // The stage input (a stage 1 h5ad); only its names, X's presence and one obs column are read
    tuple val(meta), path(h5ad, arity: 1)
    // obs column the analysis groups by (--selected_clustering); needs at least 2 groups with cells
    val(obs_key)
    // obsm keys that must exist, comma-separated (X_<name> or <name>), or '' for none
    val(obsm_keys)

    output:
    // The input itself, passed through once it is checked, so that the analysis waits for the check
    tuple val(meta), path(h5ad, includeInputs: true), emit: h5ad
    path "versions.yml"                              , emit: versions

    script:
    template('checkinput.py')

    stub:
    """
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        anndata: stub
        h5py: stub
    END_VERSIONS
    """
}
