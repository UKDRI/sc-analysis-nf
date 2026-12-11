process SCVITOOLS_SCVI {
    tag "${meta.id}"
    label 'process_medium'
    label 'process_gpu'

    conda "${moduleDir}/environment.yml"
    // GPU (task.accelerator, set by -profile gpu): the scverse CUDA image; otherwise the Seqera
    // Wave CPU image (Singularity/Apptainer: its Singularity build, by its content-addressed URL)
    // ghcr.io/scverse/scvi-tools:py3.12-cu12-1.3.3-
    // community.wave.seqera.io/library/scvi-tools:1.3.3--5f405cffe4bb52f5
    // community.wave.seqera.io/library/scvi-tools:1.3.3--df115aabdccb7d6b
    container "${task.accelerator
        ? 'ghcr.io/scverse/scvi-tools@sha256:f206c30548d66c4c6dde141edec820ce6e2fbd7c5b82419037dcbc87d02f1c72'
        : workflow.containerEngine in ['singularity', 'apptainer']
            ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c8/c8764e4208e9639a54d636fc65c839c55dedbfd68def57baea90d1d2007d6a7f/data'
            : 'community.wave.seqera.io/library/scvi-tools@sha256:551e3b44c38300767c20c993a8ef3203adc3fc2727cd4f56b3cc3fad4872b837'}"

    input:
    // Raw counts in layers['counts'] (X when the layer is missing)
    tuple val(meta), path(h5ad, arity: 1)
    // Reference scVI model (model.pt) to map the cells onto (query mode); [] to train from scratch
    path(reference_model, stageAs: 'reference_model/model.pt')
    // obs column with the batches
    val(batch_col)
    // Comma-separated obs columns of categorical / continuous covariates, '' for none (scratch only)
    val(categorical_covariates)
    val(continuous_covariates)
    // Map: n_latent, n_hidden, n_layers, dispersion, gene_likelihood, max_epochs (null: the
    // scvi-tools heuristic), query_max_epochs
    val(scvi)

    output:
    // Fragment: obsm X_scvi on the cells with counts, no genes and no X
    tuple val(meta), path("${prefix}.h5ad")          , emit: h5ad
    tuple val(meta), path("${prefix}_model/model.pt"), emit: model
    path "versions.yml"                              , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_scvi"
    // The template uses the GPU when the task has an accelerator (task.accelerator, -profile gpu)
    template('scvi.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_scvi"
    """
    touch "${prefix}.h5ad"
    mkdir -p "${prefix}_model"
    touch "${prefix}_model/model.pt"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        scvi-tools: stub
        anndata: stub
        pandas: stub
        torch: stub
    END_VERSIONS
    """
}
