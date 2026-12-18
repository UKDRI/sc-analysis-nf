process SCVITOOLS_SCANVI {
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
    // 'from_scvi': the scVI model to start from; 'query': the reference scANVI model; 'scratch': []
    path(reference_model, stageAs: 'reference_model/model.pt')
    // 'from_scvi', 'query' or 'scratch'
    val(mode)
    // obs column with the batches (scratch only; the other modes use the model's)
    val(batch_col)
    // obs column with the labels, and the label of unlabelled cells (from_scvi and scratch)
    val(label_col)
    val(unknown_label)
    // Comma-separated obs columns of categorical / continuous covariates, '' for none (scratch only)
    val(categorical_covariates)
    val(continuous_covariates)
    // The prediction columns are scanvi:<model_name> and scanvi:<model_name>:conf
    val(model_name)
    // Map: n_latent, n_hidden, n_layers, dispersion, gene_likelihood, max_epochs (null: the
    // scvi-tools heuristic), query_max_epochs
    val(scvi)
    // obsm key of the latent space in the fragment (qc_clustering and train_models: 'X_scanvi';
    // annotate: 'X_scanvi_<model_name>'); '' fails
    val(latent_key)

    output:
    // Fragment: obsm latent_key, obs scanvi:<model_name>, scanvi:<model_name>:conf and, in query
    // mode, label_input, on the cells with counts; no genes and no X
    tuple val(meta), path("${prefix}.h5ad")          , emit: h5ad
    tuple val(meta), path("${prefix}_model/model.pt"), emit: model
    path "versions.yml"                              , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}_scanvi"
    // The template uses the GPU when the task has an accelerator (task.accelerator, -profile gpu)
    template('scanvi.py')

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_scanvi"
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
