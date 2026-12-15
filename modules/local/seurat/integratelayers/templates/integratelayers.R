#!/usr/bin/env Rscript

# Seurat v5 integration of the batches of the Seurat object written by SEURAT_NORMALIZE (split by
# batch, normalised with SCTransform or LogNormalize, with the `pca` reduction): IntegrateLayers
# with RPCAIntegration or CCAIntegration. The integrated embedding, rounded to 6 decimals, is
# written as a fragment h5ad with obsm['X_seurat_<method>'] on the object's cells (no genes, no X);
# ADATA_ADD_OBS_OBSM adds it to the stage object. The h5ad is not read again: the cell names come
# from the object.
#
# Integration features: every feature of the object, i.e. the stage's highly variable genes
# (IntegrateLayers keeps those in every batch's scaled data), not Seurat's default of 2000
# (LogNormalize) or 3000 (SCT) of them.
#
# Seed (val(seed), --seurat_seed): set with set.seed(), so it covers every draw from R's RNG in
# this step (and future's RNG streams when Seurat runs the anchor search on several future
# workers). The random steps inside IntegrateLayers set fixed seeds of their own that cannot be
# passed: IntegrateLayers' `...` reaches only FindIntegrationAnchors, which takes no seed and no
# `...`. They are RPCAIntegration's per-batch RunPCA (seed.use = 42, the random start of its
# truncated SVD) and the RunCCA that FindIntegrationAnchors runs for each pair of batches with CCA
# (seed.use = 42). The Annoy neighbour searches use Annoy's own fixed seed, not R's RNG. With
# Seurat 5.5.1 the seed therefore does not change the result of this step; the integrated
# embedding depends on it through SEURAT_NORMALIZE (SCTransform and its PCA).
#
# Replaces the integration part of the fork's SEURAT_INTEGRATION (Seurat v4
# FindIntegrationAnchors / IntegrateData, always CCA, the whole object written back with
# obsm['X_emb']; DESIGN.md §9).

suppressPackageStartupMessages({
    library(anndataR)
    library(Seurat)
})

rds <- "${rds}"
prefix <- "${prefix}"
method <- "${method}"
normalization <- "${normalization}"
dims <- suppressWarnings(as.integer("${dims}"))
k_weight <- suppressWarnings(as.integer("${k_weight}"))
seed_text <- "${seed}"

# Names of the reductions and the output key (structure, not parameters)
orig_reduction <- "pca"
new_reduction <- "integrated"
obsm_key <- paste0("X_seurat_", method)
# Rounding the coordinates keeps output hashes stable (as for Harmony)
n_decimals <- 6

fail <- function(...) stop(paste0("SEURAT_INTEGRATELAYERS: ", ...), call. = FALSE)

integration <- switch(method, rpca = RPCAIntegration, cca = CCAIntegration, NULL)
if (is.null(integration)) {
    fail("method must be 'rpca' or 'cca', not '", method, "'.")
}
normalization_method <- switch(normalization, sct = "SCT", lognormalize = "LogNormalize", NULL)
if (is.null(normalization_method)) {
    fail("normalization must be 'sct' or 'lognormalize', not '", normalization, "'.")
}
if (is.na(dims) || dims < 2) {
    fail("dims (--seurat_dims) must be an integer of at least 2, not '${dims}'.")
}
if (is.na(k_weight) || k_weight < 1) {
    fail("k_weight (--seurat_k_weight) must be a positive integer, not '${k_weight}'.")
}
# A whole number that fits R's integers (set.seed's range); as.integer alone would cut "1.5" to 1
seed <- if (grepl("^-?[0-9]+\$", seed_text)) suppressWarnings(as.integer(seed_text)) else NA_integer_
if (is.na(seed)) {
    fail("seed (--seurat_seed) must be an integer between -2147483647 and 2147483647, not '", seed_text, "'.")
}
set.seed(seed)

obj <- readRDS(rds)

recorded <- Misc(obj, slot = "normalization")
if (!identical(recorded, normalization)) {
    fail(
        "the object was normalised with '", if (is.null(recorded)) "unknown" else recorded, "' (SEURAT_NORMALIZE), ",
        "but normalization is '", normalization, "'; both steps must get the same --seurat_normalization_method."
    )
}
n_pcs <- ncol(Embeddings(obj, reduction = orig_reduction))
if (dims > n_pcs) {
    fail("--seurat_dims (", dims, ") is larger than the ", n_pcs, " components of the object's PCA.")
}

assay <- DefaultAssay(obj)
message(
    "SEURAT_INTEGRATELAYERS: ", method, " (", normalization_method, ") on ", ncol(obj), " cells, ", nrow(obj[[assay]]),
    " features, dims 1:", dims, ", k.weight ", k_weight
)

obj <- tryCatch(
    IntegrateLayers(
        object = obj,
        method = integration,
        normalization.method = normalization_method,
        orig.reduction = orig_reduction,
        new.reduction = new_reduction,
        features = rownames(obj[[assay]]),
        dims = seq_len(dims),
        k.weight = k_weight,
        verbose = FALSE
    ),
    error = function(e) {
        # FindWeights: a batch pair has fewer anchor cells than k.weight
        if (grepl("less than k.weight", conditionMessage(e), fixed = TRUE)) {
            fail(
                "Seurat found fewer anchor cells between two batches than --seurat_k_weight (", k_weight, "); ",
                "lower --seurat_k_weight. Seurat's message: ", conditionMessage(e)
            )
        }
        stop(e)
    }
)

# The embedding on the object's cells, in the object's order
embedding <- Embeddings(obj, reduction = new_reduction)[colnames(obj), , drop = FALSE]
embedding <- round(embedding, n_decimals)
if (anyNA(embedding)) {
    fail("the integrated embedding has missing values.")
}
cells <- rownames(embedding)
dimnames(embedding) <- NULL

# Fragment: obs names and the embedding, no genes and no X
fragment <- AnnData(
    obs = data.frame(row.names = cells),
    var = data.frame(row.names = character(0)),
    obsm = setNames(list(embedding), obsm_key)
)
write_h5ad(fragment, paste0(prefix, ".h5ad"))
message("SEURAT_INTEGRATELAYERS: obsm['", obsm_key, "'], ", nrow(embedding), " cells x ", ncol(embedding), " dimensions")

# Versions
writeLines(
    c(
        '"${task.process}":',
        paste0('    r: "', paste(version[["major"]], version[["minor"]], sep = "."), '"'),
        paste0('    Seurat: "', as.character(packageVersion("Seurat")), '"'),
        paste0('    SeuratObject: "', as.character(packageVersion("SeuratObject")), '"'),
        paste0('    anndataR: "', as.character(packageVersion("anndataR")), '"'),
        # anndataR writes the h5ad through rhdf5
        paste0('    rhdf5: "', as.character(packageVersion("rhdf5")), '"')
    ),
    "versions.yml"
)
