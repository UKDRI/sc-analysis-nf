#!/usr/bin/env Rscript

# Normalisation for the Seurat v5 integration (SEURAT_INTEGRATELAYERS): the Seurat object of
# ANNDATA_TO_SEURAT (the stage's highly variable genes, with the counts and the log-normalised X
# as layers, the stage's PCA, the batch and the per-cell totals over all genes) is split by batch
# and normalised, and the slimmed Seurat object is written as an RDS (an RDS hand-off between
# processes, DESIGN.md §6; never published).
#
# - sct: SCTransform v2 per batch on the counts of the HVGs (the counts layer), with every one of
#   them as a variable feature. Its cell covariate log_umi (log10 of the total count per cell) is
#   computed from the totals over all genes (meta.data total_counts) and passed in as a cell
#   attribute, because the totals of the HVGs alone would bias the size factor (sctransform uses a
#   log_umi cell attribute when it is given; checked below). One part still comes from the HVG
#   counts: v2 fixes the intercept of its Poisson genes (theta = Inf) with the mean total of the
#   counts it gets. Then a PCA of the residuals with `dims` components. Cells without counts on
#   the HVGs are removed (they cannot be modelled), with a warning.
# - lognormalize: the log-normalised HVGs (the data layer), split by batch and scaled, and the
#   first `dims` components of the stage's PCA (the pca reduction).
#
# The run stops before normalising when an element this normalisation needs is missing, when there
# are fewer than 2 batches, or when a batch is too small for --seurat_k_weight / --seurat_dims or
# Seurat's anchor scoring.
#
# Seed (val(seed), --seurat_seed): set with set.seed() and passed as seed.use to SCTransform
# (default 1448145) and RunPCA (default 42), which otherwise reset R's RNG to their own defaults.
# With sct it reaches SCTransform's sample of 2000 genes for the model fit (sctransform's vst
# n_genes, whenever more genes pass, e.g. the default 3000 HVGs: so in every batch) and of 5000
# cells (ncells, batches with more cells), and the random start of RunPCA's truncated SVD (irlba).
# lognormalize has no random step: the stage's PCA is used as it is. The integration steps
# (SEURAT_INTEGRATELAYERS) use Seurat's own fixed seeds.
#
# Replaces the normalisation part of the fork's SEURAT_INTEGRATION (Seurat v4 SCTransform on all
# genes of the whole object; DESIGN.md §9).

suppressPackageStartupMessages({
    library(Matrix)
    library(Seurat)
})

rds <- "${rds}"
prefix <- "${prefix}"
normalization <- "${normalization}"
dims <- suppressWarnings(as.integer("${dims}"))
k_weight <- suppressWarnings(as.integer("${k_weight}"))
seed_text <- "${seed}"

# Names in the object of ANNDATA_TO_SEURAT, and the h5ad elements they come from (structure, not
# parameters)
assay <- "RNA"
batch_key <- "batch"
totals_key <- "total_counts"
counts_layer <- "counts"
pca_key <- "X_pca"
# FindIntegrationAnchors' k.score (Seurat's default, which IntegrateLayers keeps): the neighbours
# within each batch its anchors are scored on. A batch with no more cells stops the integration
# with an unclear error, so it is checked here
k_score <- 30

fail <- function(...) stop(paste0("SEURAT_NORMALIZE: ", ...), call. = FALSE)
warn <- function(...) message("WARNING: SEURAT_NORMALIZE: ", ...)

if (!normalization %in% c("sct", "lognormalize")) {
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

# Batch sizes against what IntegrateLayers needs: a batch needs more cells than k.weight (the
# anchors weighting each cell), than the integrated dimensions, and than k_score
check_batch_sizes <- function(batch, when) {
    sizes <- table(batch)
    if (min(sizes) <= max(k_weight, dims, k_score)) {
        fail(
            "the smallest batch has ", min(sizes), " cells", when, "; Seurat integration needs more ",
            "cells per batch than --seurat_k_weight (", k_weight, "), than --seurat_dims (", dims, ") and than ", k_score,
            " (the neighbours Seurat scores its anchors on). ",
            "Batch sizes: ", paste0(names(sizes), ": ", as.integer(sizes), collapse = ", "), ". ",
            "Lower --seurat_k_weight / --seurat_dims, or merge or remove the small batches."
        )
    }
    invisible(sizes)
}

#
# Reading and checks (before any normalisation)
#

obj <- readRDS(rds)
if (!inherits(obj, "Seurat") || !assay %in% Assays(obj) || !batch_key %in% colnames(obj[[]])) {
    fail("the input is not a Seurat object of ANNDATA_TO_SEURAT (an ", assay, " assay and meta.data ", batch_key, ").")
}
layers <- Layers(obj[[assay]])
if (normalization == "sct" && !(counts_layer %in% layers && totals_key %in% colnames(obj[[]]))) {
    fail("the input has no layers['", counts_layer, "'], which --seurat_normalization_method sct needs.")
}
if (normalization == "lognormalize" && !"data" %in% layers) {
    fail("the input has no X, which --seurat_normalization_method lognormalize needs.")
}
if (normalization == "lognormalize" && !"pca" %in% Reductions(obj)) {
    fail("the input has no obsm['", pca_key, "'], which --seurat_normalization_method lognormalize uses as the PCA; run SCANPY_PCA first.")
}

batch <- as.character(obj[[batch_key, drop = TRUE]])
if (anyNA(batch)) {
    fail(sum(is.na(batch)), " cells have no value in the batch column.")
}
if (length(unique(batch)) < 2) {
    fail("the batch column has ", length(unique(batch)), " batch; Seurat integration needs at least 2.")
}

n_obs <- ncol(obj)
n_hvg <- nrow(obj)
if (n_hvg <= dims) {
    fail("there are ", n_hvg, " highly variable genes; --seurat_dims (", dims, ") must be smaller.")
}

check_batch_sizes(batch, "")

if (normalization == "lognormalize") {
    pca <- Embeddings(obj, reduction = "pca")
    if (dims > ncol(pca)) {
        fail("--seurat_dims (", dims, ") is larger than the ", ncol(pca), " components of obsm['", pca_key, "'] (--pca_n_comps).")
    }
}

element <- if (normalization == "sct") paste0("layers['", counts_layer, "']") else "X"
message(
    "SEURAT_NORMALIZE: ", normalization, " on ", element, ", ", n_obs, " cells x ", n_hvg, " highly variable genes, ",
    length(unique(batch)), " batches"
)

# Only the layer this normalisation uses and the per-cell values go on, into a new object below
obs_names <- colnames(obj)
mat <- LayerData(obj, assay = assay, layer = if (normalization == "sct") counts_layer else "data")
meta <- data.frame(batch = batch, row.names = obs_names)
totals <- if (normalization == "sct") obj[[totals_key, drop = TRUE]] else NULL
rm(obj)
invisible(gc())

if (normalization == "sct") {
    # A cell without counts on the HVGs has nothing SCTransform can model
    keep <- colSums(mat) > 0
    if (!any(keep)) {
        fail("none of the ", n_obs, " cells has counts on the ", n_hvg, " highly variable genes.")
    }
    if (!all(keep)) {
        warn(
            sum(!keep), " of ", n_obs, " cells have no counts on the ", n_hvg, " highly variable genes and are removed; ",
            "the output has no Seurat embedding for them."
        )
        mat <- mat[, keep, drop = FALSE]
        meta <- meta[keep, , drop = FALSE]
        totals <- totals[keep]
        # As a factor of all batches, so that a batch left without cells shows as 0
        check_batch_sizes(factor(meta[["batch"]], levels = unique(batch)), " after removing the cells without counts")
    }
    # SCTransform's cell covariate from the totals over all genes (sctransform computes it from
    # the counts it gets, here the HVGs only, when no log_umi cell attribute is given)
    meta[["log_umi"]] <- log10(totals)

    obj <- CreateSeuratObject(counts = mat, meta.data = meta)
    rm(mat)
    obj[["RNA"]] <- split(obj[["RNA"]], f = obj[["batch", drop = TRUE]])
    obj <- SCTransform(obj, vst.flavor = "v2", variable.features.n = nrow(obj), seed.use = seed, verbose = FALSE)

    # SCTransform must have used the log_umi given (it computes its own only when it is missing)
    used <- SCTResults(obj[["SCT"]], slot = "cell.attributes")
    used_log_umi <- unlist(unname(lapply(used, function(attr) setNames(attr[["log_umi"]], rownames(attr)))))
    if (!isTRUE(all.equal(unname(used_log_umi[colnames(obj)]), unname(obj[["log_umi", drop = TRUE]])))) {
        fail("SCTransform did not use the log_umi computed from all genes.")
    }

    obj <- RunPCA(obj, assay = "SCT", npcs = dims, seed.use = seed, verbose = FALSE)
    # Slim: the SCT assay with its models and residuals (scale.data), and the PCA. The RNA counts
    # and SCT's corrected counts are dropped, and its log-corrected counts (data, which a v3-style
    # SCT assay cannot drop together with the counts) are emptied: IntegrateLayers reads the
    # residuals only, and its result is the same on the test data
    obj <- DietSeurat(obj, assays = "SCT", layers = c("data", "scale.data"), dimreducs = "pca")
    empty <- sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = dim(obj[["SCT"]]), dimnames = dimnames(obj[["SCT"]]))
    obj <- SetAssayData(obj, assay = "SCT", layer = "data", new.data = empty)
} else {
    # A data-only assay: no nCount/nFeature columns, which are computed from counts (as Seurat's
    # own RPCAIntegration does for its data-only objects)
    op <- options(Seurat.object.assay.calcn = FALSE)
    obj <- CreateSeuratObject(counts = CreateAssay5Object(data = mat), meta.data = meta)
    options(op)
    rm(mat)
    obj[["RNA"]] <- split(obj[["RNA"]], f = obj[["batch", drop = TRUE]])
    VariableFeatures(obj) <- rownames(obj)
    obj <- ScaleData(obj, features = rownames(obj), verbose = FALSE)

    # The stage's PCA (the first dims components) as the reduction IntegrateLayers corrects
    # (no feature loadings: IntegrateEmbeddings only copies them into the integrated reduction)
    embeddings <- pca[, seq_len(dims), drop = FALSE]
    dimnames(embeddings) <- list(obs_names, paste0("PC_", seq_len(dims)))
    loadings <- matrix(numeric(0), nrow = 0, ncol = dims, dimnames = list(NULL, colnames(embeddings)))
    obj[["pca"]] <- CreateDimReducObject(embeddings = embeddings, loadings = loadings, key = "PC_", assay = "RNA")
}

# The normalisation used, checked by SEURAT_INTEGRATELAYERS
Misc(obj, slot = "normalization") <- normalization

normalized <- if (normalization == "sct") {
    paste0(
        length(SCTResults(obj[["SCT"]], slot = "cell.attributes")), " SCT models (one per batch), residuals of ",
        nrow(GetAssayData(obj, assay = "SCT", layer = "scale.data")), " genes"
    )
} else {
    paste0("layers ", paste(Layers(obj), collapse = ", "))
}
message(
    "SEURAT_NORMALIZE: ", prefix, ".rds: ", ncol(obj), " cells, ", normalized, ", reduction pca with ",
    ncol(Embeddings(obj, "pca")), " components, normalization '", normalization, "'"
)

# Uncompressed: gzip is single-threaded and slow on files of several GB
saveRDS(obj, file = paste0(prefix, ".rds"), compress = FALSE)

# Versions
writeLines(
    c(
        '"${task.process}":',
        paste0('    r: "', paste(version[["major"]], version[["minor"]], sep = "."), '"'),
        paste0('    Seurat: "', as.character(packageVersion("Seurat")), '"'),
        paste0('    SeuratObject: "', as.character(packageVersion("SeuratObject")), '"'),
        paste0('    sctransform: "', as.character(packageVersion("sctransform")), '"'),
        paste0('    glmGamPoi: "', as.character(packageVersion("glmGamPoi")), '"')
    ),
    "versions.yml"
)
