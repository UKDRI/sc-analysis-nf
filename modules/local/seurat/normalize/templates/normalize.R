#!/usr/bin/env Rscript

# Normalisation for the Seurat v5 integration (SEURAT_INTEGRATELAYERS): the stage's PCA object is
# read selectively from the h5ad, split by batch and normalised, and the slimmed Seurat object is
# written as an RDS (the one RDS hand-off between processes, DESIGN.md §6; never published).
#
# - sct: SCTransform v2 per batch on the counts (layers['counts']) of the stage's highly variable
#   genes (var['highly_variable']), with every one of them as a variable feature. Its cell
#   covariate log_umi (log10 of the total count per cell) is computed from all genes and passed
#   in as a cell attribute, because the totals of the HVGs alone would bias the size factor
#   (sctransform uses a log_umi cell attribute when it is given; checked below). One part still
#   comes from the HVG counts: v2 fixes the intercept of its Poisson genes (theta = Inf) with the
#   mean total of the counts it gets. Then a PCA of the residuals with `dims` components. Cells
#   without counts on the HVGs are removed (they cannot be modelled), with a warning.
# - lognormalize: the stage's log-normalised X on the HVGs as the data layer, split by batch and
#   scaled, and the first `dims` components of the stage's X_pca as the `pca` reduction.
#
# Only the obs and var names, the batch column, var['highly_variable'] and either the HVG columns
# of layers['counts'] or those of X plus obsm['X_pca'] are read, with rhdf5: anndataR 1.2.1 reads
# whole elements (every layer at once, a layer with all genes). The run stops before normalising
# when an input is missing, when there are fewer than 2 batches, when a batch is too small for
# --seurat_k_weight / --seurat_dims or Seurat's anchor scoring, or when the HVG counts have more
# non-zero values than one sparse matrix in R can hold.
#
# Replaces the normalisation part of the fork's SEURAT_INTEGRATION (Seurat v4 SCTransform on all
# genes of the whole object; DESIGN.md §9).

suppressPackageStartupMessages({
    library(Matrix)
    library(rhdf5)
    library(Seurat)
})

h5ad <- "${h5ad}"
prefix <- "${prefix}"
batch_col <- "${batch_col}"
normalization <- "${normalization}"
dims <- suppressWarnings(as.integer("${dims}"))
k_weight <- suppressWarnings(as.integer("${k_weight}"))

# Fixed seed, so that everything random in this step is reproducible between runs (SCTransform
# and RunPCA also set their own default seeds)
set.seed(0)

# Element names (structure, not parameters)
counts_layer <- "counts"
hvg_col <- "highly_variable"
pca_key <- "X_pca"
# R's sparse matrices (dgCMatrix) index their non-zero values with 32-bit integers
max_nnz <- .Machine\$integer.max
# Non-zero values read from the h5ad at a time: bounds the memory of the reading only
chunk_nnz <- 5e7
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

#
# Reading h5ad elements with rhdf5
#

h5_exists <- function(fid, path) {
    parts <- strsplit(path, "/", fixed = TRUE)[[1]]
    all(vapply(seq_along(parts), function(i) H5Lexists(fid, paste(parts[seq_len(i)], collapse = "/")), logical(1)))
}

h5_attr <- function(fid, path, name) h5readAttributes(fid, path)[[name]]

# The anndata encoding of an element (absent in files not written by anndata >= 0.8)
h5_encoding <- function(fid, path, element) {
    type <- h5_attr(fid, path, "encoding-type")
    if (is.null(type)) {
        fail(element, " has no 'encoding-type' attribute; the input must be an h5ad written by anndata >= 0.8.")
    }
    type
}

# A count as text, e.g. 2,147,483,647
format_count <- function(n) format(n, scientific = FALSE, big.mark = ",")

read_index <- function(fid, group) {
    as.character(as.vector(h5read(fid, paste0(group, "/", h5_attr(fid, group, "_index")))))
}

# One obs or var column as a vector (categories as their labels, missing values as NA)
read_column <- function(fid, group, col) {
    path <- paste0(group, "/", col)
    type <- h5_encoding(fid, path, paste0(group, "['", col, "']"))
    if (identical(type, "categorical")) {
        codes <- as.vector(h5read(fid, paste0(path, "/codes")))
        categories <- as.character(as.vector(h5read(fid, paste0(path, "/categories"))))
        values <- rep(NA_character_, length(codes))
        values[codes >= 0] <- categories[codes[codes >= 0] + 1L]
        return(values)
    }
    if (type %in% c("nullable-boolean", "nullable-integer")) {
        values <- as.vector(h5read(fid, paste0(path, "/values")))
        if (is.factor(values)) values <- as.character(values)
        values[as.logical(as.character(as.vector(h5read(fid, paste0(path, "/mask")))))] <- NA
        return(values)
    }
    values <- as.vector(h5read(fid, path))
    # HDF5 booleans (h5py's enum) arrive as a factor with the levels FALSE and TRUE
    if (is.factor(values)) values <- as.character(values)
    values
}

# The columns `keep` of a cells x genes matrix (CSR, CSC or dense), as a genes x cells dgCMatrix,
# read in chunks; with totals = TRUE also the total of every cell over all genes. Before any value
# is loaded, the non-zero values on the kept columns are checked against what one dgCMatrix can
# hold (counted from the indices only, and only when the total could exceed it).
read_gene_subset <- function(fid, path, keep, n_obs, element, totals = FALSE) {
    type <- h5_encoding(fid, path, element)
    n_vars <- length(keep)
    n_keep <- sum(keep)
    gene_map <- integer(n_vars)
    gene_map[keep] <- seq_len(n_keep)
    cell_totals <- if (totals) numeric(n_obs) else NULL

    check_nnz <- function(kept) {
        if (kept > max_nnz) {
            fail(
                element, " has at least ", format_count(kept), " non-zero values on the ", n_keep, " highly variable genes, more than ",
                "the ", format_count(max_nnz), " (2^31 - 1) one sparse matrix in R (dgCMatrix) can hold. ",
                "Seurat integration is not suited to a dataset this large; use scVI or Harmony ",
                "(--integration_methods scvi,harmony) instead."
            )
        }
    }

    if (type %in% c("csr_matrix", "csc_matrix")) {
        indptr <- as.vector(h5read(fid, paste0(path, "/indptr"), bit64conversion = "double"))
        # Rows: cells for CSR, genes for CSC
        n_major <- length(indptr) - 1L
        total_nnz <- indptr[n_major + 1L]
        message("SEURAT_NORMALIZE: ", element, " (", sub("_matrix", "", type), "): ", format_count(total_nnz), " non-zero values in total")

        # Chunks of rows with at most chunk_nnz values each (at least one row)
        firsts <- integer(0)
        lasts <- integer(0)
        first <- 1L
        while (first <= n_major) {
            last <- min(n_major, max(first, findInterval(indptr[first] + chunk_nnz, indptr) - 1L))
            firsts <- c(firsts, first)
            lasts <- c(lasts, last)
            first <- last + 1L
        }
        read_chunk <- function(name, first, last) {
            n <- indptr[last + 1L] - indptr[first]
            as.vector(h5read(fid, paste0(path, "/", name), start = indptr[first] + 1, count = n, bit64conversion = "double"))
        }

        # The non-zero values on the kept genes, before loading any value: for CSC from indptr, for
        # CSR from the indices (only when the total exceeds the limit)
        if (total_nnz > max_nnz) {
            if (type == "csc_matrix") {
                kept <- sum(diff(indptr)[keep])
            } else {
                kept <- 0
                for (chunk in seq_along(firsts)) {
                    if (indptr[lasts[chunk] + 1L] > indptr[firsts[chunk]]) {
                        kept <- kept + sum(gene_map[read_chunk("indices", firsts[chunk], lasts[chunk]) + 1L] > 0L)
                        check_nnz(kept)
                    }
                }
            }
            check_nnz(kept)
            message("SEURAT_NORMALIZE: ", element, ": ", format_count(kept), " non-zero values on the highly variable genes")
        }

        # CSR: one genes x cells block per chunk of cells; CSC: the kept triplets
        blocks <- list()
        i_list <- list()
        x_list <- list()
        j_list <- list()
        for (chunk in seq_along(firsts)) {
            first <- firsts[chunk]
            last <- lasts[chunk]
            per_row <- diff(indptr[first:(last + 1L)])
            if (sum(per_row) > 0) {
                idx <- read_chunk("indices", first, last)
                # As doubles: integer counts (int32/int64 data) would overflow in the sums
                dat <- as.numeric(read_chunk("data", first, last))
                row <- rep.int(seq_len(last - first + 1L), per_row)
                if (type == "csr_matrix") {
                    if (totals) {
                        cumulative <- c(0, cumsum(dat))
                        offsets <- indptr[first:(last + 1L)] - indptr[first]
                        cell_totals[first:last] <- cumulative[offsets[-1L] + 1] - cumulative[offsets[-length(offsets)] + 1]
                    }
                    sel <- gene_map[idx + 1L] > 0L
                    # sparseMatrix sorts the values within each cell (anndata does not guarantee
                    # sorted indices: a concatenated matrix can have them unsorted) and sums
                    # duplicates, as scipy reads them
                    blocks[[chunk]] <- sparseMatrix(
                        i = gene_map[idx[sel] + 1L], j = row[sel], x = dat[sel],
                        dims = c(n_keep, last - first + 1L), repr = "C"
                    )
                } else {
                    if (totals) {
                        sums <- rowsum(dat, idx)
                        cells <- as.integer(rownames(sums)) + 1L
                        cell_totals[cells] <- cell_totals[cells] + sums[, 1]
                    }
                    genes <- first - 1L + row
                    sel <- gene_map[genes] > 0L
                    i_list[[chunk]] <- idx[sel]
                    j_list[[chunk]] <- gene_map[genes[sel]] - 1L
                    x_list[[chunk]] <- dat[sel]
                }
            } else if (type == "csr_matrix") {
                blocks[[chunk]] <- sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(n_keep, last - first + 1L), repr = "C")
            }
        }
        if (type == "csr_matrix") {
            # The kept values of each cell are a column of the genes x cells matrix
            mat <- if (length(blocks) == 1L) blocks[[1L]] else do.call(cbind, blocks)
            rm(blocks)
        } else {
            # sparseMatrix sorts the triplets (unsorted indices are allowed) and sums duplicates
            mat <- sparseMatrix(
                i = as.integer(unlist(j_list)), j = as.integer(unlist(i_list)), x = as.numeric(unlist(x_list)),
                dims = c(n_keep, n_obs), index1 = FALSE, repr = "C"
            )
        }
    } else if (identical(type, "array")) {
        # rhdf5 returns the (cells, genes) dataset as genes x cells, read in chunks of cells
        cells_per_chunk <- max(1L, as.integer(chunk_nnz %/% n_vars))
        firsts <- seq(1L, n_obs, by = cells_per_chunk)
        read_block <- function(first) {
            block <- h5read(fid, path, index = list(NULL, first:min(n_obs, first + cells_per_chunk - 1L)), bit64conversion = "double")
            storage.mode(block) <- "double"
            block
        }
        message("SEURAT_NORMALIZE: ", element, " (dense): ", format_count(as.numeric(n_obs) * n_vars), " values in total")
        # The non-zero values on the kept genes, counted before any block is kept (only when the
        # kept genes could exceed the limit)
        if (as.numeric(n_obs) * n_keep > max_nnz) {
            kept <- 0
            for (first in firsts) {
                kept <- kept + sum(read_block(first)[keep, , drop = FALSE] != 0)
                check_nnz(kept)
            }
        }
        parts <- list()
        for (first in firsts) {
            block <- read_block(first)
            if (totals) cell_totals[first:(first + ncol(block) - 1L)] <- colSums(block)
            parts[[length(parts) + 1L]] <- as(block[keep, , drop = FALSE], "CsparseMatrix")
        }
        mat <- do.call(cbind, parts)
    } else {
        fail(element, " has the encoding '", type, "'; a CSR, CSC or dense matrix is needed.")
    }
    list(matrix = mat, totals = cell_totals)
}

# Batch sizes against what IntegrateLayers needs: a batch needs more cells than k.weight (the
# anchors weighting each cell), than the integrated dimensions, and than k_score
check_batch_sizes <- function(batch, when) {
    sizes <- table(batch)
    if (min(sizes) <= max(k_weight, dims, k_score)) {
        fail(
            "the smallest batch in '", batch_col, "' has ", min(sizes), " cells", when, "; Seurat integration needs more ",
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

fid <- H5Fopen(h5ad, flags = "H5F_ACC_RDONLY")

obs_names <- read_index(fid, "obs")
var_names <- read_index(fid, "var")
n_obs <- length(obs_names)

if (!h5_exists(fid, paste0("obs/", batch_col))) {
    fail("the batch column '", batch_col, "' is not in the input's obs.")
}
matrix_path <- if (normalization == "sct") paste0("layers/", counts_layer) else "X"
element <- if (normalization == "sct") paste0("layers['", counts_layer, "']") else "X"
if (!h5_exists(fid, matrix_path)) {
    fail("the input has no ", element, ", which --seurat_normalization_method ", normalization, " needs.")
}
if (normalization == "lognormalize" && !h5_exists(fid, paste0("obsm/", pca_key))) {
    fail("the input has no obsm['", pca_key, "'], which --seurat_normalization_method lognormalize uses as the PCA; run SCANPY_PCA first.")
}
if (!h5_exists(fid, paste0("var/", hvg_col))) {
    fail("the input has no var['", hvg_col, "']; Seurat integration uses the stage's highly variable genes (SCANPY_HVGS).")
}

batch <- as.character(read_column(fid, "obs", batch_col))
if (anyNA(batch)) {
    fail(sum(is.na(batch)), " cells have no value in the batch column '", batch_col, "'.")
}
if (length(unique(batch)) < 2) {
    fail("the batch column '", batch_col, "' has ", length(unique(batch)), " batch; Seurat integration needs at least 2.")
}

hvg <- read_column(fid, "var", hvg_col)
hvg <- !is.na(hvg) & as.logical(hvg)
n_hvg <- sum(hvg)
if (n_hvg <= dims) {
    fail("there are ", n_hvg, " highly variable genes; --seurat_dims (", dims, ") must be smaller.")
}

check_batch_sizes(batch, "")

if (normalization == "lognormalize") {
    pca <- t(h5read(fid, paste0("obsm/", pca_key)))
    if (dims > ncol(pca)) {
        fail("--seurat_dims (", dims, ") is larger than the ", ncol(pca), " components of obsm['", pca_key, "'] (--pca_n_comps).")
    }
}

message(
    "SEURAT_NORMALIZE: ", normalization, " on ", element, ", ", n_obs, " cells x ", n_hvg, " highly variable genes (of ",
    length(var_names), "), ", length(unique(batch)), " batches in '", batch_col, "'"
)

read <- read_gene_subset(fid, matrix_path, hvg, n_obs, element, totals = normalization == "sct")
H5Fclose(fid)

# Seurat replaces underscores in feature names with dashes; done here, kept unique
features <- make.unique(gsub("_", "-", var_names[hvg], fixed = TRUE))
mat <- read[["matrix"]]
dimnames(mat) <- list(features, obs_names)
meta <- data.frame(batch = batch, row.names = obs_names)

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
        read[["totals"]] <- read[["totals"]][keep]
        # As a factor of all batches, so that a batch left without cells shows as 0
        check_batch_sizes(factor(meta[["batch"]], levels = unique(batch)), " after removing the cells without counts")
    }
    # SCTransform's cell covariate from the totals over all genes (sctransform computes it from
    # the counts it gets, here the HVGs only, when no log_umi cell attribute is given)
    meta[["log_umi"]] <- log10(read[["totals"]])

    obj <- CreateSeuratObject(counts = mat, meta.data = meta)
    rm(mat, read)
    obj[["RNA"]] <- split(obj[["RNA"]], f = obj[["batch", drop = TRUE]])
    obj <- SCTransform(obj, vst.flavor = "v2", variable.features.n = nrow(obj), verbose = FALSE)

    # SCTransform must have used the log_umi given (it computes its own only when it is missing)
    used <- SCTResults(obj[["SCT"]], slot = "cell.attributes")
    used_log_umi <- unlist(unname(lapply(used, function(attr) setNames(attr[["log_umi"]], rownames(attr)))))
    if (!isTRUE(all.equal(unname(used_log_umi[colnames(obj)]), unname(obj[["log_umi", drop = TRUE]])))) {
        fail("SCTransform did not use the log_umi computed from all genes.")
    }

    obj <- RunPCA(obj, assay = "SCT", npcs = dims, verbose = FALSE)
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
    rm(mat, read)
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
        paste0('    glmGamPoi: "', as.character(packageVersion("glmGamPoi")), '"'),
        paste0('    rhdf5: "', as.character(packageVersion("rhdf5")), '"')
    ),
    "versions.yml"
)
