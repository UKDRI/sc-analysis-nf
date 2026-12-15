#!/usr/bin/env Rscript

# Conversion for the Seurat v5 integration (SEURAT_NORMALIZE, SEURAT_INTEGRATELAYERS): the elements
# of the stage's PCA object that the Seurat steps use are read selectively from the h5ad into a
# standard Seurat object, independent of the normalisation, and written as an RDS (an RDS hand-off
# between processes, DESIGN.md §6; never published). No split, no normalisation, nothing random.
#
# The object (cells named by the obs index; features: the stage's highly variable genes,
# var['highly_variable'], with underscores replaced by dashes as Seurat does):
# - assay RNA, layer counts: layers['counts'] on the HVGs;
# - assay RNA, layer data: X (log-normalised) on the HVGs;
# - reduction pca: obsm['X_pca'] (all its components, without feature loadings);
# - meta.data batch: the batch column; total_counts: the total of layers['counts'] per cell over
#   all genes (SCTransform's log_umi covariate, SEURAT_NORMALIZE).
# A missing layers['counts'], X or obsm['X_pca'] is left out of the object (no layer, no
# total_counts, no reduction), with a message; SEURAT_NORMALIZE stops when its normalisation needs
# it. The run stops on a missing batch column or var['highly_variable'], on cells without a batch
# or fewer than 2 batches, on no highly variable genes, on neither layers['counts'] nor X, and,
# before any value of a matrix is loaded, when it has more non-zero values on the HVGs than one
# sparse matrix in R can hold.
#
# Only the obs and var names, the batch column, var['highly_variable'], the HVG columns of
# layers['counts'] and X, and obsm['X_pca'] are read, with rhdf5: anndataR 1.2.1 reads whole
# elements (every layer at once, a layer with all genes).
#
# Replaces the reading part of the fork's SEURAT_INTEGRATION (anndataR's whole object; DESIGN.md
# §9).

suppressPackageStartupMessages({
    library(Matrix)
    library(rhdf5)
    library(Seurat)
})

h5ad <- "${h5ad}"
prefix <- "${prefix}"
batch_col <- "${batch_col}"

# Element names (structure, not parameters)
counts_layer <- "counts"
hvg_col <- "highly_variable"
pca_key <- "X_pca"
# R's sparse matrices (dgCMatrix) index their non-zero values with 32-bit integers
max_nnz <- .Machine\$integer.max
# Non-zero values read from the h5ad at a time: bounds the memory of the reading only
chunk_nnz <- 5e7

fail <- function(...) stop(paste0("ANNDATA_TO_SEURAT: ", ...), call. = FALSE)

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
        message("ANNDATA_TO_SEURAT: ", element, " (", sub("_matrix", "", type), "): ", format_count(total_nnz), " non-zero values in total")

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
            message("ANNDATA_TO_SEURAT: ", element, ": ", format_count(kept), " non-zero values on the highly variable genes")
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
        message("ANNDATA_TO_SEURAT: ", element, " (dense): ", format_count(as.numeric(n_obs) * n_vars), " values in total")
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

#
# Reading
#

fid <- H5Fopen(h5ad, flags = "H5F_ACC_RDONLY")

obs_names <- read_index(fid, "obs")
var_names <- read_index(fid, "var")
n_obs <- length(obs_names)

if (!h5_exists(fid, paste0("obs/", batch_col))) {
    fail("the batch column '", batch_col, "' is not in the input's obs.")
}
if (!h5_exists(fid, paste0("var/", hvg_col))) {
    fail("the input has no var['", hvg_col, "']; Seurat integration uses the stage's highly variable genes (SCANPY_HVGS).")
}
has_counts <- h5_exists(fid, paste0("layers/", counts_layer))
has_x <- h5_exists(fid, "X")
has_pca <- h5_exists(fid, paste0("obsm/", pca_key))
if (!has_counts && !has_x) {
    fail("the input has neither layers['", counts_layer, "'] nor X.")
}

batch <- as.character(read_column(fid, "obs", batch_col))
# Stops these cases before the matrices are read (SEURAT_NORMALIZE checks them again)
if (anyNA(batch)) {
    fail(sum(is.na(batch)), " cells have no value in the batch column '", batch_col, "'.")
}
if (length(unique(batch)) < 2) {
    fail("the batch column '", batch_col, "' has ", length(unique(batch)), " batch; Seurat integration needs at least 2.")
}

hvg <- read_column(fid, "var", hvg_col)
hvg <- !is.na(hvg) & as.logical(hvg)
n_hvg <- sum(hvg)
if (n_hvg == 0) {
    fail("var['", hvg_col, "'] marks no gene as highly variable.")
}

message(
    "ANNDATA_TO_SEURAT: ", n_obs, " cells x ", n_hvg, " highly variable genes (of ", length(var_names), "), ",
    "batch column '", batch_col, "'"
)

counts <- NULL
totals <- NULL
if (has_counts) {
    read <- read_gene_subset(fid, paste0("layers/", counts_layer), hvg, n_obs, paste0("layers['", counts_layer, "']"), totals = TRUE)
    counts <- read[["matrix"]]
    totals <- read[["totals"]]
    rm(read)
}
data <- if (has_x) read_gene_subset(fid, "X", hvg, n_obs, "X")[["matrix"]] else NULL
pca <- if (has_pca) t(h5read(fid, paste0("obsm/", pca_key))) else NULL
H5Fclose(fid)

#
# The Seurat object
#

# Seurat replaces underscores in feature names with dashes; done here, kept unique
features <- make.unique(gsub("_", "-", var_names[hvg], fixed = TRUE))
if (!is.null(counts)) dimnames(counts) <- list(features, obs_names)
if (!is.null(data)) dimnames(data) <- list(features, obs_names)

meta <- data.frame(batch = batch, row.names = obs_names)
if (!is.null(totals)) meta[["total_counts"]] <- totals

if (is.null(counts)) {
    # A data-only assay: no nCount/nFeature columns, which are computed from counts (as Seurat's
    # own RPCAIntegration does for its data-only objects)
    op <- options(Seurat.object.assay.calcn = FALSE)
    obj <- CreateSeuratObject(counts = CreateAssay5Object(data = data), meta.data = meta)
    options(op)
} else if (is.null(data)) {
    obj <- CreateSeuratObject(counts = CreateAssay5Object(counts = counts), meta.data = meta)
} else {
    obj <- CreateSeuratObject(counts = CreateAssay5Object(counts = counts, data = data), meta.data = meta)
}
rm(counts, data)

if (!is.null(pca)) {
    # No feature loadings: IntegrateEmbeddings only copies them into the integrated reduction
    dimnames(pca) <- list(obs_names, paste0("PC_", seq_len(ncol(pca))))
    loadings <- matrix(numeric(0), nrow = 0, ncol = ncol(pca), dimnames = list(NULL, colnames(pca)))
    obj[["pca"]] <- CreateDimReducObject(embeddings = pca, loadings = loadings, key = "PC_", assay = "RNA")
}

missing <- c(
    if (!has_counts) paste0("no counts layer and no total_counts (the input has no layers['", counts_layer, "'])"),
    if (!has_x) "no data layer (the input has no X)",
    if (!has_pca) paste0("no pca reduction (the input has no obsm['", pca_key, "'])")
)
message(
    "ANNDATA_TO_SEURAT: ", prefix, ".rds: ", ncol(obj), " cells x ", nrow(obj), " features, ",
    "layers ", paste(Layers(obj), collapse = ", "),
    if (has_pca) paste0(", reduction pca with ", ncol(Embeddings(obj, "pca")), " components"),
    ", meta.data ", paste(colnames(obj[[]]), collapse = ", ")
)
if (has_counts) {
    message(
        "ANNDATA_TO_SEURAT: sum of the counts layer ", format_count(sum(LayerData(obj, layer = "counts"))),
        ", sum of total_counts (all genes) ", format_count(sum(obj[["total_counts", drop = TRUE]]))
    )
}
if (length(missing)) {
    message("ANNDATA_TO_SEURAT: ", paste(missing, collapse = "; "))
}

# Uncompressed: gzip is single-threaded and slow on files of several GB
saveRDS(obj, file = paste0(prefix, ".rds"), compress = FALSE)

# Versions
writeLines(
    c(
        '"${task.process}":',
        paste0('    r: "', paste(version[["major"]], version[["minor"]], sep = "."), '"'),
        paste0('    Seurat: "', as.character(packageVersion("Seurat")), '"'),
        paste0('    SeuratObject: "', as.character(packageVersion("SeuratObject")), '"'),
        paste0('    rhdf5: "', as.character(packageVersion("rhdf5")), '"')
    ),
    "versions.yml"
)
