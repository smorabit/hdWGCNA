#' AggregatePseudobulk
#'
#' Create pseudobulk samples by summing single-cell (or single-nucleus) counts
#' per biological replicate, optionally split by a grouping such as cell type,
#' and return a SummarizedExperiment.
#'
#' @description
#' This function aggregates a gene-by-cell count matrix into gene-by-pseudobulk
#' counts. Each pseudobulk is one biological replicate (for example a sample or
#' donor), or one replicate x group combination (for example sample x cell type)
#' when `group_col` is given. Pseudobulks with too few cells are dropped, genes
#' with zero variance across the kept pseudobulks are removed, and the result is
#' returned as a SummarizedExperiment with per-pseudobulk metadata.
#'
#' @param X Gene-by-cell count matrix, either a base R matrix or a sparse
#'   `Matrix`. Column names must be cell barcodes that match the row names of
#'   `meta`.
#' @param meta Per-cell metadata data frame. Row names must contain the column
#'   names of `X`.
#' @param replicate_col Name of the column in `meta` holding the biological
#'   replicate (for example sample or donor).
#' @param group_col Optional name of a column in `meta` to split each replicate
#'   by (for example cell type or cluster). If NULL (default), there is one
#'   pseudobulk per replicate.
#' @param min_cells Minimum number of cells for a pseudobulk to be kept
#'   (pseudobulks with at least `min_cells` cells are kept). Default = 10.
#' @param min_umis Optional minimum total counts for a pseudobulk to be kept.
#'   Default NULL (no minimum). Module scores of pseudobulks with few counts are
#'   dominated by sequencing depth; when some pseudobulks have fewer than
#'   100,000 counts, a message suggests `min_umis` (or `depth_covariate` in
#'   [FindPseudobulkDMEs()]). See Details.
#' @param assay_name Name of the count assay in the returned object.
#'   Default = "counts".
#'
#' @return A SummarizedExperiment with:
#'   - one assay (genes x pseudobulks) of summed counts, named `assay_name`;
#'   - colData with one row per pseudobulk, holding every metadata column that
#'     is constant within each pseudobulk (for example sample-level covariates
#'     such as age, sex or condition), plus `nCells` (number of cells), `nUMI`
#'     (total counts) and `nFeatures` (number of genes detected);
#'   - `metadata(se)$pseudobulk`, a list recording `replicate_col`, `group_col`,
#'     `min_cells`, `min_umis` and `cells`, a named character vector giving the pseudobulk
#'     each kept cell was summed into.
#'
#' @details
#' Pseudobulk names are the replicate names, or `replicate.group` when
#' `group_col` is given (for example "S01.Astro").
#'
#' The `cells` record lets later steps go back from pseudobulks to cells, for
#' example averaging single-cell module eigengenes within each pseudobulk in
#' `PseudobulkModuleScores()`.
#'
#' **Pseudobulk depth.** Aggregation does not remove the effect of sequencing
#' depth on module scores. On real data (pseudobulks of donor x cell type in
#' four datasets), halving the counts of a pseudobulk moved its scores by about
#' one between-donor standard deviation below 100,000 counts, by 0.1-0.3
#' between 100,000 and 1 million counts, and little above. `min_cells` alone
#' does not prevent small pseudobulks: 10 cells can hold fewer than 30,000
#' counts.
#'
#' @seealso [NormalizeCounts()]
#'
#' @export
AggregatePseudobulk <- function(
  X,
  meta,
  replicate_col,
  group_col = NULL,
  min_cells = 10,
  min_umis = NULL,
  assay_name = 'counts'
) {
  if (!inherits(X, 'Matrix') && !is.matrix(X)) {
    stop("'X' must be a dense matrix or a sparse 'Matrix' object from the Matrix package.")
  }
  if (!is.data.frame(meta)) {
    stop("'meta' must be a data.frame")
  }
  if (is.null(colnames(X)) || !all(colnames(X) %in% rownames(meta))) {
    missing <- setdiff(colnames(X), rownames(meta))
    stop(
      'Mismatch between cells in colnames(X) and rownames(meta) (',
      length(missing), ' cells of X not found in meta).'
    )
  }
  meta <- meta[colnames(X), , drop = FALSE]

  for (col in c(replicate_col, group_col)) {
    if (!(col %in% colnames(meta))) {
      stop(sprintf("Column '%s' not found in meta.", col))
    }
    if (any(is.na(meta[[col]]))) {
      stop(sprintf("Column '%s' contains NA values.", col))
    }
  }

  # one pseudobulk per replicate, or per replicate x group
  if (is.null(group_col)) {
    pb_groups <- droplevels(as.factor(meta[[replicate_col]]))
  } else {
    pb_groups <- interaction(meta[[replicate_col]], meta[[group_col]], drop = TRUE)
  }
  n_cells <- table(pb_groups)

  # cells x pseudobulks indicator matrix; pseudobulk = counts %*% indicator
  G <- Matrix::sparse.model.matrix(~ 0 + pb_groups)
  pb <- X %*% G
  colnames(pb) <- levels(pb_groups)

  # remove pseudobulks with too few cells
  keep <- names(n_cells)[n_cells >= min_cells]
  if (length(keep) == 0) {
    stop(
      'No pseudobulk has at least min_cells = ', min_cells, ' cells (largest: ',
      max(n_cells), '). Lower min_cells.'
    )
  }
  pb <- pb[, keep, drop = FALSE]

  # remove, or report, pseudobulks with few counts
  n_umis <- Matrix::colSums(pb)
  if (!is.null(min_umis)) {
    if (!is.numeric(min_umis) || length(min_umis) != 1 || min_umis < 0) {
      stop('min_umis must be a single non-negative number.')
    }
    if (!any(n_umis >= min_umis)) {
      stop(
        'No pseudobulk has at least min_umis = ', min_umis, ' counts (largest: ',
        max(n_umis), '). Lower min_umis.'
      )
    }
    if (any(n_umis < min_umis)) {
      message(
        sum(n_umis < min_umis), ' pseudobulk(s) with fewer than min_umis = ', min_umis,
        ' counts removed.'
      )
    }
    keep <- keep[n_umis >= min_umis]
    pb <- pb[, keep, drop = FALSE]
  } else if (any(n_umis < 1e5)) {
    message(
      sum(n_umis < 1e5), ' of ', length(n_umis), ' pseudobulks have fewer than 100,000 counts; ',
      'their module scores are strongly affected by sequencing depth. Consider min_umis = 1e5, ',
      'or depth_covariate = TRUE in FindPseudobulkDMEs().'
    )
  }

  # remove genes with zero variance across the kept pseudobulks
  if (ncol(pb) > 1) {
    pb <- pb[zero_variance_genes(pb, invert = TRUE), , drop = FALSE]
  }

  pb_meta <- make_pseudobulk_metadata(meta, pb_groups)
  pb_meta <- pb_meta[colnames(pb), , drop = FALSE]

  assay_list <- list(pb)
  names(assay_list) <- assay_name
  se <- SummarizedExperiment(assays = assay_list, colData = pb_meta)

  colData(se)$nCells <- as.numeric(n_cells[colnames(se)])
  colData(se)$nUMI <- Matrix::colSums(pb)
  colData(se)$nFeatures <- Matrix::colSums(pb > 0)

  # record how pseudobulks were built, and which cells went into each one
  kept_cells <- as.character(pb_groups) %in% keep
  cells <- as.character(pb_groups)[kept_cells]
  names(cells) <- colnames(X)[kept_cells]
  S4Vectors::metadata(se)$pseudobulk <- list(
    replicate_col = replicate_col,
    group_col = group_col,
    min_cells = min_cells,
    min_umis = min_umis,
    cells = cells
  )

  se
}


# Genes (rows) with zero variance, i.e. the same value in every column. Compares
# each row with its first column instead of computing variances, which is fast on
# sparse matrices. invert = TRUE returns the genes with non-zero variance.
zero_variance_genes <- function(X, invert = FALSE) {
  varies <- Matrix::rowSums(X != X[, 1]) > 0
  rownames(X)[if (invert) varies else !varies]
}


#' Find Replicate Columns
#'
#' Internal helper to identify metadata columns that are invariant within
#' pseudobulk groups.
#'
#' @param meta data.frame of cell metadata.
#' @param group factor defining the pseudobulk groups.
#'
#' @return Character vector of column names.
#' @noRd
#' @keywords internal
find_replicate_columns <- function(meta, group) {
  is_replicate_col <- function(col) {
    # For each group, check if all entries in that cluster-sample group are identical
    all(tapply(col, group, function(x) length(unique(x)) == 1))
  }

  replicate_cols <- names(meta)[sapply(meta, is_replicate_col)]
  replicate_cols
}


#' Create Pseudobulk Metadata
#'
#' Internal helper function to collapse single-cell metadata into pseudobulk-level
#' metadata. It iterates through the metadata columns and identifies those that
#' are consistent (invariant) within each pseudobulk group (e.g., "Age", "Sex",
#' "Condition"), retaining them in the output.
#'
#' @param meta data.frame
#'   The original cell-level metadata.
#' @param group factor
#'   A factor vector defining the pseudobulk groups (e.g. interaction of sample and cluster).
#'   Must be the same length as the number of rows in `meta`.
#'
#' @return data.frame
#'   A data frame with one row per pseudobulk group and columns corresponding
#'   to the invariant metadata fields.
#' @noRd
#' @keywords internal
make_pseudobulk_metadata <- function(meta, group) {
  # identify which columns are consistent within groups
  replicate_cols <- find_replicate_columns(meta, group)
  unique_levels <- levels(group)
  first_indices <- match(unique_levels, group)

  # subset the original metadata using these indices
  out <- meta[first_indices, replicate_cols, drop = FALSE]
  rownames(out) <- unique_levels
  return(out)
}


#' NormalizeCounts
#'
#' Perform per-sample normalization of a count assay stored in a
#' SummarizedExperiment and add the normalized matrix as a new assay.
#'
#' @param se A SummarizedExperiment containing a raw counts assay.
#' @param method Character; one of "CPM", "logCPM", "TMM", "logNorm", "VST",
#'   "rlog".
#'   - "CPM": counts per million.
#'   - "logCPM": log2(CPM + pseudocount).
#'   - "TMM": log2(CPM + pseudocount), with library sizes scaled by edgeR's TMM
#'     normalization factors ([edgeR::calcNormFactors()], requires edgeR),
#'     computed within each `split.by` group. See Details.
#'   - "logNorm": Seurat-style log1p(counts / size_factor * 1e4) where
#'     size_factor = colSums(counts) / median(colSums(counts)).
#'   - "VST", "rlog": variance-stabilizing transform or rlog via DESeq2.
#' @param assay_name Character scalar; name of the assay in `se` to normalize
#'   (default: "counts").
#' @param new_assay_name Character or NULL; name to assign the normalized assay.
#'   If NULL, defaults to the chosen `method`.
#' @param pseudocount Numeric scalar added to CPM before log2 in "logCPM" and
#'   "TMM" (default: 1).
#' @param split.by For "TMM": colData column whose groups are normalized
#'   separately. Default: the `group_col` of [AggregatePseudobulk()] (for
#'   example cell type), if any. Set to FALSE to normalize all pseudobulks
#'   together.
#' @param remove_zero_var Logical; if TRUE (default), genes with the same value
#'   in every pseudobulk are removed (with a message) before normalizing. Such
#'   genes appear after subsetting the pseudobulks, carry no information and
#'   break the DESeq2 transforms.
#' @param ... Additional arguments forwarded to DESeq2::vst or DESeq2::rlog when
#'   `method` is "VST" or "rlog".
#'
#' @return The SummarizedExperiment `se` with a new assay named
#'   `new_assay_name` containing the normalized matrix (and without the
#'   zero-variance genes if `remove_zero_var = TRUE`).
#'
#' @details The function checks that `se` is a SummarizedExperiment and that
#'   `assay_name` exists and is a (possibly sparse) matrix. For "VST" and
#'   "rlog", DESeq2 must be installed; the function converts the assay to a
#'   dense matrix and constructs a DESeqDataSet with design ~ 1 before
#'   applying the transform. Errors are raised for invalid inputs.
#'
#'   CPM and logCPM divide by the total counts of each pseudobulk. When one
#'   set of genes gains many counts in some samples (for example a module that
#'   goes up in disease), the CPM of every other gene goes down in those
#'   samples, although its expression did not change. Module scores that
#'   average expression (module eigengenes, mean expression) then show false
#'   differences. TMM estimates the library size from the genes that do not
#'   change (a trimmed mean of log ratios against a reference sample) and
#'   removes this effect. Because the compositions of different cell types
#'   differ a lot, the factors are computed within each cell type
#'   (`split.by`).
#'
#' @examples
#' # Basic usage (assuming `se` is a SummarizedExperiment with a "counts" assay)
#' # se_norm <- NormalizeCounts(se, method = "logCPM")
#'
#' @seealso DESeq2::vst, DESeq2::rlog, edgeR::calcNormFactors
#'
#' @export
NormalizeCounts <- function(
  se,
  method = c('CPM', 'logCPM', 'TMM', 'logNorm', 'VST', 'rlog'),
  assay_name = 'counts',
  new_assay_name = NULL,
  pseudocount = 1,
  remove_zero_var = TRUE,
  split.by = NULL,
  ...
) {
  method <- match.arg(method)

  # --- Check inputs ---------------------------------------------------------
  if (!inherits(se, 'SummarizedExperiment')) {
    stop("'se' must be a SummarizedExperiment object.")
  }
  if (!assay_name %in% names(assays(se))) {
    stop(paste0("Assay '", assay_name, "' not found in se."))
  }

  X <- assay(se, assay_name)

  if (!is.matrix(X) && !inherits(X, 'Matrix')) {
    stop('The assay must be a matrix or sparse Matrix.')
  }

  # drop genes that are constant across the pseudobulks (e.g. after subsetting)
  if (remove_zero_var && ncol(X) > 1) {
    constant <- zero_variance_genes(X)
    if (length(constant) > 0) {
      message('Removing ', length(constant), ' genes with zero variance across the pseudobulks.')
      se <- se[setdiff(rownames(se), constant), ]
      X <- assay(se, assay_name)
    }
  }

  # default name for normalized assay
  if (is.null(new_assay_name)) {
    new_assay_name <- method
  }

  # --- Normalization methods -----------------------------------------------

  ## CPM ---------------------------------------------------------------------
  if (method == 'CPM') {
    lib.size <- colSums(X)
    norm <- t(t(X) / lib.size) * 1e6
  }

  ## log CPM -----------------------------------------------------------------
  if (method == 'logCPM') {
    lib.size <- colSums(X)
    cpm <- t(t(X) / lib.size) * 1e6
    norm <- log2(cpm + pseudocount)
  }

  ## TMM log CPM (edgeR), within each split.by group ----------------------
  if (method == 'TMM') {
    check_suggests('edgeR', feature = 'NormalizeCounts(method = "TMM")')
    if (is.null(split.by)) {
      split.by <- S4Vectors::metadata(se)$pseudobulk$group_col
    } else if (isFALSE(split.by)) {
      split.by <- NULL
    }
    cd <- SummarizedExperiment::colData(se)
    if (!is.null(split.by) && !(split.by %in% colnames(cd))) {
      stop("split.by column '", split.by, "' not found in colData(se).")
    }
    groups <- if (is.null(split.by)) {
      list(seq_len(ncol(X)))
    } else {
      split(seq_len(ncol(X)), as.character(cd[[split.by]]))
    }
    lib.size <- colSums(X)
    for (idx in groups) {
      if (length(idx) > 1) {
        nf <- edgeR::calcNormFactors(as.matrix(X[, idx, drop = FALSE]), method = 'TMM')
        lib.size[idx] <- lib.size[idx] * nf
      }
    }
    norm <- log2(t(t(X) / lib.size) * 1e6 + pseudocount)
    norm <- as.matrix(norm)
  }

  ## Log-normalization (like Seurat: log1p(counts / size factor * 1e4)) ------
  if (method == 'logNorm') {
    size.factor <- colSums(X) / median(colSums(X))
    scaled <- t(t(X) / size.factor) * 1e4
    norm <- log1p(scaled)
  }

  ## VST using DESeq2 --------------------------------------------------------
  if (method %in% c('VST', 'rlog')) {
    check_suggests('DESeq2', feature = 'NormalizeCounts(method = "VST" or "rlog")')

    # Extract the raw counts and convert to a dense matrix
    mat_dense <- as.matrix(SummarizedExperiment::assay(se, assay_name))

    # Rebuild a SE object with dense assay for DESeq2
    se_dense <- SummarizedExperiment::SummarizedExperiment(
      assays  = list(counts = mat_dense),
      colData = SummarizedExperiment::colData(se)
    )

    # Construct DESeqDataSet
    dds <- DESeq2::DESeqDataSet(se_dense, design = ~1)

    # Run DESeq2 normalization transform
    if (method == 'VST') {
      norm <- SummarizedExperiment::assay(DESeq2::vst(dds, ...))
    } else { # rlog
      norm <- SummarizedExperiment::assay(DESeq2::rlog(dds, ...))
    }
  }

  # --- Add normalized assay and return --------------------------------------
  assay(se, new_assay_name) <- norm
  return(se)
}


#' ConstructPseudobulk (deprecated)
#'
#' This function is deprecated. Use [AggregatePseudobulk()] to build pseudobulk samples,
#' [NormalizeCounts()] to normalize them, and [SetDatExpr()] (with `mat = se`) to use them
#' for network analysis. See the pseudobulk vignette for the full workflow.
#'
#' Constructs a pseudobulk gene expression matrix summarizing the expression of each gene
#' in each biological replicate and group (for example cell type), restricted to the genes
#' selected for the hdWGCNA experiment.
#'
#' @return A matrix with one row per pseudobulk sample (named `group:replicate`) and one
#'   column per hdWGCNA gene.
#'
#' @param seurat_obj A Seurat object
#' @param group.by column in seurat_obj@meta.data containing grouping info, ie clusters or celltypes
#' @param replicate_col column in seurat_obj@meta.data denoting each replicate / sample
#' @param label_col Ignored; kept for backwards compatibility.
#' @param assay Assay in seurat_obj to aggregate.
#' @param slot Deprecated, use `layer`.
#' @param layer Layer to extract data for aggregation. Default = 'counts'.
#' @param min_reps The minimum number of different biological replicates allowed. Error will be thrown if the number of reps is too low.
#' @param wgcna_name The name of the hdWGCNA experiment in the seurat_obj@misc slot
#' @details
#' Pseudobulk samples with fewer than 3 cells are dropped. Genes with the same pseudobulk
#' expression in every sample are dropped by [AggregatePseudobulk()], so the output can
#' contain fewer genes than the hdWGCNA experiment.
#'
#' We recommend at least 20 replicates for pseudobulk network analysis; with fewer
#' replicates, correlations are noisy and results may not be reproducible.
#'
#' @seealso [AggregatePseudobulk()], [NormalizeCounts()], [SetDatExpr()]
#' @keywords internal
#' @export
ConstructPseudobulk <- function(
  seurat_obj,
  group.by,
  replicate_col,
  label_col = NULL,
  assay = 'RNA',
  slot = NULL,
  layer = 'counts',
  min_reps = 20,
  wgcna_name = NULL
) {
  .Deprecated(
    msg = paste0(
      'ConstructPseudobulk() is deprecated. Use AggregatePseudobulk() to build pseudobulk ',
      'samples, NormalizeCounts() to normalize them, and SetDatExpr(mat = se) to use them ',
      'for network analysis.'
    )
  )

  # `slot` is deprecated (defunct in SeuratObject 5); use `layer`
  if (!is.null(slot)) {
    warning('The slot argument is deprecated, please use layer instead.', call. = FALSE)
    layer <- slot
  }

  # get data from active assay if wgcna_name is not given
  if (is.null(wgcna_name)) {
    wgcna_name <- seurat_obj@misc$active_wgcna
  }
  CheckWGCNAName(seurat_obj, wgcna_name)

  # check that selected assay is in the seurat object
  if (!(assay %in% Assays(seurat_obj))) {
    stop(paste0('Invalid choice of assay: ', assay, ' not found in Assays(seurat_obj).'))
  }

  # check that layer is valid
  if (!(layer %in% c('counts', 'data', 'scale.data'))) {
    stop('Invalid choice of layer. Valid choices are counts, data, or scale.data.')
  }

  # check that group.by and replicate_col are valid
  for (col in c(group.by, replicate_col)) {
    if (!(col %in% names(seurat_obj@meta.data))) {
      stop(paste0(col, ' not found in seurat_obj@meta.data.'))
    }
    if (!(is.character(seurat_obj@meta.data[[col]]) || is.factor(seurat_obj@meta.data[[col]]))) {
      stop(paste0(col, ' must be a character or a factor column in seurat_obj@meta.data.'))
    }
  }

  # check how many replicates we have:
  n_reps <- length(unique(seurat_obj@meta.data[[replicate_col]]))
  if (n_reps < min_reps) {
    stop(paste0('The number of biological replicates (', n_reps, ') is smaller than min_reps (', min_reps, ')'))
  }
  if (n_reps < 20) {
    warning(paste0('We strongly recommend at least 20 replicates for pseudobulk hdWGCNA, and there are only ', n_reps, ' replicates detected. Results may not be reproducible or informative with low numbers of replicates so proceed at your own risk.'))
  }

  # aggregate into one gene x replicate matrix per group
  X <- SeuratObject::LayerData(seurat_obj, assay = assay, layer = layer)
  pb_list <- pseudobulk_by_group(
    X,
    meta = seurat_obj@meta.data,
    replicate_col = replicate_col,
    group_col = group.by,
    min_cells = 3
  )

  # merge into one matrix with group:replicate sample names
  datExpr <- do.call(cbind, lapply(names(pb_list), function(x) {
    cur <- pb_list[[x]]
    colnames(cur) <- paste0(x, ':', colnames(cur))
    cur
  }))

  # keep the hdWGCNA genes
  genes_use <- GetWGCNAGenes(seurat_obj, wgcna_name)
  missing_genes <- setdiff(genes_use, rownames(datExpr))
  if (length(missing_genes) > 0) {
    warning(paste0(
      length(missing_genes), ' hdWGCNA genes have the same pseudobulk expression in every ',
      'sample and were removed.'
    ))
  }
  genes_use <- intersect(genes_use, rownames(datExpr))

  # samples x genes
  t(datExpr[genes_use, , drop = FALSE])
}


# Pseudobulk counts per group: a list with one gene x replicate matrix per level of
# group_col (replicates with fewer than min_cells cells are dropped). Built on
# AggregatePseudobulk(); replaces to_pseudobulk(), which was adapted from Libra.
pseudobulk_by_group <- function(X, meta, replicate_col, group_col, min_cells = 3) {
  se <- suppressMessages(AggregatePseudobulk(
    X,
    meta,
    replicate_col = replicate_col,
    group_col = group_col,
    min_cells = min_cells
  ))
  pb <- SummarizedExperiment::assay(se)
  pb_meta <- methods::as(SummarizedExperiment::colData(se), 'data.frame')
  groups <- as.character(pb_meta[[group_col]])
  lapply(split(seq_len(ncol(pb)), groups), function(ix) {
    m <- as.matrix(pb[, ix, drop = FALSE])
    colnames(m) <- as.character(pb_meta[[replicate_col]][ix])
    m
  })
}
