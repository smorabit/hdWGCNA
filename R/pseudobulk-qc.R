#' PseudobulkPCA
#'
#' Principal component analysis of pseudobulk samples, for quality control:
#' checking which covariates drive the main axes of variation
#' ([PCRegression()]) and spotting outlier samples ([PlotPseudobulkPCA()],
#' [FindPseudobulkOutliers()]).
#'
#' @param se A SummarizedExperiment of pseudobulk expression from
#'   [AggregatePseudobulk()] and [NormalizeCounts()].
#' @param assay_name Normalized expression assay to use, for example
#'   `'logCPM'` or `'VST'`.
#' @param features Genes to use, for example the genes of the co-expression
#'   network (`GetWGCNAGenes(seurat_obj)`) when the network is built on these
#'   pseudobulks. Default NULL uses the `n_features` most variable genes.
#' @param n_features Number of most variable genes to use when `features` is
#'   NULL. Default = 2000; `Inf` uses all genes (see Details).
#' @param n_components Number of principal components to keep. Default = 10
#'   (or fewer if there are fewer samples).
#' @param scale,center Whether to scale and center the genes before the PCA.
#'   Default TRUE for both.
#' @param reduction_name Name under which the PCA is stored in
#'   `metadata(se)`. Default `'PCA'`.
#'
#' @return `se` with `metadata(se)[[reduction_name]]`, a list with
#'   `embedding` (samples x components), `loadings` (genes x components),
#'   `variance` (proportion of variance explained by each kept component),
#'   `features` and `assay_name`.
#'
#' @details By default the PCA uses the most variable genes, as is usual for
#' sample-level PCA (for example DESeq2's `plotPCA()` and limma's `plotMDS()`
#' use the top 500). With `scale = TRUE` every gene gets the same weight, so
#' using all genes lets the many lowly expressed, mostly noisy genes dilute the
#' main axes of variation. To check the data the network will be built on,
#' pass the network genes as `features`.
#'
#' @seealso [PlotPseudobulkPCA()], [PCRegression()], [FindPseudobulkOutliers()]
#' @export
PseudobulkPCA <- function(
  se,
  assay_name,
  features = NULL,
  n_features = 2000,
  n_components = 10,
  scale = TRUE,
  center = TRUE,
  reduction_name = 'PCA'
) {
  X <- pseudobulk_assay(se, assay_name)
  if (is.null(features)) {
    features <- top_variable_genes(X, n_features)
  } else {
    check_features(features, rownames(X))
  }
  X <- X[features, , drop = FALSE]
  if (scale) {
    X <- X[zero_variance_genes(X, invert = TRUE), , drop = FALSE]
  }
  n_components <- min(n_components, ncol(X) - 1, nrow(X))
  if (n_components < 1) {
    stop('At least 2 pseudobulks and 1 variable gene are needed for a PCA.')
  }

  pca <- stats::prcomp(t(X), rank. = n_components, scale. = scale, center = center)
  variance <- pca$sdev^2 / sum(pca$sdev^2)

  S4Vectors::metadata(se)[[reduction_name]] <- list(
    embedding = pca$x[, seq_len(n_components), drop = FALSE],
    loadings = pca$rotation[, seq_len(n_components), drop = FALSE],
    variance = stats::setNames(variance[seq_len(n_components)], colnames(pca$x)[seq_len(n_components)]),
    features = rownames(X),
    assay_name = assay_name
  )
  se
}


#' PlotPseudobulkPCA
#'
#' Scatter plot of two principal components of [PseudobulkPCA()], colored by a
#' metadata column (categorical or numeric) or by the expression of a gene.
#'
#' @param se A SummarizedExperiment with a PCA from [PseudobulkPCA()].
#' @param color.by Column of `colData(se)`, or a gene name (its expression in
#'   `assay_name` is used).
#' @param components The two components to plot. Default `c(1, 2)`.
#' @param reduction_name Name of the PCA in `metadata(se)`. Default `'PCA'`.
#' @param assay_name Assay used when `color.by` is a gene. Default: the assay
#'   the PCA was computed on.
#' @param label Optional logical or character column of `colData(se)`: logical
#'   columns (for example `outlier` from [FindPseudobulkOutliers()]) label the
#'   TRUE pseudobulks with their names, character columns label every point.
#' @param point_size Point size. Default = 2.
#' @param high_color,low_color Colors of the gradient for numeric values.
#'
#' @return A ggplot object.
#' @export
PlotPseudobulkPCA <- function(
  se,
  color.by,
  components = c(1, 2),
  reduction_name = 'PCA',
  assay_name = NULL,
  label = NULL,
  point_size = 2,
  high_color = 'darkorchid4',
  low_color = 'whitesmoke'
) {
  pca <- get_pseudobulk_pca(se, reduction_name)
  if (length(components) != 2 || max(components) > ncol(pca$embedding)) {
    stop('components must be two of the ', ncol(pca$embedding), ' computed components.')
  }
  pcs <- colnames(pca$embedding)[components]
  plot_df <- as.data.frame(pca$embedding[, pcs])
  cd <- as.data.frame(SummarizedExperiment::colData(se))

  if (color.by %in% colnames(cd)) {
    plot_df$value <- cd[rownames(plot_df), color.by]
  } else if (color.by %in% rownames(se)) {
    assay_name <- assay_name %||% pca$assay_name
    plot_df$value <- as.numeric(SummarizedExperiment::assay(se, assay_name)[color.by, rownames(plot_df)])
  } else {
    stop("color.by '", color.by, "' is neither a colData column nor a gene.")
  }
  numeric_color <- is.numeric(plot_df$value)
  if (numeric_color) {
    plot_df <- plot_df[order(plot_df$value), , drop = FALSE]
  }

  axis_label <- function(pc) sprintf('%s (%.1f%%)', pc, 100 * pca$variance[[pc]])
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data[[pcs[1]]], y = .data[[pcs[2]]])) +
    ggplot2::geom_point(ggplot2::aes(color = .data$value), size = point_size) +
    ggplot2::labs(x = axis_label(pcs[1]), y = axis_label(pcs[2]), color = color.by) +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(linewidth = 1, color = 'black', fill = NA),
      panel.grid.major = ggplot2::element_line(linewidth = 0.25, color = 'lightgrey'),
      plot.title = ggplot2::element_text(hjust = 0.5)
    )
  if (numeric_color) {
    p <- p + ggplot2::scale_color_gradient(low = low_color, high = high_color)
  }

  if (!is.null(label)) {
    if (!(label %in% colnames(cd))) {
      stop("label column '", label, "' not found in colData(se).")
    }
    lab <- cd[rownames(plot_df), label]
    plot_df$label <- if (is.logical(lab)) ifelse(!is.na(lab) & lab, rownames(plot_df), '') else as.character(lab)
    p <- p + ggrepel::geom_text_repel(
      data = plot_df, ggplot2::aes(label = .data$label), size = 3, min.segment.length = 0, max.overlaps = Inf
    )
  }
  p
}


#' PCRegression
#'
#' Measures how much of each principal component of [PseudobulkPCA()] is
#' explained by each sample covariate (for example condition, batch, sex,
#' nUMI or nCells), by regressing each component on each covariate separately.
#' Technical covariates (nUMI, nCells) that explain the top components point to
#' technical variation that may also affect module scores.
#'
#' @param se A SummarizedExperiment with a PCA from [PseudobulkPCA()].
#' @param covariates Columns of `colData(se)` to test. Default NULL uses every
#'   column that varies across pseudobulks, excluding categorical columns with
#'   a different value for every pseudobulk (identifiers).
#' @param reduction_name Name of the PCA in `metadata(se)`. Default `'PCA'`.
#'
#' @return A data frame with one row per component and covariate: `component`,
#'   `covariate`, `R2`, `adj_R2`, `p_val` (F-test of the regression) and
#'   `p_val_adj` (Benjamini-Hochberg over all tests).
#'
#' @seealso [PlotPCRegression()]
#' @export
PCRegression <- function(se, covariates = NULL, reduction_name = 'PCA') {
  pca <- get_pseudobulk_pca(se, reduction_name)
  cd <- as.data.frame(SummarizedExperiment::colData(se))[rownames(pca$embedding), , drop = FALSE]

  if (is.null(covariates)) {
    covariates <- names(Filter(function(x) {
      x <- x[!is.na(x)]
      n <- length(unique(x))
      n > 1 && (is.numeric(x) || n < length(x))
    }, cd))
  }
  missing <- setdiff(covariates, colnames(cd))
  if (length(missing) > 0) {
    stop('Covariate(s) not found in colData(se): ', paste(missing, collapse = ', '))
  }

  results <- do.call(rbind, lapply(covariates, function(cv) {
    x <- cd[[cv]]
    if (!is.numeric(x)) {
      x <- factor(x)
    }
    ok <- !is.na(x)
    if (length(unique(x[ok])) < 2) {
      message("Skipping covariate '", cv, "': fewer than two distinct values.")
      return(NULL)
    }
    do.call(rbind, lapply(seq_len(ncol(pca$embedding)), function(i) {
      fit <- summary(stats::lm(pca$embedding[ok, i] ~ x[ok]))
      f <- fit$fstatistic
      data.frame(
        component = colnames(pca$embedding)[i],
        covariate = cv,
        R2 = fit$r.squared,
        adj_R2 = fit$adj.r.squared,
        p_val = if (is.null(f)) NA_real_ else unname(stats::pf(f[1], f[2], f[3], lower.tail = FALSE))
      )
    }))
  }))
  if (is.null(results)) {
    stop('No covariate could be tested.')
  }
  results$p_val_adj <- stats::p.adjust(results$p_val, method = 'BH')
  results$component <- factor(results$component, levels = colnames(pca$embedding))
  rownames(results) <- NULL
  results
}


#' PlotPCRegression
#'
#' Heatmap of [PCRegression()] results: the variance of each principal
#' component explained by each covariate, with stars for significance.
#'
#' @param pcr A data frame from [PCRegression()].
#' @param high_color Color for the highest R2. Default `'navy'`.
#'
#' @return A ggplot object.
#' @export
PlotPCRegression <- function(pcr, high_color = 'navy') {
  needed <- c('component', 'covariate', 'R2', 'p_val_adj')
  if (!all(needed %in% colnames(pcr))) {
    stop('pcr must be the output of PCRegression().')
  }
  pcr$stars <- as.character(gtools::stars.pval(pcr$p_val_adj))
  pcr$stars[is.na(pcr$stars) | pcr$stars == '.'] <- ''
  pcr$covariate <- factor(pcr$covariate, levels = rev(unique(pcr$covariate)))
  pcr$text_color <- ifelse(pcr$R2 > 0.6, 'white', 'black')

  ggplot2::ggplot(pcr, ggplot2::aes(x = .data$component, y = .data$covariate, fill = .data$R2)) +
    ggplot2::geom_tile(color = 'white') +
    ggplot2::geom_text(ggplot2::aes(label = .data$stars, color = .data$text_color), vjust = 0.75) +
    ggplot2::scale_color_identity() +
    ggplot2::scale_fill_gradient(low = 'white', high = high_color, limits = c(0, 1)) +
    ggplot2::coord_equal() +
    ggplot2::labs(x = NULL, y = NULL, fill = expression(R^2)) +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.background = ggplot2::element_blank()
    )
}


#' FindPseudobulkOutliers
#'
#' Flags pseudobulk samples that look unusual compared with the other samples
#' of the same group (for example the same cell type), so they can be inspected
#' and, if justified, removed before network analysis or testing. Nothing is
#' removed automatically.
#'
#' @param se A SummarizedExperiment of pseudobulk expression from
#'   [AggregatePseudobulk()] and [NormalizeCounts()].
#' @param assay_name Normalized expression assay to use, for example
#'   `'logCPM'` or `'VST'`.
#' @param split.by Column of `colData(se)` defining the groups within which
#'   samples are compared. If NULL (default) and the pseudobulks were built per
#'   replicate x group by [AggregatePseudobulk()], that group is used. Set to
#'   FALSE to compare all pseudobulks together.
#' @param methods Which checks to run, any of:
#'   - `'connectivity'` (default): standardized sample connectivity, the
#'     sample outlier measure used in WGCNA (Oldham et al. 2012). Samples are
#'     connected by the adjacency `((1 + cor) / 2)^2` of their expression; a
#'     sample whose total connectivity is far below the others
#'     (`Z.k < -connectivity_z`) has a profile unlike the rest of its group.
#'   - `'qc'` (default): robust z-scores of log10 nUMI, nFeatures and nCells;
#'     flags samples more than `qc_z` MADs below the median of their group
#'     (low depth or few cells).
#'   - `'pca'`: robust z-score of each sample on each of the first `n_pcs`
#'     principal components of its group; flags samples with `|z| > pca_z` on
#'     any component. Not run by default: in simulations it flagged many more
#'     clean samples than the connectivity check without finding more
#'     outliers.
#' @param features Genes used by the connectivity and PCA checks, for example
#'   the network genes (`GetWGCNAGenes(seurat_obj)`) when the network is built
#'   on these pseudobulks. Default NULL uses the `n_features` most variable
#'   genes within each group.
#' @param n_features Number of most variable genes (within each group) used when
#'   `features` is NULL. Default = 2000; `Inf` uses all genes.
#' @param n_pcs Number of components for the PCA check. Default = 3.
#' @param connectivity_z,qc_z,pca_z Thresholds for the three checks. Defaults
#'   4, 5 and 5 (see Details).
#' @param min_samples Groups with fewer samples are not checked (NA). Default 5.
#'
#' @return `se` with new colData columns: `Z.k` (standardized connectivity),
#'   `pca_robust_z` (largest absolute robust z on the PCs), `qc_robust_z`
#'   (lowest robust z of the QC metrics), the flags `outlier_connectivity`,
#'   `outlier_pca` and `outlier_qc`, and `outlier` (flagged by any check).
#'
#' @details All scores are robust z-scores, `(x - median) / mad`, so a single
#' extreme sample cannot hide itself by inflating the spread. (Oldham et al.
#' standardize the connectivity with the mean and SD instead; with n samples
#' that score cannot go below `-(n - 1) / sqrt(n)`, so with 8 samples it can
#' never reach -2.5.)
#'
#' The default thresholds come from simulations with 8 samples per group
#' (`data-raw/calibrate_pseudobulk_outliers.R` in the package source): they
#' flagged about 1.7% of clean pseudobulks, and detected every sample with 5%
#' of its genes scrambled or with 40% of the typical sequencing depth. Lower
#' thresholds find milder problems at the cost of more false flags.
#'
#' On real data the checks catch less. On SEA-AD (723 donor x cell type
#' pseudobulks) the defaults flagged 0.5-1.2% of pseudobulks, but found only
#' half of those with 20% of their genes scrambled, a fifth with 5%, and few
#' with their counts cut to 15%: real pseudobulk depth varies over 1,000-fold,
#' so a thinned sample looks like a naturally small one. The checks find
#' grossly abnormal profiles, not low depth. To remove shallow pseudobulks set
#' an absolute floor with `min_umis` in [AggregatePseudobulk()]. With few
#' samples per group all checks are imprecise; treat flags as a prompt to look
#' at the sample (for example with [PlotPseudobulkPCA()] and
#' `label = 'outlier'`), not as a verdict.
#'
#' @references Oldham MC, Langfelder P, Horvath S (2012). Network methods for
#'   describing sample relationships in genomic datasets: application to
#'   Huntington's disease. BMC Systems Biology 6:63.
#'
#' @seealso [PseudobulkPCA()], [PlotPseudobulkPCA()]
#' @export
FindPseudobulkOutliers <- function(
  se,
  assay_name,
  split.by = NULL,
  methods = c('connectivity', 'qc'),
  features = NULL,
  n_features = 2000,
  n_pcs = 3,
  connectivity_z = 4,
  qc_z = 5,
  pca_z = 5,
  min_samples = 5
) {
  methods <- match.arg(methods, c('connectivity', 'qc', 'pca'), several.ok = TRUE)
  X <- pseudobulk_assay(se, assay_name)
  cd <- SummarizedExperiment::colData(se)
  if (!is.null(features)) {
    check_features(features, rownames(X))
    X <- X[features, , drop = FALSE]
  }

  if (is.null(split.by)) {
    split.by <- S4Vectors::metadata(se)$pseudobulk$group_col
  } else if (isFALSE(split.by)) {
    split.by <- NULL
  }
  if (!is.null(split.by) && !(split.by %in% colnames(cd))) {
    stop("split.by column '", split.by, "' not found in colData(se).")
  }
  groups <- if (is.null(split.by)) list(all = colnames(se)) else split(colnames(se), as.character(cd[[split.by]]))

  out <- data.frame(
    Z.k = rep(NA_real_, ncol(se)), pca_robust_z = NA_real_, qc_robust_z = NA_real_,
    row.names = colnames(se)
  )
  qc_cols <- intersect(c('nUMI', 'nFeatures', 'nCells'), colnames(cd))
  if ('qc' %in% methods && length(qc_cols) == 0) {
    warning("No nUMI / nFeatures / nCells columns found; skipping the 'qc' check.", call. = FALSE)
  }

  skipped <- character(0)
  for (cur_group in names(groups)) {
    cols <- groups[[cur_group]]
    if (length(cols) < min_samples) {
      skipped <- c(skipped, cur_group)
      next
    }
    cur_X <- X[, cols, drop = FALSE]
    cur_X <- cur_X[top_variable_genes(cur_X, if (is.null(features)) n_features else Inf), , drop = FALSE]

    if ('connectivity' %in% methods) {
      A <- ((1 + stats::cor(cur_X)) / 2)^2
      k <- colSums(A) - 1
      out[cols, 'Z.k'] <- robust_z(k)
    }
    if ('pca' %in% methods) {
      n <- min(n_pcs, length(cols) - 1)
      emb <- stats::prcomp(t(cur_X), rank. = n, scale. = TRUE)$x[, seq_len(n), drop = FALSE]
      z <- apply(emb, 2, robust_z)
      out[cols, 'pca_robust_z'] <- apply(abs(z), 1, max, na.rm = TRUE)
    }
    if ('qc' %in% methods && length(qc_cols) > 0) {
      qc <- vapply(qc_cols, function(qc_col) robust_z(log10(as.numeric(cd[cols, qc_col]) + 1)), numeric(length(cols)))
      qc <- matrix(qc, nrow = length(cols))
      out[cols, 'qc_robust_z'] <- apply(qc, 1, min, na.rm = TRUE)
    }
  }
  if (length(skipped) > 0) {
    message(
      'Not checked (fewer than ', min_samples, ' pseudobulks): ', paste(skipped, collapse = ', ')
    )
  }

  out$outlier_connectivity <- !is.na(out$Z.k) & out$Z.k < -connectivity_z
  out$outlier_pca <- !is.na(out$pca_robust_z) & out$pca_robust_z > pca_z
  out$outlier_qc <- !is.na(out$qc_robust_z) & out$qc_robust_z < -qc_z
  out$outlier <- out$outlier_connectivity | out$outlier_pca | out$outlier_qc

  for (col in colnames(out)) {
    SummarizedExperiment::colData(se)[[col]] <- out[colnames(se), col]
  }
  n_out <- sum(out$outlier)
  message(
    n_out, ' of ', ncol(se), ' pseudobulks flagged as possible outliers',
    if (n_out > 0) paste0(': ', paste(utils::head(rownames(out)[out$outlier], 10), collapse = ', ')) else '',
    if (n_out > 10) ', ...' else ''
  )
  se
}


# ---- helpers ----

# Checked dense expression matrix of a pseudobulk SummarizedExperiment.
pseudobulk_assay <- function(se, assay_name) {
  if (!inherits(se, 'SummarizedExperiment')) {
    stop('se must be a SummarizedExperiment of pseudobulk expression.')
  }
  if (!(assay_name %in% SummarizedExperiment::assayNames(se))) {
    stop(
      "Assay '", assay_name, "' not found. Assays: ",
      paste(SummarizedExperiment::assayNames(se), collapse = ', ')
    )
  }
  X <- as.matrix(SummarizedExperiment::assay(se, assay_name))
  if (any(!is.finite(X))) {
    stop('The expression assay contains NA or infinite values.')
  }
  X
}

check_features <- function(features, genes) {
  missing <- setdiff(features, genes)
  if (length(missing) > 0) {
    stop(
      length(missing), ' features not found in the assay, e.g. ',
      paste(utils::head(missing, 5), collapse = ', ')
    )
  }
}

# The n most variable genes (rows) of a matrix (all genes with non-zero variance if n = Inf).
top_variable_genes <- function(X, n) {
  v <- apply(X, 1, stats::var)
  v <- v[v > 0]
  names(sort(v, decreasing = TRUE))[seq_len(min(n, length(v)))]
}

get_pseudobulk_pca <- function(se, reduction_name) {
  pca <- S4Vectors::metadata(se)[[reduction_name]]
  if (is.null(pca$embedding)) {
    stop("No PCA named '", reduction_name, "' in metadata(se). Run PseudobulkPCA() first.")
  }
  pca
}

# (x - median) / MAD; 0 when the MAD is 0.
robust_z <- function(x) {
  s <- stats::mad(x, na.rm = TRUE)
  if (is.na(s) || s == 0) {
    return(rep(0, length(x)))
  }
  (x - stats::median(x, na.rm = TRUE)) / s
}
