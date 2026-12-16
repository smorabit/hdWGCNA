#' PseudobulkConnectivity
#'
#' Computes module connectivity (kME) at the pseudobulk level: the correlation
#' of each gene's expression with each module's score across pseudobulk
#' samples, within each group (for example cell type).
#'
#' @param x A MultiAssayExperiment from [PseudobulkModuleScores()], or a
#'   SummarizedExperiment of normalized pseudobulk expression (from
#'   [NormalizeCounts()]).
#' @param modules A data frame with one row per gene, with columns `gene_name`
#'   and `module`, for example from [GetModules()]. kMEs are computed for all
#'   its genes (grey genes included) against all its modules (grey excluded).
#' @param assay_name The normalized expression assay to use (for example
#'   `'logCPM'` or `'VST'`); use the one the scores were computed from.
#' @param score The module score to correlate with. `'eigengene'` (default)
#'   computes the module eigengenes from `assay_name` within each group, as in
#'   WGCNA. Otherwise the name of a score assay already stored in the score
#'   experiment by [PseudobulkModuleScores()] (for example `'ulm'`).
#' @param split.by Column of the pseudobulk metadata to compute kMEs within,
#'   for example cell type. If NULL (default) and the pseudobulks were built per
#'   replicate x group by [AggregatePseudobulk()], kMEs are computed within each
#'   group. Set to FALSE to use all pseudobulks together (kMEs then reflect
#'   differences between groups, for example cell-type composition).
#' @param cor_method Correlation: `'bicor'` (default, biweight midcorrelation,
#'   robust to single outlying samples), `'pearson'` or `'spearman'`.
#' @param min_samples Groups with fewer pseudobulks than this give a warning
#'   (kME estimates from few samples are noisy). Default 30: on SEA-AD,
#'   kMEs from 30 donors correlated about 0.85 with kMEs from all 84 donors
#'   (10 donors 0.55, 20 donors 0.75). Groups with fewer than 4 pseudobulks
#'   are skipped.
#' @param experiment Name of the score experiment, for `score` other than
#'   `'eigengene'`. Default `'modules'`.
#' @param rna_experiment Name of the expression experiment in a
#'   MultiAssayExperiment. Default `'RNA'`.
#'
#' @return `x`, with the result stored in `metadata(x)$kME`; get it with
#'   [GetPseudobulkConnectivity()]. The result is a data frame with one row per
#'   gene and group: `gene_name`, `module` (the gene's module), `group` (the
#'   `split.by` level, `'all'`, or `'combined'`), `n_samples`, `kME` and
#'   `kME_p` (the correlation with the gene's own module and its p-value; NA
#'   for grey genes), and `kME_<module>` for every module.
#'
#'   With several groups, rows with `group = 'combined'` summarize them: the
#'   correlations are averaged on Fisher's z scale weighted by `n_samples - 3`,
#'   and `kME_p` combines the groups' evidence (Stouffer's method with the same
#'   weights). These rows can be passed to [PseudobulkModuleScores()] as
#'   `modules`, with `weight_col = 'kME'`.
#'
#' @details
#' p-values are from [WGCNA::corPvalueStudent()] with `n_samples` (for bicor
#' and spearman this is an approximation, as in WGCNA).
#'
#' As with single-cell kMEs, a gene's correlation with the eigengene of its own
#' module is inflated when the module is small, because the gene contributes to
#' the eigengene.
#'
#' @seealso [ModuleConnectivity()] for single-cell kMEs,
#'   [GetPseudobulkConnectivity()]
#'
#' @export
PseudobulkConnectivity <- function(
  x,
  modules,
  assay_name,
  score = 'eigengene',
  split.by = NULL,
  cor_method = c('bicor', 'pearson', 'spearman'),
  min_samples = 30,
  experiment = 'modules',
  rna_experiment = 'RNA'
) {
  cor_method <- match.arg(cor_method)

  # ---- expression, metadata and (optionally) stored scores ----
  if (inherits(x, 'MultiAssayExperiment')) {
    if (!(rna_experiment %in% names(x))) {
      stop(
        "Experiment '", rna_experiment, "' not found. Experiments: ",
        paste(names(x), collapse = ', ')
      )
    }
    se <- x[[rna_experiment]]
    meta <- as.data.frame(MultiAssayExperiment::colData(x))[colnames(se), , drop = FALSE]
  } else if (inherits(x, 'SummarizedExperiment')) {
    se <- x
    meta <- as.data.frame(SummarizedExperiment::colData(se))
  } else {
    stop(
      'x must be a MultiAssayExperiment from PseudobulkModuleScores() or a SummarizedExperiment.'
    )
  }
  if (missing(assay_name) || !(assay_name %in% SummarizedExperiment::assayNames(se))) {
    stop(
      'assay_name must be one of the expression assays: ',
      paste(SummarizedExperiment::assayNames(se), collapse = ', ')
    )
  }
  X <- as.matrix(SummarizedExperiment::assay(se, assay_name))

  stored <- NULL
  if (score != 'eigengene') {
    if (!inherits(x, 'MultiAssayExperiment') || !(experiment %in% names(x))) {
      stop(
        "score = '", score, "' needs the MultiAssayExperiment from PseudobulkModuleScores() ",
        "with the score experiment '", experiment, "'."
      )
    }
    score_se <- x[[experiment]]
    if (!(score %in% SummarizedExperiment::assayNames(score_se))) {
      stop(
        "Score assay '", score, "' not found. Assays: ",
        paste(SummarizedExperiment::assayNames(score_se), collapse = ', '), ", or 'eigengene'."
      )
    }
    stored <- as.matrix(SummarizedExperiment::assay(score_se, score))
  }

  # ---- genes and modules ----
  if (!is.data.frame(modules) || !all(c('gene_name', 'module') %in% colnames(modules))) {
    stop("modules must be a data frame with columns 'gene_name' and 'module'.")
  }
  gene_module <- data.frame(
    gene_name = as.character(modules$gene_name), module = as.character(modules$module)
  )
  gene_module <- gene_module[!duplicated(gene_module$gene_name), , drop = FALSE]
  gene_module <- gene_module[gene_module$gene_name %in% rownames(X), , drop = FALSE]
  if (nrow(gene_module) == 0) {
    stop('None of the module genes are in the expression assay.')
  }
  mods <- setdiff(unique(gene_module$module), 'grey')
  if (!is.null(stored)) {
    missing_mods <- setdiff(mods, rownames(stored))
    if (length(missing_mods) > 0) {
      stop('Modules without stored scores: ', paste(missing_mods, collapse = ', '))
    }
  }
  if (length(mods) == 0) {
    stop('No modules other than grey.')
  }
  mod_table <- gene_module[gene_module$module %in% mods, , drop = FALSE]

  # ---- groups ----
  if (is.null(split.by)) {
    split.by <- S4Vectors::metadata(se)$pseudobulk$group_col
    if (!is.null(split.by)) {
      message(
        'Computing kMEs within each ', split.by, ' (the pseudobulk grouping). ',
        'Set split.by = FALSE to use all pseudobulks together.'
      )
    }
  } else if (isFALSE(split.by)) {
    split.by <- NULL
  }
  if (!is.null(split.by) && !(split.by %in% colnames(meta))) {
    stop("split.by column '", split.by, "' not found in the pseudobulk metadata.")
  }
  groups <- if (is.null(split.by)) {
    list(all = colnames(X))
  } else {
    split(colnames(X), as.character(meta[[split.by]]))
  }

  # ---- kME per group ----
  results <- list()
  for (g in names(groups)) {
    cols <- groups[[g]]
    if (length(cols) < 4) {
      warning(
        'Skipping ', g, ': ', length(cols), ' pseudobulks (at least 4 needed).', call. = FALSE
      )
      next
    }
    if (length(cols) < min_samples) {
      warning(
        g, ': kMEs from ', length(cols), ' pseudobulks (min_samples = ', min_samples,
        ') are noisy.', call. = FALSE
      )
    }
    S <- if (is.null(stored)) {
      pseudobulk_eigengenes(X[, cols, drop = FALSE], mod_table, NULL, NULL)
    } else {
      stored[mods, cols, drop = FALSE]
    }
    results[[g]] <- pseudobulk_kme_table(
      X[gene_module$gene_name, cols, drop = FALSE], S[mods, , drop = FALSE],
      gene_module, cor_method, g
    )
  }
  if (length(results) == 0) {
    stop('No group had enough pseudobulks to compute kMEs.')
  }
  if (length(results) > 1) {
    results$combined <- combine_kme_tables(results, mods, gene_module)
  }
  kme <- do.call(rbind, results)
  rownames(kme) <- NULL

  S4Vectors::metadata(x)$kME <- kme
  x
}


#' GetPseudobulkConnectivity
#'
#' Returns the pseudobulk kMEs computed by [PseudobulkConnectivity()].
#'
#' @param x The MultiAssayExperiment or SummarizedExperiment returned by
#'   [PseudobulkConnectivity()].
#' @param group Optional: only the rows of these groups (for example
#'   `'combined'`, or a cell type).
#'
#' @return A data frame (see [PseudobulkConnectivity()]).
#'
#' @export
GetPseudobulkConnectivity <- function(x, group = NULL) {
  kme <- S4Vectors::metadata(x)$kME
  if (is.null(kme)) {
    stop('No pseudobulk kMEs found. Run PseudobulkConnectivity() first.')
  }
  if (!is.null(group)) {
    missing <- setdiff(group, kme$group)
    if (length(missing) > 0) {
      stop(
        'Group(s) not found: ', paste(missing, collapse = ', '), '. Groups: ',
        paste(unique(kme$group), collapse = ', ')
      )
    }
    kme <- kme[kme$group %in% group, , drop = FALSE]
    rownames(kme) <- NULL
  }
  kme
}


# kME table for one group: correlations of genes (rows of X) with module scores (rows of S)
# across the same pseudobulks.
pseudobulk_kme_table <- function(X, S, gene_module, cor_method, group) {
  n <- ncol(X)
  r <- switch(cor_method,
    bicor = suppressWarnings(WGCNA::bicor(t(X), t(S), use = 'p')),
    pearson = suppressWarnings(stats::cor(t(X), t(S))),
    spearman = suppressWarnings(stats::cor(t(X), t(S), method = 'spearman'))
  )
  r <- matrix(r, nrow = nrow(X), dimnames = list(rownames(X), rownames(S)))
  own <- match(gene_module$module, colnames(r))
  own_r <- r[cbind(seq_len(nrow(r)), own)]
  out <- data.frame(
    gene_name = gene_module$gene_name, module = gene_module$module, group = group,
    n_samples = n, kME = own_r, kME_p = WGCNA::corPvalueStudent(own_r, n),
    stringsAsFactors = FALSE
  )
  kme_cols <- as.data.frame(r)
  colnames(kme_cols) <- paste0('kME_', colnames(r))
  cbind(out, kme_cols)
}


# Combines per-group kME tables: Fisher z average weighted by n - 3, Stouffer p.
combine_kme_tables <- function(tables, mods, gene_module) {
  w <- vapply(tables, function(t) t$n_samples[1] - 3, numeric(1))
  combine <- function(col) {
    Z <- vapply(
      tables, function(t) atanh(pmin(pmax(t[[col]], -1 + 1e-12), 1 - 1e-12)),
      numeric(nrow(gene_module))
    )
    Z <- matrix(Z, nrow = nrow(gene_module))
    W <- matrix(w, nrow(Z), ncol(Z), byrow = TRUE) * !is.na(Z)
    Z[is.na(Z)] <- 0
    zbar <- rowSums(W * Z) / rowSums(W)
    stouffer <- rowSums(W * Z) / sqrt(rowSums(W))
    list(r = tanh(zbar), p = 2 * stats::pnorm(-abs(stouffer)))
  }
  own <- combine('kME')
  out <- data.frame(
    gene_name = gene_module$gene_name, module = gene_module$module, group = 'combined',
    n_samples = sum(vapply(tables, function(t) t$n_samples[1], numeric(1))),
    kME = own$r, kME_p = own$p, stringsAsFactors = FALSE
  )
  for (m in mods) {
    out[[paste0('kME_', m)]] <- combine(paste0('kME_', m))$r
  }
  out
}
