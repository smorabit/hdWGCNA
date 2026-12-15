#' FindPseudobulkDMEs
#'
#' Tests for differential module activity between conditions using pseudobulk
#' module scores, with biological samples rather than cells as the replicates.
#'
#' @param x A MultiAssayExperiment from [PseudobulkModuleScores()], or a
#'   SummarizedExperiment of module scores (modules x pseudobulks) whose
#'   colData holds the sample metadata.
#' @param condition Column of the pseudobulk metadata to test. A categorical
#'   column is tested as `ident.1` versus `ident.2`; a numeric column (for
#'   example age) is tested as a linear trend, and `ident.1` / `ident.2` are
#'   ignored.
#' @param ident.1 Level of `condition` of interest. Positive effects mean
#'   higher scores in this group.
#' @param ident.2 Reference level of `condition`. If NULL (default), `ident.1`
#'   is compared with all other pseudobulks.
#' @param covariates Optional columns of the pseudobulk metadata to adjust for
#'   (for example `c('sex', 'age', 'batch')`). Numeric columns are used as
#'   numeric, others as factors.
#' @param depth_covariate If TRUE, adjust for the sequencing depth of each
#'   pseudobulk: `log10(nUMI)` (total counts, recorded by
#'   [AggregatePseudobulk()]) is added to `covariates`. Default FALSE. Useful
#'   when library size differs between the compared groups; see Details.
#' @param block Optional column identifying repeated measures, for example the
#'   donor when a donor contributes several samples (timepoints, tissues). The
#'   within-block correlation is estimated with [limma::duplicateCorrelation()]
#'   and accounted for in the test.
#' @param split.by Column of the pseudobulk metadata to test within, for example
#'   cell type: one test per level. If NULL (default) and the pseudobulks were
#'   built per replicate x group by [AggregatePseudobulk()], the test is run
#'   within each group. Set to FALSE to test all pseudobulks together.
#' @param assay_name Score assay to test (for example `'ulm'`). Default: the
#'   first assay of the score experiment.
#' @param experiment Name of the score experiment in a MultiAssayExperiment.
#'   Default `'modules'`.
#' @param min_samples Minimum number of pseudobulks in each group being
#'   compared. Groups (`split.by` levels) with fewer are skipped with a warning.
#'   Default = 2.
#'
#' @return A data frame with one row per module (and `split.by` level):
#'   - `module`, and `group` (the `split.by` level, or `'all'`);
#'   - `effect`: the difference in mean score between `ident.1` and `ident.2`
#'     adjusted for the covariates, or the slope for a numeric condition. The
#'     scores are not on a log scale, so this is not a log fold change;
#'   - `SE`, `t`, `p_val` and `p_val_adj` (Benjamini-Hochberg within each
#'     group) from limma's moderated t-test;
#'   - `avg_score`, the mean score of the module;
#'   - `n.1`, `n.2`, the number of pseudobulks in each compared group;
#'   - `n_genes` and `color`, the number of genes scored and the module color,
#'     when known.
#'
#' [PlotDMEsVolcano()] and [PlotDMEsLollipop()] plot the result directly,
#' without the Seurat object.
#'
#' @details
#' For each module the score is modelled across pseudobulks as
#' `score ~ condition + covariates` with [limma::lmFit()], and the condition
#' coefficient is tested with the moderated t-statistics of [limma::eBayes()].
#' With few modules, the empirical Bayes moderation borrows little information
#' across modules, and the results are close to ordinary per-module t-tests.
#'
#' Unlike [FindDMEs()], which treats every cell as a replicate, this test
#' compares samples, so its p-values account for sample-to-sample variation.
#' It is the recommended test for comparing conditions across donors.
#'
#' **Sequencing depth.** Module scores of low-depth pseudobulks are biased,
#' because log-normalized expression of lowly expressed genes is compressed
#' when counts are few. When depth differs between the compared groups, this
#' bias shows up as differential activity. In real data (four datasets,
#' pseudobulks of donor x cell type) with half of the donors thinned to 50% of
#' their counts, 18-50% of unchanged modules came out as significant at
#' p < 0.05; with `depth_covariate = TRUE`, 9-13%, without loss of power. The
#' adjustment is incomplete for small pseudobulks (median 0.35 million counts:
#' 17-35%). Compare `nUMI` between groups before testing, and consider
#' removing pseudobulks with few counts.
#'
#' @seealso [PseudobulkModuleScores()], [FindDMEs()]
#'
#' @export
FindPseudobulkDMEs <- function(
  x,
  condition,
  ident.1 = NULL,
  ident.2 = NULL,
  covariates = NULL,
  depth_covariate = FALSE,
  block = NULL,
  split.by = NULL,
  assay_name = NULL,
  experiment = 'modules',
  min_samples = 2
) {
  # ---- scores and sample metadata ----
  if (inherits(x, 'MultiAssayExperiment')) {
    if (!(experiment %in% names(x))) {
      stop("Experiment '", experiment, "' not found. Experiments: ", paste(names(x), collapse = ', '))
    }
    score_se <- x[[experiment]]
    meta <- as.data.frame(MultiAssayExperiment::colData(x))[colnames(score_se), , drop = FALSE]
  } else if (inherits(x, 'SummarizedExperiment')) {
    score_se <- x
    meta <- as.data.frame(SummarizedExperiment::colData(score_se))
  } else {
    stop('x must be a MultiAssayExperiment from PseudobulkModuleScores() or a SummarizedExperiment of scores.')
  }
  assay_name <- assay_name %||% SummarizedExperiment::assayNames(score_se)[1]
  if (!(assay_name %in% SummarizedExperiment::assayNames(score_se))) {
    stop(
      "Assay '", assay_name, "' not found. Assays: ",
      paste(SummarizedExperiment::assayNames(score_se), collapse = ', ')
    )
  }
  scores <- as.matrix(SummarizedExperiment::assay(score_se, assay_name))
  group_col <- S4Vectors::metadata(score_se)$pseudobulk$group_col

  # ---- which metadata columns ----
  if (is.null(split.by)) {
    split.by <- group_col
    if (!is.null(split.by)) {
      message(
        'Testing within each ', split.by, ' (the pseudobulk grouping). ',
        'Set split.by = FALSE to test all pseudobulks together.'
      )
    }
  } else if (isFALSE(split.by)) {
    split.by <- NULL
  }
  if (isTRUE(depth_covariate)) {
    meta <- add_depth_column(meta)
    covariates <- unique(c(covariates, 'log10_nUMI'))
  }
  needed <- c(condition, covariates, block, split.by)
  missing_cols <- setdiff(needed, colnames(meta))
  if (length(missing_cols) > 0) {
    stop('Column(s) not found in the pseudobulk metadata: ', paste(missing_cols, collapse = ', '))
  }
  if (anyNA(meta[, needed, drop = FALSE])) {
    stop('The condition, covariate, block and split.by columns must not contain NA values.')
  }

  numeric_condition <- is.numeric(meta[[condition]])
  if (!numeric_condition) {
    meta[[condition]] <- as.character(meta[[condition]])
    if (is.null(ident.1)) {
      stop('ident.1 is required when condition is categorical.')
    }
    levels_found <- unique(meta[[condition]])
    for (id in c(ident.1, ident.2)) {
      if (!(id %in% levels_found)) {
        stop("'", id, "' is not a level of ", condition, '. Levels: ', paste(levels_found, collapse = ', '))
      }
    }
    if (identical(ident.1, ident.2)) {
      stop('ident.1 and ident.2 must be different.')
    }
  }

  # ---- one test per split.by level ----
  groups <- if (is.null(split.by)) list(all = rownames(meta)) else split(rownames(meta), as.character(meta[[split.by]]))
  results <- lapply(names(groups), function(cur_group) {
    res <- pseudobulk_limma(
      scores[, groups[[cur_group]], drop = FALSE], meta[groups[[cur_group]], , drop = FALSE],
      condition, ident.1, ident.2, covariates, block, numeric_condition, min_samples, cur_group
    )
    if (!is.null(res)) {
      res$group <- cur_group
    }
    res
  })
  results <- do.call(rbind, results)
  if (is.null(results)) {
    stop('No group had enough pseudobulks to test (min_samples = ', min_samples, ').')
  }

  rd <- SummarizedExperiment::rowData(score_se)
  results$n_genes <- if ('n_genes' %in% colnames(rd)) rd[results$module, 'n_genes'] else NA_integer_
  results$color <- if ('color' %in% colnames(rd)) as.character(rd[results$module, 'color']) else NA_character_
  rownames(results) <- NULL
  results[, c(
    'module', 'group', 'effect', 'SE', 't', 'p_val', 'p_val_adj', 'avg_score', 'n.1', 'n.2',
    'n_genes', 'color'
  )]
}


# limma test of one condition coefficient for one set of pseudobulks.
pseudobulk_limma <- function(scores, meta, condition, ident.1, ident.2, covariates, block,
                             numeric_condition, min_samples, group_name) {
  if (numeric_condition) {
    n1 <- n2 <- NA_integer_
    if (nrow(meta) < min_samples + 1) {
      warning('Skipping ', group_name, ': too few pseudobulks.', call. = FALSE)
      return(NULL)
    }
  } else {
    keep <- if (is.null(ident.2)) rep(TRUE, nrow(meta)) else meta[[condition]] %in% c(ident.1, ident.2)
    meta <- meta[keep, , drop = FALSE]
    scores <- scores[, keep, drop = FALSE]
    is_1 <- meta[[condition]] == ident.1
    n1 <- sum(is_1)
    n2 <- sum(!is_1)
    if (n1 < min_samples || n2 < min_samples) {
      warning(
        'Skipping ', group_name, ': ', n1, ' vs ', n2, ' pseudobulks (min_samples = ', min_samples, ').',
        call. = FALSE
      )
      return(NULL)
    }
    meta[[condition]] <- factor(ifelse(is_1, 'ident.1', 'ident.2'), levels = c('ident.2', 'ident.1'))
  }

  # covariates that are constant in this group cannot be estimated
  covariates <- covariates[vapply(covariates, function(cv) length(unique(meta[[cv]])) > 1, logical(1))]
  for (cv in covariates) {
    if (!is.numeric(meta[[cv]])) {
      meta[[cv]] <- factor(meta[[cv]])
    }
  }
  design <- stats::model.matrix(stats::reformulate(c(condition, covariates)), data = meta)
  if (qr(design)$rank < ncol(design)) {
    warning(
      'Skipping ', group_name, ': the condition is confounded with the covariates ',
      '(the design matrix is not of full rank).', call. = FALSE
    )
    return(NULL)
  }
  if (nrow(design) <= ncol(design)) {
    warning('Skipping ', group_name, ': no residual degrees of freedom.', call. = FALSE)
    return(NULL)
  }
  coef <- colnames(design)[2]

  # modules without any score in this group cannot be tested
  scores <- scores[rowSums(!is.na(scores)) > ncol(design), , drop = FALSE]

  if (is.null(block)) {
    fit <- limma::lmFit(scores, design)
  } else {
    blocks <- as.character(meta[[block]])
    dc <- limma::duplicateCorrelation(scores, design, block = blocks)
    fit <- limma::lmFit(scores, design, block = blocks, correlation = dc$consensus.correlation)
  }
  fit <- limma::eBayes(fit)
  tt <- limma::topTable(fit, coef = coef, number = Inf, sort.by = 'none')

  data.frame(
    module = rownames(tt),
    effect = tt$logFC,
    SE = unname(fit$stdev.unscaled[, coef] * sqrt(fit$s2.post)),
    t = tt$t,
    p_val = tt$P.Value,
    p_val_adj = tt$adj.P.Val,
    avg_score = tt$AveExpr,
    n.1 = n1,
    n.2 = n2,
    stringsAsFactors = FALSE
  )
}


# Adds log10_nUMI (log10 total counts of each pseudobulk) to the pseudobulk metadata, for
# depth_covariate = TRUE.
add_depth_column <- function(meta) {
  if (!('nUMI' %in% colnames(meta))) {
    stop(
      'depth_covariate = TRUE needs the nUMI column (total counts per pseudobulk) that ',
      'AggregatePseudobulk() records in the pseudobulk metadata.', call. = FALSE
    )
  }
  numi <- meta$nUMI
  if (!is.numeric(numi) || any(is.na(numi) | numi <= 0)) {
    stop('nUMI must be positive numbers for depth_covariate = TRUE.', call. = FALSE)
  }
  meta$log10_nUMI <- log10(numi)
  meta
}
