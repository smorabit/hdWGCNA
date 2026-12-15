#' FindPseudobulkDMEs
#'
#' Tests for differential module activity between conditions using pseudobulk
#' module scores, with biological samples rather than cells as the replicates.
#'
#' @param x A MultiAssayExperiment from [PseudobulkModuleScores()], or a
#'   SummarizedExperiment of module scores (modules x pseudobulks) whose
#'   colData holds the sample metadata.
#' @param condition Column of the pseudobulk metadata to test. A categorical
#'   column is tested as `ident.1` versus `ident.2`, or across all its levels
#'   when `ident.1` is NULL; a numeric column (for example age) is tested as a
#'   linear trend, and `ident.1` / `ident.2` are ignored.
#' @param ident.1 Level of `condition` of interest. Positive effects mean
#'   higher scores in this group. If NULL (default) for a categorical
#'   condition, all levels are tested together with an F-test (does the score
#'   differ between any of the levels?). [FindAllPseudobulkDMEs()] tests each
#'   level against the rest.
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
#' @param min_samples Minimum number of pseudobulks in each compared group
#'   (each level for the F-test; twice this in total for a numeric condition).
#'   Groups (`split.by` levels) with fewer are skipped with a warning.
#'   Default = 3.
#'
#' @return A data frame with one row per module (and `split.by` level):
#'   - `module`, and `group` (the `split.by` level, or `'all'`);
#'   - `effect`: the difference in mean score between `ident.1` and `ident.2`
#'     adjusted for the covariates, or the slope for a numeric condition. The
#'     scores are not on a log scale, so this is not a log fold change;
#'   - `SE`, `t`, `df` (residual degrees of freedom), `p_val` and `p_val_adj`
#'     (Benjamini-Hochberg within each group);
#'   - `avg_score`, the mean score of the module;
#'   - `n.1`, `n.2`, the number of pseudobulks in each compared group;
#'   - `n_genes` and `color`, the number of genes scored and the module color,
#'     when known.
#'
#'   For the F-test across all levels (`ident.1 = NULL`), `effect`, `SE`, `t`,
#'   `df`, `n.1` and `n.2` are replaced by `F`, `df1`, `df2`, `eta2` (partial
#'   eta squared: the share of score variance explained by the condition after
#'   the covariates) and `n` (number of pseudobulks).
#'
#' [PlotDMEsVolcano()] and [PlotDMEsLollipop()] plot the result directly,
#' without the Seurat object.
#'
#' @details
#' For each module the score is modelled across pseudobulks as
#' `score ~ condition + covariates` with [limma::lmFit()], and the condition
#' is tested with an ordinary t-test (one coefficient) or F-test (several
#' levels), without empirical Bayes moderation: with only a few modules there is
#' little to borrow across modules. The tests are the same as in
#' [ModuleTraitCorrelation()] with `mode = 'pseudobulk'`, so a binary trait
#' gets the same p-value from both functions.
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
#' @seealso [PseudobulkModuleScores()], [FindAllPseudobulkDMEs()], [FindDMEs()]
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
  min_samples = 3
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

  type <- if (is.numeric(meta[[condition]])) {
    'numeric'
  } else if (is.null(ident.1)) {
    'omnibus'
  } else {
    'pairwise'
  }
  if (type != 'numeric') {
    meta[[condition]] <- as.character(meta[[condition]])
    levels_found <- unique(meta[[condition]])
    for (id in c(ident.1, ident.2)) {
      if (!(id %in% levels_found)) {
        stop(
          "'", id, "' is not a level of ", condition, '. Levels: ',
          paste(levels_found, collapse = ', ')
        )
      }
    }
    if (!is.null(ident.1) && identical(ident.1, ident.2)) {
      stop('ident.1 and ident.2 must be different.')
    }
    if (type == 'omnibus' && !is.null(ident.2)) {
      stop('ident.2 needs ident.1. Leave both NULL to test all levels of ', condition, ' together.')
    }
    if (type == 'omnibus' && length(levels_found) < 2) {
      stop(condition, ' has only one level.')
    }
  }

  # ---- one test per split.by level ----
  groups <- if (is.null(split.by)) {
    list(all = rownames(meta))
  } else {
    split(rownames(meta), as.character(meta[[split.by]]))
  }
  results <- lapply(names(groups), function(cur_group) {
    res <- pseudobulk_limma(
      scores[, groups[[cur_group]], drop = FALSE], meta[groups[[cur_group]], , drop = FALSE],
      condition, ident.1, ident.2, covariates, block, type, min_samples, cur_group
    )
    if (!is.null(res)) {
      res$group <- cur_group
      res$p_val_adj <- stats::p.adjust(res$p_val, method = 'BH')
    }
    res
  })
  results <- do.call(rbind, results)
  if (is.null(results)) {
    stop('No group had enough pseudobulks to test (min_samples = ', min_samples, ').')
  }

  rd <- SummarizedExperiment::rowData(score_se)
  results$n_genes <- if ('n_genes' %in% colnames(rd)) rd[results$module, 'n_genes'] else NA_integer_
  results$color <- NA_character_
  if ('color' %in% colnames(rd)) {
    results$color <- as.character(rd[results$module, 'color'])
  }
  rownames(results) <- NULL
  cols <- if (type == 'omnibus') {
    c('module', 'group', 'F', 'df1', 'df2', 'eta2', 'p_val', 'p_val_adj', 'avg_score', 'n')
  } else {
    c('module', 'group', 'effect', 'SE', 't', 'df', 'p_val', 'p_val_adj', 'avg_score', 'n.1', 'n.2')
  }
  results[, c(cols, 'n_genes', 'color')]
}


#' FindAllPseudobulkDMEs
#'
#' Tests each level of a categorical condition against all other pseudobulks
#' with [FindPseudobulkDMEs()], for example each disease stage against the
#' rest.
#'
#' @inheritParams FindPseudobulkDMEs
#' @param condition Categorical column of the pseudobulk metadata.
#' @param ... Further arguments passed to [FindPseudobulkDMEs()] (`covariates`,
#'   `depth_covariate`, `block`, `split.by`, `assay_name`, `experiment`,
#'   `min_samples`).
#'
#' @return The results of [FindPseudobulkDMEs()] for every level, combined,
#'   with a column `ident.1` naming the level tested against the rest.
#'   `p_val_adj` is adjusted within each level and group, as in
#'   [FindPseudobulkDMEs()].
#'
#' @seealso [FindPseudobulkDMEs()], [FindAllDMEs()]
#'
#' @export
FindAllPseudobulkDMEs <- function(x, condition, ...) {
  args <- list(...)
  if (any(c('ident.1', 'ident.2') %in% names(args))) {
    stop(
      'FindAllPseudobulkDMEs() tests every level of condition; ident.1 and ident.2 are not used.'
    )
  }
  meta <- if (inherits(x, 'MultiAssayExperiment')) {
    MultiAssayExperiment::colData(x)
  } else if (inherits(x, 'SummarizedExperiment')) {
    SummarizedExperiment::colData(x)
  } else {
    stop(
      'x must be a MultiAssayExperiment from PseudobulkModuleScores() or a ',
      'SummarizedExperiment of scores.'
    )
  }
  if (!(condition %in% colnames(meta))) {
    stop('Column not found in the pseudobulk metadata: ', condition)
  }
  if (is.numeric(meta[[condition]])) {
    stop(
      'condition must be categorical for FindAllPseudobulkDMEs(); ',
      'use FindPseudobulkDMEs() for a numeric one.'
    )
  }
  lvls <- unique(as.character(stats::na.omit(meta[[condition]])))
  lvls <- if (is.factor(meta[[condition]])) {
    intersect(levels(meta[[condition]]), lvls)
  } else {
    sort(lvls)
  }
  if (length(lvls) < 2) {
    stop(condition, ' has only one level.')
  }
  results <- lapply(seq_along(lvls), function(i) {
    res <- tryCatch(
      if (i == 1) {
        FindPseudobulkDMEs(x, condition, ident.1 = lvls[i], ...)
      } else {
        suppressMessages(FindPseudobulkDMEs(x, condition, ident.1 = lvls[i], ...))
      },
      error = function(e) {
        warning('Skipping ', lvls[i], ': ', conditionMessage(e), call. = FALSE)
        NULL
      }
    )
    if (!is.null(res)) {
      res <- cbind(ident.1 = lvls[i], res, stringsAsFactors = FALSE)
    }
    res
  })
  results <- do.call(rbind, results)
  if (is.null(results)) {
    stop('No level of ', condition, ' could be tested.')
  }
  rownames(results) <- NULL
  results
}


# limma test of the condition in one set of pseudobulks: a t-test of ident.1 vs ident.2 (or
# the slope of a numeric condition), or an F-test across all levels (type = 'omnibus').
pseudobulk_limma <- function(scores, meta, condition, ident.1, ident.2, covariates, block,
                             type, min_samples, group_name) {
  skip <- function(why) {
    warning('Skipping ', group_name, ': ', why, call. = FALSE)
    NULL
  }
  n1 <- n2 <- NA_integer_
  if (type == 'numeric') {
    if (nrow(meta) < 2 * min_samples) {
      return(skip(paste0(nrow(meta), ' pseudobulks (min_samples = ', min_samples, ' x 2).')))
    }
  } else if (type == 'pairwise') {
    keep <- rep(TRUE, nrow(meta))
    if (!is.null(ident.2)) {
      keep <- meta[[condition]] %in% c(ident.1, ident.2)
    }
    meta <- meta[keep, , drop = FALSE]
    scores <- scores[, keep, drop = FALSE]
    is_1 <- meta[[condition]] == ident.1
    n1 <- sum(is_1)
    n2 <- sum(!is_1)
    if (n1 < min_samples || n2 < min_samples) {
      return(skip(paste0(n1, ' vs ', n2, ' pseudobulks (min_samples = ', min_samples, ').')))
    }
    meta[[condition]] <- factor(
      ifelse(is_1, 'ident.1', 'ident.2'),
      levels = c('ident.2', 'ident.1')
    )
  } else {
    n_level <- table(meta[[condition]])
    if (length(n_level) < 2 || any(n_level < min_samples)) {
      return(skip(paste0(
        'pseudobulks per level ', paste(names(n_level), n_level, sep = ' = ', collapse = ', '),
        ' (min_samples = ', min_samples, ').'
      )))
    }
    meta[[condition]] <- factor(meta[[condition]])
  }

  # covariates that are constant in this group cannot be estimated
  varies <- vapply(covariates, function(cv) length(unique(meta[[cv]])) > 1, logical(1))
  covariates <- covariates[varies]
  for (cv in covariates) {
    if (!is.numeric(meta[[cv]])) {
      meta[[cv]] <- factor(meta[[cv]])
    }
  }
  design <- stats::model.matrix(stats::reformulate(c(condition, covariates)), data = meta)
  if (qr(design)$rank < ncol(design)) {
    return(skip(
      'the condition is confounded with the covariates (the design matrix is not of full rank).'
    ))
  }
  if (nrow(design) <= ncol(design)) {
    return(skip('no residual degrees of freedom.'))
  }

  # modules without scores in all of these pseudobulks cannot be tested
  scores <- scores[rowSums(is.na(scores)) == 0, , drop = FALSE]
  if (nrow(scores) == 0) {
    return(skip('no module has scores in all pseudobulks.'))
  }

  idx <- which(attr(design, 'assign') == 1)
  test <- pseudobulk_lm_test(scores, design, meta, block, idx)
  out <- data.frame(module = rownames(scores), stringsAsFactors = FALSE)
  if (type == 'omnibus') {
    # with two levels the single coefficient is t-tested; F = t^2
    out$F <- if (length(idx) == 1) test$stat^2 else test$stat
    out$df1 <- length(idx)
    out$df2 <- test$df
    out$eta2 <- out$F * length(idx) / (out$F * length(idx) + test$df)
    out$n <- nrow(meta)
  } else {
    out$effect <- test$effect
    out$SE <- test$se
    out$t <- test$stat
    out$df <- test$df
  }
  out$p_val <- test$p
  out$avg_score <- unname(rowMeans(scores))
  out$n.1 <- n1
  out$n.2 <- n2
  out
}


# Ordinary least-squares test of the design columns `idx` for every row of `scores` with
# limma::lmFit (no empirical Bayes moderation): a t-test for one column, an F-test for
# several. `block` (a metadata column) adds limma::duplicateCorrelation for repeated
# measures. Used by FindPseudobulkDMEs() and ModuleTraitCorrelation(mode = 'pseudobulk').
pseudobulk_lm_test <- function(scores, design, meta, block, idx) {
  if (is.null(block)) {
    fit <- limma::lmFit(scores, design)
  } else {
    blocks <- as.character(meta[[block]])
    dc <- limma::duplicateCorrelation(scores, design, block = blocks)
    fit <- limma::lmFit(scores, design, block = blocks, correlation = dc$consensus.correlation)
  }
  df <- unname(fit$df.residual)
  sigma <- unname(fit$sigma)
  if (length(idx) == 1) {
    effect <- unname(fit$coefficients[, idx])
    se <- unname(fit$stdev.unscaled[, idx]) * sigma
    stat <- effect / se
    p <- 2 * stats::pt(-abs(stat), df)
  } else {
    b <- fit$coefficients[, idx, drop = FALSE]
    c_inv <- solve(fit$cov.coefficients[idx, idx])
    stat <- unname(rowSums((b %*% c_inv) * b) / (length(idx) * sigma^2))
    p <- stats::pf(stat, length(idx), df, lower.tail = FALSE)
    effect <- se <- NA_real_
  }
  list(effect = effect, se = se, stat = stat, df = df, p = p)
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
