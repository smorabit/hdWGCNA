#' Module-Trait Correlation
#'
#' Correlates co-expression modules with traits (metadata variables), either
#' across pseudobulk samples (for sample- or donor-level traits such as age,
#' sex, disease or response) or within samples across single cells (for traits
#' that vary between the cells of a sample, such as pseudotime, another gene
#' program or a cell's QC metrics).
#'
#' @param x The object holding the module scores: a MultiAssayExperiment from
#'   [PseudobulkModuleScores()] (or a SummarizedExperiment of pseudobulk scores)
#'   for `mode = 'pseudobulk'`, or a Seurat object with an hdWGCNA experiment
#'   for `mode = 'cells'`.
#' @param traits Character vector of metadata columns to correlate with each
#'   module: colData columns of the pseudobulks, or `meta.data` columns of the
#'   Seurat object. Numeric, integer, logical, factor and character columns are
#'   accepted (see Details for how each is tested).
#' @param mode `'pseudobulk'` or `'cells'`. By default inferred from `x`
#'   (`'pseudobulk'` for a MultiAssayExperiment or SummarizedExperiment,
#'   `'cells'` for a Seurat object).
#' @param group.by Metadata column to test within, for example cell type: one
#'   set of correlations per level. For `mode = 'pseudobulk'`, defaults to the
#'   grouping of [AggregatePseudobulk()] (`group_col`); set to FALSE to use all
#'   pseudobulks together. For `mode = 'cells'`, NULL (default) uses all cells
#'   together.
#' @param sample_col For `mode = 'cells'` (required): the metadata column
#'   identifying the biological sample (or donor) of each cell. Correlations are
#'   computed within each sample and combined across samples.
#' @param covariates For `mode = 'pseudobulk'`: optional colData columns to
#'   adjust for (for example `c('sex', 'age')`). The correlation is then a
#'   partial correlation. Numeric columns are used as numeric, others as
#'   factors; columns that are constant within a group are dropped there.
#' @param depth_covariate For `mode = 'pseudobulk'`: if TRUE, `log10(nUMI)`
#'   (total counts of each pseudobulk, recorded by [AggregatePseudobulk()]) is
#'   added to `covariates`, adjusting for sequencing depth. Default FALSE. See
#'   [FindPseudobulkDMEs()] for when this helps.
#' @param block For `mode = 'pseudobulk'`: optional column identifying repeated
#'   measures, for example the donor when a donor contributes several samples
#'   (timepoints, tissues). The within-donor correlation is estimated with
#'   [limma::duplicateCorrelation()] and accounted for in the test.
#' @param features For `mode = 'cells'`: the single-cell module summary to use:
#'   `'hMEs'` (harmonized module eigengenes, default), `'MEs'` (module
#'   eigengenes) or `'scores'` (module scores from [ModuleExprScore()]).
#' @param assay_name For `mode = 'pseudobulk'`: the score assay to use (for
#'   example `'ulm'`). Default: the first assay of the score experiment.
#' @param experiment For `mode = 'pseudobulk'`: the name of the score
#'   experiment in the MultiAssayExperiment. Default `'modules'`.
#' @param cor_method `'pearson'` (default) or `'spearman'`.
#' @param min_samples Minimum number of samples (pseudobulks, or for
#'   `mode = 'cells'` samples with at least `min_cells` cells) needed to test a
#'   trait in a group. Groups with fewer are skipped with a warning.
#'   Default = 6.
#' @param min_cells For `mode = 'cells'`: minimum number of cells of a sample in
#'   a group for the sample to be used. Default = 10.
#' @param subset_by,subset_groups For `mode = 'cells'`: optionally use only the
#'   cells whose `subset_by` column is in `subset_groups`.
#' @param wgcna_name For `mode = 'cells'`: the name of the hdWGCNA experiment.
#'   Default: the active experiment.
#'
#' @return `x`, with the results stored as a data frame (one row per group,
#'   trait and module): in `metadata()` of the score experiment
#'   (`mode = 'pseudobulk'`) or in `seurat_obj@misc[[wgcna_name]]$mt_cor`
#'   (`mode = 'cells'`). Retrieve it with [GetModuleTraitCorrelation()] and plot
#'   it with [PlotModuleTraitCorrelation()]. Columns:
#'   - `group` (the `group.by` level, or `'all'`), `trait`, `module`;
#'   - `type`: `'numeric'`, `'binary'` (two levels) or `'categorical'` (more
#'     than two levels);
#'   - `contrast`: for binary traits, which level is compared with which
#'     (a positive `r` means higher scores in the first level);
#'   - `r`: the (partial) correlation, NA for categorical traits;
#'   - `eta2`: for categorical traits, the share of score variance explained by
#'     the trait (see Details), NA otherwise;
#'   - `statistic` (t, or F for categorical traits), `df`, `p_val`, and
#'     `p_val_adj` (Benjamini-Hochberg across modules and traits within each
#'     group);
#'   - `n_samples`: the number of samples the test used;
#'   - for `mode = 'cells'` also `n_cells`, `frac_same_sign` (the share of
#'     samples whose own correlation has the sign of `r`) and `r_pooled` (the
#'     correlation over all cells of the group, descriptive only);
#'   - `color`, the module color when known.
#'
#' @details
#' **Choosing the mode.** A trait measured per sample or donor (age, sex,
#' diagnosis, a clinical score) has the same value in every cell of that
#' sample. Correlating it with module eigengenes across cells treats every cell
#' as an independent observation, so the p-values reflect the number of cells
#' rather than the number of donors and are far too small (in simulations,
#' most modules came out "significant" without any true association). Such
#' traits are therefore tested across pseudobulk samples (`mode =
#' 'pseudobulk'`), and `mode = 'cells'` refuses traits that are constant within
#' every sample. Build the pseudobulk input with [AggregatePseudobulk()],
#' [NormalizeCounts()] and [PseudobulkModuleScores()].
#'
#' **mode = 'pseudobulk'.** Within each group, each module's score is modelled
#' as `score ~ trait + covariates` across pseudobulks ([limma::lmFit()], without
#' empirical Bayes moderation). For a numeric or binary trait, `statistic` is
#' the t of the trait and `r` is `t / sqrt(t^2 + df)`; without covariates or
#' `block`, this is exactly the Pearson correlation and its usual test
#' ([stats::cor.test()]), and with covariates it is the partial correlation.
#' A binary trait is coded 0/1, so `r` is the point-biserial correlation.
#' With `cor_method = 'spearman'`, scores and numeric traits are ranked within
#' each group first.
#'
#' **mode = 'cells'.** Within each group, the correlation of each module with
#' the trait is computed separately in each sample (cells of samples with at
#' least `min_cells` cells and a non-constant trait), converted with Fisher's z,
#' and averaged across samples; `r` is the back-transformed mean, and the
#' p-value comes from a one-sample t-test of the per-sample z values, so the
#' samples, not the cells, are the replicates. `r_pooled` is the correlation
#' over all cells, reported for description only.
#'
#' **Categorical traits** (more than two levels) have no correlation. For
#' `mode = 'pseudobulk'` they are tested with an F-test of all levels, and
#' `eta2` is the partial eta squared, `F df1 / (F df1 + df2)`. For
#' `mode = 'cells'`, the mean score of each level in each sample is tested with
#' a two-way ANOVA (sample + level, so that samples are the replicates), and
#' `eta2` is the mean of the per-sample eta squared. For pairwise comparisons
#' between levels use [FindPseudobulkDMEs()].
#'
#' Rows with missing trait or covariate values are left out of that trait's
#' test; `n_samples` says how many samples were used.
#'
#' @seealso [PseudobulkModuleScores()], [FindPseudobulkDMEs()],
#'   [PlotModuleTraitCorrelation()]
#'
#' @keywords scRNA-seq
#' @export
ModuleTraitCorrelation <- function(
  x,
  traits,
  mode = NULL,
  group.by = NULL,
  sample_col = NULL,
  covariates = NULL,
  depth_covariate = FALSE,
  block = NULL,
  features = 'hMEs',
  assay_name = NULL,
  experiment = 'modules',
  cor_method = 'pearson',
  min_samples = 6,
  min_cells = 10,
  subset_by = NULL,
  subset_groups = NULL,
  wgcna_name = NULL
) {
  # ---- mode ----
  x_mode <- if (inherits(x, 'Seurat')) {
    'cells'
  } else if (inherits(x, c('MultiAssayExperiment', 'SummarizedExperiment'))) {
    'pseudobulk'
  } else {
    stop(
      'x must be a MultiAssayExperiment from PseudobulkModuleScores() (mode = \'pseudobulk\') ',
      'or a Seurat object (mode = \'cells\').'
    )
  }
  mode <- match.arg(mode %||% x_mode, c('pseudobulk', 'cells'))
  if (mode != x_mode) {
    if (mode == 'pseudobulk') {
      stop(
        "mode = 'pseudobulk' needs the MultiAssayExperiment from PseudobulkModuleScores(), ",
        'not a Seurat object. Build it with AggregatePseudobulk(), NormalizeCounts() and ',
        'PseudobulkModuleScores().'
      )
    }
    stop("mode = 'cells' needs a Seurat object.")
  }
  cor_method <- match.arg(cor_method, c('pearson', 'spearman'))
  if (length(traits) == 0 || !is.character(traits)) {
    stop('traits must be a character vector of metadata column names.')
  }

  # ---- arguments that only apply to one mode ----
  if (mode == 'cells') {
    unused <- c(
      covariates = !is.null(covariates), depth_covariate = isTRUE(depth_covariate),
      block = !is.null(block), assay_name = !is.null(assay_name)
    )
  } else {
    unused <- c(
      sample_col = !is.null(sample_col), subset_by = !is.null(subset_by),
      wgcna_name = !is.null(wgcna_name)
    )
  }
  if (any(unused)) {
    stop(
      paste(names(unused)[unused], collapse = ', '), " cannot be used with mode = '", mode, "'."
    )
  }

  if (mode == 'pseudobulk') {
    mtc_pseudobulk(
      x, traits, group.by, covariates, block, assay_name, experiment, cor_method, min_samples,
      depth_covariate
    )
  } else {
    mtc_cells(
      x, traits, group.by, sample_col, features, cor_method, min_samples, min_cells,
      subset_by, subset_groups, wgcna_name
    )
  }
}


# ---- mode = 'pseudobulk' ----------------------------------------------------------------------

mtc_pseudobulk <- function(x, traits, group.by, covariates, block, assay_name, experiment,
                           cor_method, min_samples, depth_covariate = FALSE) {
  # scores and sample metadata (as in FindPseudobulkDMEs)
  if (inherits(x, 'MultiAssayExperiment')) {
    if (!(experiment %in% names(x))) {
      stop(
        "Experiment '", experiment, "' not found. Experiments: ", paste(names(x), collapse = ', ')
      )
    }
    score_se <- x[[experiment]]
    meta <- as.data.frame(MultiAssayExperiment::colData(x))[colnames(score_se), , drop = FALSE]
  } else {
    score_se <- x
    meta <- as.data.frame(SummarizedExperiment::colData(score_se))
  }
  assay_name <- assay_name %||% SummarizedExperiment::assayNames(score_se)[1]
  if (!(assay_name %in% SummarizedExperiment::assayNames(score_se))) {
    stop(
      "Assay '", assay_name, "' not found. Assays: ",
      paste(SummarizedExperiment::assayNames(score_se), collapse = ', ')
    )
  }
  scores <- as.matrix(SummarizedExperiment::assay(score_se, assay_name))

  # grouping: default to the pseudobulk group_col
  if (is.null(group.by)) {
    group.by <- S4Vectors::metadata(score_se)$pseudobulk$group_col
    if (!is.null(group.by)) {
      message(
        'Correlating within each ', group.by, ' (the pseudobulk grouping). ',
        'Set group.by = FALSE to use all pseudobulks together.'
      )
    }
  } else if (isFALSE(group.by)) {
    group.by <- NULL
  }
  if (isTRUE(depth_covariate)) {
    meta <- add_depth_column(meta)
    covariates <- unique(c(covariates, 'log10_nUMI'))
  }
  check_columns(meta, c(traits, covariates, block, group.by), 'the pseudobulk metadata')
  check_trait_classes(meta, traits)
  if (any(traits %in% c(covariates, block, group.by))) {
    stop('A trait cannot also be a covariate, the block or the group.by column.')
  }

  groups <- if (is.null(group.by)) {
    list(all = rownames(meta))
  } else {
    split(rownames(meta), as.character(meta[[group.by]]))
  }

  skipped <- character(0)
  results <- list()
  for (cur_group in names(groups)) {
    cells <- groups[[cur_group]]
    for (tr in traits) {
      res <- mtc_pseudobulk_test(
        scores[, cells, drop = FALSE], meta[cells, , drop = FALSE], tr, covariates, block,
        cor_method, min_samples
      )
      if (is.character(res)) {
        skipped <- c(skipped, paste0(cur_group, ' / ', tr, ': ', res))
        next
      }
      res$group <- cur_group
      results[[length(results) + 1]] <- res
    }
  }
  colors <- SummarizedExperiment::rowData(score_se)$color
  results <- mtc_finish(results, skipped, colors, rownames(scores))

  S4Vectors::metadata(score_se)$mt_cor <- results
  if (inherits(x, 'MultiAssayExperiment')) {
    x[[experiment]] <- score_se
  } else {
    x <- score_se
  }
  x
}


# One trait in one group of pseudobulks. Returns a data frame, or a character reason for skipping.
mtc_pseudobulk_test <- function(scores, meta, trait, covariates, block, cor_method, min_samples) {
  # complete cases of trait, covariates and block
  keep <- stats::complete.cases(meta[, c(trait, covariates, block), drop = FALSE])
  meta <- meta[keep, , drop = FALSE]
  scores <- scores[, keep, drop = FALSE]

  # modules with missing scores in these pseudobulks cannot be tested
  scores <- scores[rowSums(is.na(scores)) == 0, , drop = FALSE]
  if (nrow(scores) == 0) {
    return('no module has scores in all pseudobulks')
  }
  if (nrow(meta) < min_samples) {
    return(paste0(nrow(meta), ' pseudobulks (min_samples = ', min_samples, ')'))
  }

  coded <- code_trait(meta[[trait]])
  if (coded$type == 'constant') {
    return('the trait is constant')
  }
  tval <- coded$value
  if (cor_method == 'spearman') {
    scores <- t(apply(scores, 1, rank))
    if (coded$type == 'numeric') {
      tval <- rank(tval)
    }
  }

  # design: trait first, then the covariates that vary in this group
  varies <- vapply(covariates, function(cv) length(unique(meta[[cv]])) > 1, logical(1))
  covariates <- covariates[varies]
  df <- data.frame(.trait = tval, row.names = rownames(meta))
  for (cv in covariates) {
    df[[cv]] <- if (is.numeric(meta[[cv]])) meta[[cv]] else factor(meta[[cv]])
  }
  design <- stats::model.matrix(stats::reformulate(c('.trait', covariates)), data = df)
  if (qr(design)$rank < ncol(design)) {
    return('the trait is confounded with the covariates')
  }
  if (nrow(design) <= ncol(design)) {
    return('no residual degrees of freedom')
  }
  idx <- which(attr(design, 'assign') == 1)

  if (is.null(block)) {
    fit <- limma::lmFit(scores, design)
  } else {
    blocks <- as.character(meta[[block]])
    dc <- limma::duplicateCorrelation(scores, design, block = blocks)
    fit <- limma::lmFit(scores, design, block = blocks, correlation = dc$consensus.correlation)
  }
  res_df <- fit$df.residual
  sigma <- fit$sigma

  if (length(idx) == 1) {
    stat <- fit$coefficients[, idx] / (fit$stdev.unscaled[, idx] * sigma)
    p <- 2 * stats::pt(-abs(stat), res_df)
    r <- stat / sqrt(stat^2 + res_df)
    eta2 <- NA_real_
  } else {
    b <- fit$coefficients[, idx, drop = FALSE]
    c_inv <- solve(fit$cov.coefficients[idx, idx])
    q <- length(idx)
    stat <- rowSums((b %*% c_inv) * b) / (q * sigma^2)
    p <- stats::pf(stat, q, res_df, lower.tail = FALSE)
    r <- NA_real_
    eta2 <- stat * q / (stat * q + res_df)
  }

  data.frame(
    trait = trait,
    module = rownames(scores),
    type = coded$type,
    contrast = coded$contrast,
    r = unname(r),
    eta2 = unname(eta2),
    statistic = unname(stat),
    df = unname(res_df),
    p_val = unname(p),
    n_samples = nrow(meta),
    stringsAsFactors = FALSE
  )
}


# ---- mode = 'cells' -----------------------------------------------------------------------

mtc_cells <- function(seurat_obj, traits, group.by, sample_col, features, cor_method,
                      min_samples, min_cells, subset_by, subset_groups, wgcna_name) {
  if (is.null(wgcna_name)) {
    wgcna_name <- seurat_obj@misc$active_wgcna
  }
  CheckWGCNAName(seurat_obj, wgcna_name)
  if (isFALSE(group.by)) {
    group.by <- NULL
  }
  if (is.null(sample_col)) {
    stop(
      "sample_col is required with mode = 'cells': the metadata column of each cell's ",
      'biological sample (or donor). Correlations are computed within samples and ',
      'combined across them.'
    )
  }

  # module summaries
  MEs <- switch(features,
    hMEs = GetMEs(seurat_obj, TRUE, wgcna_name),
    MEs = GetMEs(seurat_obj, FALSE, wgcna_name),
    scores = GetModuleScores(seurat_obj, wgcna_name),
    stop("Invalid features. Valid choices: 'hMEs', 'MEs', 'scores'.")
  )
  MEs <- as.matrix(MEs)
  MEs <- MEs[, colnames(MEs) != 'grey', drop = FALSE]

  meta <- seurat_obj@meta.data
  check_columns(meta, c(traits, sample_col, group.by, subset_by), 'the Seurat metadata')
  check_trait_classes(meta, traits)
  if (any(traits %in% c(sample_col, group.by))) {
    stop('A trait cannot also be the sample_col or the group.by column.')
  }
  if (!is.null(subset_by)) {
    meta <- meta[meta[[subset_by]] %in% subset_groups, , drop = FALSE]
    if (nrow(meta) == 0) {
      stop('No cells left after subsetting by ', subset_by, '.')
    }
  }
  if (!all(rownames(meta) %in% rownames(MEs))) {
    stop('Some cells are missing from the module eigengenes. Re-run ModuleEigengenes().')
  }
  MEs <- MEs[rownames(meta), , drop = FALSE]

  # sample-level traits belong to mode = 'pseudobulk'
  sample_level <- traits[vapply(traits, function(tr) {
    n_per_sample <- tapply(meta[[tr]], meta[[sample_col]], function(v) length(unique(v[!is.na(v)])))
    all(n_per_sample <= 1, na.rm = TRUE)
  }, logical(1))]
  if (length(sample_level) > 0) {
    stop(
      'Trait(s) ', paste(sample_level, collapse = ', '), ' have one value per ', sample_col,
      '. Correlating them across cells counts every cell as a replicate and gives false ',
      "positives. Test sample-level traits with mode = 'pseudobulk': AggregatePseudobulk(), ",
      'NormalizeCounts(), PseudobulkModuleScores(), then ModuleTraitCorrelation() on the result.'
    )
  }

  groups <- if (is.null(group.by)) {
    list(all = rownames(meta))
  } else {
    split(rownames(meta), as.character(meta[[group.by]]))
  }

  skipped <- character(0)
  results <- list()
  for (cur_group in names(groups)) {
    cells <- groups[[cur_group]]
    for (tr in traits) {
      res <- mtc_cells_test(
        MEs[cells, , drop = FALSE], meta[cells, tr], as.character(meta[cells, sample_col]),
        cor_method, min_samples, min_cells
      )
      if (is.character(res)) {
        skipped <- c(skipped, paste0(cur_group, ' / ', tr, ': ', res))
        next
      }
      res$trait <- tr
      res$group <- cur_group
      results[[length(results) + 1]] <- res
    }
  }

  mods <- GetModules(seurat_obj, wgcna_name)
  colors <- stats::setNames(as.character(mods$color), as.character(mods$module))
  colors <- colors[!duplicated(names(colors))]
  results <- mtc_finish(results, skipped, colors[colnames(MEs)], colnames(MEs))

  SetModuleTraitCorrelation(seurat_obj, results, wgcna_name)
}


# One trait in one group of cells. Returns a data frame, or a character reason for skipping.
mtc_cells_test <- function(MEs, trait, samples, cor_method, min_samples, min_cells) {
  ok <- !is.na(trait)
  MEs <- MEs[ok, , drop = FALSE]
  trait <- trait[ok]
  samples <- samples[ok]

  coded <- code_trait(trait)
  if (coded$type == 'constant') {
    return('the trait is constant')
  }
  tval <- coded$value

  # samples with enough cells and a trait that varies within them
  by_sample <- split(seq_along(samples), samples)
  by_sample <- by_sample[vapply(by_sample, function(i) {
    length(i) >= min_cells && length(unique(tval[i])) > 1
  }, logical(1))]
  if (length(by_sample) < min_samples) {
    return(paste0(
      length(by_sample), ' samples with >= ', min_cells, ' cells and a varying trait ',
      '(min_samples = ', min_samples, ')'
    ))
  }
  used <- unlist(by_sample, use.names = FALSE)
  mods <- colnames(MEs)

  if (coded$type != 'categorical') {
    # per-sample correlations, Fisher z, one-sample t-test across samples
    r_s <- vapply(by_sample, function(i) {
      suppressWarnings(stats::cor(tval[i], MEs[i, , drop = FALSE], method = cor_method))[1, ]
    }, numeric(length(mods)))
    r_s <- matrix(r_s, nrow = length(mods), dimnames = list(mods, names(by_sample)))
    z <- atanh(pmax(pmin(r_s, 1 - 1e-7), -1 + 1e-7))
    res <- t(apply(z, 1, function(zz) {
      zz <- zz[!is.na(zz)]
      n <- length(zz)
      if (n < 2) {
        return(c(r = NA, statistic = NA, df = NA, p_val = NA, n_samples = n, frac = NA))
      }
      zbar <- mean(zz)
      tt <- zbar / (stats::sd(zz) / sqrt(n))
      c(
        r = tanh(zbar), statistic = tt, df = n - 1, p_val = 2 * stats::pt(-abs(tt), n - 1),
        n_samples = n, frac = mean(sign(zz) == sign(zbar))
      )
    }))
    r_pooled <- suppressWarnings(
      stats::cor(tval[used], MEs[used, , drop = FALSE], method = cor_method)
    )[1, ]
    eta2 <- NA_real_
  } else {
    # level means per sample (levels with >= 3 cells), two-way ANOVA sample + level
    lv <- factor(tval)
    res <- t(vapply(mods, function(m) {
      cell_means <- do.call(rbind, lapply(names(by_sample), function(s) {
        i <- by_sample[[s]]
        n_lv <- table(lv[i])
        keep_lv <- names(n_lv)[n_lv >= 3]
        if (length(keep_lv) < 2) {
          return(NULL)
        }
        mu <- tapply(MEs[i, m], lv[i], mean)[keep_lv]
        data.frame(sample = s, level = keep_lv, score = as.numeric(mu))
      }))
      eta_s <- vapply(by_sample, function(i) eta_squared(MEs[i, m], lv[i]), numeric(1))
      n <- if (is.null(cell_means)) 0 else length(unique(cell_means$sample))
      if (n < 2 || length(unique(cell_means$level)) < 2) {
        return(c(statistic = NA, df = NA, p_val = NA, n_samples = n, eta2 = NA))
      }
      fit <- stats::lm(score ~ sample + level, data = cell_means)
      av <- stats::anova(fit)
      if (av['Residuals', 'Df'] < 1) {
        return(c(statistic = NA, df = NA, p_val = NA, n_samples = n, eta2 = NA))
      }
      c(
        statistic = av['level', 'F value'], df = av['Residuals', 'Df'],
        p_val = av['level', 'Pr(>F)'], n_samples = n, eta2 = mean(eta_s, na.rm = TRUE)
      )
    }, numeric(5)))
    eta2 <- res[, 'eta2']
    res <- cbind(res, r = NA, frac = NA)
    r_pooled <- NA_real_
  }

  data.frame(
    module = mods,
    type = coded$type,
    contrast = coded$contrast,
    r = unname(res[, 'r']),
    eta2 = unname(eta2),
    statistic = unname(res[, 'statistic']),
    df = unname(res[, 'df']),
    p_val = unname(res[, 'p_val']),
    n_samples = as.integer(res[, 'n_samples']),
    n_cells = length(used),
    frac_same_sign = unname(res[, 'frac']),
    r_pooled = unname(r_pooled),
    stringsAsFactors = FALSE
  )
}


# ---- shared helpers ------------------------------------------------------------------------

# Trait type and numeric coding: numeric as is, two levels as 0/1 (second level = 1),
# more levels as a factor.
code_trait <- function(v) {
  if (is.numeric(v)) {
    type <- if (length(unique(v[!is.na(v)])) > 1) 'numeric' else 'constant'
    return(list(type = type, value = as.numeric(v), contrast = NA_character_))
  }
  lv <- if (is.factor(v)) levels(droplevels(v)) else sort(unique(as.character(v[!is.na(v)])))
  if (length(lv) < 2) {
    return(list(type = 'constant', value = NULL, contrast = NA_character_))
  }
  if (length(lv) == 2) {
    return(list(
      type = 'binary', value = as.numeric(as.character(v) == lv[2]),
      contrast = paste(lv[2], 'vs', lv[1])
    ))
  }
  list(type = 'categorical', value = factor(as.character(v), levels = lv), contrast = NA_character_)
}


eta_squared <- function(y, g) {
  g <- droplevels(g)
  if (nlevels(g) < 2 || stats::var(y) == 0) {
    return(NA_real_)
  }
  ss_between <- sum(tapply(y, g, function(v) length(v) * (mean(v) - mean(y))^2))
  ss_between / sum((y - mean(y))^2)
}


check_columns <- function(meta, cols, where) {
  missing_cols <- setdiff(cols, colnames(meta))
  if (length(missing_cols) > 0) {
    stop('Column(s) not found in ', where, ': ', paste(missing_cols, collapse = ', '))
  }
}


check_trait_classes <- function(meta, traits) {
  ok <- vapply(traits, function(tr) {
    v <- meta[[tr]]
    is.numeric(v) || is.factor(v) || is.character(v) || is.logical(v)
  }, logical(1))
  if (!all(ok)) {
    stop(
      'Trait(s) ', paste(traits[!ok], collapse = ', '),
      ' must be numeric, logical, factor or character.'
    )
  }
}


# Combine per-test results, add FDR within each group and module colors, report skipped tests.
mtc_finish <- function(results, skipped, colors, module_order) {
  if (length(skipped) > 0) {
    warning(
      'Skipped ', length(skipped), ' group / trait combination(s):\n  ',
      paste(skipped, collapse = '\n  '),
      call. = FALSE
    )
  }
  if (length(results) == 0) {
    stop('No group / trait combination could be tested.')
  }
  results <- do.call(rbind, results)
  results$p_val_adj <- stats::ave(results$p_val, results$group, FUN = function(p) {
    stats::p.adjust(p, method = 'BH')
  })
  results$color <- NA_character_
  if (!is.null(colors)) {
    colors <- stats::setNames(as.character(colors), module_order)
    results$color <- unname(colors[results$module])
  }
  cols <- c(
    'group', 'trait', 'module', 'type', 'contrast', 'r', 'eta2', 'statistic', 'df',
    'p_val', 'p_val_adj', 'n_samples', 'n_cells', 'frac_same_sign', 'r_pooled', 'color'
  )
  results <- results[, intersect(cols, colnames(results))]
  rownames(results) <- NULL
  results
}


#' PlotModuleTraitCorrelation
#'
#' Plots the results of [ModuleTraitCorrelation()] as heatmaps of modules x
#' traits, one per group.
#'
#' @param x The object [ModuleTraitCorrelation()] was run on (a
#'   MultiAssayExperiment, a SummarizedExperiment of pseudobulk scores or a
#'   Seurat object), or the results data frame from
#'   [GetModuleTraitCorrelation()].
#' @param high_color color for positive correlation
#' @param mid_color color for zero correlation
#' @param low_color color for negative correlation
#' @param label which statistic to label in each cell of the heatmap: 'pval',
#'   'fdr', or NULL (default) for no labels
#' @param label_symbol show the labels as 'stars' or as 'numeric'
#' @param plot_max maximum value of correlation to show on the colorbar
#' @param text_size size of the labels
#' @param text_color color of the text labels
#' @param text_digits how many digits to show in the text labels
#' @param combine logical determining whether to plot as one combined plot
#'   (TRUE) or to return individual plots as a list (FALSE)
#' @param wgcna_name For a Seurat object: the name of the hdWGCNA experiment.
#'   Defaults to the active experiment.
#' @param experiment For a MultiAssayExperiment: the score experiment holding
#'   the results. Default `'modules'`.
#'
#' @details
#' Numeric and binary traits are colored by their correlation `r`. Binary
#' traits are labelled with their contrast (for example "condition: disease vs
#' control": red means higher in disease). Categorical traits with more than
#' two levels have no correlation: their tiles are left blank and a dot sized
#' by eta squared shows how much of the module's variance they explain.
#'
#' @return If \code{combine = TRUE}, a patchwork object stacking one heatmap per
#'   group above a module color bar; otherwise a named list of ggplot objects.
#' @keywords scRNA-seq
#' @export
PlotModuleTraitCorrelation <- function(
  x,
  high_color = 'red',
  mid_color = 'grey90',
  low_color = 'blue',
  label = NULL,
  label_symbol = 'stars',
  plot_max = NULL,
  text_size = 2,
  text_color = 'black',
  text_digits = 3,
  combine = TRUE,
  wgcna_name = NULL,
  experiment = 'modules'
) {
  res <- if (is.data.frame(x)) x else GetModuleTraitCorrelation(x, wgcna_name, experiment)
  if (is.null(res)) {
    stop('No module-trait correlation results found. Run ModuleTraitCorrelation() first.')
  }
  if (!is.data.frame(res)) {
    stop(
      'These module-trait correlation results come from an older version of hdWGCNA. ',
      'Re-run ModuleTraitCorrelation().'
    )
  }
  if (!is.null(label) && !(label %in% c('pval', 'fdr'))) {
    stop("label must be 'pval', 'fdr' or NULL.")
  }
  if (!(label_symbol %in% c('stars', 'numeric'))) {
    stop('Invalid input for label_symbol. Valid choices are stars or numeric.')
  }

  # module order and colors
  mod_levels <- unique(res$module)
  res$module <- factor(res$module, levels = mod_levels)
  mod_colors <- res$color[match(mod_levels, res$module)]
  has_colors <- !anyNA(mod_colors)

  # trait labels: binary traits show their contrast
  res$trait_label <- ifelse(
    res$type == 'binary', paste0(res$trait, ': ', res$contrast),
    ifelse(res$type == 'categorical', paste0(res$trait, ' (η²)'), res$trait)
  )
  res$trait_label <- factor(res$trait_label, levels = rev(unique(res$trait_label)))

  # labels
  if (!is.null(label)) {
    p <- if (label == 'fdr') res$p_val_adj else res$p_val
    res$significance <- if (label_symbol == 'stars') {
      gtools::stars.pval(p)
    } else {
      ifelse(!is.na(p) & p <= 0.05, formatC(p, digits = text_digits), '')
    }
    res$significance[is.na(p)] <- ''
  }

  max_plot <- plot_max %||% max(abs(res$r), na.rm = TRUE)
  if (!is.finite(max_plot) || max_plot == 0) {
    max_plot <- 1
  }
  res$r_plot <- pmax(pmin(res$r, max_plot), -max_plot)
  max_eta <- max(c(res$eta2, 0), na.rm = TRUE)

  plot_list <- list()
  for (cur_group in unique(res$group)) {
    plot_df <- res[res$group == cur_group, , drop = FALSE]
    p <- ggplot(plot_df, aes(x = module, y = trait_label)) +
      geom_tile(aes(fill = r_plot)) +
      scale_fill_gradient2(
        limits = c(-max_plot, max_plot),
        high = high_color, mid = mid_color, low = low_color, na.value = 'white',
        guide = guide_colorbar(ticks = FALSE, barwidth = 16, barheight = 0.5)
      ) +
      ggplot2::scale_x_discrete(drop = FALSE) +
      RotatedAxis() +
      xlab('') +
      ylab('') +
      ggtitle(cur_group) +
      theme(
        plot.title = element_text(hjust = 0.5),
        axis.line = element_blank(),
        axis.ticks.y = element_blank(),
        legend.title = element_blank(),
        legend.position = 'bottom'
      )

    categorical <- plot_df[plot_df$type == 'categorical' & !is.na(plot_df$eta2), , drop = FALSE]
    if (nrow(categorical) > 0) {
      p <- p +
        geom_point(data = categorical, aes(size = eta2), color = 'grey30') +
        ggplot2::scale_size_area(
          max_size = 4, limits = c(0, max(max_eta, 1e-6)), name = 'η²'
        )
    }
    if (!is.null(label)) {
      p <- p + geom_text(aes(label = significance), color = text_color, size = text_size)
    }
    plot_list[[cur_group]] <- p
  }

  if (!combine) {
    return(plot_list)
  }

  for (i in seq_along(plot_list)) {
    plot_list[[i]] <- plot_list[[i]] +
      ylab(names(plot_list)[i]) +
      theme(
        plot.margin = margin(t = 0, r = 0, b = 0, l = 0),
        axis.title.x = element_blank(),
        plot.title = element_blank(),
        axis.text.x = if (has_colors) element_blank() else element_text(angle = 45, hjust = 1),
        axis.ticks = element_blank(),
        axis.title.y = element_text(angle = 0, vjust = 0.5)
      )
  }

  heights <- rep(1, length(plot_list))
  if (has_colors) {
    colorbar <- data.frame(module = factor(mod_levels, levels = mod_levels), var = 1) %>%
      ggplot(aes(x = module, y = var, fill = module)) +
      geom_tile() +
      scale_fill_manual(values = stats::setNames(mod_colors, mod_levels)) +
      NoLegend() +
      RotatedAxis() +
      theme(
        plot.title = element_blank(),
        axis.line = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.y = element_blank(),
        axis.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0)
      )
    plot_list[['module']] <- colorbar
    heights <- c(heights, 0.15)
  }

  wrap_plots(plot_list, ncol = 1) +
    plot_layout(guides = 'collect', heights = heights) +
    plot_annotation(
      theme = theme(legend.position = 'bottom', legend.justification = 0.5)
    )
}
