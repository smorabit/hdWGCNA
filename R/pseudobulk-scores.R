#' PseudobulkModuleScores
#'
#' Scores co-expression modules (or any weighted gene sets) in each pseudobulk
#' sample and stores the scores next to the pseudobulk expression in a
#' MultiAssayExperiment.
#'
#' @param pseudobulk A SummarizedExperiment of pseudobulk expression from
#'   [AggregatePseudobulk()] (usually after [NormalizeCounts()]), or a
#'   MultiAssayExperiment returned by an earlier call of this function.
#' @param modules A data frame with one row per gene and module, with columns
#'   `gene_name` and `module`, for example from [GetModules()] or
#'   `GetHubGenes(n_hubs = Inf)`. Optional columns: `color` (stored for
#'   plotting), the weight column named by `weight_col`, and `network` when the
#'   table combines modules from several hdWGCNA networks.
#' @param method Scoring method: `'ulm'` (default, univariate linear model,
#'   computed by hdWGCNA; identical to decoupleR's `run_ulm()` with
#'   `background = 'all'`); another
#'   decoupleR method (requires the decoupleR package): `'mlm'`, `'wmean'`,
#'   `'wsum'`, `'viper'`, `'aucell'`, `'gsva'`, `'ora'`, `'fgsea'`, `'udt'` or
#'   `'mdt'`; `'eigengene'` for module eigengenes
#'   computed on the pseudobulk expression with [WGCNA::moduleEigengenes()]; or
#'   `'average_ME'` to average single-cell module eigengenes over the cells of
#'   each pseudobulk.
#' @param assay_name Name of the expression assay to score (for example
#'   `'logCPM'` or `'VST'`). Required for the decoupleR methods and
#'   `'eigengene'`; not used for `'average_ME'`.
#' @param weight_col Column of `modules` used as gene weights by the decoupleR
#'   methods (the "mode of regulation"). Default `'kME'`. If `modules` has no
#'   `kME` column but has the `kME_<module>` columns from [GetModules()], each
#'   gene's kME in its own module is used. Set to NULL to weight all genes
#'   equally.
#' @param n_genes If set, only the top `n_genes` genes of each module by weight
#'   are used. Default NULL (all genes).
#' @param MEs For `method = 'average_ME'`: a cells x modules matrix or data
#'   frame of single-cell module eigengenes, for example
#'   `GetMEs(seurat_obj, harmonized = TRUE)`.
#' @param split.by For `method = 'eigengene'`: optional colData column (for
#'   example cell type). Eigengenes are then computed separately within each
#'   level, so they describe variation between samples rather than between
#'   cell types.
#' @param background For `method = 'ulm'`: the genes each module is compared
#'   with. `'grey'` (default) compares it with the grey (unassigned) genes of
#'   its network, which passed the same gene selection as the module genes and
#'   so have similar expression levels; networks with fewer than 200 grey genes
#'   in the data (or none in `modules`) use `'non_module'` instead, with a
#'   message. `'non_module'` leaves out the genes of the other modules of the
#'   same network, so that a module is compared with all genes outside the
#'   network's modules; `'all'` compares with all other genes, as decoupleR's
#'   `run_ulm()` does.
#'   Advanced: a character vector of gene names (for example housekeeping or
#'   expression-matched control genes) is used as the background of every
#'   module, leaving out genes of the other modules of the same network. See
#'   Details.
#' @param statistic For decoupleR methods that return several statistics (for
#'   example `'wmean'` returns `wmean`, `norm_wmean` and `corr_wmean`), the one
#'   to keep. Default: the statistic named like the method.
#' @param experiment Name of the score experiment in the MultiAssayExperiment.
#'   Default `'modules'`. Use another name to score unrelated gene sets (for
#'   example `'hallmarks'`).
#' @param new_assay_name Name of the score assay. Default: the method name.
#' @param rna_experiment Name of the expression experiment. Default `'RNA'`.
#' @param exclude_grey Remove the grey module (unassigned genes). Default TRUE.
#' @param ... Additional arguments passed to the decoupleR method, for example
#'   `minsize` (minimum number of module genes in the data, default 5; also
#'   accepted by `'ulm'`).
#'
#' @return A MultiAssayExperiment with one column per pseudobulk and the shared
#'   pseudobulk metadata as colData, containing:
#'   - the expression experiment (`rna_experiment`), unchanged;
#'   - the score experiment (`experiment`), a SummarizedExperiment with one row
#'     per module and one assay per scoring method. Its rowData holds the
#'     module, network, color and the number of genes scored, and
#'     `metadata()$scores` records the parameters used for each assay.
#'
#' Calling the function again on the result adds another assay (another method)
#' to the same experiment, or a new experiment for a different gene set table.
#'
#' @details
#' The decoupleR methods treat each module as a gene set whose genes are
#' weighted by `weight_col` (kME by default, so hub genes count more). For
#' `'ulm'`, the score of a module in a pseudobulk is the t-value of a linear
#' regression of the expression of all genes on the module weights (0 for genes
#' outside the module), as in decoupleR (Badia-i-Mompel et al. 2022). By
#' default (`background = 'grey'`), only the module's genes and the grey genes
#' of its network enter this regression. When
#' `modules` has a `network` column, the methods are run separately for each
#' network, so that multivariate methods such as `'mlm'` are not fitted on
#' overlapping modules from different networks. Module names must be unique
#' across networks.
#'
#' With `background = 'all'`, a strong change in one module also shifts the
#' scores of every other module: if module A goes up in a condition, the
#' background that module B is compared with goes up too, and B looks lower
#' although its genes did not change. In a simulation where one module of 50
#' genes (5% of genes) went up 2.5-fold, two unchanged modules came out as
#' significantly lower in [FindPseudobulkDMEs()] (p = 4e-4 and 0.01); with
#' `background = 'non_module'` they did not (p = 0.09 and 0.5), and the changed
#' module was found as before. Genes that change but belong to no module can
#' still shift the background.
#'
#' With `background = 'grey'`, every module is compared with the same set of
#' genes, the grey genes of its network. These are expressed at levels similar
#' to the module genes, whereas the `'non_module'` background is mostly genes
#' outside the network, many of them lowly expressed. In real data (four
#' datasets, one module raised 2-fold), the grey background gave the fewest
#' false positives in the unchanged modules (about 5%, against 9% for
#' `'non_module'` and 10% for `'all'`). The grey genes are taken from `modules`
#' (as returned by [GetModules()]; they are used as background even with
#' `exclude_grey = TRUE`). Scores computed from 200 random grey genes
#' correlated 0.96-0.98 with scores from all grey genes, hence the fallback to
#' `'non_module'` below 200 grey genes; networks that fell back are recorded in
#' `metadata()$scores` of the score experiment. A custom background given as
#' gene names gives a warning below 200 genes; the background genes found in
#' the data are recorded in the same place.
#'
#' Both the grey and the `'non_module'` backgrounds are sensitive to genes
#' outside the modules that shift together in one direction (for example many
#' genes induced by the condition): the module then looks lower relative to
#' its background.
#'
#' The `'eigengene'` and `'average_ME'` scores, and the mean expression of
#' module genes, are affected by a related effect of library-size
#' normalization: when many counts go to the genes of one module, the CPM of all
#' other genes goes down. [NormalizeCounts()] with `method = 'TMM'` corrects
#' for this.
#'
#' The `'eigengene'` method reproduces running [WGCNA::moduleEigengenes()] on
#' each module's genes across the pseudobulks (scaled data, sign aligned with
#' the module's average expression).
#'
#' The `'average_ME'` method needs the cell membership recorded by
#' [AggregatePseudobulk()].
#'
#' Modules that a method cannot score (for example decoupleR drops modules with
#' fewer than `minsize` genes in the data) get NA scores, with a message.
#'
#' @seealso [AggregatePseudobulk()], [NormalizeCounts()]
#'
#' @export
PseudobulkModuleScores <- function(
  pseudobulk,
  modules,
  method = 'ulm',
  assay_name = NULL,
  weight_col = 'kME',
  n_genes = NULL,
  MEs = NULL,
  split.by = NULL,
  background = c('grey', 'non_module', 'all'),
  statistic = NULL,
  experiment = 'modules',
  new_assay_name = NULL,
  rna_experiment = 'RNA',
  exclude_grey = TRUE,
  ...
) {
  decoupler_methods <- c(
    'ulm', 'mlm', 'wmean', 'wsum', 'viper', 'aucell', 'gsva', 'ora', 'fgsea', 'udt', 'mdt'
  )
  if (!(length(method) == 1 && method %in% c(decoupler_methods, 'eigengene', 'average_ME'))) {
    stop(
      "method must be one of the decoupleR methods (", paste(decoupler_methods, collapse = ', '),
      "), 'eigengene' or 'average_ME'."
    )
  }
  background_genes <- NULL
  keywords <- c('grey', 'non_module', 'all')
  if (identical(background, keywords)) {
    background <- 'grey'
  } else if (!(is.character(background) && length(background) == 1 && background %in% keywords)) {
    if (!is.character(background) || length(background) < 2 || anyNA(background)) {
      stop(
        "background must be 'grey', 'non_module', 'all' or a character vector of gene names."
      )
    }
    if (method != 'ulm') {
      stop("A custom background (gene names) is only used with method = 'ulm'.")
    }
    background_genes <- unique(background)
    background <- 'custom'
  }
  if (is.null(new_assay_name)) {
    new_assay_name <- method
  }

  # ---- inputs: the pseudobulk expression, and any existing MultiAssayExperiment ----
  if (inherits(pseudobulk, 'MultiAssayExperiment')) {
    mae <- pseudobulk
    if (!(rna_experiment %in% names(mae))) {
      stop("Experiment '", rna_experiment, "' not found. Experiments: ", paste(names(mae), collapse = ', '))
    }
    se <- mae[[rna_experiment]]
  } else if (inherits(pseudobulk, 'SummarizedExperiment')) {
    mae <- NULL
    se <- pseudobulk
  } else {
    stop('pseudobulk must be a SummarizedExperiment (from AggregatePseudobulk) or a MultiAssayExperiment.')
  }

  grey <- NULL
  if (method == 'ulm' && background == 'grey') {
    grey <- pseudobulk_grey_genes(modules)
  }
  modules <- pseudobulk_gene_sets(modules, weight_col, n_genes, exclude_grey)

  # ---- scores: modules x pseudobulks ----
  if (method %in% decoupler_methods || method == 'eigengene') {
    if (is.null(assay_name)) {
      stop("assay_name is required for method = '", method, "' (for example 'logCPM' or 'VST').")
    }
    if (!(assay_name %in% SummarizedExperiment::assayNames(se))) {
      stop(
        "Assay '", assay_name, "' not found. Assays: ",
        paste(SummarizedExperiment::assayNames(se), collapse = ', ')
      )
    }
    X <- as.matrix(SummarizedExperiment::assay(se, assay_name))
  }
  scores <- switch(method,
    eigengene = pseudobulk_eigengenes(X, modules, se, split.by),
    average_ME = pseudobulk_average_MEs(se, modules, MEs),
    ulm = pseudobulk_ulm(
      X, modules, background = background, grey = grey, background_genes = background_genes, ...
    ),
    pseudobulk_decoupler(X, modules, method, statistic, ...)
  )

  missing <- rownames(scores)[rowSums(!is.na(scores)) == 0]
  if (length(missing) > 0) {
    message(
      length(missing), ' module(s) could not be scored and have NA scores: ',
      paste(utils::head(missing, 10), collapse = ', '), if (length(missing) > 10) ', ...'
    )
  }

  params <- list(
    method = method, assay_name = assay_name, weight_col = weight_col, n_genes = n_genes,
    split.by = split.by, statistic = statistic,
    background = if (method == 'ulm') background else NULL,
    grey_fallback = if (method == 'ulm' && background == 'grey') attr(scores, 'grey_fallback'),
    background_genes = if (!is.null(background_genes)) intersect(background_genes, rownames(X))
  )
  store_pseudobulk_scores(mae, se, scores, modules, experiment, new_assay_name, rna_experiment, params)
}


# Grey (unassigned) genes of a module table, for ulm with background = 'grey' (NULL if none).
pseudobulk_grey_genes <- function(modules) {
  if (!is.data.frame(modules) || !all(c('gene_name', 'module') %in% colnames(modules))) {
    stop("modules must be a data frame with columns 'gene_name' and 'module'.")
  }
  is_grey <- as.character(modules$module) == 'grey'
  if (!any(is_grey)) {
    return(NULL)
  }
  network <- NA_character_
  if ('network' %in% colnames(modules)) {
    network <- as.character(modules$network[is_grey])
  }
  data.frame(gene_name = as.character(modules$gene_name[is_grey]), network = network)
}


# Checks and tidies the gene set table: gene_name, module, weight, plus color and network
# when present. Takes each gene's own-module kME from GetModules()-style kME_<module> columns.
pseudobulk_gene_sets <- function(modules, weight_col, n_genes, exclude_grey) {
  if (!is.data.frame(modules) || !all(c('gene_name', 'module') %in% colnames(modules))) {
    stop("modules must be a data frame with columns 'gene_name' and 'module'.")
  }
  modules <- as.data.frame(modules)
  modules$gene_name <- as.character(modules$gene_name)
  modules$module <- as.character(modules$module)
  if (exclude_grey) {
    modules <- modules[modules$module != 'grey', , drop = FALSE]
  }
  if (nrow(modules) == 0) {
    stop('No modules to score.')
  }

  if (is.null(weight_col)) {
    modules$weight <- 1
  } else if (weight_col %in% colnames(modules)) {
    modules$weight <- as.numeric(modules[[weight_col]])
  } else if (weight_col == 'kME' && all(paste0('kME_', unique(modules$module)) %in% colnames(modules))) {
    kme_cols <- paste0('kME_', modules$module)
    modules$weight <- vapply(
      seq_len(nrow(modules)), function(i) as.numeric(modules[i, kme_cols[i]]), numeric(1)
    )
  } else {
    stop(
      "Weight column '", weight_col, "' not found in modules. Run ModuleConnectivity() for kMEs, ",
      "or set weight_col = NULL to weight all genes equally."
    )
  }
  if (any(is.na(modules$weight))) {
    stop('The gene weights contain NA values.')
  }

  if (!is.null(n_genes)) {
    modules <- modules[order(modules$module, -modules$weight), , drop = FALSE]
    rank <- stats::ave(seq_len(nrow(modules)), modules$module, FUN = seq_along)
    modules <- modules[rank <= n_genes, , drop = FALSE]
  }

  if (!('network' %in% colnames(modules))) {
    modules$network <- NA_character_
  }
  modules$network <- as.character(modules$network)
  dup <- tapply(modules$network, modules$module, function(x) length(unique(x)) > 1)
  if (any(dup)) {
    stop(
      'Module names must be unique across networks; found in several networks: ',
      paste(names(dup)[dup], collapse = ', ')
    )
  }
  modules
}


# Univariate linear model (ulm) scores, reimplementing decoupleR::run_ulm(): for each module
# and sample, the t-value of regressing the expression of the genes on the module weights
# (0 outside the module). This equals the correlation r between weights and expression,
# scaled to a t-statistic. With background = 'all', all genes are used (as decoupleR); with
# 'non_module', the genes of the other modules of the same network are left out of each
# module's regression; with 'grey', only the module's own genes and the grey genes of its
# network (data frame `grey`: gene_name, network) are used; with 'custom', the module's own
# genes and `background_genes`, without the genes of other modules of the same network.
# Modules with fewer than minsize
# genes in the data are not scored (NA).
pseudobulk_ulm <- function(X, modules, minsize = 5, background = 'all', grey = NULL,
                           background_genes = NULL, min_grey = 200) {
  if (any(!is.finite(X))) {
    stop('The expression assay contains NA or infinite values.')
  }
  mods <- unique(modules$module)
  scores <- matrix(NA_real_, length(mods), ncol(X), dimnames = list(mods, colnames(X)))

  in_data <- modules[modules$gene_name %in% rownames(X), , drop = FALSE]
  n_in_data <- table(factor(in_data$module, levels = mods))
  scored <- mods[n_in_data >= minsize]
  if (length(scored) == 0) {
    return(scores)
  }
  scored_genes <- in_data[in_data$module %in% scored, , drop = FALSE]

  # genes x modules weight matrix, 0 for genes outside a module
  W <- matrix(0, nrow(X), length(scored), dimnames = list(rownames(X), scored))
  W[cbind(match(scored_genes$gene_name, rownames(X)), match(scored_genes$module, scored))] <-
    scored_genes$weight

  if (background == 'all') {
    df <- nrow(X) - 2
    r <- stats::cor(W, X)
    scores[scored, ] <- r * sqrt(df / ((1 - r + 1e-20) * (1 + r + 1e-20)))
    return(scores)
  }

  network <- ifelse(is.na(in_data$network), '', in_data$network)
  mod_network <- network[match(scored, in_data$module)]
  fallback <- character(0)
  K <- if (background == 'grey') {
    # grey genes in the data per network; networks with fewer than min_grey fall back to
    # 'non_module'
    grey_net <- if (is.null(grey)) character(0) else ifelse(is.na(grey$network), '', grey$network)
    in_x <- if (is.null(grey)) logical(0) else grey$gene_name %in% rownames(X)
    nets <- unique(mod_network)
    n_grey <- vapply(nets, function(nt) sum(in_x[grey_net == nt]), numeric(1))
    fallback <- nets[n_grey < min_grey]
    keep <- ulm_keep_non_module(rownames(X), in_data, scored, network, mod_network)
    use_grey <- !(mod_network %in% fallback)
    if (any(use_grey)) {
      keep[, use_grey] <- ulm_keep_grey(
        rownames(X), in_data, scored[use_grey], mod_network[use_grey], grey
      )
    }
    if (length(fallback) > 0) {
      labels <- ifelse(fallback == '', 'the network', paste0("network '", fallback, "'"))
      message(
        'Fewer than ', min_grey, ' grey genes in the data for ', paste(labels, collapse = ', '),
        ' (', paste(n_grey[n_grey < min_grey], collapse = ', '), "); using background = ",
        "'non_module' there instead."
      )
    }
    keep
  } else {
    keep_nm <- ulm_keep_non_module(rownames(X), in_data, scored, network, mod_network)
    if (background == 'custom') {
      bg <- setdiff(intersect(background_genes, rownames(X)), in_data$gene_name)
      if (length(bg) < 10) {
        stop(
          'Only ', length(bg), ' of the background genes are in the data and outside the ',
          'modules; at least 10 are needed.', call. = FALSE
        )
      }
      if (length(bg) < 200) {
        warning(
          'Few background genes in the data (', length(bg), '); the module scores will be noisy.',
          call. = FALSE
        )
      }
      own <- matrix(FALSE, nrow(X), length(scored))
      own_idx <- cbind(match(scored_genes$gene_name, rownames(X)), match(scored_genes$module, scored))
      own[own_idx] <- TRUE
      keep_nm <- keep_nm * (rownames(X) %in% background_genes | own)
    }
    keep_nm
  }

  # correlation over the kept genes of each module, from sums (the weights are 0 on the
  # genes that are not kept, so the weight sums are unchanged)
  n_k <- colSums(K)
  sx <- crossprod(K, X)
  sxx <- crossprod(K, X^2)
  swx <- crossprod(W, X)
  sw <- colSums(W)
  sww <- colSums(W^2)
  cov_wx <- swx / n_k - (sw / n_k) * sx / n_k
  var_w <- sww / n_k - (sw / n_k)^2
  var_x <- sxx / n_k - (sx / n_k)^2
  r <- cov_wx / sqrt(pmax(var_w, 0) * pmax(var_x, 0))
  df <- n_k - 2
  scores[scored, ] <- r * sqrt(df / ((1 - r + 1e-20) * (1 + r + 1e-20)))
  attr(scores, 'grey_fallback') <- fallback
  scores
}



# genes x modules 0/1 matrix of the genes in each module's ulm regression with
# background = 'non_module': all genes except those of the other modules of the same
# network (grey is background); genes also in the module itself are kept.
ulm_keep_non_module <- function(genes, in_data, scored, network, mod_network) {
  is_module <- in_data$module != 'grey'
  module_genes <- in_data$gene_name[is_module]
  module_network <- network[is_module]
  module_name <- in_data$module[is_module]
  K <- vapply(seq_along(scored), function(k) {
    other <- module_genes[module_name != scored[k] & module_network == mod_network[k]]
    own <- in_data$gene_name[in_data$module == scored[k]]
    !(genes %in% setdiff(other, own))
  }, logical(length(genes)))
  matrix(K * 1, nrow = length(genes), dimnames = list(genes, scored))
}


# genes x modules 0/1 matrix with background = 'grey': each module's own genes plus the
# grey (unassigned) genes of its network.
ulm_keep_grey <- function(genes, in_data, scored, mod_network, grey) {
  grey_network <- ifelse(is.na(grey$network), '', grey$network)
  K <- vapply(seq_along(scored), function(k) {
    own <- in_data$gene_name[in_data$module == scored[k]]
    bg <- grey$gene_name[grey_network == mod_network[k]]
    genes %in% c(own, bg)
  }, logical(length(genes)))
  matrix(K * 1, nrow = length(genes), dimnames = list(genes, scored))
}

# decoupleR scores, run once per network.
pseudobulk_decoupler <- function(X, modules, method, statistic, ...) {
  check_suggests('decoupleR', feature = paste0("PseudobulkModuleScores(method = '", method, "')"))
  run_fn <- switch(method,
    mlm = decoupleR::run_mlm, wmean = decoupleR::run_wmean,
    wsum = decoupleR::run_wsum, viper = decoupleR::run_viper, aucell = decoupleR::run_aucell,
    gsva = decoupleR::run_gsva, ora = decoupleR::run_ora, fgsea = decoupleR::run_fgsea,
    udt = decoupleR::run_udt, mdt = decoupleR::run_mdt
  )
  statistic <- statistic %||% method
  mods <- unique(modules$module)
  scores <- matrix(NA_real_, length(mods), ncol(X), dimnames = list(mods, colnames(X)))

  networks <- unique(modules$network)
  for (cur_net in networks) {
    net <- modules[modules$network %in% cur_net, c('module', 'gene_name', 'weight')]
    args <- list(mat = X, network = net, .source = 'module', .target = 'gene_name', ...)
    if ('.mor' %in% names(formals(run_fn))) {
      args$.mor <- 'weight'
    }
    res <- do.call(run_fn, args)
    if (!(statistic %in% res$statistic)) {
      stop(
        "Statistic '", statistic, "' not returned by decoupleR method '", method, "'. Available: ",
        paste(unique(res$statistic), collapse = ', ')
      )
    }
    res <- res[res$statistic == statistic, , drop = FALSE]
    scores[cbind(match(res$source, mods), match(res$condition, colnames(X)))] <- res$score
  }
  scores
}


# Module eigengenes on the pseudobulk expression, optionally within each level of split.by.
pseudobulk_eigengenes <- function(X, modules, se, split.by) {
  mods <- unique(modules$module)
  scores <- matrix(NA_real_, length(mods), ncol(X), dimnames = list(mods, colnames(X)))

  if (is.null(split.by)) {
    col_groups <- list(all = colnames(X))
  } else {
    cd <- SummarizedExperiment::colData(se)
    if (!(split.by %in% colnames(cd))) {
      stop("split.by column '", split.by, "' not found in the pseudobulk colData.")
    }
    col_groups <- split(colnames(X), as.character(cd[[split.by]]))
  }

  for (cur_cols in col_groups) {
    if (length(cur_cols) < 3) {
      warning('Skipping a split.by group with fewer than 3 pseudobulks.', call. = FALSE)
      next
    }
    cur_X <- X[, cur_cols, drop = FALSE]
    cur_X <- cur_X[zero_variance_genes(cur_X, invert = TRUE), , drop = FALSE]
    for (cur_mod in mods) {
      genes <- intersect(modules$gene_name[modules$module == cur_mod], rownames(cur_X))
      if (length(genes) < 2) {
        next
      }
      colors <- rep(cur_mod, length(genes))
      ME <- WGCNA::moduleEigengenes(t(cur_X[genes, , drop = FALSE]), colors = colors)$eigengenes
      scores[cur_mod, cur_cols] <- ME[[1]]
    }
  }
  scores
}


# Mean single-cell module eigengene over the cells of each pseudobulk.
pseudobulk_average_MEs <- function(se, modules, MEs) {
  if (is.null(MEs)) {
    stop("MEs is required for method = 'average_ME', for example MEs = GetMEs(seurat_obj, harmonized = TRUE).")
  }
  cells <- S4Vectors::metadata(se)$pseudobulk$cells
  if (is.null(cells)) {
    stop(
      "method = 'average_ME' needs the cell membership recorded by AggregatePseudobulk() ",
      'in metadata(se)$pseudobulk$cells. Rebuild the pseudobulks with the current AggregatePseudobulk().'
    )
  }
  MEs <- as.matrix(MEs)
  mods <- intersect(unique(modules$module), colnames(MEs))
  if (length(mods) == 0) {
    stop('None of the modules are columns of MEs.')
  }
  cells <- cells[cells %in% colnames(se)]
  common <- intersect(names(cells), rownames(MEs))
  if (length(common) == 0) {
    stop('None of the pseudobulk cells are rows of MEs (check that the cell names match).')
  }
  if (length(common) < length(cells)) {
    message(length(cells) - length(common), ' pseudobulk cells are missing from MEs and were ignored.')
  }
  sums <- rowsum(MEs[common, mods, drop = FALSE], cells[common])
  n <- as.vector(table(cells[common])[rownames(sums)])
  avg <- t(sums / n)

  all_mods <- unique(modules$module)
  scores <- matrix(NA_real_, length(all_mods), ncol(se), dimnames = list(all_mods, colnames(se)))
  scores[rownames(avg), colnames(avg)] <- avg
  scores
}


# Adds the scores as an assay of the score experiment, creating the MultiAssayExperiment
# (layout: one column per pseudobulk, shared colData) and the experiment as needed.
store_pseudobulk_scores <- function(mae, se, scores, modules, experiment, new_assay_name,
                                    rna_experiment, params) {
  if (experiment == rna_experiment) {
    stop('experiment and rna_experiment must have different names.')
  }
  scores <- scores[, colnames(se), drop = FALSE]
  if (is.null(mae)) {
    experiments <- list(se)
    names(experiments) <- rna_experiment
    mae <- MultiAssayExperiment::MultiAssayExperiment(
      experiments = experiments,
      colData = SummarizedExperiment::colData(se)
    )
  }

  if (experiment %in% names(mae)) {
    score_se <- mae[[experiment]]
    if (!identical(rownames(score_se), rownames(scores)) || !identical(colnames(score_se), colnames(scores))) {
      stop(
        "Experiment '", experiment, "' already holds scores for a different set of modules or ",
        'pseudobulks. Use another experiment name.'
      )
    }
    if (new_assay_name %in% SummarizedExperiment::assayNames(score_se)) {
      message("Replacing the existing '", new_assay_name, "' assay in experiment '", experiment, "'.")
    }
    SummarizedExperiment::assay(score_se, new_assay_name, withDimnames = FALSE) <- scores
    S4Vectors::metadata(score_se)$scores[[new_assay_name]] <- params
    mae[[experiment]] <- score_se
  } else {
    first <- !duplicated(modules$module)
    row_data <- data.frame(
      module = modules$module[first],
      network = modules$network[first],
      row.names = modules$module[first]
    )
    if ('color' %in% colnames(modules)) {
      row_data$color <- as.character(modules$color[first])
    }
    row_data$n_genes <- as.vector(table(modules$module)[row_data$module])
    row_data <- row_data[rownames(scores), , drop = FALSE]

    assays <- list(scores)
    names(assays) <- new_assay_name
    score_se <- SummarizedExperiment::SummarizedExperiment(
      assays = assays,
      rowData = row_data,
      colData = SummarizedExperiment::colData(se)
    )
    S4Vectors::metadata(score_se)$scores <- stats::setNames(list(params), new_assay_name)
    # how the pseudobulks were built (lets FindPseudobulkDMEs test within each group)
    pb_info <- S4Vectors::metadata(se)$pseudobulk
    if (!is.null(pb_info)) {
      S4Vectors::metadata(score_se)$pseudobulk <- pb_info[setdiff(names(pb_info), 'cells')]
    }
    mae <- c(mae, stats::setNames(list(score_se), experiment))
  }
  mae
}
