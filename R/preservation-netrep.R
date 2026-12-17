#' ModulePreservationNetRep
#'
#' Tests whether the co-expression modules of a reference network are preserved
#' in a query network, with the permutation procedure of the NetRep package
#' (Ritchie et al. 2016), and summarises the result per module.
#'
#' @param seurat_query A Seurat object with the query hdWGCNA network (its TOM is
#'   used). The results are stored here.
#' @param seurat_ref A Seurat object with the reference hdWGCNA network, whose
#'   modules are tested. Can be the same object as `seurat_query` with a
#'   different `wgcna_name_ref`.
#' @param name Name under which the results are stored, for example
#'   `'Liver_T1_in_Liver_T2'`.
#' @param data_ref,data_query Expression data used for the module statistics of
#'   each network. Default NULL uses the expression the network was built on
#'   (`GetDatExpr()`, for example metacells). Can be a SummarizedExperiment
#'   (genes x samples, for example pseudobulks from [AggregatePseudobulk()] and
#'   [NormalizeCounts()]; see `assay_name`) or a samples x genes matrix.
#' @param assay_name Assay of `data_ref` / `data_query` when they are
#'   SummarizedExperiments, for example `'VST'`.
#' @param n_permutations Number of permutations. Default = 1000. Runtime grows with
#'   the number of permutations and the size of the networks: on SEA-AD astrocyte
#'   networks (about 14,000 genes, 15 modules) 1,000 permutations took 1-3 h with
#'   8 threads. With 1,000 permutations the smallest p-value is about 0.001.
#' @param n_threads Number of threads used by NetRep. Default = 1.
#' @param alpha Significance level for counting significant statistics and
#'   classifying preservation (see Value). Default = 0.05.
#' @param p_adjust Method of [stats::p.adjust()] applied to the p-values of
#'   each statistic across modules before counting significant statistics.
#'   Default `'BH'` (false discovery rate); `'none'` uses the raw p-values.
#' @param keep_nulls Keep NetRep's null distributions (an array of modules x
#'   statistics x permutations, which can be large) in the stored result.
#'   Default FALSE.
#' @param gene_mapping Optional data frame mapping gene names of the query
#'   dataset to the reference (for example across species), with the columns
#'   named by `genome_query_col` and `genome_ref_col`.
#' @param genome_ref_col,genome_query_col Columns of `gene_mapping` with the
#'   reference and query gene names.
#' @param wgcna_name Name of the hdWGCNA experiment of `seurat_query` where the
#'   results are stored. Defaults to the active experiment.
#' @param wgcna_name_ref Name of the reference hdWGCNA experiment. Defaults to
#'   the active experiment of `seurat_ref`.
#' @param TOM_use Name of the hdWGCNA experiment of `seurat_query` whose
#'   network (TOM) and, if `data_query` is NULL, expression data are used.
#'   Default: `wgcna_name`. Set it when the results go into a different
#'   experiment, for example one holding modules projected from the reference
#'   with [ProjectModules()], which has no network of its own.
#' @param ref_power,query_power Deprecated and ignored: the correlation
#'   matrices are now the Pearson correlations of the expression data, as
#'   NetRep expects.
#' @param ... Additional arguments passed to [NetRep::modulePreservation()].
#'
#' @details
#' For each dataset NetRep needs a network (the hdWGCNA TOM), the expression
#' data, and the gene-gene correlation of that data. The data can differ from
#' the data the network was built on: for example the networks can be built on
#' metacells and the module statistics computed on pseudobulk samples. The
#' reference modules (without grey) are tested using the genes present in both
#' networks and both datasets.
#'
#' NetRep computes seven statistics per module (`avg.weight`, `coherence`,
#' `cor.cor`, `cor.degree`, `cor.contrib`, `avg.cor`, `avg.contrib`) and their
#' permutation p-values. Each statistic is also expressed as a Z-score relative
#' to its permutation null, `(observed - mean(null)) / sd(null)`.
#'
#' Only two of the statistics test whether the module is still a module in the
#' query: `avg.weight` (mean TOM edge weight among the module genes) and
#' `coherence` (variance explained by the module eigengene). The other five
#' compare the pattern of correlations or connectivity among the module genes
#' between the two datasets. Gene-gene correlations replicate between datasets
#' of the same or related tissues for almost any set of genes, so these five are
#' significant for random gene sets too: on SEA-AD, random gene sets of module
#' size tested in other donors or another cell type were significant for
#' `cor.cor` 100% of the time and for `avg.cor` 98-100%, but for `avg.weight`
#' and `coherence` 1-5%. A significant correlation-pattern statistic is
#' therefore weak evidence on its own; a non-significant one (the genes do not
#' even keep their pairwise correlations) is informative. `Z_density`, the mean
#' Z-score of `avg.weight` and `coherence`, summarises preservation; the mean of
#' all seven Z-scores would be dominated by the correlation-pattern statistics
#' (on SEA-AD its median for random gene sets was 17.6).
#'
#' @return `seurat_query`, with the NetRep result stored under `name` (retrieve
#'   it with `GetModulePreservation(seurat_query, name)`). The result is the
#'   list returned by [NetRep::modulePreservation()] (without `nulls` unless
#'   `keep_nulls = TRUE`) plus `summary`, a data frame with one row per module:
#'   `module`, `color`, `n_genes` (module genes tested, i.e. present in the
#'   reference network and data), `prop_present` (share of them present in the
#'   query), `Z_density`, `n_significant` (statistics with adjusted p <
#'   `alpha`), `status`, and `Z_<statistic>`, `p_<statistic>` and
#'   `padj_<statistic>` columns. `status` classifies preservation as
#'   `'Strong'` (all seven statistics significant), `'Moderate'` (at least
#'   four, including `avg.weight` or `coherence`), `'Weak'` (at least two,
#'   including `avg.weight` or `coherence`) or `'None'`. Without a significant
#'   density statistic a module is `'None'` however many correlation-pattern
#'   statistics are significant. On SEA-AD, 6% of random gene sets were called
#'   anything (2% Strong) and 96% of modules tested in an independent half of
#'   the donors were (70% Strong).
#'
#' @references
#' Ritchie SC, Watts S, Fearnley LG, Holt KE, Abraham G, Inouye M (2016). A
#' scalable permutation approach reveals replication and preservation patterns
#' of network modules in large datasets. Cell Systems 3:71-82.
#'
#' Langfelder P, Luo R, Oldham MC, Horvath S (2011). Is my network module
#' preserved and reproducible? PLoS Computational Biology 7:e1001057.
#'
#' @seealso [PlotModulePreservationOverlap()], [PlotModuleTOMComparison()],
#'   [ModulePreservation()] for the WGCNA implementation.
#' @export
ModulePreservationNetRep <- function(
  seurat_query,
  seurat_ref,
  name,
  data_ref = NULL,
  data_query = NULL,
  assay_name = NULL,
  n_permutations = 1000,
  n_threads = 1,
  alpha = 0.05,
  p_adjust = 'BH',
  keep_nulls = FALSE,
  gene_mapping = NULL,
  genome_ref_col = NULL,
  genome_query_col = NULL,
  wgcna_name = NULL,
  wgcna_name_ref = NULL,
  TOM_use = NULL,
  ref_power = NULL,
  query_power = NULL,
  ...
) {
  check_suggests('NetRep', feature = 'ModulePreservationNetRep()')
  if (!is.null(ref_power) || !is.null(query_power)) {
    warning(
      'ref_power and query_power are deprecated and ignored: NetRep now receives the ',
      'Pearson correlations of the expression data.',
      call. = FALSE
    )
  }
  wgcna_name <- wgcna_name %||% seurat_query@misc$active_wgcna
  wgcna_name_ref <- wgcna_name_ref %||% seurat_ref@misc$active_wgcna
  TOM_use <- TOM_use %||% wgcna_name
  CheckWGCNAName(seurat_query, wgcna_name)
  CheckWGCNAName(seurat_query, TOM_use)
  CheckWGCNAName(seurat_ref, wgcna_name_ref)

  # ---- networks and data ----
  modules <- GetModules(seurat_ref, wgcna_name_ref)
  modules <- modules[modules$module != 'grey', , drop = FALSE]
  TOM_ref <- GetTOM(seurat_ref, wgcna_name_ref)
  TOM_query <- GetTOM(seurat_query, TOM_use)
  X_ref <- preservation_data(data_ref, seurat_ref, wgcna_name_ref, assay_name, 'data_ref')
  X_query <- preservation_data(data_query, seurat_query, TOM_use, assay_name, 'data_query')

  # query gene names -> reference gene names
  if (!is.null(gene_mapping)) {
    if (is.null(genome_ref_col) || is.null(genome_query_col)) {
      stop('genome_ref_col and genome_query_col are required with gene_mapping.')
    }
    map <- stats::setNames(
      as.character(gene_mapping[[genome_ref_col]]), as.character(gene_mapping[[genome_query_col]])
    )
    X_query <- rename_genes(X_query, map, 'columns')
    TOM_query <- rename_genes(TOM_query, map, 'both')
  }

  ref_genes <- Reduce(intersect, list(modules$gene_name, colnames(TOM_ref), colnames(X_ref)))
  query_genes <- Reduce(intersect, list(ref_genes, colnames(TOM_query), colnames(X_query)))
  if (length(query_genes) < 10) {
    stop('Only ', length(query_genes), ' module genes are shared by the reference and query; check the gene names.')
  }
  module_labels <- stats::setNames(
    as.character(modules$module[match(ref_genes, modules$gene_name)]), ref_genes
  )

  network <- list(ref = as.matrix(TOM_ref[ref_genes, ref_genes]), query = as.matrix(TOM_query[query_genes, query_genes]))
  data <- list(ref = X_ref[, ref_genes, drop = FALSE], query = X_query[, query_genes, drop = FALSE])
  correlation <- list(ref = stats::cor(data$ref), query = stats::cor(data$query))

  res <- NetRep::modulePreservation(
    network = network, data = data, correlation = correlation,
    moduleAssignments = module_labels, discovery = 'ref', test = 'query',
    nPerm = n_permutations, nThreads = n_threads, verbose = FALSE, ...
  )

  res$summary <- netrep_summary(res, modules, module_labels, alpha, p_adjust)
  if (!keep_nulls) {
    res$nulls <- NULL
  }
  res$params <- list(
    reference = wgcna_name_ref, query = TOM_use, n_permutations = n_permutations, alpha = alpha,
    p_adjust = p_adjust,
    data_ref = if (is.null(data_ref)) 'datExpr' else 'user', data_query = if (is.null(data_query)) 'datExpr' else 'user'
  )
  SetModulePreservation(seurat_query, res, name, wgcna_name)
}


# Samples x genes expression for a preservation dataset.
preservation_data <- function(data, seurat_obj, wgcna_name, assay_name, arg) {
  if (is.null(data)) {
    return(as.matrix(GetDatExpr(seurat_obj, wgcna_name)))
  }
  if (inherits(data, 'SummarizedExperiment')) {
    if (is.null(assay_name) || !(assay_name %in% SummarizedExperiment::assayNames(data))) {
      stop(
        'assay_name must name an assay of ', arg, '. Assays: ',
        paste(SummarizedExperiment::assayNames(data), collapse = ', ')
      )
    }
    return(t(as.matrix(SummarizedExperiment::assay(data, assay_name))))
  }
  if (is.matrix(data) || is.data.frame(data) || inherits(data, 'Matrix')) {
    return(as.matrix(data))
  }
  stop(arg, ' must be a SummarizedExperiment or a samples x genes matrix.')
}


# Renames genes with a named vector (old -> new), dropping genes without a mapping.
rename_genes <- function(X, map, margin) {
  keep <- colnames(X) %in% names(map)
  if (margin == 'both') {
    X <- X[keep, keep, drop = FALSE]
    rownames(X) <- unname(map[rownames(X)])
  } else {
    X <- X[, keep, drop = FALSE]
  }
  colnames(X) <- unname(map[colnames(X)])
  X
}


# Per-module summary of a NetRep result: Z-scores from the permutation nulls, Z_density
# (mean Z of the density statistics avg.weight and coherence), number of significant
# statistics and preservation status. Moderate and Weak need a significant density
# statistic: the correlation-pattern statistics are significant for random gene sets.
netrep_summary <- function(res, modules, module_labels, alpha, p_adjust = 'BH') {
  obs <- res$observed
  pvals <- res$p.values
  padj <- apply(pvals, 2, stats::p.adjust, method = p_adjust)
  padj <- matrix(padj, nrow = nrow(pvals), dimnames = dimnames(pvals))
  mods <- rownames(obs)
  null_mean <- apply(res$nulls, c(1, 2), mean, na.rm = TRUE)
  null_sd <- apply(res$nulls, c(1, 2), stats::sd, na.rm = TRUE)
  z <- (obs - null_mean) / null_sd
  z[!is.finite(z)] <- 0

  n_sig <- rowSums(padj < alpha, na.rm = TRUE)
  density_sig <- padj[, 'avg.weight'] < alpha | padj[, 'coherence'] < alpha
  density_sig[is.na(density_sig)] <- FALSE
  status <- ifelse(n_sig == ncol(padj), 'Strong',
    ifelse(n_sig >= 4 & density_sig, 'Moderate', ifelse(n_sig >= 2 & density_sig, 'Weak', 'None'))
  )

  color <- as.character(modules$color[match(mods, modules$module)])
  out <- data.frame(
    module = mods,
    color = color,
    n_genes = as.vector(table(module_labels)[mods]),
    prop_present = as.numeric(res$propVarsPresent[mods]),
    Z_density = rowMeans(z[, c('avg.weight', 'coherence'), drop = FALSE]),
    n_significant = n_sig,
    status = factor(status, levels = c('None', 'Weak', 'Moderate', 'Strong')),
    stringsAsFactors = FALSE
  )
  colnames(z) <- paste0('Z_', colnames(z))
  colnames(pvals) <- paste0('p_', colnames(pvals))
  colnames(padj) <- paste0('padj_', colnames(padj))
  out <- cbind(out, z[mods, , drop = FALSE], pvals[mods, , drop = FALSE], padj[mods, , drop = FALSE])
  rownames(out) <- NULL
  out
}


#' PlotModulePreservationOverlap
#'
#' Compares the modules of two networks: a dot heatmap of the gene overlap
#' between every pair of modules, with bar plots of each network's module
#' preservation in the other ([ModulePreservationNetRep()] in one or both
#' directions) along the margins.
#'
#' @param seurat_ref,seurat_query Seurat objects with the two hdWGCNA networks
#'   (can be the same object). Reference modules are the columns, query
#'   modules the rows.
#' @param name Name of the preservation of the reference modules in the query,
#'   stored in `seurat_query` by [ModulePreservationNetRep()]. NULL to omit the
#'   top bar plot.
#' @param name_reverse Optional name of the preservation of the query modules in
#'   the reference, stored in `seurat_ref`, for the side bar plot.
#' @param wgcna_name_ref,wgcna_name_query hdWGCNA experiment names. Default:
#'   the active experiments.
#' @param max_odds Odds ratios above this are drawn with the darkest color.
#'   Default = 150.
#' @param fdr_cutoff Pairs with an overlap FDR below this get a black outline.
#'   Default = 0.05.
#' @param status_colors Colors of the preservation status classes.
#' @param return_table If TRUE, return the overlap table instead of the plot.
#'
#' @details The overlap of each pair of modules is tested with a one-sided
#' Fisher's exact test, with all genes of either network as the background;
#' p-values are FDR-adjusted over all pairs. Point size is the Jaccard index and
#' fill the odds ratio.
#'
#' @return A patchwork, or with `return_table = TRUE` a data frame of overlaps
#'   (`module_ref`, `module_query`, `n_overlap`, `jaccard`, `odds_ratio`,
#'   `p_val`, `fdr`).
#' @export
PlotModulePreservationOverlap <- function(
  seurat_ref,
  seurat_query,
  name = NULL,
  name_reverse = NULL,
  wgcna_name_ref = NULL,
  wgcna_name_query = NULL,
  max_odds = 150,
  fdr_cutoff = 0.05,
  status_colors = c(None = 'lightgrey', Weak = 'grey50', Moderate = 'coral', Strong = 'firebrick'),
  return_table = FALSE
) {
  wgcna_name_ref <- wgcna_name_ref %||% seurat_ref@misc$active_wgcna
  wgcna_name_query <- wgcna_name_query %||% seurat_query@misc$active_wgcna
  mods_ref <- GetModules(seurat_ref, wgcna_name_ref)
  mods_query <- GetModules(seurat_query, wgcna_name_query)
  overlap <- module_overlap(mods_ref, mods_query)
  if (return_table) {
    return(overlap)
  }

  levels_ref <- levels(overlap$module_ref)
  levels_query <- levels(overlap$module_query)
  overlap$module_query <- factor(overlap$module_query, levels = rev(levels_query))
  sig <- overlap[overlap$fdr < fdr_cutoff, , drop = FALSE]

  p_overlap <- ggplot2::ggplot(overlap, ggplot2::aes(x = .data$module_ref, y = .data$module_query)) +
    ggplot2::geom_point(
      ggplot2::aes(size = .data$jaccard, fill = .data$odds_ratio),
      shape = 21, color = 'lightgrey', stroke = 0.5
    ) +
    ggplot2::geom_point(data = sig, ggplot2::aes(size = .data$jaccard), shape = 21, color = 'black', fill = NA) +
    ggplot2::scale_fill_gradient(low = 'white', high = 'navy', limits = c(0, max_odds), oob = scales::squish) +
    ggplot2::scale_size_continuous(range = c(0.5, 6), limits = c(0, 1), breaks = c(0.25, 0.5, 1)) +
    ggplot2::labs(
      x = paste0(wgcna_name_ref, ' modules'), y = paste0(wgcna_name_query, ' modules'),
      fill = 'Odds ratio', size = 'Jaccard'
    ) +
    ggplot2::theme(
      panel.background = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(fill = NA, color = 'black', linewidth = 1),
      panel.grid.major = ggplot2::element_line(linewidth = 0.25, color = 'lightgrey'),
      axis.line = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5),
      plot.margin = ggplot2::margin(0, 0, 0, 0)
    )

  bar_theme <- ggplot2::theme(
    panel.background = ggplot2::element_blank(),
    panel.grid.major = ggplot2::element_line(linewidth = 0.25, color = 'lightgrey'),
    axis.line = ggplot2::element_blank(),
    plot.margin = ggplot2::margin(0, 0, 0, 0)
  )
  status_scale <- ggplot2::scale_fill_manual(values = status_colors, drop = FALSE, name = 'Preservation')

  top <- NULL
  if (!is.null(name)) {
    pres <- GetModulePreservation(seurat_query, name, wgcna_name_query)$summary
    check_netrep_summary(pres, name)
    pres <- pres[pres$module %in% levels_ref, , drop = FALSE]
    pres$module <- factor(pres$module, levels = levels_ref)
    top <- ggplot2::ggplot(pres, ggplot2::aes(x = .data$module, y = .data$Z_density, fill = .data$status)) +
      ggplot2::geom_col(color = 'white') +
      ggplot2::scale_x_discrete(drop = FALSE) +
      ggplot2::scale_y_continuous(breaks = scales::breaks_pretty(n = 3)) +
      status_scale +
      ggplot2::labs(x = NULL, y = 'Z density') +
      bar_theme +
      ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
  }
  side <- NULL
  if (!is.null(name_reverse)) {
    pres <- GetModulePreservation(seurat_ref, name_reverse, wgcna_name_ref)$summary
    check_netrep_summary(pres, name_reverse)
    pres <- pres[pres$module %in% levels_query, , drop = FALSE]
    pres$module <- factor(pres$module, levels = rev(levels_query))
    side <- ggplot2::ggplot(pres, ggplot2::aes(y = .data$module, x = .data$Z_density, fill = .data$status)) +
      ggplot2::geom_col(color = 'white') +
      ggplot2::scale_y_discrete(drop = FALSE) +
      ggplot2::scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
      status_scale +
      ggplot2::labs(y = NULL, x = 'Z density') +
      bar_theme +
      ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
  }

  design_top <- if (is.null(top)) NULL else (top + patchwork::plot_spacer() + patchwork::plot_layout(widths = c(5, 1)))
  bottom <- if (is.null(side)) {
    p_overlap + patchwork::plot_spacer() + patchwork::plot_layout(widths = c(5, 1))
  } else {
    p_overlap + side + patchwork::plot_layout(widths = c(5, 1))
  }
  if (is.null(design_top)) {
    return(bottom + patchwork::plot_layout(guides = 'collect'))
  }
  (design_top / bottom) + patchwork::plot_layout(heights = c(1, 5), guides = 'collect')
}


check_netrep_summary <- function(pres, name) {
  if (is.null(pres) || !all(c('module', 'Z_density', 'status') %in% colnames(pres))) {
    stop(
      "Preservation result '", name, "' has no NetRep summary. Run ModulePreservationNetRep() ",
      '(results of ModulePreservation() are plotted with PlotModulePreservation()).'
    )
  }
}


# Pairwise gene overlap of the (non-grey) modules of two networks: Jaccard index, odds ratio
# and one-sided Fisher's exact test, with the union of both networks' genes as background.
module_overlap <- function(mods_ref, mods_query) {
  universe <- union(mods_ref$gene_name, mods_query$gene_name)
  mods_ref <- mods_ref[mods_ref$module != 'grey', , drop = FALSE]
  mods_query <- mods_query[mods_query$module != 'grey', , drop = FALSE]
  levels_ref <- module_levels(mods_ref)
  levels_query <- module_levels(mods_query)
  sets_ref <- split(as.character(mods_ref$gene_name), as.character(mods_ref$module))
  sets_query <- split(as.character(mods_query$gene_name), as.character(mods_query$module))
  n <- length(universe)

  grid <- expand.grid(module_ref = levels_ref, module_query = levels_query, stringsAsFactors = FALSE)
  stats <- t(mapply(function(a, b) {
    A <- sets_ref[[a]]
    B <- sets_query[[b]]
    k <- length(intersect(A, B))
    tab <- matrix(c(k, length(A) - k, length(B) - k, n - length(union(A, B))), 2)
    ft <- stats::fisher.test(tab, alternative = 'greater')
    c(k, k / length(union(A, B)), unname(ft$estimate), ft$p.value)
  }, grid$module_ref, grid$module_query))
  out <- data.frame(
    module_ref = factor(grid$module_ref, levels = levels_ref),
    module_query = factor(grid$module_query, levels = levels_query),
    n_overlap = stats[, 1],
    jaccard = stats[, 2],
    odds_ratio = stats[, 3],
    p_val = stats[, 4]
  )
  out$fdr <- stats::p.adjust(out$p_val, method = 'BH')
  out
}

# Module order: factor levels if the module column is a factor, otherwise first appearance.
module_levels <- function(modules) {
  m <- modules$module
  lv <- if (is.factor(m)) levels(droplevels(m)) else unique(as.character(m))
  setdiff(lv, 'grey')
}


#' PlotModuleTOMComparison
#'
#' Side-by-side heatmaps of the topological overlap (TOM) between the genes of
#' each reference module in the reference and in the query network, to see
#' whether the module's connectivity pattern is kept.
#'
#' @param seurat_ref,seurat_query Seurat objects with the reference and query
#'   hdWGCNA networks (can be the same object).
#' @param mods Reference modules to plot. Default `'all'`.
#' @param wgcna_name_ref,wgcna_name_query hdWGCNA experiment names. Default:
#'   the active experiments.
#' @param quantile_max Upper limit of the color scale, as a quantile of the TOM
#'   values shown (shared by both heatmaps of a module). Default = 0.999.
#' @param titles Titles of the two heatmaps. Default: the experiment names.
#'
#' @details Genes are ordered by their kME in the reference module (hub genes
#' first) when kMEs are available, and only the upper triangle is drawn. Genes
#' missing from the query network are left blank in its heatmap.
#'
#' @return A named list of patchworks, one per module (combine with
#'   [patchwork::wrap_plots()] or save with [SavePlotList()]).
#' @export
PlotModuleTOMComparison <- function(
  seurat_ref,
  seurat_query,
  mods = 'all',
  wgcna_name_ref = NULL,
  wgcna_name_query = NULL,
  quantile_max = 0.999,
  titles = NULL
) {
  wgcna_name_ref <- wgcna_name_ref %||% seurat_ref@misc$active_wgcna
  wgcna_name_query <- wgcna_name_query %||% seurat_query@misc$active_wgcna
  titles <- titles %||% c(wgcna_name_ref, wgcna_name_query)
  modules <- GetModules(seurat_ref, wgcna_name_ref)
  mods <- select_modules(modules, mods, wgcna_name_ref)
  TOM_ref <- GetTOM(seurat_ref, wgcna_name_ref)
  TOM_query <- GetTOM(seurat_query, wgcna_name_query)
  colors <- scales::viridis_pal(option = 'G', direction = -1)(256)

  plot_list <- list()
  for (cur_mod in mods) {
    cur <- modules[modules$module == cur_mod, , drop = FALSE]
    kme_col <- paste0('kME_', cur_mod)
    if (kme_col %in% colnames(cur)) {
      cur <- cur[order(-cur[[kme_col]]), , drop = FALSE]
    }
    genes <- intersect(as.character(cur$gene_name), colnames(TOM_ref))
    tom_df <- function(TOM) {
      M <- matrix(NA_real_, length(genes), length(genes), dimnames = list(genes, genes))
      present <- intersect(genes, colnames(TOM))
      M[present, present] <- as.matrix(TOM[present, present])
      M[lower.tri(M, diag = TRUE)] <- NA
      df <- reshape2::melt(M, varnames = c('gene1', 'gene2'), na.rm = TRUE)
      df$gene1 <- factor(df$gene1, levels = genes)
      df$gene2 <- factor(df$gene2, levels = rev(genes))
      df
    }
    df_ref <- tom_df(TOM_ref)
    df_query <- tom_df(TOM_query)
    max_val <- stats::quantile(c(df_ref$value, df_query$value), quantile_max, na.rm = TRUE)

    n_query <- length(intersect(genes, colnames(TOM_query)))
    mod_title <- paste0(
      cur_mod, ' (', length(genes), ' genes',
      if (n_query < length(genes)) paste0(', ', n_query, ' in query') else '', ')'
    )
    heatmap <- function(df, title, subtitle) {
      ggplot2::ggplot(df, ggplot2::aes(x = .data$gene1, y = .data$gene2, fill = .data$value)) +
        ggplot2::geom_raster() +
        ggplot2::scale_fill_gradientn(
          colours = c('white', colors), limits = c(0, max_val), oob = scales::squish, name = 'TOM'
        ) +
        ggplot2::scale_x_discrete(drop = FALSE) +
        ggplot2::scale_y_discrete(drop = FALSE) +
        ggplot2::coord_equal() +
        ggplot2::labs(x = NULL, y = NULL, title = title, subtitle = subtitle) +
        ggplot2::theme(
          axis.text = ggplot2::element_blank(),
          axis.ticks = ggplot2::element_blank(),
          axis.line = ggplot2::element_blank(),
          panel.background = ggplot2::element_blank(),
          plot.title = ggplot2::element_text(hjust = 0),
          plot.subtitle = ggplot2::element_text(hjust = 0.5)
        )
    }
    plot_list[[cur_mod]] <- (heatmap(df_ref, mod_title, titles[1]) | heatmap(df_query, '', titles[2])) +
      patchwork::plot_layout(guides = 'collect')
  }
  plot_list
}
