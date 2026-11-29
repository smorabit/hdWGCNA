#' FindDMEs
#'
#' Function to compare expression levels of co-expression modules between two sets of cell barcodes.
#'
#' @param seurat_obj A Seurat object
#' @param barcodes1 character vector containing cell barcodes for the first group to test. Positive fold-change means up-regulated in this group.
#' @param barcodes2 character vector containing cell barcodes for the second group to test. Negative fold-change means up-regulated in this group.
#' @param features indicate whether to use "MEs" or "ModuleScores" for the comparison
#' @param harmonized logical determining whether or not to use harmonized MEs
#' @param wgcna_name The name of the hdWGCNA experiment in the seurat_obj@misc slot
#' @param add_missing logical determining whether or not to add missing modules back into the resulting dataframe with NA values.
#' @param test.use Statistical test passed to \code{Seurat::FindMarkers}. Default = 'wilcox'.
#' @param only.pos logical passed to \code{Seurat::FindMarkers}; if TRUE, only return positive results.
#' @param logfc.threshold Minimum log fold-change passed to \code{Seurat::FindMarkers}. Default = 0.
#' @param min.pct Minimum fraction of cells expressing the feature passed to \code{Seurat::FindMarkers}. Default = 0.
#' @param verbose logical passed to \code{Seurat::FindMarkers} controlling progress output.
#' @param pseudocount.use Pseudocount added before computing fold-changes, passed to \code{Seurat::FindMarkers}. Default = 0.
#' @param ... Additional parameters for the FindMarkers function. \code{latent.vars} may be given as column names of \code{seurat_obj@meta.data}.
#' @keywords scRNA-seq
#' @export
#' @return A data.frame of \code{Seurat::FindMarkers} results with one row per module and a \code{module} column.
FindDMEs <- function(
  seurat_obj,
  barcodes1,
  barcodes2,
  features = 'MEs',
  harmonized = TRUE,
  wgcna_name = NULL,
  add_missing = FALSE,
  test.use = 'wilcox',
  only.pos = FALSE,
  logfc.threshold = 0,
  min.pct = 0,
  verbose = FALSE,
  pseudocount.use = 0,
  ...
) {
  if (is.null(wgcna_name)) {
    wgcna_name <- seurat_obj@misc$active_wgcna
  }
  CheckWGCNAName(seurat_obj, wgcna_name)

  # ensure that selected barcodes are in the seurat obj
  if (!(all(barcodes1 %in% colnames(seurat_obj)))) {
    stop('Some barcodes in barcodes1 not found in colnames(seurat_obj).')
  }
  if (!(all(barcodes2 %in% colnames(seurat_obj)))) {
    stop('Some barcodes in barcodes2 not found in colnames(seurat_obj).')
  }

  # check for overlap in the two groups of bacrodes:
  if (length(intersect(barcodes1, barcodes2)) > 0) {
    stop('Some barcodes overlap in barcodes1 and barcodes2')
  }

  # what features are we using?
  if (features == 'MEs') {
    MEs <- GetMEs(seurat_obj, harmonized, wgcna_name)
  } else if (features == 'ModuleScores') {
    MEs <- GetModuleScores(seurat_obj, wgcna_name)
  } else {
    stop('Invalid selection for features. Valid choices are MEs or ModuleScores.')
  }

  # remove grey module
  MEs <- MEs[, colnames(MEs) != 'grey']

  # set all negative values to zero
  MEs[MEs < 0] <- 0

  # transpose MEs so cells are columns and rows are MEs
  MEs <- t(MEs)

  # create new assay for MEs:
  ME_assay <- Seurat::CreateAssayObject(MEs)

  # run differential test on the ME assay
  DMEs <- do.call(FindMarkers, c(
    list(
      ME_assay,
      cells.1 = barcodes1,
      cells.2 = barcodes2,
      slot = 'counts',
      test.use = test.use,
      only.pos = only.pos,
      logfc.threshold = logfc.threshold,
      min.pct = min.pct,
      verbose = verbose,
      pseudocount.use = pseudocount.use
    ),
    resolve_latent_vars(list(...), seurat_obj, c(barcodes1, barcodes2))
  ))
  DMEs$module <- rownames(DMEs)

  # add missing modules if specified
  if (add_missing) {
    missing_mods <- rownames(MEs)[!(rownames(MEs) %in% DMEs$module)]
    for (cur_mod in missing_mods) {
      DMEs[cur_mod, ] <- NA
      DMEs[cur_mod, 'module'] <- cur_mod
    }
  }

  DMEs
}


#' FindAllDMEs
#'
#' Function to compare expression levels of co-expression modules between two sets of cell barcodes.
#'
#' @param seurat_obj A Seurat object
#' @param group.by column in seurat_obj@meta.data containing cell grouping information
#' @param features indicate whether to use "MEs" or "ModuleScores" for the comparison
#' @param harmonized logical determining whether or not to use harmonized MEs
#' @param wgcna_name The name of the hdWGCNA experiment in the seurat_obj@misc slot
#' @param add_missing logical determining whether or not to add missing modules back into the resulting dataframe with NA values.
#' @param test.use Statistical test passed to \code{Seurat::FindMarkers}. Default = 'wilcox'.
#' @param only.pos logical passed to \code{Seurat::FindMarkers}; if TRUE, only return positive results.
#' @param logfc.threshold Minimum log fold-change passed to \code{Seurat::FindMarkers}. Default = 0.
#' @param min.pct Minimum fraction of cells expressing the feature passed to \code{Seurat::FindMarkers}. Default = 0.
#' @param verbose logical passed to \code{Seurat::FindMarkers} controlling progress output.
#' @param pseudocount.use Pseudocount added before computing fold-changes, passed to \code{Seurat::FindMarkers}. Default = 0.
#' @param ... Additional parameters for the FindMarkers function. \code{latent.vars} may be given as column names of \code{seurat_obj@meta.data}.
#' @keywords scRNA-seq
#' @export
#' @return A data.frame of \code{Seurat::FindMarkers} results for each group in \code{group.by} versus all other cells, with \code{module} and \code{group} columns.
FindAllDMEs <- function(
  seurat_obj,
  group.by,
  features = 'MEs',
  harmonized = TRUE,
  add_missing = FALSE,
  wgcna_name = NULL,
  test.use = 'wilcox',
  only.pos = FALSE,
  logfc.threshold = 0,
  min.pct = 0,
  verbose = FALSE,
  pseudocount.use = 0,
  ...
) {
  if (is.null(wgcna_name)) {
    wgcna_name <- seurat_obj@misc$active_wgcna
  }
  CheckWGCNAName(seurat_obj, wgcna_name)

  # get list of groups
  groups <- as.character(unique(seurat_obj@meta.data[[group.by]]))

  # what features are we using?
  if (features == 'MEs') {
    MEs <- GetMEs(seurat_obj, harmonized, wgcna_name)
  } else if (features == 'ModuleScores') {
    MEs <- GetModuleScores(seurat_obj, wgcna_name)
  } else {
    stop('Invalid selection for features. Valid choices are MEs or ModuleScores.')
  }

  # remove grey module
  MEs <- MEs[, colnames(MEs) != 'grey']

  # set all negative values to zero
  MEs[MEs < 0] <- 0

  # transpose MEs so cells are columns and rows are MEs
  MEs <- t(MEs)

  # create new assay for MEs:
  ME_assay <- Seurat::CreateAssayObject(MEs)

  DMEs_list <- list()
  for (cur_group in groups) {

    barcodes1 <- colnames(seurat_obj)[seurat_obj@meta.data[[group.by]] == cur_group]
    barcodes2 <- colnames(seurat_obj)[seurat_obj@meta.data[[group.by]] != cur_group]

    # run differential test on the ME assay
    DMEs <- do.call(FindMarkers, c(
      list(
        ME_assay,
        cells.1 = barcodes1,
        cells.2 = barcodes2,
        slot = 'counts',
        test.use = test.use,
        only.pos = only.pos,
        logfc.threshold = logfc.threshold,
        min.pct = min.pct,
        verbose = verbose,
        pseudocount.use = pseudocount.use
      ),
      resolve_latent_vars(list(...), seurat_obj, c(barcodes1, barcodes2))
    ))
    DMEs$module <- rownames(DMEs)
    DMEs$group <- cur_group

    # add missing modules if specified
    if (add_missing) {
      missing_mods <- rownames(MEs)[!(rownames(MEs) %in% DMEs$module)]
      for (cur_mod in missing_mods) {
        DMEs[cur_mod, ] <- NA
        DMEs[cur_mod, 'module'] <- cur_mod
      }
    }

    # add to ongoing list:
    DMEs_list[[cur_group]] <- DMEs
  }

  DMEs <- do.call(rbind, DMEs_list)
  DMEs
}


# FindMarkers() on an Assay needs latent.vars as a data.frame of per-cell values, but users
# pass metadata column names (as for a Seurat object). Convert names to that data.frame.
resolve_latent_vars <- function(dots, seurat_obj, cells) {
  lv <- dots$latent.vars
  if (!is.null(lv) && is.character(lv)) {
    missing_vars <- setdiff(lv, colnames(seurat_obj@meta.data))
    if (length(missing_vars) > 0) {
      stop(paste0(
        'latent.vars not found in seurat_obj@meta.data: ', paste0(missing_vars, collapse = ', ')
      ))
    }
    dots$latent.vars <- seurat_obj@meta.data[cells, lv, drop = FALSE]
  }
  dots
}


#' PlotDMEsVolcano
#'
#' Volcano plot of differential module expression (DME) results from
#' [FindDMEs()], [FindAllDMEs()] or [FindPseudobulkDMEs()].
#'
#' @param seurat_obj A Seurat object with the hdWGCNA experiment, used for the
#'   module colors. Optional when `DMEs` has a `color` column (as returned by
#'   [FindPseudobulkDMEs()]); the DMEs table can then be given as the first
#'   argument.
#' @param DMEs A data frame of DME results with a `module` column, an effect
#'   column (see `effect`) and a `p_val_adj` column.
#' @param plot_labels Logical, determines whether to plot the module labels on the volcano plot. Default is TRUE.
#' @param mod_point_size Numeric, the size of the points on the volcano plot. Default is 4.
#' @param label_size Numeric, the size of the module labels on the plot. Default is 4.
#' @param show_cutoff Logical, determines whether to plot the significance cutoff. Set this to FALSE if using facet_wrap. Default is TRUE.
#' @param wgcna_name Character, the name of the hdWGCNA experiment in the `seurat_obj@misc` slot. Default is NULL, in which case it pulls the active WGCNA experiment from `seurat_obj@misc$active_wgcna`.
#' @param xlim_range A numeric vector of length 2 specifying the x-axis limits. Default is NULL, which automatically calculates limits based on the data.
#' @param ylim_range A numeric vector of length 2 specifying the y-axis limits for the -log10(p-value). Default is NULL, which automatically calculates limits based on the data.
#' @param effect Name of the effect size column. Default NULL picks
#'   `avg_log2FC` (log fold change, from [FindDMEs()]) or `effect` (difference
#'   in mean score, from [FindPseudobulkDMEs()]), and labels the axis
#'   accordingly.
#' @keywords scRNA-seq
#' @export
#' @return A ggplot object containing the volcano plot for the DME results.
#' @examples
#' \dontrun{
#' PlotDMEsVolcano(seurat_obj, DMEs, wgcna_name = 'MG')
#'
#' # pseudobulk results carry the module colors
#' PlotDMEsVolcano(FindPseudobulkDMEs(mae, 'condition', 'disease', 'control'))
#' }
PlotDMEsVolcano <- function(
  seurat_obj = NULL,
  DMEs,
  plot_labels = TRUE,
  mod_point_size = 4,
  label_size = 4,
  show_cutoff = TRUE,
  wgcna_name = NULL,
  xlim_range = NULL,
  ylim_range = NULL,
  effect = NULL
) {
  if (is.data.frame(seurat_obj) && missing(DMEs)) {
    DMEs <- seurat_obj
    seurat_obj <- NULL
  }
  eff <- dme_effect_column(DMEs, effect)

  # remove rows with missing results
  DMEs <- DMEs[!is.na(DMEs[[eff$col]]) & !is.na(DMEs$p_val_adj), , drop = FALSE]

  # replace adjusted p-values of 0 with the lowest non-zero value
  lowest <- min(DMEs$p_val_adj[DMEs$p_val_adj > 0])
  DMEs$p_val_adj[DMEs$p_val_adj == 0] <- lowest

  # cap infinite fold changes at the largest finite one
  x <- DMEs[[eff$col]]
  max_fc <- max(abs(x[is.finite(x)]))
  x[x == Inf] <- max_fc
  x[x == -Inf] <- -max_fc
  DMEs[[eff$col]] <- x

  mod_colors <- dme_module_colors(seurat_obj, DMEs, wgcna_name)
  DMEs$module <- as.character(DMEs$module)

  # annotate modules with significant DME
  DMEs$anno <- ifelse(DMEs$p_val_adj < 0.05, DMEs$module, '')

  if (is.null(xlim_range)) {
    xlim_range <- c(-max_fc - 0.1, max_fc + 0.1)
  }
  if (is.null(ylim_range)) {
    ylim_range <- c(0, max(-log10(DMEs$p_val_adj)) + 1)
  }

  p <- ggplot(DMEs, aes(
    x = .data[[eff$col]], y = -log10(.data$p_val_adj), fill = .data$module
  ))

  if (show_cutoff) {
    p <- p +
      geom_vline(xintercept = 0, linetype = 'dashed', color = 'grey75', alpha = 0.8) +
      annotate(
        'rect',
        xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = -log10(0.05), fill = 'grey75', alpha = 0.8
      )
  }

  p <- p + geom_point(size = mod_point_size, pch = 21, color = 'black')

  if (plot_labels) {
    p <- p + ggrepel::geom_text_repel(
      aes(label = .data$anno),
      color = 'black', min.segment.length = 0, max.overlaps = Inf, size = label_size
    )
  }

  p +
    scale_fill_manual(values = mod_colors) +
    xlim(xlim_range) +
    ylim(ylim_range) +
    xlab(eff$label) +
    ylab(bquote('-log'[10] ~ '(Adj. P-value)')) +
    theme(
      panel.border = element_rect(color = 'black', fill = NA, linewidth = 1),
      panel.grid.major = element_blank(),
      axis.line = element_blank(),
      plot.title = element_text(hjust = 0.5),
      legend.position = 'none'
    )
}


#' PlotDMEsLollipop
#'
#' Lollipop plot of differential module expression (DME) results from
#' [FindDMEs()], [FindAllDMEs()] or [FindPseudobulkDMEs()].
#'
#' @param seurat_obj A Seurat object with the hdWGCNA experiment, used for the
#'   module colors and sizes. Optional when `DMEs` has a `color` column (as
#'   returned by [FindPseudobulkDMEs()]); the DMEs table can then be given as
#'   the first argument.
#' @param DMEs A data frame of DME results.
#' @param wgcna_name The name of the hdWGCNA experiment in the seurat_obj@misc slot. Defaults to the active experiment.
#' @param group.by Column of `DMEs` holding the comparison or group (for
#'   example `'group'` for [FindAllDMEs()] or [FindPseudobulkDMEs()] results);
#'   one plot is made per value.
#' @param comparison Values of `group.by` to plot. Default: all.
#' @param pvalue Name of the p-value column used to mark significant modules. Default = 'p_val_adj'.
#' @param effect Name of the effect size column. Default NULL picks
#'   `avg_log2FC` (from [FindDMEs()]) or `effect` (from [FindPseudobulkDMEs()]).
#' @param avg_log2FC Deprecated; use `effect`.
#' @keywords scRNA-seq
#' @export
#' @return A ggplot object if \code{group.by} is not supplied, otherwise a named list of ggplot objects, one per comparison.
PlotDMEsLollipop <- function(
  seurat_obj = NULL,
  DMEs,
  wgcna_name = NULL,
  group.by = NULL,
  comparison = NULL,
  pvalue = 'p_val_adj',
  effect = NULL,
  avg_log2FC = NULL
) {
  if (is.data.frame(seurat_obj) && missing(DMEs)) {
    DMEs <- seurat_obj
    seurat_obj <- NULL
  }
  if (!(pvalue %in% colnames(DMEs))) {
    stop('Selected pvalue is not found in DMEs dataframe column names.')
  }
  effect <- effect %||% avg_log2FC
  eff <- dme_effect_column(DMEs, effect)

  # module colors and sizes come from the hdWGCNA experiment if given
  modules <- NULL
  if (!is.null(seurat_obj)) {
    wgcna_name <- wgcna_name %||% seurat_obj@misc$active_wgcna
    CheckWGCNAName(seurat_obj, wgcna_name)
    modules <- GetModules(seurat_obj, wgcna_name)
    modules <- modules[modules$module != 'grey', , drop = FALSE]
  } else if (!('color' %in% colnames(DMEs))) {
    stop('Provide seurat_obj, or DMEs with a color column (as returned by FindPseudobulkDMEs).')
  }

  if (is.null(group.by)) {
    if (!is.null(comparison)) {
      stop('comparison requires group.by, the column of DMEs holding the comparisons.')
    }
    message('No group.by given: PlotDMEsLollipop treats all DMEs as one comparison.')
    p <- PlotLollipop(modules, DMEs, pvalue, avg_log2FC = eff$col, effect_label = eff$label)
    return(p + geom_stripes(aes(y = .data$module), inherit.aes = FALSE, data = DMEs))
  }

  if (!(group.by %in% colnames(DMEs))) {
    stop('The group.by column is not found in the DMEs data.')
  }
  comparisons <- comparison %||% unique(as.character(DMEs[[group.by]]))
  if (!all(comparisons %in% DMEs[[group.by]])) {
    stop('Not all selected comparisons are found in DMEs[[group.by]].')
  }

  plot_list <- list()
  for (cur_comp in comparisons) {
    cur_DMEs <- DMEs[DMEs[[group.by]] == cur_comp, , drop = FALSE]
    p <- PlotLollipop(modules, cur_DMEs, pvalue, avg_log2FC = eff$col, effect_label = eff$label)
    plot_list[[cur_comp]] <- p +
      ggtitle(cur_comp) +
      geom_stripes(aes(y = .data$module), inherit.aes = FALSE, data = cur_DMEs)
  }
  plot_list
}


#' PlotLollipop
#'
#' Internal function for PlotDMEsLollipop: lollipop plot of one comparison.
#'
#' @param modules The module assignment table from \code{GetModules}, with the
#'   grey module removed, or NULL to take colors (and sizes, if present) from
#'   the \code{color} and \code{n_genes} columns of \code{cur_DMEs}.
#' @param cur_DMEs DME results for a single comparison.
#' @param pvalue Name of the p-value column used to mark significant modules.
#' @param avg_log2FC Name of the effect size column.
#' @param effect_label Axis label for the effect size.
#' @keywords internal
#' @noRd
PlotLollipop <- function(
  modules,
  cur_DMEs,
  pvalue,
  avg_log2FC = 'avg_log2FC',
  effect_label = bquote('Avg. log'[2] ~ '(Fold Change)')
) {
  # filled circle when significant, cross otherwise
  cur_DMEs$shape <- ifelse(cur_DMEs[[pvalue]] < 0.05, 21, 4)
  cur_DMEs <- cur_DMEs[order(cur_DMEs[[avg_log2FC]]), ]
  cur_DMEs$module <- factor(as.character(cur_DMEs$module), levels = as.character(cur_DMEs$module))

  # colors, and point size from the number of genes per module when known
  if (!is.null(modules)) {
    n_genes <- dash_aliases(c(table(as.character(modules$module))))
    cur_DMEs$n_genes <- as.numeric(n_genes[as.character(cur_DMEs$module)])
    mod_colors <- unique(modules[, c('module', 'color')])
    cp <- dash_aliases(stats::setNames(as.character(mod_colors$color), as.character(mod_colors$module)))
  } else {
    cp <- stats::setNames(as.character(cur_DMEs$color), as.character(cur_DMEs$module))
  }
  if ('n_genes' %in% colnames(cur_DMEs) && !anyNA(cur_DMEs$n_genes)) {
    points <- list(
      geom_point(aes(size = log(.data$n_genes))),
      geom_point(aes(size = log(.data$n_genes)), shape = cur_DMEs$shape, color = 'black', fill = NA)
    )
  } else {
    points <- list(
      geom_point(size = 3),
      geom_point(size = 3, shape = cur_DMEs$shape, color = 'black', fill = NA)
    )
  }

  cur_DMEs %>%
    ggplot(aes(y = .data$module, x = .data[[avg_log2FC]], color = .data$module)) +
    geom_vline(xintercept = 0, color = 'black') +
    geom_segment(aes(yend = .data$module, x = 0, xend = .data[[avg_log2FC]]), linewidth = 0.5, alpha = 0.3) +
    points +
    scale_color_manual(values = cp, guide = 'none') +
    ylab('') +
    xlab(effect_label) +
    theme(
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      plot.title = element_text(hjust = 0.5, face = 'plain', size = 10),
      legend.position = 'none'
    )
}


# The effect size column of a DME table and its axis label: avg_log2FC from FindDMEs,
# effect (difference in mean score) from FindPseudobulkDMEs, or a user-given column.
dme_effect_column <- function(DMEs, effect = NULL) {
  if (is.null(effect)) {
    effect <- intersect(c('avg_log2FC', 'effect'), colnames(DMEs))[1]
    if (is.na(effect)) {
      stop('No effect size column found in DMEs (expected avg_log2FC or effect); set effect.')
    }
  }
  if (!(effect %in% colnames(DMEs))) {
    stop("Effect column '", effect, "' not found in DMEs.")
  }
  label <- switch(effect,
    avg_log2FC = bquote('Avg. log'[2] ~ '(Fold Change)'),
    effect = 'Effect (difference in module score)',
    effect
  )
  list(col = effect, label = label)
}


# Module colors for DME plots: the color column of the DME table if present, otherwise the
# hdWGCNA experiment of seurat_obj.
dme_module_colors <- function(seurat_obj, DMEs, wgcna_name = NULL) {
  if ('color' %in% colnames(DMEs) && !anyNA(DMEs$color)) {
    cols <- unique(DMEs[, c('module', 'color')])
    return(stats::setNames(as.character(cols$color), as.character(cols$module)))
  }
  if (is.null(seurat_obj)) {
    stop('Provide seurat_obj, or DMEs with a color column (as returned by FindPseudobulkDMEs).')
  }
  wgcna_name <- wgcna_name %||% seurat_obj@misc$active_wgcna
  modules <- GetModules(seurat_obj, wgcna_name)
  cols <- unique(modules[modules$module != 'grey', c('module', 'color')])
  dash_aliases(stats::setNames(as.character(cols$color), as.character(cols$module)))
}


# FindDMEs() results name modules as Seurat features, which turns '_' into '-'. Adds the
# dashed module names as extra names of a named vector so lookups work with either form.
dash_aliases <- function(x) {
  dashed <- gsub('_', '-', names(x))
  extra <- x[dashed != names(x)]
  names(extra) <- dashed[dashed != names(x)]
  c(x, extra)
}
