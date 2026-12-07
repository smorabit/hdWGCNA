#' CutNetwork
#'
#' Re-detect the modules of an existing co-expression network with different module detection
#' settings, without recomputing the network.
#'
#' @param seurat_obj A Seurat object with a network from \code{ConstructNetwork}.
#' @param deepSplit Sensitivity of the Dynamic Tree Cut (0-4). Default = NULL to keep the value used by ConstructNetwork.
#' @param minModuleSize Minimum number of genes in a module. Default = NULL to keep the stored value.
#' @param mergeCutHeight Dendrogram cut height for merging modules with similar eigengenes. Default = NULL to keep the stored value.
#' @param detectCutHeight Dendrogram cut height for module detection. Default = NULL to keep the stored value.
#' @param pamStage logical; whether to run the PAM stage of Dynamic Tree Cut. Default = NULL to keep the stored value.
#' @param wgcna_name The name of the hdWGCNA experiment in the seurat_obj@misc slot. Defaults to the active experiment.
#' @param wgcna_name_new Optional name of a new hdWGCNA experiment for the re-cut modules, to keep the original modules in \code{wgcna_name}. The new experiment becomes the active one. Default = NULL to replace the modules of \code{wgcna_name}.
#' @param ... Further module detection settings of WGCNA::blockwiseConsensusModules, such as \code{minKMEtoStay}, \code{minCoreKME} or \code{maxCoreScatter}.
#'
#' @details
#' ConstructNetwork computes the topological overlap matrix (TOM), clusters the genes and then
#' detects modules: Dynamic Tree Cut, removal of genes and modules with low module membership,
#' reassignment of genes to better-fitting modules, and merging of similar modules. The TOM and
#' the clustering are the expensive steps and do not depend on the module detection settings.
#' CutNetwork reuses them (the TOM from \code{tom_outdir}, or from the Seurat object if
#' ConstructNetwork was run with \code{store_tom_in_seurat = TRUE}) and repeats only the module
#' detection, which takes seconds. The result is the same as running ConstructNetwork again with
#' the new settings.
#'
#' This makes it practical to try several settings, for example when a network has too few or
#' too many modules: \code{deepSplit} and \code{minModuleSize} control how finely the dendrogram
#' is split, and \code{mergeCutHeight} how similar modules must be to be merged (higher values
#' merge more).
#'
#' Module eigengenes, connectivity (kME) and other results computed for the previous modules no
#' longer match the new modules and are removed; run ModuleEigengenes and ModuleConnectivity
#' again. Consensus networks are not supported.
#'
#' @return The input Seurat object with the new module assignments.
#'
#' @examples
#' \dontrun{
#' # fewer, larger modules
#' seurat_obj <- CutNetwork(seurat_obj, deepSplit = 2, minModuleSize = 100)
#' # keep the original modules and compare
#' seurat_obj <- CutNetwork(seurat_obj, mergeCutHeight = 0.3, wgcna_name = 'INH', wgcna_name_new = 'INH_merged')
#' }
#' @export
CutNetwork <- function(
  seurat_obj, deepSplit = NULL, minModuleSize = NULL, mergeCutHeight = NULL,
  detectCutHeight = NULL, pamStage = NULL, wgcna_name = NULL, wgcna_name_new = NULL, ...
) {
  if (is.null(wgcna_name)) {
    wgcna_name <- seurat_obj@misc$active_wgcna
  }
  CheckWGCNAName(seurat_obj, wgcna_name)
  net <- GetNetworkData(seurat_obj, wgcna_name)
  params <- GetWGCNAParams(seurat_obj, wgcna_name)
  if (is.null(net) || is.null(params)) {
    stop('No network found for ', wgcna_name, '. Run ConstructNetwork first.')
  }
  if (!is.null(seurat_obj@misc[[wgcna_name]]$multiExpr) && is.null(seurat_obj@misc[[wgcna_name]]$datExpr)) {
    stop('CutNetwork does not support consensus networks.')
  }
  if (length(net$dendrograms) != 1) {
    stop('CutNetwork supports networks built in a single block.')
  }
  opts <- list(...)
  unknown <- setdiff(names(opts), fast_network_args)
  if (length(unknown) > 0) {
    stop('Unsupported arguments: ', paste(unknown, collapse = ', '))
  }

  # new settings, stored ones otherwise
  new <- list(
    deepSplit = deepSplit, minModuleSize = minModuleSize, mergeCutHeight = mergeCutHeight,
    detectCutHeight = detectCutHeight, pamStage = pamStage
  )
  new <- new[!vapply(new, is.null, logical(1))]
  params[names(new)] <- new

  datExpr <- GetDatExpr(seurat_obj, wgcna_name)
  good_genes <- net$goodGenes %||% rep(TRUE, ncol(datExpr))
  good_samples <- net$goodSamples[[1]] %||% rep(TRUE, nrow(datExpr))
  expr <- datExpr[good_samples, good_genes, drop = FALSE]

  TOM <- GetTOM(seurat_obj, wgcna_name)
  if (nrow(TOM) != ncol(expr)) {
    stop('The TOM (', nrow(TOM), ' genes) does not match the network genes (', ncol(expr), ').')
  }
  diss <- stats::as.dist(1 - TOM)
  attr(diss, 'Labels') <- NULL
  attr(diss, 'Size') <- as.integer(attr(diss, 'Size'))
  rm(TOM)

  min_size <- params$minModuleSize
  if ((opts$checkMinModuleSize %||% TRUE) && min_size > ncol(datExpr) / 2) {
    min_size <- ncol(datExpr) / 2
    warning('minModuleSize appeared too large and was lowered to ', min_size, call. = FALSE)
  }
  if (!is.null(params$randomSeed)) {
    withr::local_seed(params$randomSeed)
  }
  mods <- network_modules(
    expr,
    dendro = net$dendrograms[[1]], diss = diss,
    deepSplit = params$deepSplit, detectCutHeight = params$detectCutHeight,
    minModuleSize = min_size, pamStage = params$pamStage,
    mergeCutHeight = params$mergeCutHeight, networkType = params$networkType,
    corType = params$corType, consensusQuantile = params$consensusQuantile, opts = opts
  )

  colors <- unmerged <- stats::setNames(rep('grey', ncol(datExpr)), colnames(datExpr))
  colors[good_genes] <- mods$colors
  unmerged[good_genes] <- mods$unmergedColors
  net$colors <- colors
  net$unmergedColors <- unmerged
  net$multiMEs <- list(list(data = mods$MEs))

  # new experiment: copy the inputs and network, then replace the modules
  if (!is.null(wgcna_name_new)) {
    keep <- c('wgcna_genes', 'wgcna_metacell_obj', 'metacell_params', 'datExpr',
              'wgcna_powerTable', 'wgcna_TOM')
    seurat_obj@misc[[wgcna_name_new]] <- seurat_obj@misc[[wgcna_name]][intersect(keep, names(seurat_obj@misc[[wgcna_name]]))]
    seurat_obj@misc$active_wgcna <- wgcna_name_new
    wgcna_name <- wgcna_name_new
  } else {
    stale <- intersect(
      c('MEs', 'hMEs', 'ME_loadings', 'hME_loadings', 'ME_params', 'ME_var_explained', 'ME_pcs',
        'module_scores', 'avg_modules',
        'module_umap', 'wgcna_degrees', 'mt_cor', 'enrichr_table', 'module_preservation',
        'motif_module_overlaps'),
      names(seurat_obj@misc[[wgcna_name]])
    )
    if (length(stale) > 0) {
      message('Removed results computed for the previous modules (', paste(stale, collapse = ', '),
              '); run ModuleEigengenes and ModuleConnectivity again.')
      seurat_obj@misc[[wgcna_name]][stale] <- NULL
    }
  }
  seurat_obj <- SetWGCNAParams(seurat_obj, params, wgcna_name)
  seurat_obj <- SetNetworkData(seurat_obj, net, wgcna_name)
  seurat_obj <- SetModules(
    seurat_obj,
    modules = data.frame(
      gene_name = names(colors),
      module = factor(colors, levels = unique(colors)),
      color = colors
    ), wgcna_name
  )
  n_mods <- length(setdiff(unique(colors), 'grey'))
  message(
    n_mods, ' modules; ', sum(colors == 'grey'), ' of ', length(colors), ' genes unassigned (grey).'
  )
  seurat_obj
}
