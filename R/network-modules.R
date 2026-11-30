# Single-dataset network construction without WGCNA::blockwiseConsensusModules.
#
# For one dataset in one block, blockwiseConsensusModules computes the TOM, clusters it, cuts the
# tree, trims modules by kME, reassigns genes and merges close modules. It also writes the TOM to
# disk and reads it back, and calls collectGarbage() many times; each full garbage collection
# scans the whole R heap, Seurat object included, which dominated ConstructNetwork's runtime.
# These functions run the same steps with the same WGCNA functions and give identical modules
# (tests compare with blockwiseConsensusModules). Consensus networks, user-defined blocks and
# networks larger than maxBlockSize still use blockwiseConsensusModules.

# Arguments of blockwiseConsensusModules (passed through ConstructNetwork's ...) that the
# single-dataset path supports. Any other argument sends ConstructNetwork to the blockwise path.
fast_network_args <- c(
  # TOM
  'maxPOutliers', 'quickCor', 'pearsonFallback', 'cosineCorrelation',
  'replaceMissingAdjacencies', 'suppressNegativeTOM', 'nThreads',
  # module detection
  'checkMinModuleSize', 'maxCoreScatter', 'minGap', 'maxAbsCoreScatter', 'minAbsGap',
  'minSplitHeight', 'minAbsSplitHeight', 'pamRespectsDendro', 'minCoreKME', 'minCoreKMESize',
  'minKMEtoStay', 'reassignThresholdPS', 'trimmingConsensusQuantile', 'impute',
  'mergeConsensusQuantile', 'equalizeQuantilesForModuleMerging', 'quantileSummaryForModuleMerging',
  # settings that do not affect a single dataset in one block
  'useDiskCache', 'chunkSize', 'cacheDir', 'cacheBase', 'individualTOMFileNames', 'verbose',
  'indent', 'numericLabels'
)

# TOM similarity of a single dataset, as blockwiseIndividualTOMs computes it, as a 'dist'.
network_tom <- function(datExpr, power, networkType, TOMType, TOMDenom, corType, opts = list()) {
  tom <- WGCNA::TOMsimilarityFromExpr(
    datExpr,
    corType = corType, networkType = networkType, power = power,
    TOMType = TOMType, TOMDenom = TOMDenom,
    maxPOutliers = opts$maxPOutliers %||% 1,
    quickCor = opts$quickCor %||% 0,
    pearsonFallback = opts$pearsonFallback %||% 'individual',
    cosineCorrelation = opts$cosineCorrelation %||% FALSE,
    replaceMissingAdjacencies = opts$replaceMissingAdjacencies %||% FALSE,
    suppressNegativeTOM = opts$suppressNegativeTOM %||% FALSE,
    nThreads = opts$nThreads %||% 0,
    verbose = 0
  )
  tom <- stats::as.dist(tom)
  attr(tom, 'Labels') <- NULL
  attr(tom, 'Size') <- as.integer(attr(tom, 'Size'))
  tom
}

# Module detection from a TOM, as blockwiseConsensusModules does it for one dataset in one block:
# average-linkage clustering of 1 - TOM, hybrid dynamic tree cut, removal of modules without a
# core of high-kME genes and of low-kME genes, reassignment of genes to better-fitting modules, and
# merging of modules with correlated eigengenes.
#   datExpr  samples x genes, good samples and genes only (see WGCNA::goodSamplesGenesMS)
#   tom      TOM similarity of datExpr ('dist'); not needed if dendro and diss are given
#   dendro   optional: the clustering of 1 - TOM, to re-cut a network without re-clustering
# Returns colors (unmerged and merged), the dendrogram and the merged module eigengenes.
network_modules <- function(
  datExpr, tom = NULL, dendro = NULL, diss = NULL,
  deepSplit = 4, detectCutHeight = 0.995, minModuleSize = 50, pamStage = FALSE,
  mergeCutHeight = 0.2, networkType = 'signed', corType = 'pearson', consensusQuantile = 0.3,
  opts = list()
) {
  if (is.null(diss)) {
    diss <- 1 - tom
    rm(tom)
  }
  if (is.null(dendro)) {
    dendro <- fastcluster::hclust(diss, method = 'average')
  }
  o <- list(
    minCoreKME = 0.5, minCoreKMESize = minModuleSize / 3, minKMEtoStay = 0.2,
    reassignThresholdPS = 1e-04, pamRespectsDendro = TRUE, impute = TRUE,
    trimmingConsensusQuantile = consensusQuantile, mergeConsensusQuantile = consensusQuantile,
    equalizeQuantilesForModuleMerging = FALSE, quantileSummaryForModuleMerging = 'mean'
  )
  o[names(opts)] <- opts
  unsigned <- networkType == 'unsigned'
  cor_fun <- if (corType == 'bicor') {
    function(x, y) WGCNA::bicor(x, y, use = 'p')
  } else {
    function(x, y) WGCNA::cor(x, y, use = 'p')
  }
  n_samples <- nrow(datExpr)
  multiExpr <- list(list(data = datExpr))

  labels <- dynamicTreeCut::cutreeDynamic(
    dendro = dendro, distM = as.matrix(diss), deepSplit = deepSplit,
    cutHeight = detectCutHeight, minClusterSize = minModuleSize, method = 'hybrid',
    maxCoreScatter = o$maxCoreScatter, minGap = o$minGap,
    maxAbsCoreScatter = o$maxAbsCoreScatter, minAbsGap = o$minAbsGap,
    minSplitHeight = o$minSplitHeight, minAbsSplitHeight = o$minAbsSplitHeight,
    pamStage = pamStage, pamRespectsDendro = o$pamRespectsDendro, verbose = 0
  )
  labels <- as.vector(labels)

  all_grey <- function() {
    colors <- rep('grey', ncol(datExpr))
    list(colors = colors, unmergedColors = colors, dendrogram = dendro, MEs = NULL)
  }
  if (sum(labels > 0) == 0) {
    return(all_grey())
  }

  # eigengenes of the detected modules; drop modules without a core of high-kME genes and genes
  # with low kME
  MEs <- try(WGCNA::multiSetMEs(
    multiExpr,
    universalColors = labels, excludeGrey = TRUE, grey = 0, impute = o$impute, verbose = 0
  ), silent = TRUE)
  if (inherits(MEs, 'try-error')) {
    return(all_grey())
  }
  ME_data <- as.matrix(MEs[[1]]$data)
  label_index <- as.numeric(levels(as.factor(labels[labels != 0])))
  delete <- NULL
  for (mod in seq_len(ncol(ME_data))) {
    mod_genes <- labels == label_index[mod]
    kme <- matrix(cor_fun(datExpr[, mod_genes], ME_data[, mod]), ncol = 1)
    if (unsigned) kme <- abs(kme)
    cons_kme <- apply(kme, 1, stats::quantile, probs = o$trimmingConsensusQuantile, names = FALSE, na.rm = TRUE)
    if (sum(cons_kme > o$minCoreKME) < o$minCoreKMESize) {
      labels[mod_genes] <- 0
      delete <- union(delete, mod)
    } else if (sum(cons_kme < o$minKMEtoStay) > 0) {
      labels[mod_genes][cons_kme < o$minKMEtoStay] <- 0
      if (sum(labels[mod_genes] > 0) < minModuleSize) {
        delete <- union(delete, mod)
        labels[mod_genes] <- 0
      }
    }
  }
  if (!is.null(delete)) {
    ME_data <- ME_data[, -delete, drop = FALSE]
    labels[labels %in% label_index[delete]] <- 0
    label_index <- label_index[-delete]
  }
  if (sum(labels > 0) == 0) {
    return(all_grey())
  }

  # reassign genes whose module membership is clearly better in another module. As in WGCNA,
  # a reassigned gene gets the index of its best module among the remaining ones as its label.
  delete <- NULL
  prop_labels <- labels[labels != 0]
  assigned <- which(labels != 0)
  kme <- cor_fun(datExpr[, labels != 0, drop = FALSE], ME_data)
  if (unsigned) kme <- abs(kme)
  lp <- -2 * log(WGCNA::corPvalueFisher(kme, n_samples, twoSided = FALSE))
  score <- as.matrix(lp * (1 + sign(kme)) / 2)
  score[!is.finite(score)] <- 0.001
  best <- apply(score, 1, max)
  threshold <- o$reassignThresholdPS
  for (mod in seq_len(ncol(ME_data))) {
    mod_genes <- which(prop_labels == label_index[mod])
    score_mod <- score[mod_genes, mod]
    candidates <- best[mod_genes] > score_mod
    candidates[!is.finite(candidates)] <- FALSE
    if (sum(candidates) > 0) {
      p_module <- stats::pchisq(score_mod[candidates], 1, log.p = TRUE)
      which_best <- apply(score[mod_genes[candidates], , drop = FALSE], 1, which.max)
      p_best <- stats::pchisq(best[mod_genes[candidates]], 1, log.p = TRUE)
      reassign <- ifelse(is.finite(p_best - p_module), (p_best - p_module) < log(threshold), FALSE)
      if (sum(reassign) > 0) {
        labels[assigned[mod_genes[candidates][reassign]]] <- which_best[reassign]
        if (length(mod_genes) - sum(reassign) < minModuleSize) {
          delete <- union(delete, mod)
        }
      }
    }
  }
  if (!is.null(delete)) {
    labels[labels %in% label_index[delete]] <- 0
  }

  # merge modules with correlated eigengenes
  colors <- WGCNA::labels2colors(labels)
  merged <- try(WGCNA::mergeCloseModules(
    multiExpr, colors,
    equalizeQuantiles = o$equalizeQuantilesForModuleMerging,
    quantileSummary = o$quantileSummaryForModuleMerging,
    consensusQuantile = o$mergeConsensusQuantile,
    cutHeight = mergeCutHeight, relabel = TRUE, impute = o$impute, verbose = 0
  ), silent = TRUE)
  if (inherits(merged, 'try-error')) {
    warning('mergeCloseModules failed; returning unmerged modules: ', merged, call. = FALSE)
    return(list(colors = colors, unmergedColors = colors, dendrogram = dendro, MEs = NULL))
  }
  list(
    colors = merged$colors, unmergedColors = colors, dendrogram = dendro,
    MEs = merged$newMEs[[1]]$data
  )
}

# ConstructNetwork for a single dataset: filter genes and samples as blockwiseIndividualTOMs
# does, compute the TOM, optionally save it (as the 'consTomDS' object GetTOM reads), detect
# modules. Returns the network list (same fields hdWGCNA uses from blockwiseConsensusModules)
# and, if keep_tom, the TOM.
construct_network_single <- function(
  datExpr, power, networkType, TOMType, TOMDenom, corType, deepSplit, detectCutHeight,
  minModuleSize, pamStage, mergeCutHeight, consensusQuantile, randomSeed = NULL,
  tom_file = NULL, keep_tom = FALSE, opts = list()
) {
  if (!is.null(randomSeed)) {
    withr::local_seed(randomSeed)
  }
  n_genes <- ncol(datExpr)
  gsg <- WGCNA::goodSamplesGenesMS(list(list(data = datExpr)), verbose = 0)
  expr <- datExpr[gsg$goodSamples[[1]], gsg$goodGenes, drop = FALSE]

  if ((opts$checkMinModuleSize %||% TRUE) && minModuleSize > n_genes / 2) {
    minModuleSize <- n_genes / 2
    warning('minModuleSize appeared too large and was lowered to ', minModuleSize, call. = FALSE)
  }

  consTomDS <- network_tom(expr, power, networkType, TOMType, TOMDenom, corType, opts)
  if (!is.null(tom_file)) {
    save(consTomDS, file = tom_file)
  }
  mods <- network_modules(
    expr,
    tom = consTomDS, deepSplit = deepSplit, detectCutHeight = detectCutHeight,
    minModuleSize = minModuleSize, pamStage = pamStage, mergeCutHeight = mergeCutHeight,
    networkType = networkType, corType = corType, consensusQuantile = consensusQuantile,
    opts = opts[intersect(names(opts), fast_network_args)]
  )

  colors <- unmerged <- stats::setNames(rep('grey', n_genes), colnames(datExpr))
  colors[gsg$goodGenes] <- mods$colors
  unmerged[gsg$goodGenes] <- mods$unmergedColors
  net <- list(
    colors = colors, unmergedColors = unmerged,
    multiMEs = list(list(data = mods$MEs)),
    goodSamples = gsg$goodSamples, goodGenes = gsg$goodGenes,
    dendrograms = list(mods$dendrogram),
    TOMFiles = tom_file,
    blockGenes = list(which(gsg$goodGenes)), blocks = rep(1, n_genes)
  )
  list(net = net, tom = if (keep_tom) consTomDS)
}
