# Depth (nUMI) confounding of single-cell module scores: benchmark on simulated data.
#
# Run from the package root:  pixi run Rscript data-raw/benchmark_depth_confounding.R [n_reps]
# Writes data-raw/benchmark_depth_confounding.rds (per replicate results) and prints a summary.
#
# The true per-cell activity of each planted module is known (sim$latent). For the modules
# active in cell type A (M1, M2, M4) each scoring method is compared with it in A cells:
#   truth_cor     cor(score, true activity)                      higher is better
#   depth_leak    cor(residual of score ~ true activity, log nUMI) closer to 0 is better:
#                 depth signal in the score that the biology does not explain
#   depth_cor     cor(score, log nUMI), for reference (cor(truth, log nUMI) is truth_depth)
#
# Scenarios (library size spread lib_scale = 0.6, typical of real data):
#   A  depth independent of module activity
#   B  cells with more M2 activity have more RNA (depth_coupling M2 = 0.3): depth now carries
#      biology, so methods that remove all depth signal also remove real M2 signal
#
# Methods: ME (hdWGCNA default PCA on scaled data), hME (harmony on Sample), ME with
# ScaleData vars.to.regress = log nUMI, ME residualised on log nUMI after the fact, ME on
# SCTransform residuals, a prototype background-adjusted ME (control genes subtracted per
# cell before the PCA), mean log-normalized expression, Seurat AddModuleScore, UCell (if
# installed), and ulm (decoupleR's univariate linear model, as in PseudobulkModuleScores) on
# single cells.

devtools::load_all(quiet = TRUE)
source('data-raw/sim_functions.R')

args <- commandArgs(trailingOnly = TRUE)
n_reps <- if (length(args) > 0) as.integer(args[1]) else 5
mods <- c('M1', 'M2', 'M4')
colors <- c(M1 = 'red', M2 = 'blue', M3 = 'green', M4 = 'gold', M5 = 'pink')

score_methods <- function(so, truth) {
  so$log_nUMI <- log10(so$nCount_RNA)
  out <- list()
  me <- function(obj, name, ...) {
    obj <- suppressWarnings(suppressMessages(
      ProjectModules(obj, modules = truth, wgcna_name_proj = name, ...)
    ))
    obj
  }

  # eigengenes
  so <- me(so, 'me')
  out$ME <- GetMEs(so, harmonized = FALSE, 'me')[, mods]
  so <- me(so, 'hme', group.by.vars = 'Sample')
  out$hME <- GetMEs(so, harmonized = TRUE, 'hme')[, mods]
  so <- me(so, 'reg', vars.to.regress = 'log_nUMI')
  out$ME_regress_nUMI <- GetMEs(so, harmonized = FALSE, 'reg')[, mods]
  out$ME_residualised <- apply(out$ME, 2, function(x) stats::resid(stats::lm(x ~ so$log_nUMI)))

  # SCTransform residuals
  sct <- suppressWarnings(Seurat::SCTransform(so, verbose = FALSE, return.only.var.genes = FALSE))
  sct <- me(sct, 'sct', assay = 'SCT')
  out$ME_SCT <- GetMEs(sct, harmonized = FALSE, 'sct')[, mods]

  # gene set scores
  X <- SeuratObject::LayerData(so, layer = 'data')
  sets <- split(truth$gene_name, truth$module)[mods]

  # prototype: background-adjusted ME. Per module, subtract from each cell the mean
  # expression of control genes matched to the module genes by average expression (as in
  # AddModuleScore), then take PC1 of the scaled module genes, signed like the module mean.
  out$ME_background <- sapply(sets, function(g) background_me(X, g, seed = 1))
  out$mean_expr <- sapply(sets, function(g) Matrix::colMeans(X[g, ]))
  ams <- Seurat::AddModuleScore(so, features = unname(sets), name = 'AMS', seed = 1, nbin = 10, ctrl = 20)
  out$AddModuleScore <- as.matrix(ams@meta.data[, paste0('AMS', seq_along(mods))])
  colnames(out$AddModuleScore) <- mods
  if (requireNamespace('UCell', quietly = TRUE)) {
    u <- UCell::ScoreSignatures_UCell(X, features = sets, name = '')
    out$UCell <- as.matrix(u[, mods])
  }
  net <- data.frame(gene_name = truth$gene_name, module = truth$module, weight = 1)
  out$ulm <- t(pseudobulk_ulm(as.matrix(X), net[net$module %in% mods, ]))[, mods]
  out
}

background_me <- function(X, genes, nbin = 10, ctrl = 20, seed = 1) {
  set.seed(seed)
  avg <- Matrix::rowMeans(X)
  bins <- cut(rank(avg, ties.method = 'first'), nbin, labels = FALSE)
  names(bins) <- rownames(X)
  pool <- setdiff(rownames(X), genes)
  ctrl_genes <- unique(unlist(lapply(genes, function(g) {
    cand <- pool[bins[pool] == bins[g]]
    cand[sample.int(length(cand), min(ctrl, length(cand)))]
  })))
  bg <- Matrix::colMeans(X[ctrl_genes, , drop = FALSE])
  Y <- t(as.matrix(X[genes, , drop = FALSE])) - bg
  Y <- scale(Y)
  Y <- Y[, colSums(is.na(Y)) == 0, drop = FALSE]
  pc <- stats::prcomp(Y, center = FALSE, rank. = 1)$x[, 1]
  if (stats::cor(pc, rowMeans(Y)) < 0) pc <- -pc
  pc
}

evaluate <- function(scores, latent, log_numi, cells) {
  do.call(rbind, lapply(names(scores), function(method) {
    s <- as.matrix(scores[[method]])[cells, , drop = FALSE]
    do.call(rbind, lapply(mods, function(m) {
      truth <- latent[cells, m]
      x <- s[, m]
      data.frame(
        method = method, module = m,
        truth_cor = stats::cor(x, truth),
        depth_leak = stats::cor(stats::resid(stats::lm(x ~ truth)), log_numi[cells]),
        depth_cor = stats::cor(x, log_numi[cells]),
        truth_depth = stats::cor(truth, log_numi[cells])
      )
    }))
  }))
}

scenarios <- list(A = NULL, B = c(M2 = 0.3))
results <- do.call(rbind, lapply(names(scenarios), function(scen) {
  do.call(rbind, lapply(seq_len(n_reps), function(rep) {
    message('scenario ', scen, ', replicate ', rep)
    sim <- simulate_hdwgcna_data(
      n_genes = 1000, cells_per_sample = 400, n_samples = 8, lib_scale = 0.6,
      depth_coupling = scenarios[[scen]], seed = 3000 + rep
    )
    so <- Seurat::NormalizeData(sim$seurat, verbose = FALSE)
    truth <- sim$modules
    truth$color <- colors[truth$module]
    scores <- score_methods(so, truth)
    res <- evaluate(scores, sim$latent, log10(so$nCount_RNA), colnames(so)[so$cell_type == 'A'])
    res$scenario <- scen
    res$rep <- rep
    res
  }))
}))
saveRDS(results, 'data-raw/benchmark_depth_confounding.rds')

summ <- stats::aggregate(
  cbind(truth_cor, depth_leak, depth_cor, truth_depth) ~ scenario + module + method,
  data = results, FUN = mean
)
summ <- summ[order(summ$scenario, summ$module, -summ$truth_cor), ]
print(summ, digits = 2, row.names = FALSE)
