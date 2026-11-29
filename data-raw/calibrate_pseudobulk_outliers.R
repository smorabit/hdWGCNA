# Calibration of FindPseudobulkOutliers() thresholds on simulated data.
#
# Run from the package root:  pixi run Rscript data-raw/calibrate_pseudobulk_outliers.R [n_reps]
#
# Each replicate simulates 8 samples x 3 cell types with no outliers (null), then corrupts
# one pseudobulk of cell type B in two ways: shuffling the expression of a fraction of genes
# (an unusual profile; env SHUF_FRAC, default 0.2) and keeping a fraction of its counts (a
# low-depth sample; env THIN_FRAC, default 0.15). Reports, per check and threshold, the
# fraction of clean pseudobulks flagged and whether the corrupted one is.
#
# Results 2026-11-29 (20 reps): robust Z.k < -4 flags 1.2% of clean pseudobulks and detects
# SHUF_FRAC = 0.05 in 100%; qc < -5 flags 0.4% and detects THIN_FRAC = 0.4 in 100%; the PCA
# check flags 8% of clean pseudobulks at 3.5 and 2.5% at 5 → defaults 4 / 5, PCA off.

devtools::load_all(quiet = TRUE)
source('data-raw/sim_functions.R')

args <- commandArgs(trailingOnly = TRUE)
n_reps <- if (length(args) > 0) as.integer(args[1]) else 20

zs <- function(se) {
  se <- suppressMessages(FindPseudobulkOutliers(se, 'logCPM', methods = c('connectivity', 'qc', 'pca')))
  as.data.frame(SummarizedExperiment::colData(se))[, c('cell_type', 'Z.k', 'pca_robust_z', 'qc_robust_z')]
}

res <- do.call(rbind, lapply(seq_len(n_reps), function(rep) {
  sim <- simulate_hdwgcna_data(n_genes = 800, cells_per_sample = 300, n_samples = 8, seed = 2000 + rep)
  so <- sim$seurat
  X <- SeuratObject::LayerData(so, layer = 'counts')
  pb <- AggregatePseudobulk(X, so@meta.data, 'Sample', 'cell_type')
  norm <- function(se) suppressMessages(NormalizeCounts(se, 'logCPM', remove_zero_var = FALSE))

  null <- zs(norm(pb))
  null$type <- 'clean'

  # unusual profile: shuffle 20% of genes in S03.B (counts level)
  shuf <- pb
  m <- SummarizedExperiment::assay(shuf, 'counts')
  set.seed(rep)
  idx <- sample(nrow(m), round(as.numeric(Sys.getenv("SHUF_FRAC", "0.2")) * nrow(m)))
  m[idx, 'S03.B'] <- m[sample(idx), 'S03.B']
  SummarizedExperiment::assay(shuf, 'counts') <- m
  shuf_z <- zs(norm(shuf))['S03.B', ]
  shuf_z$type <- 'shuffled'

  # low depth: thin S03.B counts to 15%
  thin <- pb
  m <- SummarizedExperiment::assay(thin, 'counts')
  m[, 'S03.B'] <- stats::rbinom(nrow(m), as.integer(m[, "S03.B"]), as.numeric(Sys.getenv("THIN_FRAC", "0.15")))
  SummarizedExperiment::assay(thin, 'counts') <- m
  thin$nUMI <- Matrix::colSums(m)
  thin$nFeatures <- Matrix::colSums(m > 0)
  thin_z <- zs(norm(thin))['S03.B', ]
  thin_z$type <- 'low depth'

  rbind(null, shuf_z, thin_z)
}))

summ <- function(type, col, th, lower) {
  x <- res[res$type == type, col]
  mean(if (lower) x < -th else x > th, na.rm = TRUE)
}
grid <- expand.grid(check = c('Z.k', 'pca_robust_z', 'qc_robust_z'), threshold = c(2.5, 3, 3.5, 4, 5))
grid$lower <- grid$check != 'pca_robust_z'
for (type in c('clean', 'shuffled', 'low depth')) {
  grid[[type]] <- mapply(function(c, t, l) summ(type, c, t, l), as.character(grid$check), grid$threshold, grid$lower)
}
message('Flag rates over ', n_reps, ' simulated datasets (clean = per clean pseudobulk):')
print(grid[order(grid$check, grid$threshold), ], digits = 2, row.names = FALSE)
