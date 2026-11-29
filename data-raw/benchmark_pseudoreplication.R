# Pseudoreplication benchmark: false positive rate of cell-level versus pseudobulk tests
# for differential module activity when modules vary between samples but not between
# conditions.
#
# Run from the package root:  pixi run Rscript data-raw/benchmark_pseudoreplication.R [n_reps]
#
# Each replicate simulates 8 samples (4 control, 4 disease) with no condition effect on
# any module (disease_shift = 0) and per-sample random module activity
# (module_sample_sd). For the modules active in cell type A (M1, M2, M4), it tests
# disease vs control within cell type A with
#   - a cell-level Wilcoxon test on per-cell module scores (cells as replicates, the
#     approach of FindDMEs), and
#   - FindPseudobulkDMEs() on ulm pseudobulk scores (samples as replicates).
# Every rejection is a false positive.

devtools::load_all(quiet = TRUE)
source('data-raw/sim_functions.R')

args <- commandArgs(trailingOnly = TRUE)
n_reps <- if (length(args) > 0) as.integer(args[1]) else 20
module_sample_sd <- 0.3

design <- default_module_design()
design$disease_shift <- 0

results <- do.call(rbind, lapply(seq_len(n_reps), function(rep) {
  sim <- simulate_hdwgcna_data(
    n_genes = 600, cells_per_sample = 300, n_samples = 8, module_design = design,
    genes_per_module = 40, module_sample_sd = module_sample_sd, seed = 1000 + rep
  )
  so <- sim$seurat
  truth <- sim$modules
  mods <- c('M1', 'M2', 'M4')

  # cell-level: mean log-normalized expression of the module genes in each cell
  so <- Seurat::NormalizeData(so, verbose = FALSE)
  lognorm <- SeuratObject::LayerData(so, layer = 'data')
  cells_A <- colnames(so)[so$cell_type == 'A']
  disease <- so$condition[match(cells_A, colnames(so))] == 'disease'
  p_cell <- vapply(mods, function(m) {
    score <- Matrix::colMeans(lognorm[truth$gene_name[truth$module == m], cells_A])
    stats::wilcox.test(score[disease], score[!disease])$p.value
  }, numeric(1))

  # pseudobulk: ulm scores per sample, limma across samples
  X <- SeuratObject::LayerData(so, layer = 'counts')
  se <- AggregatePseudobulk(X, so@meta.data, 'Sample', 'cell_type')
  se <- suppressMessages(NormalizeCounts(se, 'logCPM'))
  mae <- PseudobulkModuleScores(se, truth, assay_name = 'logCPM', weight_col = NULL)
  dmes <- suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease', 'control'))
  dmes <- dmes[dmes$group == 'A' & dmes$module %in% mods, ]
  p_pb <- dmes$p_val[match(mods, dmes$module)]

  data.frame(rep = rep, module = mods, p_cell = p_cell, p_pseudobulk = p_pb)
}))

fpr <- c(
  cell_level = mean(results$p_cell < 0.05),
  pseudobulk = mean(results$p_pseudobulk < 0.05)
)
message(
  'False positive rate at p < 0.05 over ', nrow(results), ' null tests (', n_reps,
  ' simulated datasets, module_sample_sd = ', module_sample_sd, '):'
)
print(round(fpr, 3))
message('Median p-value: cell level ', signif(stats::median(results$p_cell), 2),
        ', pseudobulk ', signif(stats::median(results$p_pseudobulk), 2))
saveRDS(results, file.path(tempdir(), 'benchmark_pseudoreplication.rds'))
