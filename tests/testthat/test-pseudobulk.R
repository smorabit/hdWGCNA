test_that('AggregatePseudobulk sums counts per replicate and group', {
  so <- hdw_sim
  X <- SeuratObject::LayerData(so, layer = 'counts')
  se <- AggregatePseudobulk(X, so@meta.data, replicate_col = 'Sample', group_col = 'cell_type')

  expect_s4_class(se, 'SummarizedExperiment')
  expect_equal(ncol(se), 24) # 8 samples x 3 cell types
  cells <- colnames(so)[so$Sample == 'S01' & so$cell_type == 'A']
  pb <- SummarizedExperiment::assay(se)
  expect_equal(
    unname(pb[, 'S01.A']),
    unname(Matrix::rowSums(X[rownames(pb), cells]))
  )
  expect_equal(SummarizedExperiment::colData(se)['S01.A', 'nCells'], length(cells))
})

test_that('AggregatePseudobulk records pseudobulk membership of each cell', {
  so <- hdw_sim
  X <- SeuratObject::LayerData(so, layer = 'counts')
  se <- AggregatePseudobulk(X, so@meta.data, replicate_col = 'Sample', group_col = 'cell_type')

  info <- S4Vectors::metadata(se)$pseudobulk
  expect_equal(info$replicate_col, 'Sample')
  expect_equal(info$group_col, 'cell_type')
  expect_equal(unname(info$cells[colnames(so)]), paste0(so$Sample, '.', so$cell_type))
  # the membership reproduces the summed counts
  pb <- SummarizedExperiment::assay(se)
  expect_equal(
    unname(pb[, 'S02.B']),
    unname(Matrix::rowSums(X[rownames(pb), names(info$cells)[info$cells == 'S02.B']]))
  )
  expect_equal(
    unname(SummarizedExperiment::colData(se)$nFeatures),
    unname(Matrix::colSums(pb > 0))
  )
})

test_that('AggregatePseudobulk without group_col gives one pseudobulk per replicate', {
  so <- hdw_sim
  X <- SeuratObject::LayerData(so, layer = 'counts')
  se <- AggregatePseudobulk(X, so@meta.data, replicate_col = 'Sample')

  expect_equal(colnames(se), sort(unique(as.character(so$Sample))))
  expect_null(S4Vectors::metadata(se)$pseudobulk$group_col)
  expect_equal(
    unname(SummarizedExperiment::assay(se)[, 'S03']),
    unname(Matrix::rowSums(X[rownames(se), so$Sample == 'S03']))
  )
  # sample-level metadata carries over, cell-level metadata does not
  cd <- SummarizedExperiment::colData(se)
  expect_true('Sample' %in% colnames(cd))
  expect_false('cell_type' %in% colnames(cd))
})

test_that('AggregatePseudobulk keeps pseudobulks with exactly min_cells cells', {
  so <- hdw_sim
  X <- SeuratObject::LayerData(so, layer = 'counts')
  n <- min(table(so$Sample, so$cell_type))
  se <- AggregatePseudobulk(X, so@meta.data, 'Sample', 'cell_type', min_cells = n)
  expect_equal(ncol(se), 24)
  se <- AggregatePseudobulk(X, so@meta.data, 'Sample', 'cell_type', min_cells = n + 1)
  expect_lt(ncol(se), 24)
  expect_error(
    AggregatePseudobulk(X, so@meta.data, 'Sample', min_cells = ncol(so) + 1),
    'No pseudobulk has at least'
  )
})

test_that('NormalizeCounts drops genes that become constant after subsetting', {
  so <- hdw_sim
  X <- SeuratObject::LayerData(so, layer = 'counts')
  se <- AggregatePseudobulk(X, so@meta.data, 'Sample', 'cell_type')
  sub <- se[, se$cell_type == 'A']
  n_const <- length(zero_variance_genes(SummarizedExperiment::assay(sub)))
  skip_if(n_const == 0, 'no constant genes in the subset')

  expect_message(norm <- NormalizeCounts(sub, method = 'logCPM'), 'zero variance')
  expect_equal(nrow(norm), nrow(sub) - n_const)
  expect_true('logCPM' %in% SummarizedExperiment::assayNames(norm))
  expect_silent(norm <- NormalizeCounts(sub, method = 'logCPM', remove_zero_var = FALSE))
  expect_equal(nrow(norm), nrow(sub))
})

test_that('zero_variance_genes works on dense and sparse matrices', {
  m <- rbind(a = c(1, 1, 1), b = c(0, 2, 0), c = c(0, 0, 0))
  colnames(m) <- paste0('s', 1:3)
  expect_equal(zero_variance_genes(m), c('a', 'c'))
  expect_equal(zero_variance_genes(Matrix::Matrix(m, sparse = TRUE)), c('a', 'c'))
  expect_equal(zero_variance_genes(m, invert = TRUE), 'b')
})

test_that('ConstructPseudobulk is deprecated but still returns samples x genes', {
  so <- SetupForWGCNA(hdw_sim, gene_select = 'fraction', fraction = 0.05, wgcna_name = 'pb')
  expect_warning(
    expect_warning(
      pb <- ConstructPseudobulk(so, group.by = 'cell_type', replicate_col = 'Sample', min_reps = 2),
      'deprecated'
    ),
    'recommend at least 20 replicates'
  )
  expect_equal(nrow(pb), 24)
  expect_true(all(grepl('^[ABC]:S0[1-8]$', rownames(pb))))
  expect_true(all(colnames(pb) %in% GetWGCNAGenes(so, 'pb')))
})

test_that('pseudobulk_by_group drops only replicates with too few cells', {
  so <- hdw_sim
  drop <- colnames(so)[so$cell_type == 'C' & so$Sample == 'S03'][-(1:2)]
  so <- subset(so, cells = setdiff(colnames(so), drop))
  X <- SeuratObject::LayerData(so, layer = 'counts')

  pb <- pseudobulk_by_group(X, so@meta.data, replicate_col = 'Sample', group_col = 'cell_type')
  expect_equal(sort(names(pb)), c('A', 'B', 'C'))
  expect_equal(ncol(pb$C), 7)
  expect_false('S03' %in% colnames(pb$C))
})


test_that('NormalizeCounts TMM uses edgeR factors within each group', {
  skip_if_not_installed('edgeR')
  so <- hdw_sim
  X <- SeuratObject::LayerData(so, layer = 'counts')
  se <- AggregatePseudobulk(X, so@meta.data, 'Sample', 'cell_type')
  tmm <- SummarizedExperiment::assay(NormalizeCounts(se, 'TMM'), 'TMM')
  C <- as.matrix(SummarizedExperiment::assay(se, 'counts'))
  a <- as.character(se$cell_type) == 'A'
  nf <- edgeR::calcNormFactors(C[, a], method = 'TMM')
  expect_equal(tmm[, a], log2(t(t(C[, a]) / (colSums(C[, a]) * nf)) * 1e6 + 1))

  # all pseudobulks together give other factors
  together <- SummarizedExperiment::assay(NormalizeCounts(se, 'TMM', split.by = FALSE), 'TMM')
  expect_false(isTRUE(all.equal(together, tmm)))
  expect_error(NormalizeCounts(se, 'TMM', split.by = 'nope'), 'not found')

  # the planted M4 increase (disease, cell type A) lowers the logCPM of the unchanged M3
  # genes; TMM removes most of it
  logcpm <- SummarizedExperiment::assay(NormalizeCounts(se, 'logCPM'), 'logCPM')
  m3 <- hdw_sim_modules$gene_name[hdw_sim_modules$module == 'M3']
  dis <- se$condition[a] == 'disease'
  p_m3 <- function(Y) summary(stats::lm(colMeans(Y[m3, a]) ~ dis))$coefficients[2, 4]
  expect_lt(p_m3(logcpm), 0.01)
  expect_gt(p_m3(tmm), 0.01)
})

test_that('min_umis removes pseudobulks with few counts; small ones are reported', {
  so <- hdw_sim
  X <- SeuratObject::LayerData(so, layer = 'counts')
  all_pb <- suppressMessages(AggregatePseudobulk(X, so@meta.data, 'Sample', 'cell_type'))
  n_umi <- all_pb$nUMI
  cutoff <- stats::median(n_umi)
  expect_message(
    se <- AggregatePseudobulk(X, so@meta.data, 'Sample', 'cell_type', min_umis = cutoff),
    'with fewer than min_umis'
  )
  expect_equal(colnames(se), colnames(all_pb)[n_umi >= cutoff])
  expect_true(all(se$nUMI >= cutoff))
  info <- S4Vectors::metadata(se)$pseudobulk
  expect_equal(info$min_umis, cutoff)
  expect_true(all(info$cells %in% colnames(se)))
  expect_error(
    AggregatePseudobulk(X, so@meta.data, 'Sample', 'cell_type', min_umis = max(n_umi) + 1),
    'No pseudobulk has at least min_umis'
  )
  expect_error(AggregatePseudobulk(X, so@meta.data, 'Sample', 'cell_type', min_umis = -1), 'non-negative')

  # without min_umis, pseudobulks below 1e5 counts are reported, not removed
  if (any(n_umi < 1e5)) {
    expect_message(AggregatePseudobulk(X, so@meta.data, 'Sample', 'cell_type'), 'fewer than 100,000 counts')
  }
  big <- X * 100L
  expect_no_message(AggregatePseudobulk(big, so@meta.data, 'Sample', 'cell_type'))
})
