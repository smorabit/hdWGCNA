sim_pb_logcpm <- function() {
  if (is.null(.fixture_cache$pb_logcpm)) {
    so <- hdw_sim
    X <- SeuratObject::LayerData(so, layer = 'counts')
    se <- AggregatePseudobulk(X, so@meta.data, 'Sample', 'cell_type')
    .fixture_cache$pb_logcpm <- suppressMessages(NormalizeCounts(se, 'logCPM'))
  }
  .fixture_cache$pb_logcpm
}

test_that('PseudobulkPCA stores a PCA of the most variable genes', {
  se <- PseudobulkPCA(sim_pb_logcpm(), 'logCPM', n_features = 300, n_components = 5)
  pca <- S4Vectors::metadata(se)$PCA
  expect_equal(dim(pca$embedding), c(24, 5))
  expect_equal(dim(pca$loadings), c(300, 5))
  expect_length(pca$features, 300)
  expect_true(all(diff(pca$variance) <= 0))
  expect_lt(sum(pca$variance), 1)

  X <- SummarizedExperiment::assay(se, 'logCPM')
  v <- apply(X, 1, var)
  expect_setequal(pca$features, names(sort(v, decreasing = TRUE))[1:300])
  expected <- stats::prcomp(t(X[pca$features, ]), scale. = TRUE)$x[, 1]
  expect_equal(abs(unname(pca$embedding[, 1])), abs(unname(expected)))

  # n_components is capped by the number of samples
  small <- PseudobulkPCA(se[, 1:4], 'logCPM', n_components = 10, reduction_name = 'small')
  expect_equal(ncol(S4Vectors::metadata(small)$small$embedding), 3)
  expect_error(PseudobulkPCA(se, 'VST'), "Assay 'VST' not found")
  expect_error(PseudobulkPCA(se, 'logCPM', features = 'nope'), 'not found')
})

test_that('PlotPseudobulkPCA colors by categorical, numeric and gene values', {
  se <- PseudobulkPCA(sim_pb_logcpm(), 'logCPM')
  p <- PlotPseudobulkPCA(se, 'cell_type')
  expect_s3_class(p, 'ggplot')
  expect_match(p$labels$x, '^PC1 \\(')
  expect_silent(ggplot2::ggplot_build(p))

  p <- PlotPseudobulkPCA(se, 'nUMI', components = c(2, 3))
  expect_match(p$labels$y, '^PC3')
  expect_silent(ggplot2::ggplot_build(p))

  gene <- rownames(se)[1]
  p <- PlotPseudobulkPCA(se, gene, label = 'Sample')
  expect_equal(p$labels$colour, gene)
  expect_silent(ggplot2::ggplot_build(p))

  expect_error(PlotPseudobulkPCA(se, 'nope'), 'neither a colData column nor a gene')
  expect_error(PlotPseudobulkPCA(sim_pb_logcpm(), 'cell_type'), 'Run PseudobulkPCA')
})

test_that('PCRegression finds that cell type drives the top components', {
  se <- PseudobulkPCA(sim_pb_logcpm(), 'logCPM')
  pcr <- PCRegression(se, covariates = c('cell_type', 'condition', 'nUMI'))
  expect_equal(colnames(pcr), c('component', 'covariate', 'R2', 'adj_R2', 'p_val', 'p_val_adj'))
  expect_equal(nrow(pcr), 30)
  top <- pcr[pcr$component %in% c('PC1', 'PC2') & pcr$covariate == 'cell_type', ]
  expect_true(all(top$R2 > 0.7))
  expect_true(all(top$p_val_adj < 0.001))

  # R2 equals that of the corresponding linear model
  emb <- S4Vectors::metadata(se)$PCA$embedding
  r2 <- summary(lm(emb[, 'PC3'] ~ se$nUMI))$r.squared
  expect_equal(pcr$R2[pcr$component == 'PC3' & pcr$covariate == 'nUMI'], r2)

  # default covariates skip identifier columns
  auto <- PCRegression(se)
  expect_true(all(c('cell_type', 'condition', 'nUMI', 'nCells') %in% auto$covariate))
  expect_error(PCRegression(se, covariates = 'nope'), 'not found')

  p <- PlotPCRegression(pcr)
  expect_s3_class(p, 'ggplot')
  expect_silent(ggplot2::ggplot_build(p))
  expect_error(PlotPCRegression(data.frame(x = 1)), 'output of PCRegression')
})

test_that('FindPseudobulkOutliers flags a corrupted pseudobulk and not clean ones', {
  se <- sim_pb_logcpm()
  expect_message(clean <- FindPseudobulkOutliers(se, 'logCPM'), '0 of 24 pseudobulks flagged')
  expect_true(all(c('Z.k', 'qc_robust_z', 'outlier_connectivity', 'outlier_qc', 'outlier') %in%
    colnames(SummarizedExperiment::colData(clean))))
  expect_true(all(is.na(clean$pca_robust_z))) # PCA check is off by default

  # scramble 20% of the genes of one pseudobulk
  bad <- se
  m <- SummarizedExperiment::assay(bad, 'logCPM')
  set.seed(2)
  idx <- sample(nrow(m), round(0.2 * nrow(m)))
  m[idx, 'S03.B'] <- m[sample(idx), 'S03.B']
  SummarizedExperiment::assay(bad, 'logCPM') <- m
  expect_message(bad <- FindPseudobulkOutliers(bad, 'logCPM'), '1 of 24 pseudobulks flagged.*S03.B')
  expect_true(bad$outlier_connectivity[colnames(bad) == 'S03.B'])

  # a low-depth pseudobulk is caught by the QC check
  low <- se
  low$nUMI[colnames(low) == 'S05.A'] <- low$nUMI[colnames(low) == 'S05.A'] / 10
  low <- suppressMessages(FindPseudobulkOutliers(low, 'logCPM', methods = 'qc'))
  expect_equal(colnames(low)[low$outlier], 'S05.A')
  expect_true(all(is.na(low$Z.k)))
})

test_that('FindPseudobulkOutliers compares samples within groups', {
  se <- sim_pb_logcpm()
  # grouping recorded by AggregatePseudobulk is used by default; groups below min_samples are skipped
  expect_message(
    res <- FindPseudobulkOutliers(se[, se$cell_type != 'C' | se$Sample %in% c('S01', 'S02')], 'logCPM'),
    'Not checked.*: C'
  )
  expect_true(all(is.na(res$Z.k[res$cell_type == 'C'])))
  expect_false(anyNA(res$Z.k[res$cell_type != 'C']))

  # all pseudobulks together: cell types dominate, so the result differs
  together <- suppressMessages(FindPseudobulkOutliers(se, 'logCPM', split.by = FALSE))
  within <- suppressMessages(FindPseudobulkOutliers(se, 'logCPM'))
  expect_false(isTRUE(all.equal(together$Z.k, within$Z.k)))

  with_pca <- suppressMessages(FindPseudobulkOutliers(se, 'logCPM', methods = c('connectivity', 'pca')))
  expect_false(anyNA(with_pca$pca_robust_z))
  expect_error(FindPseudobulkOutliers(se, 'logCPM', split.by = 'nope'), 'not found')
})

test_that('QC can use a given gene set or all genes', {
  se <- sim_pb_logcpm()
  genes <- hdw_sim_modules$gene_name
  pca <- S4Vectors::metadata(PseudobulkPCA(se, 'logCPM', features = genes))$PCA
  expect_setequal(pca$features, intersect(genes, rownames(se)))
  all_genes <- S4Vectors::metadata(PseudobulkPCA(se, 'logCPM', n_features = Inf))$PCA
  expect_length(all_genes$features, nrow(se))

  a <- suppressMessages(FindPseudobulkOutliers(se, 'logCPM', features = intersect(genes, rownames(se))))
  b <- suppressMessages(FindPseudobulkOutliers(se, 'logCPM'))
  expect_false(isTRUE(all.equal(a$Z.k, b$Z.k)))
  expect_error(FindPseudobulkOutliers(se, 'logCPM', features = 'nope'), 'not found')
})

test_that('robust_z handles constant input', {
  expect_equal(robust_z(c(1, 1, 1)), c(0, 0, 0))
  expect_equal(robust_z(c(1, 2, 3)), c(-1, 0, 1) / stats::mad(1:3))
})
