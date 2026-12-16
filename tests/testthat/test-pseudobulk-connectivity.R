# pseudobulks of hdw_sim (8 donors x 3 cell types) with logCPM, and the planted modules
pb_kme_input <- function() {
  so <- hdw_sim
  X <- SeuratObject::LayerData(so, layer = 'counts')
  se <- suppressMessages(AggregatePseudobulk(X, so@meta.data, 'Sample', 'cell_type'))
  suppressMessages(NormalizeCounts(se, 'logCPM'))
}

test_that('pearson kMEs equal WGCNA::signedKME on the module eigengenes', {
  se <- pb_kme_input()
  mods <- hdw_sim_modules[, c('gene_name', 'module')]
  # 24 pseudobulks is below the default min_samples (30)
  expect_warning(
    out <- PseudobulkConnectivity(se, mods, assay_name = 'logCPM', split.by = FALSE, cor_method = 'pearson'),
    'all: kMEs from 24 pseudobulks \\(min_samples = 30\\) are noisy'
  )
  kme <- GetPseudobulkConnectivity(out)
  expect_equal(unique(kme$group), 'all')
  expect_equal(unique(kme$n_samples), 24)

  X <- as.matrix(SummarizedExperiment::assay(se, 'logCPM'))
  X <- X[hdWGCNA:::zero_variance_genes(X, invert = TRUE), ]
  genes <- intersect(mods$gene_name, rownames(X))
  datExpr <- t(X[genes, ])
  MEs <- WGCNA::moduleEigengenes(datExpr, colors = mods$module[match(genes, mods$gene_name)])$eigengenes
  ref <- WGCNA::signedKME(datExpr, MEs)
  colnames(ref) <- sub('^kME', 'kME_', colnames(ref))
  # signedKME has no sign alignment; hdWGCNA aligns eigengenes with mean expression
  k <- kme[match(genes, kme$gene_name), ]
  for (m in unique(mods$module)) {
    col <- paste0('kME_', m)
    expect_equal(abs(k[[col]]), abs(ref[, col]), tolerance = 1e-8)
  }
  # own-module kME and its p-value
  own <- k$kME
  km <- as.matrix(k[, grep('^kME_', colnames(k))])
  expect_equal(own, unname(km[cbind(seq_len(nrow(k)), match(paste0('kME_', k$module), colnames(km)))]))
  expect_equal(k$kME_p, WGCNA::corPvalueStudent(own, 24))
  # planted module genes correlate with their own eigengene
  expect_gt(stats::median(k$kME), 0.5)
})

test_that('bicor is the default; kMEs are computed within groups and combined', {
  se <- pb_kme_input()
  mods <- hdw_sim_modules[, c('gene_name', 'module')]
  expect_message(
    out <- suppressWarnings(PseudobulkConnectivity(se, mods, assay_name = 'logCPM')),
    'Computing kMEs within each cell_type'
  )
  w <- capture_warnings(suppressMessages(PseudobulkConnectivity(se, mods, assay_name = 'logCPM')))
  expect_length(w, 3)
  expect_match(w, 'are noisy')
  kme <- GetPseudobulkConnectivity(out)
  expect_equal(sort(unique(kme$group)), c('A', 'B', 'C', 'combined'))

  # group A equals bicor with A's own eigengenes
  a_cols <- colnames(se)[se$cell_type == 'A']
  X <- as.matrix(SummarizedExperiment::assay(se, 'logCPM'))[, a_cols]
  ME <- hdWGCNA:::pseudobulk_eigengenes(X, mods, NULL, NULL)
  a <- GetPseudobulkConnectivity(out, group = 'A')
  g <- a$gene_name[1:20]
  ref <- WGCNA::bicor(t(X[g, ]), t(ME), use = 'p')
  expect_equal(as.matrix(a[1:20, paste0('kME_', rownames(ME))]), ref, ignore_attr = TRUE)

  # combined = Fisher z average with weights n - 3 (equal here: 8 per group)
  per_group <- sapply(c('A', 'B', 'C'), function(gr) GetPseudobulkConnectivity(out, gr)$kME_M1)
  comb <- GetPseudobulkConnectivity(out, 'combined')
  expect_equal(comb$kME_M1, tanh(rowMeans(atanh(per_group))))
  expect_equal(unique(comb$n_samples), 24)
  own_z <- sapply(c('A', 'B', 'C'), function(gr) atanh(GetPseudobulkConnectivity(out, gr)$kME))
  z <- rowSums(own_z * 5) / sqrt(15)
  expect_equal(comb$kME_p, 2 * stats::pnorm(-abs(z)))

  expect_error(GetPseudobulkConnectivity(out, 'D'), "Group\\(s\\) not found: D")
})

test_that('stored scores can be used, and kMEs work as score weights', {
  mae <- sim_truth_scores()
  mods <- hdw_sim_modules[, c('gene_name', 'module')]
  out <- suppressWarnings(suppressMessages(
    PseudobulkConnectivity(mae, mods, assay_name = 'logCPM', score = 'ulm')
  ))
  expect_s4_class(out, 'MultiAssayExperiment')
  kme <- GetPseudobulkConnectivity(out, 'combined')
  expect_true(all(c('kME_M1', 'kME_M5') %in% colnames(kme)))

  scored <- suppressMessages(
    PseudobulkModuleScores(out, kme, assay_name = 'logCPM', weight_col = 'kME', experiment = 'kme_weighted')
  )
  expect_true('kme_weighted' %in% names(scored))

  expect_error(
    PseudobulkConnectivity(mae, mods, assay_name = 'logCPM', score = 'nope'),
    "Score assay 'nope' not found"
  )
  expect_error(PseudobulkConnectivity(mae, mods, assay_name = 'VST'), 'assay_name must be one of')
  expect_error(PseudobulkConnectivity(mae, mods[, 'gene_name', drop = FALSE], assay_name = 'logCPM'), "'gene_name' and 'module'")
  expect_error(GetPseudobulkConnectivity(mae), 'Run PseudobulkConnectivity')
})

test_that('grey genes get kMEs to every module but no own-module kME', {
  se <- pb_kme_input()
  X <- SummarizedExperiment::assay(se, 'logCPM')
  grey <- utils::head(setdiff(rownames(X), hdw_sim_modules$gene_name), 30)
  mods <- rbind(hdw_sim_modules[, c('gene_name', 'module')], data.frame(gene_name = grey, module = 'grey'))
  kme <- GetPseudobulkConnectivity(
    PseudobulkConnectivity(se, mods, assay_name = 'logCPM', split.by = FALSE, min_samples = 20)
  )
  g <- kme[kme$module == 'grey', ]
  expect_equal(nrow(g), 30)
  expect_true(all(is.na(g$kME)))
  expect_false('kME_grey' %in% colnames(kme))
  expect_false(all(is.na(g$kME_M1)))
})

test_that('pseudobulk kMEs agree with single-cell kMEs', {
  so <- sim_wgcna('kmes')
  X <- SeuratObject::LayerData(so, layer = 'counts')
  se <- suppressMessages(AggregatePseudobulk(X, so@meta.data, 'Sample', 'cell_type'))
  se <- suppressMessages(NormalizeCounts(se, 'logCPM'))
  mods <- GetModules(so)
  kme <- GetPseudobulkConnectivity(
    PseudobulkConnectivity(se, mods, assay_name = 'logCPM', split.by = FALSE, min_samples = 20), 'all'
  )
  kme <- kme[kme$module != 'grey', ]
  sc <- mods[match(kme$gene_name, mods$gene_name), ]
  sc_own <- as.numeric(sc[cbind(seq_len(nrow(sc)), match(paste0('kME_', sc$module), colnames(sc)))])
  # 24 pseudobulks only: moderate agreement (0.45 when written)
  expect_gt(stats::cor(sc_own, kme$kME, method = 'spearman'), 0.3)
})
