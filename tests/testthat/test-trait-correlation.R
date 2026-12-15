# ---- mode = 'pseudobulk' ----------------------------------------------------------------------

# pseudobulk scores of the planted modules with sample-level traits added
sim_trait_mae <- function() {
  mae <- sim_truth_scores()
  samples <- sprintf('S%02d', 1:8)
  withr::with_seed(1, {
    age <- stats::setNames(round(stats::runif(8, 20, 80)), samples)
    bmi <- stats::setNames(stats::rnorm(8, 25, 3), samples)
  })
  mae$age <- age[as.character(mae$Sample)]
  mae$bmi <- bmi[as.character(mae$Sample)]
  mae$cond3 <- c(rep('control', 3), rep('mild', 3), rep('disease', 2))[as.integer(mae$Sample)]
  mae
}

pb_scores <- function(mae, group) {
  se <- mae[['modules']]
  keep <- as.character(MultiAssayExperiment::colData(mae)[colnames(se), 'cell_type']) == group
  list(
    scores = SummarizedExperiment::assay(se, 'ulm')[, keep],
    meta = as.data.frame(MultiAssayExperiment::colData(mae))[colnames(se)[keep], ]
  )
}

test_that('pseudobulk mode equals cor.test within each group', {
  mae <- sim_trait_mae()
  expect_message(out <- ModuleTraitCorrelation(mae, traits = 'age'), 'within each cell_type')
  res <- GetModuleTraitCorrelation(out)
  expect_s3_class(res, 'data.frame')
  expect_setequal(unique(res$group), c('A', 'B', 'C'))
  expect_true(all(res$type == 'numeric'))
  expect_true(all(res$n_samples == 8))

  d <- pb_scores(mae, 'B')
  for (m in rownames(d$scores)) {
    ct <- stats::cor.test(d$scores[m, ], d$meta$age)
    row <- res[res$group == 'B' & res$module == m, ]
    expect_equal(row$r, unname(ct$estimate), tolerance = 1e-10)
    expect_equal(row$p_val, ct$p.value, tolerance = 1e-10)
    expect_equal(row$df, 6)
  }
  # BH within each group
  b <- res[res$group == 'B', ]
  expect_equal(b$p_val_adj, stats::p.adjust(b$p_val, 'BH'))
  expect_equal(b$color, c('red', 'blue', 'green', 'gold', 'pink'))

  # spearman: the correlation of the ranks
  sp <- GetModuleTraitCorrelation(suppressMessages(
    ModuleTraitCorrelation(mae, traits = 'age', cor_method = 'spearman')
  ))
  expect_equal(
    sp$r[sp$group == 'B'],
    unname(apply(d$scores, 1, stats::cor, y = d$meta$age, method = 'spearman')),
    tolerance = 1e-10
  )
  expect_error(ModuleTraitCorrelation(mae, traits = 'age', cor_method = 'kendall'))
})

test_that('pseudobulk mode with covariates gives the partial correlation', {
  mae <- sim_trait_mae()
  res <- GetModuleTraitCorrelation(suppressMessages(
    ModuleTraitCorrelation(mae, traits = 'age', covariates = 'bmi')
  ))
  d <- pb_scores(mae, 'A')
  for (m in rownames(d$scores)) {
    partial <- stats::cor(
      stats::resid(stats::lm(d$scores[m, ] ~ d$meta$bmi)),
      stats::resid(stats::lm(d$meta$age ~ d$meta$bmi))
    )
    expect_equal(res$r[res$group == 'A' & res$module == m], partial, tolerance = 1e-10)
  }
  expect_true(all(res$df == 5))
})

test_that('binary traits give the point-biserial correlation and find the planted module', {
  mae <- sim_trait_mae()
  res <- GetModuleTraitCorrelation(
    suppressMessages(ModuleTraitCorrelation(mae, traits = 'condition'))
  )
  expect_true(all(res$type == 'binary'))
  expect_true(all(res$contrast == 'disease vs control'))

  d <- pb_scores(mae, 'A')
  is_disease <- as.numeric(d$meta$condition == 'disease')
  m4_scores <- d$scores['M4', ]
  tt <- stats::t.test(m4_scores[is_disease == 1], m4_scores[is_disease == 0], var.equal = TRUE)
  m4 <- res[res$group == 'A' & res$module == 'M4', ]
  expect_equal(m4$r, stats::cor(d$scores['M4', ], is_disease), tolerance = 1e-10)
  expect_equal(m4$p_val, tt$p.value, tolerance = 1e-10)
  expect_gt(m4$r, 0.7)
  expect_lt(m4$p_val_adj, 0.05)
})

test_that('categorical traits with more than two levels give eta squared and an F-test', {
  mae <- sim_trait_mae()
  res <- GetModuleTraitCorrelation(suppressMessages(ModuleTraitCorrelation(mae, traits = 'cond3')))
  expect_true(all(res$type == 'categorical'))
  expect_true(all(is.na(res$r)))

  d <- pb_scores(mae, 'C')
  for (m in rownames(d$scores)) {
    av <- stats::anova(stats::lm(d$scores[m, ] ~ d$meta$cond3))
    row <- res[res$group == 'C' & res$module == m, ]
    expect_equal(row$statistic, av[1, 'F value'], tolerance = 1e-8)
    expect_equal(row$p_val, av[1, 'Pr(>F)'], tolerance = 1e-8)
    expect_equal(row$eta2, av[1, 'Sum Sq'] / sum(av[, 'Sum Sq']), tolerance = 1e-8)
  }
})

test_that('pseudobulk mode: block, group.by = FALSE and missing values', {
  mae <- sim_trait_mae()
  plain <- GetModuleTraitCorrelation(suppressMessages(ModuleTraitCorrelation(mae, traits = 'age')))

  donors <- stats::setNames(rep(paste0('D', 1:4), 2), sprintf('S%02d', 1:8))
  mae$donor <- donors[as.character(mae$Sample)]
  blocked <- GetModuleTraitCorrelation(suppressMessages(
    ModuleTraitCorrelation(mae, traits = 'age', block = 'donor')
  ))
  expect_equal(nrow(blocked), nrow(plain))
  expect_false(isTRUE(all.equal(blocked$p_val, plain$p_val)))

  all_pb <- GetModuleTraitCorrelation(ModuleTraitCorrelation(mae, traits = 'age', group.by = FALSE))
  expect_equal(unique(all_pb$group), 'all')
  expect_true(all(all_pb$n_samples == 24))

  # a missing trait value drops that pseudobulk only
  mae$age[1] <- NA
  na_res <- GetModuleTraitCorrelation(suppressMessages(ModuleTraitCorrelation(mae, traits = 'age')))
  expect_equal(sort(unique(na_res$n_samples)), c(7, 8))
})

test_that('pseudobulk mode skips small groups and constant traits with a warning', {
  mae <- sim_trait_mae()
  mae$const <- 1
  expect_warning(
    out <- suppressMessages(ModuleTraitCorrelation(mae, traits = c('age', 'const'))),
    'const: the trait is constant'
  )
  expect_equal(unique(GetModuleTraitCorrelation(out)$trait), 'age')
  expect_error(
    suppressWarnings(suppressMessages(
      ModuleTraitCorrelation(mae, traits = 'age', min_samples = 9)
    )),
    'No group / trait combination'
  )
  expect_error(ModuleTraitCorrelation(mae, traits = 'nope'), 'not found')
  expect_error(ModuleTraitCorrelation(mae, traits = 'age', sample_col = 'Sample'), 'cannot be used')
  expect_error(ModuleTraitCorrelation(mae, traits = 'age', mode = 'cells'), 'needs a Seurat object')
})

test_that('pseudobulk mode keeps the false positive rate under the null', {
  mae <- sim_trait_mae()
  samples <- sprintf('S%02d', 1:8)
  p <- withr::with_seed(42, unlist(lapply(seq_len(60), function(i) {
    trait <- stats::setNames(stats::rnorm(8), samples)
    mae$null_trait <- trait[as.character(mae$Sample)]
    out <- suppressMessages(ModuleTraitCorrelation(mae, traits = 'null_trait'))
    GetModuleTraitCorrelation(out)$p_val
  })))
  expect_gt(mean(p < 0.05), 0.02)
  expect_lt(mean(p < 0.05), 0.09)
})


# ---- mode = 'cells' -----------------------------------------------------------------------

test_that('cells mode requires sample_col and refuses sample-level traits', {
  so <- sim_wgcna('mes')
  expect_error(ModuleTraitCorrelation(so, traits = 'nCount_RNA'), 'sample_col is required')
  expect_error(
    ModuleTraitCorrelation(so, traits = c('nCount_RNA', 'condition'), sample_col = 'Sample'),
    "condition have one value per Sample.*mode = 'pseudobulk'"
  )
  expect_error(
    ModuleTraitCorrelation(so, traits = 'nCount_RNA', mode = 'pseudobulk'),
    'needs the MultiAssayExperiment'
  )
  expect_error(
    ModuleTraitCorrelation(so, traits = 'nCount_RNA', sample_col = 'Sample', covariates = 'x'),
    'cannot be used'
  )
})

test_that('cells mode combines within-sample correlations across samples', {
  so <- sim_wgcna('mes')
  out <- ModuleTraitCorrelation(
    so, traits = c('nCount_RNA', 'nFeature_RNA'), group.by = 'cell_type', sample_col = 'Sample'
  )
  res <- GetModuleTraitCorrelation(out)
  expect_setequal(unique(res$group), c('A', 'B', 'C'))
  expect_setequal(unique(res$trait), c('nCount_RNA', 'nFeature_RNA'))
  expect_false(anyNA(res$color))

  # manual: per-sample r, Fisher z, one-sample t-test
  MEs <- GetMEs(so)
  meta <- so@meta.data[so$cell_type == 'B', ]
  m <- res$module[1]
  r_s <- vapply(split(rownames(meta), meta$Sample), function(cells) {
    stats::cor(MEs[cells, m], meta[cells, 'nCount_RNA'])
  }, numeric(1))
  z <- atanh(r_s)
  tt <- stats::t.test(z)
  row <- res[res$group == 'B' & res$trait == 'nCount_RNA' & res$module == m, ]
  expect_equal(row$r, tanh(mean(z)), tolerance = 1e-10)
  expect_equal(row$p_val, tt$p.value, tolerance = 1e-10)
  expect_equal(row$n_samples, 8)
  expect_equal(row$n_cells, nrow(meta))
  expect_equal(row$r_pooled, stats::cor(MEs[rownames(meta), m], meta$nCount_RNA), tolerance = 1e-10)
  expect_equal(row$frac_same_sign, mean(sign(z) == sign(mean(z))))

  # one group without group.by
  all_cells <- GetModuleTraitCorrelation(
    ModuleTraitCorrelation(so, traits = 'nCount_RNA', sample_col = 'Sample')
  )
  expect_equal(unique(all_cells$group), 'all')
})

test_that('cells mode is not fooled by sample-level structure in a cell-level trait', {
  so <- sim_wgcna('mes')
  MEs <- GetMEs(so)
  cells_a <- colnames(so)[so$cell_type == 'A']
  # the module whose per-sample mean varies most between samples (the planted disease module)
  sample_means <- apply(MEs[cells_a, ], 2, function(v) tapply(v, so$Sample[cells_a], mean))
  m <- names(which.max(apply(sample_means, 2, stats::sd)))
  # trait = the sample's mean eigengene + noise: no association within samples
  withr::with_seed(7, {
    so$cell_trait <- unname(sample_means[as.character(so$Sample), m]) * 5 + stats::rnorm(ncol(so))
  })
  res <- GetModuleTraitCorrelation(ModuleTraitCorrelation(
    so, traits = 'cell_trait', group.by = 'cell_type', sample_col = 'Sample'
  ))
  row <- res[res$group == 'A' & res$module == m, ]
  expect_gt(row$r_pooled, 0.2)
  expect_lt(abs(row$r), 0.1)
  expect_gt(row$p_val, 0.05)
})

test_that('cells mode tests categorical cell-level traits with samples as replicates', {
  so <- sim_wgcna('mes')
  withr::with_seed(3, so$cell_state <- sample(c('s1', 's2', 's3'), ncol(so), replace = TRUE))
  res <- GetModuleTraitCorrelation(ModuleTraitCorrelation(
    so, traits = 'cell_state', group.by = 'cell_type', sample_col = 'Sample'
  ))
  expect_true(all(res$type == 'categorical'))
  expect_true(all(is.na(res$r)))
  expect_true(all(res$eta2 >= 0 & res$eta2 < 0.05))
  # residual df of sample + level on the sample x level means: 8 * 3 - 8 - 2
  expect_true(all(res$df == 14))
})

test_that('PlotModuleTraitCorrelation plots pseudobulk and cell results', {
  mae <- sim_trait_mae()
  out <- suppressMessages(ModuleTraitCorrelation(mae, traits = c('age', 'condition', 'cond3')))
  expect_s3_class(PlotModuleTraitCorrelation(out, label = 'fdr'), 'ggplot')
  plots <- PlotModuleTraitCorrelation(out, combine = FALSE)
  expect_named(plots, c('A', 'B', 'C'))
  expect_s3_class(PlotModuleTraitCorrelation(GetModuleTraitCorrelation(out)), 'ggplot')

  so <- sim_wgcna('mes')
  so <- ModuleTraitCorrelation(
    so, traits = 'nCount_RNA', group.by = 'cell_type', sample_col = 'Sample'
  )
  p <- PlotModuleTraitCorrelation(so, label = 'pval', label_symbol = 'numeric')
  expect_s3_class(p, 'ggplot')

  # results stored by an older version
  so <- SetModuleTraitCorrelation(so, list(cor = list(), pval = list(), fdr = list()))
  expect_error(PlotModuleTraitCorrelation(so), 'older version')
})

test_that('depth_covariate adds log10 nUMI in pseudobulk mode only', {
  mae <- sim_trait_mae()
  res <- suppressMessages(ModuleTraitCorrelation(mae, traits = 'age', depth_covariate = TRUE))
  manual <- mae
  manual$log10_nUMI <- log10(manual$nUMI)
  ref <- suppressMessages(ModuleTraitCorrelation(manual, traits = 'age', covariates = 'log10_nUMI'))
  expect_equal(GetModuleTraitCorrelation(res), GetModuleTraitCorrelation(ref))
  expect_error(
    ModuleTraitCorrelation(sim_wgcna('mes'), traits = 'nCount_RNA', sample_col = 'Sample', depth_covariate = TRUE),
    'depth_covariate cannot be used'
  )
})
