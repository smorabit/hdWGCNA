test_that('FindPseudobulkDMEs finds the planted differential module', {
  mae <- sim_truth_scores()
  expect_message(
    res <- FindPseudobulkDMEs(mae, 'condition', ident.1 = 'disease', ident.2 = 'control'),
    'Testing within each cell_type'
  )
  expect_equal(
    colnames(res),
    c(
      'module', 'group', 'effect', 'SE', 't', 'df', 'p_val', 'p_val_adj', 'avg_score', 'n.1',
      'n.2', 'n_genes', 'color'
    )
  )
  expect_equal(nrow(res), 15) # 5 modules x 3 cell types
  m4 <- res[res$module == 'M4' & res$group == 'A', ]
  expect_gt(m4$effect, 0)
  expect_lt(m4$p_val_adj, 1e-4)
  expect_equal(c(m4$n.1, m4$n.2), c(4, 4))
  expect_equal(m4$color, 'gold')
  # M4 is the strongest result
  expect_equal(res$module[which.min(res$p_val)], 'M4')
  expect_equal(res$SE, abs(res$effect / res$t))
})

test_that('results match an ordinary per-module linear model (no eBayes)', {
  mae <- sim_truth_scores()
  mae$age <- stats::setNames(c(30, 45, 52, 61, 38, 70, 49, 58), sprintf('S%02d', 1:8))[as.character(mae$Sample)]
  res <- suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease', 'control', covariates = 'age'))
  res <- res[res$group == 'B', ]

  cd <- as.data.frame(MultiAssayExperiment::colData(mae))
  b <- cd$cell_type == 'B'
  scores <- SummarizedExperiment::assay(mae[['modules']], 'ulm')[, b]
  cond <- factor(cd$condition[b], levels = c('control', 'disease'))
  for (m in rownames(scores)) {
    co <- summary(stats::lm(scores[m, ] ~ cond + cd$age[b]))$coefficients
    expect_equal(res$effect[res$module == m], co[2, 'Estimate'])
    expect_equal(res$SE[res$module == m], co[2, 'Std. Error'])
    expect_equal(res$t[res$module == m], co[2, 't value'])
    expect_equal(res$p_val[res$module == m], co[2, 'Pr(>|t|)'])
  }
  expect_equal(unique(res$df), 5)
  expect_equal(res$p_val_adj, stats::p.adjust(res$p_val, 'BH'))
})

test_that('a binary condition gets the same p-value as ModuleTraitCorrelation', {
  mae <- sim_truth_scores()
  dme <- suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease', 'control'))
  mtc <- GetModuleTraitCorrelation(suppressMessages(ModuleTraitCorrelation(mae, traits = 'condition')))
  m <- merge(dme, mtc, by = c('group', 'module'), suffixes = c('.dme', '.mtc'))
  expect_equal(nrow(m), 15)
  expect_equal(m$p_val.dme, m$p_val.mtc)
  expect_equal(abs(m$t), abs(m$statistic))
})

test_that('ident.2 = NULL compares ident.1 with all other pseudobulks', {
  mae <- sim_truth_scores()
  a <- suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease', 'control'))
  b <- suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease'))
  expect_equal(a, b)

  # three levels: ident.2 restricts the comparison
  mae$cond3 <- ifelse(mae$Sample %in% c('S07', 'S08'), 'other', as.character(mae$condition))
  vs_control <- suppressMessages(FindPseudobulkDMEs(mae, 'cond3', 'disease', 'control', min_samples = 2))
  vs_rest <- suppressMessages(FindPseudobulkDMEs(mae, 'cond3', 'disease', min_samples = 2))
  expect_equal(unique(vs_control$n.2), 4)
  expect_equal(unique(vs_rest$n.2), 6)
})

test_that('split.by = FALSE tests all pseudobulks together', {
  mae <- sim_truth_scores()
  res <- FindPseudobulkDMEs(mae, 'condition', 'disease', 'control', split.by = FALSE)
  expect_equal(unique(res$group), 'all')
  expect_equal(unique(res$n.1), 12)
  res <- FindPseudobulkDMEs(mae, 'condition', 'disease', 'control', split.by = 'cell_type')
  expect_equal(sort(unique(res$group)), c('A', 'B', 'C'))
})

test_that('covariates, numeric conditions and blocks are handled', {
  mae <- sim_truth_scores()
  set.seed(1)
  ages <- stats::setNames(stats::rnorm(8, 60, 10), sprintf('S%02d', 1:8))
  mae$age <- ages[as.character(mae$Sample)]

  adj <- suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease', 'control', covariates = 'age'))
  plain <- suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease', 'control'))
  expect_false(isTRUE(all.equal(adj$p_val, plain$p_val)))
  expect_lt(adj$p_val[adj$module == 'M4' & adj$group == 'A'], 1e-4)

  # a numeric condition is tested as a slope
  slope <- suppressMessages(FindPseudobulkDMEs(mae, 'age', covariates = 'condition'))
  expect_true(all(is.na(slope$n.1)))
  expect_equal(nrow(slope), 15)

  # a covariate that is constant within each group is dropped, not an error
  constant <- suppressMessages(
    FindPseudobulkDMEs(mae, 'condition', 'disease', 'control', covariates = 'cell_type')
  )
  expect_equal(constant, plain)

  # repeated measures: pairs of samples from the same donor
  donors <- stats::setNames(rep(paste0('D', 1:4), 2), sprintf('S%02d', c(1, 2, 3, 4, 5, 6, 7, 8)))
  mae$donor <- donors[as.character(mae$Sample)]
  blocked <- suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease', 'control', block = 'donor'))
  expect_equal(nrow(blocked), 15)
  expect_false(isTRUE(all.equal(blocked$p_val, plain$p_val)))
})

test_that('confounded designs and small groups are skipped with a warning', {
  mae <- sim_truth_scores()
  mae$batch <- as.character(mae$condition)
  confounded <- function() {
    suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease', 'control', covariates = 'batch'))
  }
  expect_error(suppressWarnings(confounded()), 'No group had enough')
  w <- capture_warnings(try(confounded(), silent = TRUE))
  expect_length(w, 3)
  expect_match(w, 'confounded')

  # cell type C keeps a single control pseudobulk
  se <- mae[['modules']]
  se <- se[, !(se$cell_type == 'C' & se$Sample %in% c('S01', 'S02', 'S03'))]
  w <- capture_warnings(res <- suppressMessages(FindPseudobulkDMEs(se, 'condition', 'disease', 'control')))
  expect_match(w, 'Skipping C: 4 vs 1 pseudobulks')
  expect_equal(sort(unique(res$group)), c('A', 'B'))
})

test_that('a SummarizedExperiment of scores works as input', {
  mae <- sim_truth_scores()
  from_se <- suppressMessages(FindPseudobulkDMEs(mae[['modules']], 'condition', 'disease', 'control'))
  from_mae <- suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease', 'control'))
  expect_equal(from_se, from_mae)
})

test_that('input checks give clear errors', {
  mae <- sim_truth_scores()
  expect_error(FindPseudobulkDMEs(mae, 'nope', 'a'), 'not found in the pseudobulk metadata')
  expect_error(FindPseudobulkDMEs(mae, 'condition', 'sick'), "'sick' is not a level")
  expect_error(FindPseudobulkDMEs(mae, 'condition', ident.2 = 'control'), 'ident.2 needs ident.1')
  mae$one <- 'x'
  expect_error(FindPseudobulkDMEs(mae, 'one'), 'only one level')
  expect_error(FindPseudobulkDMEs(mae, 'condition', 'disease', 'disease'), 'must be different')
  expect_error(FindPseudobulkDMEs(mae, 'condition', 'disease', assay_name = 'mlm'), "Assay 'mlm'")
  expect_error(FindPseudobulkDMEs(mae, 'condition', 'disease', experiment = 'x'), "Experiment 'x'")
  expect_error(FindPseudobulkDMEs(data.frame(), 'condition', 'disease'), 'must be a MultiAssayExperiment')
})

test_that('DME plots work on pseudobulk results without a Seurat object', {
  mae <- sim_truth_scores()
  res <- suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease', 'control'))
  expect_equal(unique(res$n_genes), 50)

  p <- PlotDMEsVolcano(res[res$group == 'A', ])
  expect_s3_class(p, 'ggplot')
  expect_equal(rlang::as_label(p$mapping$x), 'effect')
  expect_equal(p$labels$x, 'Effect (difference in module score)')
  expect_silent(ggplot2::ggplot_build(p))

  plots <- PlotDMEsLollipop(res, group.by = 'group')
  expect_equal(names(plots), c('A', 'B', 'C'))
  expect_equal(plots$A$labels$x, 'Effect (difference in module score)')
  expect_silent(ggplot2::ggplot_build(plots$A))
  # module colors come from the results
  built <- ggplot2::ggplot_build(plots$A)
  expect_true('gold' %in% built$data[[3]]$colour)

  expect_error(PlotDMEsVolcano(res[, setdiff(colnames(res), 'color')]), 'Provide seurat_obj')
  expect_error(PlotDMEsVolcano(res, effect = 'nope'), "'nope' not found")
})

test_that('depth_covariate adds log10 nUMI as a covariate', {
  mae <- sim_truth_scores()
  expect_true('nUMI' %in% colnames(MultiAssayExperiment::colData(mae)))
  res <- suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease', 'control', depth_covariate = TRUE))
  manual <- mae
  manual$log10_nUMI <- log10(manual$nUMI)
  ref <- suppressMessages(FindPseudobulkDMEs(manual, 'condition', 'disease', 'control', covariates = 'log10_nUMI'))
  expect_equal(res, ref)
  default <- suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease', 'control'))
  expect_false(isTRUE(all.equal(res$p_val, default$p_val)))

  # a score SummarizedExperiment without nUMI
  se <- mae[['modules']]
  SummarizedExperiment::colData(se) <- MultiAssayExperiment::colData(mae)[colnames(se), c('condition', 'cell_type')]
  expect_error(
    FindPseudobulkDMEs(se, 'condition', 'disease', 'control', depth_covariate = TRUE),
    'needs the nUMI column'
  )
})


test_that('ident.1 = NULL tests all levels with an F-test', {
  mae <- sim_truth_scores()
  mae$cond3 <- c(rep('control', 4), rep('mild', 2), rep('disease', 2))[as.integer(mae$Sample)]
  res <- suppressMessages(FindPseudobulkDMEs(mae, 'cond3', min_samples = 2))
  expect_equal(
    colnames(res),
    c('module', 'group', 'F', 'df1', 'df2', 'eta2', 'p_val', 'p_val_adj', 'avg_score', 'n', 'n_genes', 'color')
  )
  expect_equal(nrow(res), 15)
  cd <- as.data.frame(MultiAssayExperiment::colData(mae))
  a <- cd$cell_type == 'A'
  scores <- SummarizedExperiment::assay(mae[['modules']], 'ulm')[, a]
  for (m in rownames(scores)) {
    av <- stats::anova(stats::lm(scores[m, ] ~ factor(cd$cond3[a])))
    r <- res[res$group == 'A' & res$module == m, ]
    expect_equal(r$F, av$`F value`[1])
    expect_equal(r$p_val, av$`Pr(>F)`[1])
    expect_equal(r$eta2, av$`Sum Sq`[1] / sum(av$`Sum Sq`))
    expect_equal(c(r$df1, r$df2), c(2, 5))  # 8 pseudobulks, 3 levels
  }
  # M4 (up in disease, cell type A) is found
  expect_lt(res$p_val[res$group == 'A' & res$module == 'M4'], 1e-3)
  # two levels: the F-test equals the squared t-test
  two <- suppressMessages(FindPseudobulkDMEs(mae, 'condition'))
  t_res <- suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease', 'control'))
  expect_equal(two$F, t_res$t^2)
  expect_equal(two$p_val, t_res$p_val)
  # each level needs min_samples pseudobulks
  w <- capture_warnings(
    expect_error(suppressMessages(FindPseudobulkDMEs(mae, 'cond3')), 'No group had enough')
  )
  expect_length(w, 3)
  expect_match(w, 'disease = 2')
})

test_that('FindAllPseudobulkDMEs tests each level against the rest', {
  mae <- sim_truth_scores()
  mae$cond3 <- c(rep('control', 4), rep('mild', 2), rep('disease', 2))[as.integer(mae$Sample)]
  expect_message(
    all_res <- FindAllPseudobulkDMEs(mae, 'cond3', min_samples = 2),
    'Testing within each cell_type'
  )
  expect_equal(colnames(all_res)[1], 'ident.1')
  expect_equal(sort(unique(all_res$ident.1)), c('control', 'disease', 'mild'))
  expect_equal(nrow(all_res), 45)
  one <- suppressMessages(FindPseudobulkDMEs(mae, 'cond3', 'mild', min_samples = 2))
  expect_equal(all_res[all_res$ident.1 == 'mild', -1], one, ignore_attr = TRUE)
  # a level with too few pseudobulks is skipped with a warning
  w <- capture_warnings(res3 <- FindAllPseudobulkDMEs(mae, 'cond3', min_samples = 3))
  expect_true(any(grepl('Skipping disease', w)))
  expect_false('disease' %in% res3$ident.1)
  expect_error(FindAllPseudobulkDMEs(mae, 'cond3', ident.1 = 'mild'), 'not used')
  mae$num <- as.numeric(mae$Sample)
  expect_error(FindAllPseudobulkDMEs(mae, 'num'), 'must be categorical')
})
