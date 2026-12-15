test_that('FindPseudobulkDMEs finds the planted differential module', {
  mae <- sim_truth_scores()
  expect_message(
    res <- FindPseudobulkDMEs(mae, 'condition', ident.1 = 'disease', ident.2 = 'control'),
    'Testing within each cell_type'
  )
  expect_equal(
    colnames(res),
    c(
      'module', 'group', 'effect', 'SE', 't', 'p_val', 'p_val_adj', 'avg_score', 'n.1', 'n.2',
      'n_genes', 'color'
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

test_that('results match a direct limma fit', {
  mae <- sim_truth_scores()
  res <- suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease', 'control'))
  res <- res[res$group == 'B', ]

  cd <- as.data.frame(MultiAssayExperiment::colData(mae))
  b <- cd$cell_type == 'B'
  scores <- SummarizedExperiment::assay(mae[['modules']], 'ulm')[, b]
  design <- stats::model.matrix(~ factor(cd$condition[b], levels = c('control', 'disease')))
  fit <- limma::eBayes(limma::lmFit(scores, design))
  tt <- limma::topTable(fit, coef = 2, number = Inf, sort.by = 'none')
  expect_equal(res$effect, unname(tt$logFC))
  expect_equal(res$p_val, unname(tt$P.Value))
  expect_equal(res$p_val_adj, unname(tt$adj.P.Val))
})

test_that('ident.2 = NULL compares ident.1 with all other pseudobulks', {
  mae <- sim_truth_scores()
  a <- suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease', 'control'))
  b <- suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease'))
  expect_equal(a, b)

  # three levels: ident.2 restricts the comparison
  mae$cond3 <- ifelse(mae$Sample %in% c('S07', 'S08'), 'other', as.character(mae$condition))
  vs_control <- suppressMessages(FindPseudobulkDMEs(mae, 'cond3', 'disease', 'control'))
  vs_rest <- suppressMessages(FindPseudobulkDMEs(mae, 'cond3', 'disease'))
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
  expect_error(FindPseudobulkDMEs(mae, 'condition'), 'ident.1 is required')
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
