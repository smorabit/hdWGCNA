# Pseudobulks of the simulated data, logCPM-normalized, and the modules of the 'sim' network.
sim_pseudobulk <- function() {
  if (is.null(.fixture_cache$pseudobulk)) {
    so <- sim_wgcna('kmes')
    X <- SeuratObject::LayerData(so, layer = 'counts')
    se <- AggregatePseudobulk(X, so@meta.data, 'Sample', 'cell_type')
    .fixture_cache$pseudobulk <- suppressMessages(NormalizeCounts(se, 'logCPM'))
  }
  .fixture_cache$pseudobulk
}

score_assay <- function(mae, assay, experiment = 'modules') {
  SummarizedExperiment::assay(mae[[experiment]], assay)
}

test_that('ulm scores match a direct decoupleR call with kME weights', {
  skip_if_not_installed('decoupleR')
  so <- sim_wgcna('kmes')
  se <- sim_pseudobulk()
  mae <- PseudobulkModuleScores(se, GetModules(so), assay_name = 'logCPM', background = 'all')

  expect_s4_class(mae, 'MultiAssayExperiment')
  expect_equal(names(mae), c('RNA', 'modules'))
  expect_equal(colnames(mae[['modules']]), colnames(se))

  # the workflow from Sam's analysis scripts
  net <- GetHubGenes(so, n_hubs = Inf)
  net$module <- as.character(net$module) # decoupleR indexes by factor codes otherwise
  direct <- decoupleR::run_ulm(
    mat = as.matrix(SummarizedExperiment::assay(se, 'logCPM')), network = net,
    .source = 'module', .target = 'gene_name', .mor = 'kME'
  )
  ulm <- score_assay(mae, 'ulm')
  expect_equal(ulm[cbind(direct$source, direct$condition)], direct$score)
  expect_false(anyNA(ulm))
  expect_false('grey' %in% rownames(ulm))
})

test_that('native ulm is the t-value of a regression on the module weights', {
  so <- sim_wgcna('kmes')
  se <- sim_pseudobulk()
  hubs <- GetHubGenes(so, n_hubs = Inf)
  mae <- PseudobulkModuleScores(se, hubs, assay_name = 'logCPM', background = 'all')
  X <- as.matrix(SummarizedExperiment::assay(se, 'logCPM'))
  w <- stats::setNames(rep(0, nrow(X)), rownames(X))
  blue <- hubs[hubs$module == 'blue', ]
  w[blue$gene_name] <- blue$kME
  fit <- summary(stats::lm(X[, 'S03.B'] ~ w))
  expect_equal(score_assay(mae, 'ulm')['blue', 'S03.B'], fit$coefficients['w', 't value'], tolerance = 1e-6)

  # background = 'non_module': the same regression without the other modules' genes
  mae <- PseudobulkModuleScores(se, hubs, assay_name = 'logCPM', background = 'non_module')
  expect_equal(S4Vectors::metadata(mae[['modules']])$scores$ulm$background, 'non_module')
  other <- hubs$gene_name[hubs$module != 'blue']
  keep <- !(rownames(X) %in% other)
  for (pb in c('S03.B', 'S06.A')) {
    fit <- summary(stats::lm(X[keep, pb] ~ w[keep]))
    expect_equal(
      score_assay(mae, 'ulm')['blue', pb], fit$coefficients[2, 't value'], tolerance = 1e-6
    )
  }

  # modules with fewer than minsize genes in the data are not scored
  expect_message(
    small <- PseudobulkModuleScores(se, hubs, assay_name = 'logCPM', n_genes = 4),
    'could not be scored'
  )
  expect_true(all(is.na(score_assay(small, 'ulm'))))
  small <- PseudobulkModuleScores(se, hubs, assay_name = 'logCPM', n_genes = 4, minsize = 3)
  expect_false(anyNA(score_assay(small, 'ulm')))
})

test_that('rowData describes the modules', {
  so <- sim_wgcna('kmes')
  mae <- PseudobulkModuleScores(sim_pseudobulk(), GetModules(so), assay_name = 'logCPM')
  rd <- SummarizedExperiment::rowData(mae[['modules']])
  mods <- GetModules(so)
  mods <- mods[mods$module != 'grey', ]
  expect_equal(rd['blue', 'color'], 'blue')
  expect_equal(rd['blue', 'n_genes'], sum(mods$module == 'blue'))
  expect_equal(
    S4Vectors::metadata(mae[['modules']])$scores$ulm$weight_col,
    'kME'
  )
})

test_that('eigengene method reproduces WGCNA::moduleEigengenes per module', {
  so <- sim_wgcna('kmes')
  se <- sim_pseudobulk()
  se_A <- se[, se$cell_type == 'A']
  mods <- GetModules(so)
  mae <- suppressMessages(PseudobulkModuleScores(se_A, mods, method = 'eigengene', assay_name = 'logCPM'))

  X <- as.matrix(SummarizedExperiment::assay(se_A, 'logCPM'))
  genes <- intersect(mods$gene_name[mods$module == 'blue'], rownames(X))
  expected <- WGCNA::moduleEigengenes(t(X[genes, ]), colors = rep('blue', length(genes)))$eigengenes[[1]]
  expect_equal(unname(score_assay(mae, 'eigengene')['blue', ]), expected)
})

test_that('eigengene split.by computes eigengenes within each group', {
  so <- sim_wgcna('kmes')
  se <- sim_pseudobulk()
  mods <- GetModules(so)
  split <- PseudobulkModuleScores(se, mods, method = 'eigengene', assay_name = 'logCPM', split.by = 'cell_type')
  alone <- PseudobulkModuleScores(se[, se$cell_type == 'B'], mods, method = 'eigengene', assay_name = 'logCPM')
  b <- se$cell_type == 'B'
  expect_equal(score_assay(split, 'eigengene')[, b], score_assay(alone, 'eigengene'))
  expect_error(
    PseudobulkModuleScores(se, mods, method = 'eigengene', assay_name = 'logCPM', split.by = 'nope'),
    'not found'
  )
})

test_that('average_ME averages the single-cell eigengenes of each pseudobulk', {
  so <- sim_wgcna('kmes')
  se <- sim_pseudobulk()
  MEs <- GetMEs(so)
  mae <- PseudobulkModuleScores(se, GetModules(so), method = 'average_ME', MEs = MEs)

  cells <- colnames(so)[so$Sample == 'S05' & so$cell_type == 'A']
  expect_equal(score_assay(mae, 'average_ME')['blue', 'S05.A'], mean(MEs[cells, 'blue']))
  expect_error(
    PseudobulkModuleScores(se, GetModules(so), method = 'average_ME'),
    'MEs is required'
  )
  old <- se
  S4Vectors::metadata(old)$pseudobulk <- NULL
  expect_error(
    PseudobulkModuleScores(old, GetModules(so), method = 'average_ME', MEs = MEs),
    'cell membership'
  )
})

test_that('several methods are stored as assays of one experiment', {
  skip_if_not_installed('decoupleR')
  so <- sim_wgcna('kmes')
  mods <- GetModules(so)
  mae <- PseudobulkModuleScores(sim_pseudobulk(), mods, assay_name = 'logCPM')
  mae <- PseudobulkModuleScores(mae, mods, method = 'mlm', assay_name = 'logCPM')
  mae <- PseudobulkModuleScores(mae, mods, method = 'wmean', assay_name = 'logCPM', statistic = 'norm_wmean', times = 20)
  expect_equal(SummarizedExperiment::assayNames(mae[['modules']]), c('ulm', 'mlm', 'wmean'))
  expect_equal(names(S4Vectors::metadata(mae[['modules']])$scores), c('ulm', 'mlm', 'wmean'))
  expect_message(
    PseudobulkModuleScores(mae, mods, assay_name = 'logCPM'),
    "Replacing the existing 'ulm'"
  )
  # a different set of modules cannot go into the same experiment...
  expect_error(
    PseudobulkModuleScores(mae, mods[mods$module != 'blue', ], assay_name = 'logCPM'),
    'different set of modules'
  )
  # ...but can go into another one
  mae <- PseudobulkModuleScores(mae, mods[mods$module != 'blue', ], assay_name = 'logCPM', experiment = 'subset')
  expect_equal(names(mae), c('RNA', 'modules', 'subset'))
  expect_error(
    PseudobulkModuleScores(mae, mods, method = 'wmean', assay_name = 'logCPM', statistic = 'nope', times = 20),
    "Statistic 'nope'"
  )
})

test_that('weights and n_genes select the genes used', {
  so <- sim_wgcna('kmes')
  se <- sim_pseudobulk()
  hubs <- GetHubGenes(so, n_hubs = Inf)

  # kME_<module> columns of GetModules() give the same weights as GetHubGenes()
  # (same background for both: GetHubGenes() has no grey genes)
  a <- PseudobulkModuleScores(se, GetModules(so), assay_name = 'logCPM', background = 'non_module')
  b <- PseudobulkModuleScores(se, hubs, assay_name = 'logCPM', background = 'non_module')
  expect_equal(score_assay(a, 'ulm'), score_assay(b, 'ulm')[rownames(score_assay(a, 'ulm')), ])

  top <- PseudobulkModuleScores(se, hubs, assay_name = 'logCPM', n_genes = 10)
  expect_true(all(SummarizedExperiment::rowData(top[['modules']])$n_genes == 10))

  equal <- PseudobulkModuleScores(se, hubs, assay_name = 'logCPM', weight_col = NULL)
  expect_false(isTRUE(all.equal(score_assay(equal, 'ulm'), score_assay(b, 'ulm'))))
  expect_error(PseudobulkModuleScores(se, hubs, assay_name = 'logCPM', weight_col = 'nope'), 'not found')
})

test_that('modules from several networks are scored per network', {
  skip_if_not_installed('decoupleR')
  so <- sim_wgcna('kmes')
  se <- sim_pseudobulk()
  hubs <- GetHubGenes(so, n_hubs = Inf)
  net1 <- transform(hubs, network = 'net1')
  net2 <- transform(hubs, network = 'net2', module = paste0(module, '_2'))
  both <- rbind(net1, net2)

  mae <- PseudobulkModuleScores(se, both, method = 'mlm', assay_name = 'logCPM')
  mlm <- score_assay(mae, 'mlm')
  # identical copies only stay estimable because each network is fitted on its own
  expect_false(anyNA(mlm))
  expect_equal(unname(mlm['blue', ]), unname(mlm['blue_2', ]))
  expect_equal(unique(SummarizedExperiment::rowData(mae[['modules']])$network), c('net1', 'net2'))

  net2$module <- net1$module
  expect_error(
    PseudobulkModuleScores(se, rbind(net1, net2), assay_name = 'logCPM'),
    'unique across networks'
  )
})

test_that('ulm background = non_module removes compositional false positives', {
  # hdw_sim: only M4 changes with condition (up in disease, cell type A). With all genes as
  # background, M4 rising makes the unchanged M3 and M5 look lower in A.
  so <- hdw_sim
  X <- SeuratObject::LayerData(so, layer = 'counts')
  se <- AggregatePseudobulk(X, so@meta.data, 'Sample', 'cell_type')
  se <- suppressMessages(NormalizeCounts(se, 'logCPM'))
  p_in_a <- function(background) {
    mae <- PseudobulkModuleScores(
      se, hdw_sim_modules, assay_name = 'logCPM', weight_col = NULL, background = background
    )
    res <- suppressMessages(FindPseudobulkDMEs(mae, 'condition', 'disease', 'control'))
    res <- res[res$group == 'A', ]
    stats::setNames(res$p_val, res$module)
  }
  all_bg <- p_in_a('all')
  non_module <- p_in_a('non_module')
  expect_lt(all_bg[['M3']], 0.01)
  expect_gt(non_module[['M3']], 0.05)
  expect_gt(non_module[['M5']], 0.05)
  expect_lt(non_module[['M4']], 1e-5)
})

test_that('ulm background = non_module leaves out only the same network\'s modules', {
  so <- sim_wgcna('kmes')
  se <- sim_pseudobulk()
  hubs <- GetHubGenes(so, n_hubs = Inf)
  net1 <- transform(hubs, network = 'net1')
  net2 <- hubs[hubs$module %in% c('blue', 'turquoise'), ]
  net2 <- transform(net2, network = 'net2', module = paste0(module, '_2'))
  alone <- score_assay(PseudobulkModuleScores(se, net1, assay_name = 'logCPM'), 'ulm')
  both <- score_assay(PseudobulkModuleScores(se, rbind(net1, net2), assay_name = 'logCPM'), 'ulm')
  expect_equal(both[rownames(alone), ], alone)
  # a network with only part of the modules leaves out fewer genes
  expect_false(isTRUE(all.equal(unname(both['blue', ]), unname(both['blue_2', ]))))
})

test_that('input checks give clear errors', {
  so <- sim_wgcna('kmes')
  se <- sim_pseudobulk()
  mods <- GetModules(so)
  expect_error(PseudobulkModuleScores(se, mods), 'assay_name is required')
  expect_error(PseudobulkModuleScores(se, mods, assay_name = 'VST'), "Assay 'VST' not found")
  expect_error(PseudobulkModuleScores(se, mods, method = 'pca', assay_name = 'logCPM'), 'method must be one of')
  expect_error(PseudobulkModuleScores(mods, mods), 'must be a SummarizedExperiment')
  expect_error(PseudobulkModuleScores(se, mods[, c('gene_name', 'color')]), "'gene_name' and 'module'")
  expect_error(
    PseudobulkModuleScores(se, mods, assay_name = 'logCPM', experiment = 'RNA'),
    'different names'
  )
  expect_error(
    PseudobulkModuleScores(se, mods, assay_name = 'logCPM', background = 'nope'),
    "background must be 'grey', 'non_module', 'all' or a character vector"
  )
})

test_that('ulm background = grey is the regression on the module and grey genes', {
  so <- sim_wgcna('kmes')
  se <- sim_pseudobulk()
  mods <- GetModules(so)
  X <- as.matrix(SummarizedExperiment::assay(se, 'logCPM'))
  mae <- suppressWarnings(PseudobulkModuleScores(se, mods, assay_name = 'logCPM', background = 'grey'))
  expect_equal(S4Vectors::metadata(mae[['modules']])$scores$ulm$background, 'grey')
  expect_false('grey' %in% rownames(score_assay(mae, 'ulm')))

  blue <- mods[mods$module == 'blue', ]
  w <- stats::setNames(rep(0, nrow(X)), rownames(X))
  w[blue$gene_name] <- blue$kME_blue
  keep <- rownames(X) %in% c(blue$gene_name, mods$gene_name[mods$module == 'grey'])
  for (pb in c('S03.B', 'S06.A')) {
    fit <- summary(stats::lm(X[keep, pb] ~ w[keep]))
    expect_equal(score_assay(mae, 'ulm')['blue', pb], fit$coefficients[2, 't value'], tolerance = 1e-6)
  }

  # grey is the default
  default <- PseudobulkModuleScores(se, mods, assay_name = 'logCPM')
  expect_equal(score_assay(default, 'ulm'), score_assay(mae, 'ulm'))
  expect_length(S4Vectors::metadata(default[['modules']])$scores$ulm$grey_fallback, 0)

  # without grey genes, or with fewer than 200, the non_module background is used, with a message
  nm <- score_assay(PseudobulkModuleScores(se, mods, assay_name = 'logCPM', background = 'non_module'), 'ulm')
  expect_message(
    no_grey <- PseudobulkModuleScores(se, mods[mods$module != 'grey', ], assay_name = 'logCPM'),
    "Fewer than 200 grey genes in the data for the network \\(0\\); using background = 'non_module'"
  )
  expect_equal(score_assay(no_grey, 'ulm'), nm)
  expect_equal(S4Vectors::metadata(no_grey[['modules']])$scores$ulm$grey_fallback, '')
  grey_genes <- mods$gene_name[mods$module == 'grey']
  few <- mods[mods$module != 'grey' | mods$gene_name %in% grey_genes[1:199], ]
  expect_message(
    few_sc <- score_assay(PseudobulkModuleScores(se, few, assay_name = 'logCPM'), 'ulm'),
    '\\(199\\)'
  )
  expect_equal(few_sc, nm)
  enough <- mods[mods$module != 'grey' | mods$gene_name %in% grey_genes[1:200], ]
  expect_no_message(PseudobulkModuleScores(se, enough, assay_name = 'logCPM'))
})

test_that('ulm background = grey uses the grey genes of each network', {
  so <- sim_wgcna('kmes')
  se <- sim_pseudobulk()
  mods <- GetModules(so)[, c('gene_name', 'module')]
  net2 <- transform(mods, network = 'net2', module = ifelse(module == 'grey', 'grey', paste0(module, '_2')))
  net1 <- transform(mods, network = 'net1')
  # net2 has a different grey set: half of net1's grey genes
  grey1 <- net1$gene_name[net1$module == 'grey']
  net2 <- net2[net2$module != 'grey' | net2$gene_name %in% grey1[seq_len(length(grey1) %/% 2)], ]
  sc <- suppressWarnings(score_assay(
    PseudobulkModuleScores(
      se, rbind(net1, net2), assay_name = 'logCPM', weight_col = NULL, background = 'grey'
    ), 'ulm'
  ))
  alone <- suppressWarnings(score_assay(
    PseudobulkModuleScores(se, net1, assay_name = 'logCPM', weight_col = NULL, background = 'grey'), 'ulm'
  ))
  expect_equal(sc[rownames(alone), ], alone)
  expect_false(isTRUE(all.equal(unname(sc['blue', ]), unname(sc['blue_2', ]))))

  # a network without grey genes falls back alone
  no_grey2 <- rbind(net1, net2[net2$module != 'grey', ])
  expect_message(
    mixed <- score_assay(PseudobulkModuleScores(se, no_grey2, assay_name = 'logCPM', weight_col = NULL), 'ulm'),
    "network 'net2'"
  )
  expect_equal(mixed[rownames(alone), ], alone)
  nm2 <- score_assay(PseudobulkModuleScores(
    se, no_grey2, assay_name = 'logCPM', weight_col = NULL, background = 'non_module'
  ), 'ulm')
  expect_equal(mixed[grepl('_2$', rownames(mixed)), ], nm2[grepl('_2$', rownames(nm2)), ])
})

test_that('ulm with a custom background is the regression on the module and the given genes', {
  so <- sim_wgcna('kmes')
  se <- sim_pseudobulk()
  hubs <- GetHubGenes(so, n_hubs = Inf)
  X <- as.matrix(SummarizedExperiment::assay(se, 'logCPM'))
  non_mod <- setdiff(rownames(X), hubs$gene_name)
  # background: 200 non-module genes, plus genes of other modules (left out) and of blue itself
  bg <- c(non_mod[seq_len(200)], hubs$gene_name[hubs$module == 'turquoise'][1:5],
    hubs$gene_name[hubs$module == 'blue'][1:3], 'not_a_gene')
  mae <- PseudobulkModuleScores(se, hubs, assay_name = 'logCPM', background = bg)
  meta <- S4Vectors::metadata(mae[['modules']])$scores$ulm
  expect_equal(meta$background, 'custom')
  expect_false('not_a_gene' %in% meta$background_genes)

  blue <- hubs[hubs$module == 'blue', ]
  w <- stats::setNames(rep(0, nrow(X)), rownames(X))
  w[blue$gene_name] <- blue$kME
  keep <- rownames(X) %in% c(blue$gene_name, non_mod[seq_len(200)])
  for (pb in c('S03.B', 'S06.A')) {
    fit <- summary(stats::lm(X[keep, pb] ~ w[keep]))
    expect_equal(score_assay(mae, 'ulm')['blue', pb], fit$coefficients[2, 't value'], tolerance = 1e-6)
  }

  # all non-module genes as custom background = 'non_module'
  nm <- score_assay(PseudobulkModuleScores(se, hubs, assay_name = 'logCPM'), 'ulm')
  custom_all <- score_assay(PseudobulkModuleScores(se, hubs, assay_name = 'logCPM', background = non_mod), 'ulm')
  expect_equal(custom_all, nm)

  expect_warning(
    PseudobulkModuleScores(se, hubs, assay_name = 'logCPM', background = non_mod[1:50]),
    'Few background genes'
  )
  expect_error(
    PseudobulkModuleScores(se, hubs, assay_name = 'logCPM', background = c(hubs$gene_name[1:20], 'x')),
    'at least 10 are needed'
  )
  expect_error(
    PseudobulkModuleScores(se, hubs, method = 'eigengene', assay_name = 'logCPM', background = non_mod),
    "only used with method = 'ulm'"
  )
  expect_error(PseudobulkModuleScores(se, hubs, assay_name = 'logCPM', background = 1:10), 'character vector')
})
