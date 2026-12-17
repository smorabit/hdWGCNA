# NetRep preservation of the cell type A network ('sim') in the cell type B network ('simB'),
# and the reverse. M1 (shared) should be preserved, M2 and M4 (A-specific) should not.
sim_netrep <- function() {
  if (is.null(.fixture_cache$netrep)) {
    withr::local_seed(1)
    so <- sim_two_networks()
    so <- ModulePreservationNetRep(
      so, so, name = 'A_in_B', wgcna_name = 'simB', wgcna_name_ref = 'sim', n_permutations = 200
    )
    so <- ModulePreservationNetRep(
      so, so, name = 'B_in_A', wgcna_name = 'sim', wgcna_name_ref = 'simB', n_permutations = 200
    )
    .fixture_cache$netrep <- so
  }
  .fixture_cache$netrep
}

test_that('ModulePreservationNetRep separates preserved and cell-type-specific modules', {
  skip_on_cran()
  skip_if_not_installed('NetRep')
  so <- sim_netrep()
  res <- GetModulePreservation(so, 'A_in_B', 'simB')
  s <- res$summary
  expect_equal(
    colnames(s)[1:7],
    c('module', 'color', 'n_genes', 'prop_present', 'Z_density', 'n_significant', 'status')
  )
  expect_equal(s$Z_density, (s$Z_avg.weight + s$Z_coherence) / 2)
  expect_true(all(paste0('Z_', colnames(res$observed)) %in% colnames(s)))
  expect_true(all(paste0('p_', colnames(res$observed)) %in% colnames(s)))
  expect_equal(s$padj_coherence, unname(stats::p.adjust(res$p.values[s$module, 'coherence'], 'BH')))
  expect_equal(res$params$p_adjust, 'BH')
  expect_null(res$nulls)
  expect_equal(res$params$n_permutations, 200)

  rec <- sim_module_recovery(SetActiveWGCNA(so, 'sim'))
  m1 <- s[s$module == rec['M1', 'best_match'], ]
  expect_gt(m1$Z_density, 5)
  expect_equal(as.character(m1$status), 'Strong')
  for (m in c('M2', 'M4')) {
    cur <- s[s$module == rec[m, 'best_match'], ]
    expect_lt(cur$Z_density, 2)
    # density is not preserved; correlation-pattern statistics can be (cor.cor is
    # significant for every module in this simulation), which no longer counts
    expect_true(as.character(cur$status) %in% c('None', 'Weak'))
    if (!(cur$padj_avg.weight < 0.05 || cur$padj_coherence < 0.05)) {
      expect_equal(as.character(cur$status), 'None')
    }
    expect_false(cur$padj_avg.weight < 0.05 && cur$padj_coherence < 0.05)
  }
  expect_true(all(s$prop_present == 1))
  padj <- apply(res$p.values[s$module, ], 2, stats::p.adjust, method = 'BH')
  expect_equal(s$n_significant, unname(rowSums(padj < 0.05)))
})

test_that('preservation status follows the classification rules', {
  stats <- c('avg.weight', 'coherence', 'cor.cor', 'cor.degree', 'cor.contrib', 'avg.cor', 'avg.contrib')
  # columns: avg.weight, coherence (density), then the five correlation-pattern statistics
  p <- rbind(
    strong = rep(0.01, 7),
    moderate_both = c(0.01, 0.01, 0.01, 0.01, 0.5, 0.5, 0.5),
    moderate_one = c(0.5, 0.01, 0.01, 0.01, 0.01, 0.01, 0.5),
    weak = c(0.01, 0.5, 0.01, 0.5, 0.5, 0.5, 0.5),
    # regression: five correlation-pattern statistics alone used to give 'Weak'
    none_pattern_only = c(0.5, 0.5, 0.01, 0.01, 0.01, 0.01, 0.01),
    none_one = c(0.01, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5),
    none = rep(0.5, 7)
  )
  colnames(p) <- stats
  obs <- p * 0 + 1
  res <- list(
    observed = obs, p.values = p,
    nulls = array(stats::rnorm(7 * 7 * 20), c(7, 7, 20), dimnames = list(rownames(p), stats, NULL)),
    propVarsPresent = stats::setNames(rep(1, 7), rownames(p))
  )
  modules <- data.frame(gene_name = paste0('g', 1:7), module = rownames(p), color = 'red')
  labels <- stats::setNames(rownames(p), paste0('g', 1:7))
  s <- netrep_summary(res, modules, labels, alpha = 0.05, p_adjust = 'none')
  expect_equal(
    as.character(s$status),
    c('Strong', 'Moderate', 'Moderate', 'Weak', 'None', 'None', 'None')
  )
  # with BH across the six modules, p = 0.01 stays below 0.05 here
  s_bh <- netrep_summary(res, modules, labels, alpha = 0.05)
  expect_equal(s_bh$padj_avg.weight, unname(stats::p.adjust(p[, 'avg.weight'], 'BH')))
})

test_that('ModulePreservationNetRep accepts pseudobulk data and gene mappings', {
  skip_on_cran()
  skip_if_not_installed('NetRep')
  withr::local_seed(2)
  so <- sim_two_networks()
  X <- SeuratObject::LayerData(so, layer = 'counts')
  pb <- suppressMessages(NormalizeCounts(AggregatePseudobulk(X, so@meta.data, 'Sample', 'cell_type'), 'logCPM'))
  so <- ModulePreservationNetRep(
    so, so, name = 'pb', wgcna_name = 'simB', wgcna_name_ref = 'sim', n_permutations = 100,
    data_ref = pb[, pb$cell_type == 'A'], data_query = pb[, pb$cell_type == 'B'], assay_name = 'logCPM',
    keep_nulls = TRUE
  )
  res <- GetModulePreservation(so, 'pb', 'simB')
  expect_equal(res$params$data_ref, 'user')
  expect_equal(dim(res$nulls)[3], 100)
  expect_error(
    ModulePreservationNetRep(so, so, name = 'x', wgcna_name = 'simB', wgcna_name_ref = 'sim', data_ref = pb),
    'assay_name must name an assay'
  )
})

test_that('gene_mapping renames query genes in both the TOM and the data', {
  tom <- matrix(1:4, 2, dimnames = list(c('qa', 'qb'), c('qa', 'qb')))
  out <- rename_genes(tom, c(qa = 'a', qb = 'b'), 'both')
  expect_equal(dimnames(out), list(c('a', 'b'), c('a', 'b')))
  X <- matrix(1:6, 3, dimnames = list(NULL, c('qa', 'qz')))
  out <- rename_genes(X, c(qa = 'a', qb = 'b'), 'columns')
  expect_equal(colnames(out), 'a')
})

test_that('TOM_use takes the query network from another experiment', {
  skip_on_cran()
  skip_if_not_installed('NetRep')
  withr::local_seed(3)
  so <- sim_two_networks()
  # an experiment without a network of its own (like projected modules) stores the results
  so@misc$holder <- so@misc$simB[c('wgcna_modules', 'wgcna_genes', 'wgcna_params')]
  so <- ModulePreservationNetRep(
    so, so, name = 'A_in_B', wgcna_name = 'holder', TOM_use = 'simB', wgcna_name_ref = 'sim',
    n_permutations = 50
  )
  res <- GetModulePreservation(so, 'A_in_B', 'holder')
  expect_equal(res$params$query, 'simB')
  # the lollipop plot of the vignette still works on NetRep results
  p <- PlotModulePreservationLollipop(so, name = 'A_in_B', features = 'average', wgcna_name = 'holder')
  expect_true(inherits(p, 'ggplot') || all(vapply(p, inherits, logical(1), what = 'ggplot')))
  # default for NetRep results: the two density statistics only
  p <- PlotModulePreservationLollipop(so, name = 'A_in_B', wgcna_name = 'holder')
  expect_s3_class(p, 'ggplot')
  expect_match(p$labels$title, 'Density')
  res <- GetModulePreservation(so, 'A_in_B', 'holder')
  fdr <- matrix(stats::p.adjust(res$p.values, 'fdr'), nrow(res$p.values), dimnames = dimnames(res$p.values))
  expect_equal(
    sort(p$data$value),
    sort(unname(rowMeans(fdr[, c('avg.weight', 'coherence')])))
  )
  expect_error(
    PlotModulePreservationLollipop(so, name = 'A_in_B', features = 'nope', wgcna_name = 'holder'),
    'density, average'
  )
})

test_that('deprecated arguments warn', {
  skip_on_cran()
  skip_if_not_installed('NetRep')
  so <- sim_two_networks()
  expect_warning(
    ModulePreservationNetRep(
      so, so, name = 'x', wgcna_name = 'simB', wgcna_name_ref = 'sim', n_permutations = 20, ref_power = 1
    ),
    'deprecated and ignored'
  )
})

test_that('module_overlap computes Jaccard, odds ratios and Fisher p-values', {
  ref <- data.frame(gene_name = paste0('g', 1:30), module = rep(c('a', 'b', 'grey'), each = 10))
  query <- data.frame(gene_name = paste0('g', c(1:8, 21:30, 11:20)), module = rep(c('x', 'y', 'z'), c(8, 10, 10)))
  ov <- module_overlap(ref, query)
  expect_equal(levels(ov$module_ref), c('a', 'b'))
  ax <- ov[ov$module_ref == 'a' & ov$module_query == 'x', ]
  expect_equal(ax$n_overlap, 8)
  expect_equal(ax$jaccard, 8 / 10)
  # universe: the 30 genes of either network
  ft <- stats::fisher.test(matrix(c(8, 2, 0, 20), 2), alternative = 'greater')
  expect_equal(ax$p_val, ft$p.value)
  expect_equal(ax$odds_ratio, unname(ft$estimate))
  expect_equal(ov$fdr, stats::p.adjust(ov$p_val, 'BH'))
})

test_that('preservation plots build', {
  skip_on_cran()
  skip_if_not_installed('NetRep')
  local_null_device()
  so <- sim_netrep()
  p <- PlotModulePreservationOverlap(
    so, so, name = 'A_in_B', name_reverse = 'B_in_A', wgcna_name_ref = 'sim', wgcna_name_query = 'simB'
  )
  expect_s3_class(p, 'patchwork')
  expect_no_error(patchwork::patchworkGrob(p))
  tab <- PlotModulePreservationOverlap(so, so, wgcna_name_ref = 'sim', wgcna_name_query = 'simB', return_table = TRUE)
  rec <- sim_module_recovery(so)
  best <- tab[tab$module_ref == rec['M1', 'best_match'], ]
  expect_true(min(best$fdr) < 0.05)
  # only one direction
  expect_s3_class(
    PlotModulePreservationOverlap(so, so, name = 'A_in_B', wgcna_name_ref = 'sim', wgcna_name_query = 'simB'),
    'patchwork'
  )
  expect_error(
    PlotModulePreservationOverlap(so, so, name = 'nope', wgcna_name_ref = 'sim', wgcna_name_query = 'simB'),
    'Invalid module preservation name'
  )

  plots <- PlotModuleTOMComparison(so, so, wgcna_name_ref = 'sim', wgcna_name_query = 'simB')
  mods <- setdiff(levels(GetModules(so, 'sim')$module), 'grey')
  expect_equal(names(plots), mods)
  expect_s3_class(plots[[1]], 'patchwork')
  expect_no_error(patchwork::patchworkGrob(plots[[1]]))
})
