test_that('ModuleEigengenes computes MEs and harmonized MEs for every module', {
  so <- sim_wgcna('mes')
  mods <- levels(GetModules(so)$module)
  MEs <- GetMEs(so, harmonized = FALSE)
  hMEs <- GetMEs(so, harmonized = TRUE)

  expect_true(all(mods %in% colnames(MEs)))
  expect_equal(dim(hMEs), dim(MEs))
  expect_equal(rownames(MEs), colnames(so))
  expect_false(isTRUE(all.equal(hMEs, MEs)))
})

test_that('ME loadings are numeric and do not accumulate across runs', {
  skip_on_cran()
  so <- sim_wgcna('mes')
  loadings <- GetMELoadings(so, harmonized = FALSE)
  expect_true(is.numeric(loadings))
  expect_true(all(names(loadings) %in% rownames(so)))
  expect_true(is.numeric(GetMELoadings(so, harmonized = TRUE)))

  so <- ModuleEigengenes(so, group.by.vars = 'Sample', verbose = FALSE)
  expect_length(GetMELoadings(so, harmonized = FALSE), length(loadings))
})

# regression test for #433: the ScaleData check failed when @commands had no ScaleData entry
test_that('harmonized MEs do not depend on ScaleData having been recorded', {
  skip_on_cran()
  so <- sim_wgcna('network')
  so@commands <- list()
  so <- ModuleEigengenes(so, group.by.vars = 'Sample', verbose = FALSE)
  hMEs <- GetMEs(so, harmonized = TRUE)
  expect_equal(nrow(hMEs), ncol(so))
  expect_true(all(levels(GetModules(so)$module) %in% colnames(hMEs)))
})

test_that('ModuleExprScore and AvgModuleExpr score every module', {
  so <- sim_wgcna('kmes')
  mods <- setdiff(levels(GetModules(so)$module), 'grey')

  # ctrl = 20: AddModuleScore's default of 100 control genes per bin is too many for 1,000 genes
  so <- ModuleExprScore(so, n_genes = 25, method = 'Seurat', ctrl = 20)
  scores <- GetModuleScores(so)
  expect_equal(dim(scores), c(ncol(so), length(mods)))

  if (requireNamespace('UCell', quietly = TRUE)) {
    so <- ModuleExprScore(so, n_genes = 25, method = 'UCell')
    expect_equal(dim(GetModuleScores(so)), c(ncol(so), length(mods)))
  }

  so <- AvgModuleExpr(so, n_genes = 25)
  expect_equal(ncol(GetAvgModuleExpr(so)), length(mods))
})

test_that('extra ModuleEigengenes arguments go to RunPCA or RunHarmony', {
  dots <- split_pca_harmony_args(list(approx = FALSE, theta = 1, max_iter = 5))
  expect_equal(names(dots$pca), 'approx')
  expect_equal(sort(names(dots$harmony)), c('max_iter', 'theta'))
  expect_warning(out <- split_pca_harmony_args(list(nope = 1)), 'Ignoring arguments')
  expect_length(out$pca, 0)
  expect_equal(split_pca_harmony_args(list()), list(pca = list(), harmony = list()))
  # a harmony-only argument no longer reaches RunPCA
  so <- sim_wgcna('network')
  expect_no_error(suppressWarnings(ModuleEigengenes(so, group.by.vars = 'Sample', theta = 1, max_iter = 3, verbose = FALSE)))
})

test_that('background slopes match an explicit leave-self-out regression', {
  set.seed(1)
  n <- 300
  depth <- rnorm(n)
  # 200 genes: expression level sets how strongly a gene follows depth
  level <- seq(0.2, 3, length.out = 200)
  X <- t(sapply(level, function(l) pmax(l + 0.3 * depth / l + rnorm(n, sd = 0.3), 0)))
  dimnames(X) <- list(paste0('g', 1:200), paste0('c', 1:n))
  X <- Matrix::Matrix(X, sparse = TRUE)
  genes <- paste0('g', seq(5, 200, by = 20))
  prep <- me_background_prepare(X, genes, n_bins = 5, chunk_size = 70)
  bgm <- me_background_module(prep, genes)

  # row sums of squares in chunks equal the direct computation
  expect_equal(row_sum_squares(X, 70), Matrix::rowSums(X^2))

  # background: bin means of the non-module genes weighted by the module genes' bins
  w <- tabulate(prep$bins[genes], 5) / length(genes)
  pool <- setdiff(rownames(X), genes)
  bin_means <- sapply(1:5, function(k) Matrix::colMeans(X[pool[prep$bins[pool] == k], , drop = FALSE]))
  expect_equal(unname(bgm$bg), unname(as.vector(bin_means %*% w)))

  # closed-form slope of a pool gene equals lm() on bg without the gene's own share
  j <- pool[17]
  c_j <- w[prep$bins[j]] / prep$n_pool[prep$bins[j]]
  x <- as.vector(X[j, ])
  fit <- stats::coef(stats::lm(x ~ I(bgm$bg - c_j * x)))[[2]]
  cov_xb <- as.vector(prep$xb %*% w)
  var_b <- as.numeric(crossprod(w, prep$bin_cov %*% w))
  k <- match(j, rownames(X)[prep$pool_idx])
  own <- c_j
  closed <- (cov_xb[k] - own * prep$var_x[k]) / (var_b - 2 * own * cov_xb[k] + own^2 * prep$var_x[k])
  expect_equal(unname(closed), fit)

  # low-expressed genes follow depth more strongly in this simulation
  expect_gt(bgm$slope[[1]], bgm$slope[[length(genes)]])
})

test_that('background_correct = TRUE reduces the depth signal in MEs', {
  skip_on_cran()
  so <- sim_wgcna('mes')
  plain <- GetMEs(so, harmonized = FALSE)
  expect_message(
    so <- ModuleEigengenes(so, group.by.vars = 'Sample', background_correct = TRUE),
    'expression background'
  )
  corrected <- GetMEs(so, harmonized = FALSE)
  expect_equal(dim(corrected), dim(plain))
  expect_setequal(colnames(corrected), colnames(plain))
  expect_true(so@misc[[so@misc$active_wgcna]]$ME_params$background_correct)
  expect_false(anyNA(GetMEs(so, harmonized = TRUE)))

  # modules that recover planted programs (most genes planted). The fixture also has a large
  # module of unplanted, highly expressed genes held together mostly by depth; its eigengene
  # changes wholesale under the correction, as expected for a technical module.
  modules <- GetModules(so)
  planted <- tapply(modules$gene_name %in% hdw_sim_modules$gene_name, modules$module, mean)
  mods <- setdiff(names(planted)[planted > 0.8], 'grey')
  expect_gte(length(mods), 3)

  depth <- log10(so$nCount_RNA)
  within <- function(MEs) {
    sapply(mods, function(m) {
      mean(sapply(split(seq_len(ncol(so)), so$cell_type), function(idx) stats::cor(MEs[idx, m], depth[idx])))
    })
  }
  expect_true(all(within(corrected) < within(plain)))

  # the same programs, same sign, and the same differences between cell types
  expect_true(all(diag(stats::cor(corrected[, mods], plain[, mods])) > 0.9))
  ct_means <- function(MEs) sapply(mods, function(m) tapply(as.vector(scale(MEs[, m])), so$cell_type, mean))
  expect_lt(max(abs(ct_means(corrected) - ct_means(plain))), 0.1)

  # projected modules pass the option through
  proj <- suppressWarnings(ProjectModules(
    so, modules = GetModules(so), wgcna_name_proj = 'proj_bg', background_correct = TRUE, verbose = FALSE
  ))
  expect_true(proj@misc$proj_bg$ME_params$background_correct)
  expect_equal(as.matrix(GetMEs(proj, FALSE, 'proj_bg')[, mods]), as.matrix(corrected[, mods]))
})

test_that('background_correct is validated', {
  so <- sim_wgcna('mes')
  expect_error(ModuleEigengenes(so, background_correct = 'yes'), 'TRUE or FALSE')
  expect_false(so@misc[[so@misc$active_wgcna]]$ME_params$background_correct %||% FALSE)

  # an assay with only module genes leaves no background
  X <- Matrix::Matrix(matrix(rpois(40, 3), 4, 10, dimnames = list(paste0('g', 1:4), NULL)), sparse = TRUE)
  expect_error(me_background_prepare(X, rownames(X), n_bins = 2), 'genes outside the modules')

  # module genes more highly expressed than any background gene fall in the top bin
  Y <- Matrix::Matrix(rbind(X * 10, matrix(rpois(80, 1), 8, 10)), sparse = TRUE)
  rownames(Y) <- paste0('g', 1:12)
  prep <- me_background_prepare(Y, paste0('g', 1:4), n_bins = 3)
  expect_true(all(prep$bins[paste0('g', 1:4)] == 3))
  expect_true(all(prep$n_pool > 0))
})
