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

# synthetic counts with no biology: every cell has the same expected profile, only the library
# size differs, so any association of an eigengene with depth is technical
depth_only_counts <- function(n_cells = 1500, n_genes = 400, seed = 1) {
  withr::with_seed(seed, {
    prof <- stats::rgamma(n_genes, shape = 0.6, rate = 0.6)
    prof <- prof / sum(prof)
    lib <- round(10^stats::runif(n_cells, 2.7, 3.9))
    C <- matrix(stats::rpois(n_genes * n_cells, outer(prof, lib)), n_genes, n_cells,
      dimnames = list(paste0('g', seq_len(n_genes)), paste0('c', seq_len(n_cells))))
  })
  Matrix::Matrix(C, sparse = TRUE)
}
lognorm <- function(C, sf = 1e4) {
  X <- C %*% Matrix::Diagonal(x = sf / Matrix::colSums(C))
  X@x <- log1p(X@x)
  dimnames(X) <- dimnames(C)
  X
}

test_that('the thinning calibration removes a purely technical depth effect', {
  C <- depth_only_counts()
  X <- lognorm(C)
  genes <- paste0('g', 1:60)
  D <- log10(Matrix::colSums(C))
  pca <- module_pca(X[genes, ])
  me <- pca$embeddings[, 1]
  expect_gt(abs(stats::cor(me, D)), 0.5)

  prep <- depth_thin_prepare(C, X, genes, n_calib = 1000)
  expect_equal(prep$n_calib, 1000)
  corrected <- me - depth_correction(prep, c(pca$fit, list(v = pca$loadings[, 1])), D)
  expect_lt(abs(stats::cor(corrected, D)), 0.1)
})

test_that('the scale factor of log-normalized data is recovered, other data are refused', {
  C <- depth_only_counts(n_cells = 100)
  expect_equal(infer_lognorm_scale_factor(C, lognorm(C)), 1e4, tolerance = 1e-6)
  expect_equal(infer_lognorm_scale_factor(C, lognorm(C, 1e6)), 1e6, tolerance = 1e-6)
  expect_null(infer_lognorm_scale_factor(C, log1p(C)))
  expect_error(depth_thin_prepare(C, log1p(C), 'g1'), 'LogNormalize')
})

test_that('depth_correct = TRUE reduces the depth signal and keeps the biology', {
  skip_on_cran()
  so <- sim_wgcna('mes')
  so <- ModuleEigengenes(so, group.by.vars = 'Sample', depth_correct = FALSE, verbose = FALSE)
  expect_false(so@misc[[so@misc$active_wgcna]]$ME_params$depth_correct)
  plain <- GetMEs(so, harmonized = FALSE)
  expect_message(
    so <- ModuleEigengenes(so, group.by.vars = 'Sample', depth_correct = TRUE),
    'calibrate the depth correction'
  )
  corrected <- GetMEs(so, harmonized = FALSE)
  expect_equal(dim(corrected), dim(plain))
  expect_setequal(colnames(corrected), colnames(plain))
  params <- so@misc[[so@misc$active_wgcna]]$ME_params
  expect_true(params$depth_correct)
  expect_equal(params$depth_calib_cells, min(5000, ncol(so)))
  expect_false(anyNA(GetMEs(so, harmonized = TRUE)))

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
  expect_true(all(abs(within(corrected)) < abs(within(plain))))
  # the same programs, same sign, and the same differences between cell types
  expect_true(all(diag(stats::cor(corrected[, mods], plain[, mods])) > 0.9))
  ct_means <- function(MEs) sapply(mods, function(m) tapply(as.vector(scale(MEs[, m])), so$cell_type, mean))
  expect_lt(max(abs(ct_means(corrected) - ct_means(plain))), 0.1)

  # reproducible (fixed thinning seed) and the global random stream is untouched
  set.seed(7); r1 <- stats::runif(1)
  set.seed(7); so2 <- ModuleEigengenes(so, depth_correct = TRUE, verbose = FALSE); r2 <- stats::runif(1)
  expect_equal(r1, r2)
  expect_equal(GetMEs(so2, harmonized = FALSE), corrected)

  # projected modules pass the option through
  proj <- suppressWarnings(ProjectModules(
    so, modules = GetModules(so), wgcna_name_proj = 'proj_depth', depth_correct = TRUE, verbose = FALSE
  ))
  expect_true(proj@misc$proj_depth$ME_params$depth_correct)
  expect_equal(as.matrix(GetMEs(proj, FALSE, 'proj_depth')[, mods]), as.matrix(corrected[, mods]))
})

test_that('depth_correct is validated', {
  so <- sim_wgcna('mes')
  expect_error(ModuleEigengenes(so, background_correct = TRUE), 'replaced by depth_correct')
  expect_error(ModuleEigengenes(so, depth_correct = 'yes'), 'TRUE or FALSE')
  expect_error(ModuleEigengenes(so, depth_correct = TRUE, depth_calib_cells = 10), '>= 100')
  expect_error(ModuleEigengenes(so, depth_correct = TRUE, vars.to.regress = 'nCount_RNA'), 'vars.to.regress')
  expect_error(ModuleEigengenes(so, depth_correct = TRUE, scale.model.use = 'poisson'), 'linear')
})

test_that('depth_correct is the default and is skipped with a message when it cannot run', {
  skip_on_cran()
  so <- sim_wgcna('network')
  # default: applied, with the once-per-session warning about the new default
  assign('depth_default_warned', FALSE, envir = hdWGCNA:::.hdw_state)
  withr::defer(assign('depth_default_warned', TRUE, envir = hdWGCNA:::.hdw_state))
  expect_warning(d1 <- ModuleEigengenes(so, verbose = FALSE), 'New in hdWGCNA 1.0')
  expect_true(d1@misc$sim$ME_params$depth_correct)
  expect_null(d1@misc$sim$ME_params$depth_skipped)
  expect_no_warning(d2 <- ModuleEigengenes(so, verbose = FALSE))
  expect_equal(GetMEs(d2, FALSE), GetMEs(d1, FALSE))
  # an explicit TRUE does not warn
  assign('depth_default_warned', FALSE, envir = hdWGCNA:::.hdw_state)
  expect_no_warning(ModuleEigengenes(so, depth_correct = TRUE, verbose = FALSE))
  assign('depth_default_warned', TRUE, envir = hdWGCNA:::.hdw_state)

  # settings that exclude it: default skips with a message, same MEs as depth_correct = FALSE
  plain <- GetMEs(ModuleEigengenes(so, depth_correct = FALSE, scale.model.use = 'linear', verbose = FALSE), FALSE)
  expect_message(r <- ModuleEigengenes(so, vars.to.regress = 'nCount_RNA'), 'without depth correction: .*vars.to.regress')
  expect_false(r@misc$sim$ME_params$depth_correct)
  expect_match(r@misc$sim$ME_params$depth_skipped, 'vars.to.regress')

  # data that are not LogNormalize (here log1p of the counts, as SCTransform's data layer)
  so_l <- so
  SeuratObject::LayerData(so_l, layer = 'data') <- log1p(SeuratObject::LayerData(so_l, layer = 'counts'))
  expect_message(l <- ModuleEigengenes(so_l), 'LogNormalize')
  expect_false(l@misc$sim$ME_params$depth_correct)
  expect_error(ModuleEigengenes(so_l, depth_correct = TRUE, verbose = FALSE), 'cannot be used: .*LogNormalize')
  expect_equal(
    GetMEs(l, FALSE),
    GetMEs(ModuleEigengenes(so_l, depth_correct = FALSE, verbose = FALSE), FALSE)
  )
  expect_equal(dim(plain), dim(GetMEs(l, FALSE)))
})

test_that('module_pca gives what ScaleData + RunPCA give', {
  so <- sim_wgcna('network')
  modules <- GetModules(so)
  genes <- as.character(modules$gene_name[modules$module == levels(modules$module)[2]])
  X <- SeuratObject::LayerData(so, layer = 'data')[genes, ]
  X[1, ] <- 0 # a constant gene is dropped, as in RunPCA

  pca <- module_pca(X)
  cs <- SeuratObject::CreateSeuratObject(X)
  cs <- SeuratObject::SetAssayData(cs, layer = 'data', new.data = X)
  cs <- Seurat::ScaleData(cs, features = genes, verbose = FALSE)
  ref <- suppressWarnings(Seurat::RunPCA(cs, features = genes, verbose = FALSE, approx = FALSE))@reductions$pca

  expect_equal(ncol(pca$embeddings), min(50, length(genes) - 2))
  expect_setequal(rownames(pca$loadings), genes[-1])
  # same components up to sign
  for (i in 1:5) {
    expect_equal(abs(unname(pca$embeddings[, i])), abs(unname(ref@cell.embeddings[, i])), tolerance = 1e-6)
    expect_equal(abs(unname(pca$loadings[rownames(ref@feature.loadings), i])), abs(unname(ref@feature.loadings[, i])), tolerance = 1e-6)
  }
  expect_error(module_pca(X[1:2, ] * 0), 'at least two genes')

  # variance explained as RunPCA's stdev gives it: d^2 / total sum of squares of the scaled data
  scaled <- SeuratObject::LayerData(cs, layer = 'scale.data')
  ve_ref <- ref@stdev^2 * (ncol(X) - 1) / sum(scaled^2)
  expect_equal(unname(pca$var_explained[1:5]), ve_ref[1:5], tolerance = 1e-6)
  expect_true(all(diff(pca$var_explained) <= 1e-12))
})

test_that('depth_correction handles a matrix of loadings as each column separately', {
  C <- depth_only_counts(n_cells = 800)
  X <- lognorm(C)
  genes <- paste0('g', 1:40)
  D <- log10(Matrix::colSums(C))
  pca <- module_pca(X[genes, ])
  prep <- depth_thin_prepare(C, X, genes, n_calib = 500)
  all_pcs <- depth_correction(prep, c(pca$fit, list(v = pca$loadings[, 1:3])), D)
  expect_equal(dim(all_pcs), c(ncol(X), 3L))
  for (j in 1:3) {
    expect_equal(all_pcs[, j], depth_correction(prep, c(pca$fit, list(v = pca$loadings[, j])), D))
  }
})

test_that('ModuleEigengenes leaves the global random stream alone and is reproducible', {
  skip_on_cran()
  so <- sim_wgcna('network')
  set.seed(1)
  before <- stats::runif(1)
  set.seed(1)
  a <- ModuleEigengenes(so, group.by.vars = 'Sample', verbose = FALSE)
  expect_equal(stats::runif(1), before)
  b <- ModuleEigengenes(so, group.by.vars = 'Sample', verbose = FALSE)
  expect_equal(GetMEs(a, TRUE), GetMEs(b, TRUE))
})

test_that('the Seurat path is used for vars.to.regress and RunPCA arguments', {
  skip_on_cran()
  so <- sim_wgcna('network')
  # depth_correct = FALSE: the Seurat path (here forced by a RunPCA argument) has no depth correction
  fast <- GetMEs(ModuleEigengenes(so, depth_correct = FALSE, verbose = FALSE), FALSE)
  via_seurat <- GetMEs(suppressWarnings(ModuleEigengenes(so, depth_correct = FALSE, verbose = FALSE, approx = FALSE)), FALSE)
  expect_equal(as.matrix(via_seurat[, colnames(fast)]), as.matrix(fast), tolerance = 1e-6)

  so$depth <- log10(so$nCount_RNA)
  reg <- GetMEs(suppressWarnings(ModuleEigengenes(so, vars.to.regress = 'depth', verbose = FALSE)), FALSE)
  expect_equal(dim(reg), dim(fast))
  expect_lt(max(abs(stats::cor(reg, so$depth))), max(abs(stats::cor(fast, so$depth))))
  expect_error(ModuleEigengenes(so, vars.to.regress = 'nope', verbose = FALSE), 'not found')
})

test_that('ModuleEigengenes stores variance explained and, with n_pcs, the module PCs', {
  skip_on_cran()
  so <- sim_wgcna('network')
  so <- ModuleEigengenes(so, group.by.vars = 'Sample', n_pcs = 4, verbose = FALSE)
  mods <- levels(GetModules(so)$module)

  ve <- GetMEVarExplained(so)
  expect_equal(rownames(ve), mods)
  expect_equal(colnames(ve), paste0('PC_', 1:5))
  expect_true(all(ve > 0 & ve <= 1, na.rm = TRUE))
  expect_true(all(apply(ve, 1, function(v) all(diff(v[!is.na(v)]) <= 1e-12))))
  expect_true(all(rowSums(ve, na.rm = TRUE) <= 1 + 1e-12))

  pcs <- GetModulePCs(so)
  expect_equal(names(pcs), mods)
  MEs <- GetMEs(so, harmonized = FALSE)
  hMEs <- GetMEs(so, harmonized = TRUE)
  loadings <- GetMELoadings(so, harmonized = FALSE)
  for (m in mods) {
    expect_equal(dim(pcs[[m]]$embeddings), c(ncol(so), 4L))
    expect_equal(ncol(pcs[[m]]$loadings), 4L)
    # the first PC is the (depth-corrected, signed) eigengene, with its loadings
    expect_equal(unname(pcs[[m]]$embeddings[, 1]), unname(MEs[, m]))
    expect_equal(unname(pcs[[m]]$loadings[, 1]), unname(loadings[rownames(pcs[[m]]$loadings)]))
  }
  blue <- GetModulePCs(so, module = mods[2], harmonized = TRUE)
  expect_equal(unname(blue$embeddings[, 1]), unname(hMEs[, mods[2]]))
  expect_error(GetModulePCs(so, module = 'nope'), 'not found')
  expect_equal(so@misc$sim$ME_params$n_pcs, 4)

  # PCs other than the eigengene carry no technical depth signal either: the correction is
  # applied to every PC (here vs the uncorrected PCs of the same run)
  raw <- ModuleEigengenes(so, depth_correct = FALSE, n_pcs = 4, verbose = FALSE)
  depth <- log10(so$nCount_RNA)
  m <- mods[2]
  r_raw <- abs(stats::cor(GetModulePCs(raw, m)$embeddings, depth))
  r_dc <- abs(stats::cor(GetModulePCs(so, m)$embeddings, depth))
  expect_true(mean(r_dc) < mean(r_raw))
  # variance explained is a property of the module PCA, before the correction
  expect_equal(GetMEVarExplained(raw), ve)

  # n_pcs = 0 (default) stores no PCs and clears earlier ones; variance explained still stored
  so0 <- ModuleEigengenes(so, verbose = FALSE)
  expect_error(GetModulePCs(so0), 'n_pcs > 0')
  expect_equal(dim(GetMEVarExplained(so0)), c(length(mods), 5L))
  expect_error(GetModulePCs(so0 <- ModuleEigengenes(so, n_pcs = 2, verbose = FALSE), harmonized = TRUE), 'group.by.vars')
  expect_error(ModuleEigengenes(so, n_pcs = 2.5), 'whole number')
  expect_error(ModuleEigengenes(so, n_pcs = 60), 'whole number')

  # the Seurat path (vars.to.regress) stores them too
  reg <- suppressMessages(ModuleEigengenes(so, vars.to.regress = 'nCount_RNA', n_pcs = 2, verbose = FALSE))
  expect_true(all(GetMEVarExplained(reg)[, 1] > 0))
  expect_equal(ncol(GetModulePCs(reg, mods[2])$embeddings), 2L)
})
