# Depth (nUMI) confounding of single-cell module scores: benchmark on simulated data.
#
# Run from the package root:  pixi run Rscript data-raw/benchmark_depth_confounding.R [n_reps]
# Writes data-raw/benchmark_depth_confounding.rds (per replicate results) and prints a summary.
#
# The true per-cell activity of each planted module is known (sim$latent). For the modules
# active in cell type A (M1, M2, M4) each scoring method is compared with it in A cells:
#   truth_cor     cor(score, true activity)                      higher is better
#   depth_leak    cor(residual of score ~ true activity, log nUMI) closer to 0 is better:
#                 depth signal in the score that the biology does not explain
#   depth_cor     cor(score, log nUMI), for reference (cor(truth, log nUMI) is truth_depth)
#
# Scenarios:
#   A  library size spread lib_scale = 0.6 (typical of real data), depth independent of
#      module activity
#   B  as A, but cells with more M2 activity have more RNA (depth_coupling M2 = 0.3): depth now
#      carries biology, so methods that remove all depth signal also remove real M2 signal
#   C  little depth variation (lib_scale = 0.2): a correction should do no harm
#
# Methods: ME (hdWGCNA default PCA on scaled data), hME (harmony on Sample),
# ModuleEigengenes(depth_correct = TRUE) with and without harmony (thinning-calibrated; it
# replaced the earlier background correction, a package version of the trend variant below,
# see notes/13 and studies/s02_depth for the full comparison), ME with
# ScaleData vars.to.regress = log nUMI, ME residualised on log nUMI after the fact, ME on
# SCTransform residuals, a prototype background-adjusted ME (control genes subtracted per
# cell before the PCA) and three variants that remove a per-gene share of the background
# (ME_background_gene, _trend, _joint; see background_mes), mean log-normalized expression, Seurat AddModuleScore, UCell (if
# installed), and ulm (decoupleR's univariate linear model, as in PseudobulkModuleScores) on
# single cells.

devtools::load_all(quiet = TRUE)
source('data-raw/sim_functions.R')

args <- commandArgs(trailingOnly = TRUE)
n_reps <- if (length(args) > 0) as.integer(args[1]) else 5
mods <- c('M1', 'M2', 'M4')
colors <- c(M1 = 'red', M2 = 'blue', M3 = 'green', M4 = 'gold', M5 = 'pink')

score_methods <- function(so, truth) {
  so$log_nUMI <- log10(so$nCount_RNA)
  out <- list()
  me <- function(obj, name, ...) {
    obj <- suppressWarnings(suppressMessages(
      ProjectModules(obj, modules = truth, wgcna_name_proj = name, ...)
    ))
    obj
  }

  # eigengenes
  t0 <- proc.time()[['elapsed']]
  so <- me(so, 'me')
  me_time <- proc.time()[['elapsed']] - t0
  out$ME <- structure(GetMEs(so, harmonized = FALSE, 'me')[, mods], time = me_time)
  so <- me(so, 'hme', group.by.vars = 'Sample')
  out$hME <- GetMEs(so, harmonized = TRUE, 'hme')[, mods]
  t0 <- proc.time()[['elapsed']]
  so <- me(so, 'bgc', depth_correct = TRUE)
  out$ME_depth_correct <- structure(
    GetMEs(so, harmonized = FALSE, 'bgc')[, mods], time = proc.time()[['elapsed']] - t0
  )
  so <- me(so, 'hbgc', group.by.vars = 'Sample', depth_correct = TRUE)
  out$hME_depth_correct <- GetMEs(so, harmonized = TRUE, 'hbgc')[, mods]
  so <- me(so, 'reg', vars.to.regress = 'log_nUMI')
  out$ME_regress_nUMI <- GetMEs(so, harmonized = FALSE, 'reg')[, mods]
  out$ME_residualised <- apply(out$ME, 2, function(x) stats::resid(stats::lm(x ~ so$log_nUMI)))

  # SCTransform residuals
  sct <- suppressWarnings(Seurat::SCTransform(so, verbose = FALSE, return.only.var.genes = FALSE))
  sct <- me(sct, 'sct', assay = 'SCT')
  out$ME_SCT <- GetMEs(sct, harmonized = FALSE, 'sct')[, mods]

  # gene set scores
  X <- SeuratObject::LayerData(so, layer = 'data')
  sets <- split(truth$gene_name, truth$module)[mods]

  # background-adjusted ME variants (see background_mes below)
  bgm <- background_mes(X, sets)
  out$ME_background <- bgm$one
  out$ME_background_gene <- bgm$gene
  out$ME_background_trend <- bgm$trend
  out$ME_background_joint <- bgm$joint
  out$mean_expr <- sapply(sets, function(g) Matrix::colMeans(X[g, ]))
  ams <- Seurat::AddModuleScore(so, features = unname(sets), name = 'AMS', seed = 1, nbin = 10, ctrl = 20)
  out$AddModuleScore <- as.matrix(ams@meta.data[, paste0('AMS', seq_along(mods))])
  colnames(out$AddModuleScore) <- mods
  if (requireNamespace('UCell', quietly = TRUE)) {
    u <- UCell::ScoreSignatures_UCell(X, features = sets, name = '')
    out$UCell <- as.matrix(u[, mods])
  }
  net <- data.frame(gene_name = truth$gene_name, module = truth$module, weight = 1)
  out$ulm <- t(pseudobulk_ulm(as.matrix(X), net[net$module %in% mods, ]))[, mods]
  out
}

# Background-adjusted eigengenes. Per module, control genes are drawn from the module genes'
# average-expression bins (as in AddModuleScore) and averaged per cell (bg). The module genes
# are then adjusted by bg before taking PC1 of the scaled module genes, signed like the module
# mean. How much of bg is removed from each gene differs between the variants:
#   one    y = x - bg                      (slope 1 for every gene; the first prototype)
#   gene   y = x - b_g bg, b_g from x_g ~ bg in the module gene itself
#   trend  y = x - b(avg_g) bg, b() a robust loess of slope on average expression, fitted to
#          the genes outside all modules (no module gene sets its own slope; control genes'
#          slopes leave out their own share of bg)
#   joint  y = x - b_g bg, b_g from x_g ~ bg + ME, ME from the previous iteration (start: one)
# All slopes are closed form: b = X %*% centred bg / sum(centred bg^2), no per-gene lm().
control_background <- function(X, genes, avg, bins, nbin = 10, ctrl = 20, seed = 1) {
  set.seed(seed)
  pool <- setdiff(rownames(X), genes)
  ctrl_genes <- unique(unlist(lapply(genes, function(g) {
    cand <- pool[bins[pool] == bins[g]]
    cand[sample.int(length(cand), min(ctrl, length(cand)))]
  })))
  list(genes = ctrl_genes, bg = Matrix::colMeans(X[ctrl_genes, , drop = FALSE]))
}

pc1 <- function(Y) {
  Y <- scale(Y)
  Y <- Y[, colSums(is.na(Y)) == 0, drop = FALSE]
  pc <- stats::prcomp(Y, center = FALSE, rank. = 1)$x[, 1]
  if (stats::cor(pc, rowMeans(Y)) < 0) pc <- -pc
  pc
}

slopes <- function(X, bg) {
  bgc <- bg - mean(bg)
  as.vector(X %*% bgc) / sum(bgc^2)
}

# slope of each gene on the background with the gene's own contribution removed (control
# genes are 1/K of bg): b_j = cov(x_j, bg - x_j/K) / var(bg - x_j/K), all in closed form.
# gene_stats (means and variances) do not depend on the module, so they are computed once.
gene_stats <- function(X) {
  n <- ncol(X)
  mu <- Matrix::rowMeans(X)
  list(mu = mu, var = (Matrix::rowSums(X^2) - n * mu^2) / (n - 1))
}

slopes_loo <- function(X, bg, ctrl_genes, stats_x) {
  n <- ncol(X)
  bgc <- bg - mean(bg)
  K <- length(ctrl_genes)
  cov_xb <- as.vector(X %*% bgc) / (n - 1)
  var_b <- sum(bgc^2) / (n - 1)
  own <- rownames(X) %in% ctrl_genes
  cov_loo <- ifelse(own, cov_xb - stats_x$var / K, cov_xb)
  var_loo <- ifelse(own, var_b - 2 * cov_xb / K + stats_x$var / K^2, var_b)
  stats::setNames(cov_loo / var_loo, rownames(X))
}

# slope of the background as a smooth function of average expression, fitted to the
# reference genes' slopes b at their averages a and evaluated at a_new
#   bins     median slope in 20 quantile bins of a, linearly interpolated between bin centres
#   loess    robust local linear fit, exact, on at most max_genes genes (the default)
#   loess_i  the same with loess' default kd-tree interpolation (fast, less accurate)
slope_trend <- function(b, a, a_new, smoother = 'loess', n_bins = 20, max_genes = 2000) {
  switch(smoother,
    bins = {
      br <- unique(stats::quantile(a, seq(0, 1, length.out = n_bins + 1)))
      bin <- cut(a, br, include.lowest = TRUE)
      stats::approx(tapply(a, bin, stats::median), tapply(b, bin, stats::median),
                    xout = a_new, rule = 2)$y
    },
    loess = {
      # the exact fit costs O(genes^2): use at most max_genes genes, evenly spaced in a
      if (length(a) > max_genes) {
        keep <- order(a)[unique(round(seq(1, length(a), length.out = max_genes)))]
        a <- a[keep]
        b <- b[keep]
      }
      stats::predict(
        stats::loess(b ~ a, family = 'symmetric', span = 0.5, degree = 1,
                     control = stats::loess.control(surface = 'direct')),
        data.frame(a = a_new)
      )
    },
    loess_i = {
      a_new <- pmin(pmax(a_new, min(a)), max(a))
      stats::predict(stats::loess(b ~ a, family = 'symmetric', span = 0.5, degree = 1),
                     data.frame(a = a_new))
    }
  )
}

background_mes <- function(X, sets, variants = c('one', 'gene', 'trend', 'joint'),
                           nbin = 10, ctrl = 20, n_iter = 3, seed = 1, smoother = 'loess') {
  avg <- Matrix::rowMeans(X)
  bins <- stats::setNames(cut(rank(avg, ties.method = 'first'), nbin, labels = FALSE), rownames(X))
  all_module_genes <- unique(unlist(sets))
  if ('trend' %in% variants) {
    stats_x <- gene_stats(X)
    ref <- setdiff(rownames(X)[stats_x$var > 0], all_module_genes)
  }
  out <- lapply(stats::setNames(variants, variants), function(v) list(score = NULL, time = 0))
  for (m in names(sets)) {
    genes <- sets[[m]]
    cb <- control_background(X, genes, avg, bins, nbin, ctrl, seed)
    bg <- cb$bg
    Xm <- t(as.matrix(X[genes, , drop = FALSE]))
    for (v in variants) {
      t0 <- proc.time()[['elapsed']]
      score <- switch(v,
        one = pc1(Xm - bg),
        gene = pc1(Xm - outer(bg, slopes(X[genes, , drop = FALSE], bg))),
        trend = {
          b_ref <- slopes_loo(X, bg, cb$genes, stats_x)[ref]
          b <- slope_trend(b_ref, avg[ref], avg[genes], smoother)
          pc1(Xm - outer(bg, b))
        },
        joint = {
          me <- pc1(Xm - bg)
          for (i in seq_len(n_iter)) {
            coef <- stats::lm.fit(cbind(1, bg, me), Xm)$coefficients
            me <- pc1(Xm - outer(bg, coef['bg', ]))
          }
          me
        }
      )
      out[[v]]$time <- out[[v]]$time + proc.time()[['elapsed']] - t0
      out[[v]]$score <- cbind(out[[v]]$score, stats::setNames(list(score), m)[[1]])
    }
  }
  lapply(out, function(o) {
    colnames(o$score) <- names(sets)
    structure(o$score, time = o$time)
  })
}

evaluate <- function(scores, latent, log_numi, cells) {
  do.call(rbind, lapply(names(scores), function(method) {
    s <- as.matrix(scores[[method]])[cells, , drop = FALSE]
    do.call(rbind, lapply(mods, function(m) {
      truth <- latent[cells, m]
      x <- s[, m]
      data.frame(
        method = method, module = m,
        truth_cor = stats::cor(x, truth),
        depth_leak = stats::cor(stats::resid(stats::lm(x ~ truth)), log_numi[cells]),
        depth_cor = stats::cor(x, log_numi[cells]),
        truth_depth = stats::cor(truth, log_numi[cells])
      )
    }))
  }))
}

scenarios <- list(
  A = list(lib_scale = 0.6, coupling = NULL),
  B = list(lib_scale = 0.6, coupling = c(M2 = 0.3)),
  C = list(lib_scale = 0.2, coupling = NULL)
)
results <- do.call(rbind, lapply(names(scenarios), function(scen) {
  do.call(rbind, lapply(seq_len(n_reps), function(rep) {
    message('scenario ', scen, ', replicate ', rep)
    sim <- simulate_hdwgcna_data(
      n_genes = 1000, cells_per_sample = 400, n_samples = 8, lib_scale = scenarios[[scen]]$lib_scale,
      depth_coupling = scenarios[[scen]]$coupling, seed = 3000 + rep
    )
    so <- Seurat::NormalizeData(sim$seurat, verbose = FALSE)
    truth <- sim$modules
    truth$color <- colors[truth$module]
    scores <- score_methods(so, truth)
    res <- evaluate(scores, sim$latent, log10(so$nCount_RNA), colnames(so)[so$cell_type == 'A'])
    res$scenario <- scen
    res$rep <- rep
    res$seconds <- vapply(res$method, function(mth) {
      t <- attr(scores[[mth]], 'time')
      if (is.null(t)) NA_real_ else t
    }, numeric(1))
    res
  }))
}))
saveRDS(results, 'data-raw/benchmark_depth_confounding.rds')

summ <- stats::aggregate(
  cbind(truth_cor, depth_leak, depth_cor, truth_depth) ~ scenario + module + method,
  data = results, FUN = mean
)
summ <- summ[order(summ$scenario, summ$module, -summ$truth_cor), ]
print(summ, digits = 2, row.names = FALSE)

tim <- stats::aggregate(seconds ~ method, data = results, FUN = mean)
print(tim, digits = 2, row.names = FALSE)
