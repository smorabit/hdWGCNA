# Thinning-calibrated depth correction of module eigengenes (ModuleEigengenes(depth_correct =
# TRUE); notes/13_technical_confounding.md).
#
# In log-normalized data the eigengene of a module shifts with a cell's sequencing depth for
# technical reasons (fewer molecules: more zeros, lower log values). The technical part of that
# shift is measured directly: a calibration subset of cells is thinned in silico (each count
# kept with probability p, p = 2^U(-2, 0) per cell, as capture or shallower sequencing does),
# re-normalized, and projected onto each module's eigengene with the module's own centring,
# scaling, clipping and loadings. The score change between each cell and its thinned copy is
# modelled as g(D_original) - g(D_thinned), g a natural spline in D = log10 nUMI (the
# log-normalized response is steeper at low depth), and g(D) - g(mean D) is removed from every
# cell's eigengene. No biology can enter the estimate: the same cells, only fewer molecules.
# Cells that differ in RNA content for biological reasons keep that difference except for its
# technical (sampling) component; total nUMI also carries composition, which thinning does not
# reproduce and the correction therefore leaves alone.

# package state: whether the new-default warning was shown in this session
.hdw_state <- new.env(parent = emptyenv())

# Warns once per session that ModuleEigengenes corrects for depth by default (new in 1.0).
# Planned to be removed in a later release.
warn_depth_default <- function() {
  if (isTRUE(.hdw_state$depth_default_warned)) {
    return(invisible(FALSE))
  }
  .hdw_state$depth_default_warned <- TRUE
  warning(
    'New in hdWGCNA 1.0: ModuleEigengenes() corrects module eigengenes for sequencing depth by ',
    'default (depth_correct = TRUE), so they differ from earlier versions. Use ',
    'depth_correct = FALSE for the previous behaviour; see ?ModuleEigengenes. ',
    'This warning is shown once per session.',
    call. = FALSE
  )
  invisible(TRUE)
}

# Why the depth correction cannot run on this object and these settings, or NULL if it can.
depth_correct_unavailable <- function(seurat_obj, assay, vars.to.regress, scale.model.use, dots) {
  if (!is.null(vars.to.regress)) {
    return('it cannot be combined with vars.to.regress')
  }
  if (scale.model.use != 'linear') {
    return("it needs scale.model.use = 'linear'")
  }
  if (length(suppressWarnings(split_pca_harmony_args(dots))$pca) > 0) {
    return('it cannot be combined with extra RunPCA arguments')
  }
  layers <- SeuratObject::Layers(seurat_obj[[assay]])
  if (!all(c('counts', 'data') %in% layers)) {
    return(paste0("the assay '", assay, "' needs joined 'counts' and 'data' layers"))
  }
  C <- SeuratObject::LayerData(seurat_obj, layer = 'counts', assay = assay)
  X <- SeuratObject::LayerData(seurat_obj, layer = 'data', assay = assay)
  if (!identical(dim(C), dim(X)) || is.null(infer_lognorm_scale_factor(C, X))) {
    return("it needs data normalized with NormalizeData(normalization.method = 'LogNormalize') and the matching counts")
  }
  NULL
}

# Scale factor of LogNormalize data, recovered from counts and data of a few cells; NULL if the
# data layer is not log1p(counts / total * scale_factor).
infer_lognorm_scale_factor <- function(C, X, n_check = 50) {
  tot <- Matrix::colSums(C)
  idx <- utils::head(which(tot > 0), n_check)
  if (length(idx) == 0) {
    return(NULL)
  }
  Ci <- C[, idx, drop = FALSE]
  Xi <- X[rownames(C), idx, drop = FALSE]
  nz <- Matrix::which(Ci > 0, arr.ind = TRUE)
  if (nrow(nz) == 0) {
    return(NULL)
  }
  ratio <- expm1(Xi[nz]) / Ci[nz] * tot[idx][nz[, 2]]
  sf <- stats::median(ratio)
  if (!is.finite(sf) || sf <= 0 || stats::quantile(abs(ratio / sf - 1), 0.99) > 1e-3) {
    return(NULL)
  }
  sf
}

# Thins the calibration cells once for all modules. C: counts (genes x cells, all genes of the
# assay), X: data layer, genes: the module genes, n_calib: calibration cells, seed: fixed seed.
# Returns the module genes' log-normalized expression of the original and thinned calibration
# cells, their log10 depths and the spline basis.
depth_thin_prepare <- function(C, X, genes, n_calib = 5000, seed = 1) {
  sf <- infer_lognorm_scale_factor(C, X)
  if (is.null(sf)) {
    stop(
      'depth_correct = TRUE needs log-normalized data (NormalizeData with ',
      "normalization.method = 'LogNormalize') and the matching counts layer in the assay.",
      call. = FALSE
    )
  }
  tot_all <- Matrix::colSums(C)
  cells <- which(tot_all > 0)
  withr::with_seed(seed, {
    calib <- if (length(cells) > n_calib) sort(sample(cells, n_calib)) else cells
    Cc <- methods::as(C[, calib, drop = FALSE], 'CsparseMatrix')
    p <- 2^stats::runif(length(calib), -2, 0)
    Ct <- Cc
    Ct@x <- as.numeric(stats::rbinom(length(Ct@x), Ct@x, rep(p, diff(Ct@p))))
  })
  tot0 <- Matrix::colSums(Cc)
  tot1 <- Matrix::colSums(Ct)
  ok <- tot1 > 0
  lognorm <- function(M, tot) {
    M <- methods::as(M[genes, ok, drop = FALSE] %*% Matrix::Diagonal(x = sf / tot[ok]), 'CsparseMatrix')
    M@x <- log1p(M@x)
    M
  }
  D_all <- log10(tot_all[cells])
  D1 <- log10(tot1[ok])
  knots <- stats::quantile(D_all, c(0.25, 0.5, 0.75), names = FALSE)
  boundary <- range(c(D_all, D1))
  basis <- function(D) splines::ns(D, knots = knots, Boundary.knots = boundary)
  list(
    X0 = lognorm(Cc, tot0), X1 = lognorm(Ct, tot1),
    dB = basis(log10(tot0[ok])) - basis(D1),
    basis = basis, n_calib = sum(ok)
  )
}

# Technical depth response of a module's PCs. fit: centring, scaling and clipping of the module
# genes (module_pca()$fit) and v, one loading vector or a genes x PCs loading matrix. Returns the
# per-cell amount to subtract, g(D) - g(mean D), for log10 depths D of all cells: a vector for
# one loading vector, a cells x PCs matrix otherwise.
depth_correction <- function(prep, fit, D) {
  V <- as.matrix(fit$v)
  project <- function(M) {
    A <- t((as.matrix(M[fit$genes, , drop = FALSE]) - fit$mu) / fit$sd)
    A[A > fit$scale_max] <- fit$scale_max
    A %*% V
  }
  ds <- project(prep$X0) - project(prep$X1)
  beta <- as.matrix(stats::lm.fit(prep$dB, ds)$coefficients)
  beta[is.na(beta)] <- 0
  out <- (prep$basis(D) - prep$basis(rep(mean(D), length(D)))) %*% beta
  if (is.null(dim(fit$v))) as.vector(out) else unname(out)
}
