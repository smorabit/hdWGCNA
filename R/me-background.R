# Background correction of module eigengenes for sequencing depth.
#
# In log-normalized data, a gene's expression in a cell rises with the cell's depth partly for
# technical reasons (fewer dropouts at higher depth), and the rise is larger for genes of low to
# moderate expression. Module eigengenes inherit this, so they correlate with nUMI beyond the
# biology. The correction estimates each cell's technical shift from genes outside the modules
# and removes it from the module genes before scaling and PCA:
#
#   1. Genes expressed in the assay outside the modules are split into n_bins bins by average
#      expression; module genes are placed in these bins by their average expression.
#   2. Per module, the background bg (per cell) is the mean expression of the non-module genes
#      in the bins of the module genes, weighted by how many module genes fall in each bin
#      (as AddModuleScore's control genes, but using all genes of the bin, not a random sample).
#   3. How strongly a gene follows bg depends on its average expression. The slope of every
#      non-module gene on bg is computed in closed form (leaving out the gene's own share of bg),
#      and a robust loess of slope on average expression gives each module gene its slope b.
#   4. Each module gene is replaced by x - b * bg before ScaleData and PCA.
#
# Removing all depth signal (vars.to.regress = nUMI) also removes real biology that is coupled
# to depth; this correction keeps it, because it only removes the shift seen in genes outside
# the module. Benchmark: data-raw/benchmark_depth_confounding.R.

# Precompute what all modules share: bins, per-cell bin means, gene-by-bin covariances and the
# variances of the genes in the bins. Costs two sparse products with the data matrix.
me_background_prepare <- function(X, module_genes, n_bins = 24, stable_frac = 1, chunk_size = 50000) {
  n <- ncol(X)
  avg <- Matrix::rowMeans(X)
  var_all <- (row_sum_squares(X, chunk_size) - n * avg^2) / (n - 1)

  # background pool: expressed genes outside the (non-grey) modules. Bins are quantiles of the
  # pool's average expression, so every bin has background genes; other genes go to the bin
  # whose expression range contains them (the end bins beyond the pool's range).
  pool <- avg > 0 & !(rownames(X) %in% module_genes)
  if (sum(pool) < 2) {
    stop(
      'Background correction needs genes outside the modules. ',
      'Use an assay with more genes than the network genes.'
    )
  }
  n_bins <- min(n_bins, sum(pool))
  pool_bins <- cut(rank(avg[pool], ties.method = 'first'), n_bins, labels = FALSE)
  upper <- as.vector(tapply(avg[pool], pool_bins, max))
  bins <- pmin(findInterval(avg, upper, left.open = TRUE) + 1L, n_bins)
  bins[avg == 0] <- NA_integer_
  bins[pool] <- pool_bins
  names(bins) <- rownames(X)

  # keep the least variable genes of each bin: genes that vary for biological reasons (for
  # example cell-type markers) would make the background track biology instead of depth
  if (stable_frac < 1) {
    pool_genes <- which(pool)
    keep <- unlist(lapply(split(pool_genes, pool_bins), function(idx) {
      idx[rank(var_all[idx], ties.method = 'first') <= max(1, ceiling(stable_frac * length(idx)))]
    }))
    pool <- seq_along(pool) %in% keep
  }
  n_pool <- tabulate(bins[pool], n_bins)

  # per-cell mean of the pool genes in each bin, centred
  M <- Matrix::sparseMatrix(
    i = which(pool), j = bins[pool], x = 1 / n_pool[bins[pool]],
    dims = c(nrow(X), n_bins)
  )
  bin_means <- as.matrix(Matrix::crossprod(X, M))
  bin_c <- sweep(bin_means, 2, colMeans(bin_means))

  # covariance of each pool gene with each bin mean, and pool gene variances
  pool_idx <- which(pool)
  xb <- as.matrix(X %*% bin_c)[pool_idx, , drop = FALSE] / (n - 1)
  var_x <- var_all[pool_idx]

  list(
    avg = avg, bins = bins, n_bins = n_bins, n_pool = n_pool,
    pool_idx = pool_idx, bin_means = bin_means, bin_cov = crossprod(bin_c) / (n - 1),
    xb = xb, var_x = var_x
  )
}

# Row sums of squares of a (sparse) matrix in column chunks, without copying the whole matrix.
row_sum_squares <- function(X, chunk_size = 50000) {
  out <- numeric(nrow(X))
  starts <- seq(1, ncol(X), by = chunk_size)
  for (s in starts) {
    cols <- s:min(s + chunk_size - 1, ncol(X))
    out <- out + Matrix::rowSums(X[, cols, drop = FALSE]^2)
  }
  out
}

# Background (per cell) and slopes for one module's genes.
me_background_module <- function(prep, genes, max_genes = 2000) {
  bins_mod <- prep$bins[genes]
  bins_mod <- bins_mod[!is.na(bins_mod)]
  w <- tabulate(bins_mod, prep$n_bins) / length(bins_mod)
  bg <- as.vector(prep$bin_means %*% w)

  # slope of each pool gene on bg, leaving out its own share of bg:
  # b_j = cov(x_j, bg - c_j x_j) / var(bg - c_j x_j), with c_j its weight in bg
  cov_xb <- as.vector(prep$xb %*% w)
  var_b <- as.numeric(crossprod(w, prep$bin_cov %*% w))
  pool_bins <- prep$bins[prep$pool_idx]
  own <- w[pool_bins] / prep$n_pool[pool_bins]
  slope <- (cov_xb - own * prep$var_x) / (var_b - 2 * own * cov_xb + own^2 * prep$var_x)
  a <- prep$avg[prep$pool_idx]
  ok <- is.finite(slope) & prep$var_x > 0

  b <- background_slope_trend(slope[ok], a[ok], prep$avg[genes], max_genes)
  list(bg = bg, slope = stats::setNames(b, genes))
}

# Robust local linear fit of slope on average expression, evaluated at the module genes. The
# exact fit costs O(genes^2), so it uses at most max_genes genes evenly spaced in expression.
background_slope_trend <- function(slope, a, a_new, max_genes = 2000) {
  if (length(a) > max_genes) {
    keep <- order(a)[unique(round(seq(1, length(a), length.out = max_genes)))]
    a <- a[keep]
    slope <- slope[keep]
  }
  fit <- stats::loess(
    slope ~ a,
    family = 'symmetric', span = 0.5, degree = 1,
    control = stats::loess.control(surface = 'direct')
  )
  b <- stats::predict(fit, data.frame(a = a_new))
  b[is.na(b)] <- 0 # genes not expressed in the assay: nothing to correct
  b
}
