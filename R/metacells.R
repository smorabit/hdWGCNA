#' MetacellsByGroups
#'
#' This function takes a Seurat object and constructs 'metacells' by aggregating
#' neighboring cells within the provided groupings, such as cell type and sample.
#'
#' @return The input Seurat object with the metacell Seurat object and metacell run statistics stored in \code{seurat_obj@misc[[wgcna_name]]}; retrieve the metacells with GetMetacellObject().
#'
#' @param seurat_obj A Seurat object.
#' @param group.by Required. A character vector of Seurat metadata column names; metacells are built separately within each combination of these columns. Typically the cell population and the biological replicate, e.g. \code{c('cell_type', 'Sample')}, so that no metacell mixes cells from different samples.
#' @param ident.group A column name in group.by used to set the Idents of the metacell object. Default = NULL to use the first column of group.by.
#' @param k Number of nearest neighbors aggregated into each metacell. Default = 50. Use a smaller k (e.g. 25) for cell populations with few cells per group.
#' @param reduction Required. The name of the dimensionality reduction used to find nearest neighbors, typically the integrated embedding (e.g. 'harmony').
#' @param dims A vector represnting the dimensions of the reduction to use. Either specify the names of the dimensions or the indices. Default = NULL to include all dims.
#' @param assay Assay to extract data for aggregation. Default = NULL to use the default assay.
#' @param slot Slot to extract data for aggregation. Default = 'counts'. Slot is used with Seurat v4 instead of layer.
#' @param layer Layer to extract data for aggregation. Default = 'counts'. Layer is used with Seurat v5 instead of slot.
#' @param mode How to combine the expression of the cells in a metacell: 'sum' (default) or 'average'.
#' @param cells.use A character vector of cell barcodes to use for metacell construction. Default = NULL to use all cells.
#' @param min_cells The minimum number of cells in a group; smaller groups are skipped. Default = 100
#' @param max_shared The maximum number of cells shared between any two metacells. Default = NULL to use k / 5 (10 for k = 50, 5 for k = 25).
#' @param target_metacells The maximum number of metacells to construct per group. Default = 100
#' @param max_iter the maximum number of iterations in the metacells bootstrapping loop
#' @param verbose logical indicating whether to print additional information
#' @param wgcna_name The name of the hdWGCNA experiment in the seurat_obj@misc slot. Defaults to the active experiment.
#'
#' @details
#' MetacellsByGroups merges transcriptomically similar cells into "metacells".
#' Given a dimensionally-reduced representation of the input dataset, this algorithm
#' first uses KNN to identify similar cells. A bootstrapped sampling procedure is then
#' used to group together similar cells until convergence is reached. Importantly,
#' this procedure is done in a context-specific manner based on the provided group.by parameters.
#' Typically this means that metacells will be constructed separately for each biological
#' replicate, cell type or cell state, disease condition, etc. The metacell representation is
#' considerably less sparse than the original single-cell dataset, which is preferable for
#' co-expression network analysis or othter analyses that rely on correlations.
#'
#' @export
MetacellsByGroups <- function(
  seurat_obj,
  group.by,
  ident.group = NULL,
  k = 50,
  reduction,
  dims = NULL,
  assay = NULL,
  slot = 'counts',
  layer = 'counts',
  mode = 'sum',
  cells.use = NULL,
  min_cells = 100,
  max_shared = NULL,
  target_metacells = 100,
  max_iter = 5000,
  verbose = FALSE,
  wgcna_name = NULL
) {
  if (is.null(wgcna_name)) {
    wgcna_name <- seurat_obj@misc$active_wgcna
  }
  CheckWGCNAName(seurat_obj, wgcna_name)

  # group.by and reduction have no defaults: the right choice depends on the dataset
  if (missing(group.by)) {
    stop(paste0(
      'group.by is required: the metadata columns to build metacells within, typically ',
      "the cell population and the sample, e.g. group.by = c('cell_type', 'Sample')."
    ))
  }
  if (missing(reduction)) {
    stop(paste0(
      'reduction is required: the embedding used to find nearest neighbors, typically ',
      "the integrated one, e.g. reduction = 'harmony'. Reductions in this object: ",
      paste(names(seurat_obj@reductions), collapse = ', ')
    ))
  }
  missing_cols <- setdiff(group.by, colnames(seurat_obj@meta.data))
  if (length(missing_cols) > 0) {
    stop(paste0(
      'group.by column(s) not found in the metadata: ',
      paste(missing_cols, collapse = ', ')
    ))
  }

  # check group.by for invalid characters:
  if (any(grepl('#', group.by))) {
    stop('Invalid character # found in group.by, please re-name the group.')
  }

  # check ident.group
  if (is.null(ident.group)) {
    ident.group <- group.by[1]
  }
  if (!(ident.group %in% group.by)) {
    stop('ident.group must be in group.by')
  }

  # check mode
  if (!(mode %in% c('sum', 'average'))) {
    stop('Invalid choice for mode. Mode can be either sum or average.')
  }

  # check reduction
  if (!(reduction %in% names(seurat_obj@reductions))) {
    stop(paste0('Invalid reduction (', reduction, '). Reductions in Seurat object: ', paste(names(seurat_obj@reductions), collapse = ', ')))
  }

  # check assay:
  if (is.null(assay)) {
    assay <- DefaultAssay(seurat_obj)
  } else if (!(assay %in% names(seurat_obj@assays))) {
    stop(paste0('Assay ', assay, ' not found in seurat_obj. Select a valid assay: ', paste0(names(seurat_obj@assays), collapse = ', ')))
  }

  # check slot/layer:
  if (CheckSeurat5()) {
    if (!(layer %in% c('counts', 'data', 'scale.data'))) {
      stop('Invalid input for layer. Valid choices are counts, data, scale.data.')
    } else {
      # check the shape of the matrix
      layer_dim <- dim(SeuratObject::LayerData(seurat_obj, assay = assay, layer = layer))
      if (any(layer_dim == 0)) {
        stop(paste(c('Selected layer ', layer, ' not found in this assay.')))
      }
    }
  } else {
    if (!(slot %in% c('counts', 'data', 'scale.data'))) {
      stop('Invalid input for slot. Valid choices are counts, data, scale.data.')
    } else {
      # check the shape of the matrix
      slot_dim <- dim(Seurat::GetAssayData(seurat_obj, assay = assay, slot = slot))
      if (any(slot_dim == 0)) {
        stop(paste(c('Selected slot ', slot, ' not found in this assay.')))
      }
    }
  }

  # check that k > min_cells
  if (min_cells < k) {
    warning('min_cells is smaller than k, this may result in downstream errors if very small groups are allowed.')
  }

  # check that max_shared is valid:
  if (is.null(max_shared)) {
    max_shared <- default_max_shared(k)
  }
  if (max_shared < 0) {
    max_shared <- 0
    warning(paste0('max_shared specified (', max_shared, ') is too low, setting max_shared <- 0'))
  }

  # cells to use, grouping of each cell
  cells <- colnames(seurat_obj)
  if (!is.null(cells.use)) {
    cells <- cells[cells %in% cells.use]
  }
  meta <- seurat_obj@meta.data[cells, group.by, drop = FALSE]
  grouping <- do.call(paste, c(lapply(meta, as.character), sep = '#'))
  groupings <- sort(unique(grouping))

  # remove groups that are too small:
  group_sizes <- table(grouping)
  too_small <- group_sizes < min_cells
  if (any(too_small)) {
    warning(paste0('Removing the following groups that did not meet min_cells: ', paste(names(group_sizes)[too_small], collapse = ', ')))
  }
  groupings <- groupings[groupings %in% names(group_sizes)[!too_small]]
  if (length(groupings) == 0) {
    stop('No groups met the min_cells requirement.')
  }

  # embedding used for the nearest neighbors
  check_reduction(seurat_obj, reduction)
  emb <- seurat_obj@reductions[[reduction]]@cell.embeddings
  if (!is.null(dims)) {
    valid <- if (is.numeric(dims)) all(dims %in% seq_len(ncol(emb))) else all(dims %in% colnames(emb))
    if (!valid) {
      stop('Invalid selection for dims. Check that the selected dims match the columns of the selected reduction.')
    }
    emb <- emb[, dims, drop = FALSE]
  }
  emb <- emb[cells, , drop = FALSE]

  # sample metacells within each group (neighbors of the cells within the group)
  samples <- lapply(groupings, function(g) {
    idx <- which(grouping == g)
    cs <- metacell_sample(emb[idx, , drop = FALSE], k, max_shared, target_metacells, max_iter)
    if (is.null(cs)) {
      return(NULL)
    }
    stats <- metacell_overlap(cs, k)
    if (verbose) {
      message(paste0(
        'Overlap QC metrics:\nCells per bin: ', k,
        '\nMaximum shared cells bin-bin: ', max(stats),
        '\nMean shared cells bin-bin: ', mean(stats),
        '\nMedian shared cells bin-bin: ', stats::median(stats)
      ))
      if (mean(stats) / k > 0.1) {
        warning('On average, more than 10% of cells are shared between paired bins.')
      }
    }
    list(cells = matrix(idx[cs], nrow = nrow(cs)), shared = stats)
  })
  names(samples) <- groupings

  # remove groups where metacell construction failed
  remove <- which(vapply(samples, is.null, logical(1)))
  if (length(remove) == length(samples)) {
    stop(paste0(
      'Metacell construction failed for all groups. Each group needs enough cells to form ',
      'metacells: try lowering k, raising max_shared, or making sure min_cells is well above k.'
    ))
  }
  if (length(remove) >= 1) {
    warning(paste0(
      'Metacell construction failed for ', length(remove), ' group(s), which were removed: ',
      paste0(names(samples)[remove], collapse = ', '),
      '. Try lowering k, raising max_shared, or raising min_cells to exclude small groups.'
    ))
    samples <- samples[-remove]
  }

  # aggregate the expression of all metacells with one sparse product
  if (CheckSeurat5()) {
    X <- SeuratObject::LayerData(seurat_obj, assay = assay, layer = layer)
  } else {
    X <- Seurat::GetAssayData(seurat_obj, assay = assay, slot = slot)
  }
  cell_pos <- match(cells, colnames(X))
  n_meta <- vapply(samples, function(x) nrow(x$cells), integer(1))
  mc_group <- rep(names(samples), n_meta)
  mc_names <- unlist(lapply(names(samples), function(g) paste0(g, '_', seq_len(n_meta[[g]]))))
  members <- lapply(samples, function(x) split(x$cells, row(x$cells)))
  members <- unlist(members, recursive = FALSE, use.names = FALSE)
  mask <- metacell_mask(lapply(members, function(m) cell_pos[m]), ncol(X))
  new_exprs <- X %*% mask
  if (mode == 'average') {
    new_exprs <- new_exprs / k
  }
  new_exprs <- methods::as(new_exprs, 'CsparseMatrix')
  colnames(new_exprs) <- mc_names

  # run stats per group
  nonzero <- Matrix::colSums(new_exprs > 0)
  run_stats <- do.call(rbind, lapply(names(samples), function(g) {
    sh <- samples[[g]]$shared
    n_g <- n_meta[[g]]
    data.frame(
      name = g, max_shared = max(sh), mean_shared = mean(sh), median_shared = stats::median(sh),
      density = sum(nonzero[mc_group == g] / (nrow(new_exprs) * n_g)), n = n_g
    )
  }))
  rownames(run_stats) <- seq_len(nrow(run_stats))
  for (i in seq_along(group.by)) {
    run_stats[[group.by[i]]] <- do.call(rbind, strsplit(as.character(run_stats$name), '#'))[, i]
  }
  message(metacell_summary(run_stats, k = k))

  # one Seurat object for all metacells
  metacell_obj <- CreateSeuratObject(counts = new_exprs, assay = assay)
  # orig.ident = the full group (group.by values joined by '#'); Seurat's default takes the
  # name up to the first '_' and gives 'SeuratProject' for more than 100 groups
  metacell_obj$orig.ident <- mc_group
  use_layer <- if (CheckSeurat5()) layer else slot
  if (use_layer == 'scale.data') {
    metacell_obj <- SeuratObject::SetAssayData(
      metacell_obj, layer = 'scale.data', assay = assay, new.data = as.matrix(new_exprs)
    )
  }
  metacell_obj$cells_merged <- vapply(members, function(m) paste0(cells[m], collapse = ','), character(1))
  group_vals <- do.call(rbind, strsplit(mc_group, '#', fixed = TRUE))
  for (i in seq_along(group.by)) {
    metacell_obj@meta.data[[group.by[i]]] <- group_vals[, i]
  }

  # set idents for metacell object:
  Idents(metacell_obj) <- metacell_obj@meta.data[[ident.group]]

  # add seurat metacell object to the main seurat object:
  seurat_obj <- SetMetacellObject(seurat_obj, metacell_obj, wgcna_name)

  # add other info
  param_list <- list(
    'metacell_k' = k,
    'metacell_reduction' = reduction,
    'metacell_assay' = assay,
    'metacell_stats' = run_stats
  )

  if (CheckSeurat5()) {
    param_list['metacell_layer'] <- layer
  } else {
    param_list['metacell_slot'] <- slot
  }

  seurat_obj <- SetWGCNAParams(
    seurat_obj,
    params = param_list, wgcna_name
  )

  # return the updated seurat object
  seurat_obj
}


# Metacell sampling (internal). Cells are indexed within one group.
#
# Each candidate metacell is a cell and its k - 1 nearest neighbors. Candidates are drawn at
# random and kept when they share at most max_shared cells with every metacell kept so far, until
# target_metacells are kept, the candidates run out, or max_iter draws are made. The number of
# cells two metacells share is 2k minus the size of the union of their cells. Draws use the RNG in
# the same way as hdWGCNA < 1.0, so a seed gives the same metacells.
#
# Returns a metacells x k matrix of cell indices (row i: neighbors, then the cell itself), or NULL
# when fewer than two metacells could be made.
metacell_sample <- function(emb, k, max_shared, target_metacells = 100, max_iter = 5000) {
  n <- nrow(emb)
  if (n < k) {
    warning('Metacell failed')
    return(NULL)
  }
  nn_map <- cbind(FNN::knn.index(as.data.frame(emb), k = k - 1), seq_len(n))
  k2 <- 2 * k
  sizes <- apply(nn_map, 1, function(x) length(unique(x)))
  uniq <- lapply(seq_len(n), function(i) unique(nn_map[i, ]))

  # owners[[cell]]: positions (in chosen) of the kept metacells that contain the cell
  owners <- vector('list', n)
  keep <- function(cand, pos) {
    for (cell in uniq[[cand]]) owners[[cell]] <<- c(owners[[cell]], pos)
  }

  good_choices <- seq_len(n)
  choice <- sample(seq_along(good_choices), size = 1, replace = FALSE)
  chosen <- good_choices[choice]
  good_choices <- good_choices[-choice]
  keep(chosen, 1L)
  it <- 0
  while (length(good_choices) > 0 && length(chosen) < target_metacells && it < max_iter) {
    it <- it + 1
    choice <- sample(seq_along(good_choices), size = 1, replace = FALSE)
    cand <- good_choices[choice]
    good_choices <- good_choices[-choice]
    common <- tabulate(as.integer(unlist(owners[uniq[[cand]]], use.names = FALSE)), length(chosen))
    shared <- k2 - sizes[cand] - sizes[chosen] + common
    if (max(shared) <= max_shared) {
      chosen <- c(chosen, cand)
      keep(cand, length(chosen))
    }
  }
  if (length(chosen) <= 1) {
    warning('Metacell failed')
    return(NULL)
  }
  nn_map[chosen, , drop = FALSE]
}

# Number of cells shared by each pair of metacells (rows of cell_sample), from one sparse
# cross product of the cell incidence matrix.
metacell_overlap <- function(cell_sample, k) {
  members <- lapply(seq_len(nrow(cell_sample)), function(i) unique(cell_sample[i, ]))
  inc <- metacell_mask(members, max(cell_sample))
  common <- as.matrix(Matrix::crossprod(inc))
  sizes <- lengths(members)
  shared <- 2 * k - outer(sizes, sizes, '+') + common
  shared[lower.tri(shared)]
}

# Sparse cells x metacells 0/1 matrix from a list of the cells (indices) of each metacell.
metacell_mask <- function(members, n_cells) {
  members <- lapply(members, unique)
  Matrix::sparseMatrix(
    i = unlist(members, use.names = FALSE),
    j = rep(seq_along(members), lengths(members)),
    x = 1, dims = c(n_cells, length(members))
  )
}


#' NormalizeMetacells
#'
#' Wrapper function to run Seurat's NormalizeData function on the metacell object.
#'
#' @param seurat_obj A Seurat object.
#' @param wgcna_name The name of the hdWGCNA experiment in the seurat_obj@misc slot. Defaults to the active experiment.
#' @param ... Additional arguments passed to Seurat::NormalizeData
#' @return The input Seurat object with the normalized metacell object stored in \code{seurat_obj@misc[[wgcna_name]]}; retrieve with GetMetacellObject().
#' @export
NormalizeMetacells <- function(seurat_obj, wgcna_name = NULL, ...) {
  metacell_obj <- GetMetacellObject(seurat_obj, wgcna_name)
  metacell_obj <- Seurat::NormalizeData(metacell_obj, ...)
  SetMetacellObject(seurat_obj, metacell_obj, wgcna_name)
}


#' ScaleMetacells
#'
#' Wrapper function to run Seurat's ScaleData function on the metacell object.
#'
#' @param seurat_obj A Seurat object.
#' @param wgcna_name The name of the hdWGCNA experiment in the seurat_obj@misc slot. Defaults to the active experiment.
#' @param ... Additional arguments passed to Seurat::ScaleData
#' @return The input Seurat object with the scaled metacell object stored in \code{seurat_obj@misc[[wgcna_name]]}; retrieve with GetMetacellObject().
#' @export
ScaleMetacells <- function(seurat_obj, wgcna_name = NULL, ...) {
  if (!exists('features')) {
    features <- VariableFeatures(seurat_obj)
  }
  metacell_obj <- GetMetacellObject(seurat_obj, wgcna_name)
  metacell_obj <- Seurat::ScaleData(metacell_obj, ...)
  SetMetacellObject(seurat_obj, metacell_obj, wgcna_name)
}


#' RunPCAMetacells
#'
#' Wrapper function to run Seurat's RunPCA function on the metacell object.
#'
#' @param seurat_obj A Seurat object.
#' @param wgcna_name The name of the hdWGCNA experiment in the seurat_obj@misc slot. Defaults to the active experiment.
#' @param ... Additional arguments passed to Seurat::RunPCA
#' @return The input Seurat object with the PCA-reduced metacell object stored in \code{seurat_obj@misc[[wgcna_name]]}; retrieve with GetMetacellObject().
#' @export
RunPCAMetacells <- function(seurat_obj, wgcna_name = NULL, ...) {
  metacell_obj <- GetMetacellObject(seurat_obj, wgcna_name)
  metacell_obj <- Seurat::RunPCA(metacell_obj, ...)
  SetMetacellObject(seurat_obj, metacell_obj, wgcna_name)
}


#' RunHarmonyMetacells
#'
#' Wrapper function to run harmony's RunHarmony function on the metacell object.
#'
#' @param seurat_obj A Seurat object.
#' @param ... Additional arguments passed to harmony::RunHarmony
#' @return The input Seurat object with the Harmony-corrected metacell object stored in the active hdWGCNA experiment; retrieve with GetMetacellObject().
#' @export
RunHarmonyMetacells <- function(seurat_obj, ...) {
  seurat_obj@misc[[seurat_obj@misc$active_wgcna]]$wgcna_metacell_obj <- harmony::RunHarmony(seurat_obj@misc[[seurat_obj@misc$active_wgcna]]$wgcna_metacell_obj, ...)
  seurat_obj
}


#' RunUMAPMetacells
#'
#' Wrapper function to run Seurat's RunUMAP function on the metacell object.
#'
#' @param seurat_obj A Seurat object.
#' @param ... Additional arguments passed to Seurat::RunUMAP
#' @return The input Seurat object with the UMAP-reduced metacell object stored in the active hdWGCNA experiment; retrieve with GetMetacellObject().
#' @keywords scRNA-seq
#' @export
RunUMAPMetacells <- function(seurat_obj, ...) {
  seurat_obj@misc[[seurat_obj@misc$active_wgcna]]$wgcna_metacell_obj <- Seurat::RunUMAP(seurat_obj@misc[[seurat_obj@misc$active_wgcna]]$wgcna_metacell_obj, ...)
  seurat_obj
}


#' DimPlotMetacells
#'
#' Wrapper function to run Seurat's DimPlot function on the metacell object.
#'
#' @param seurat_obj A Seurat object.
#' @param ... Additional arguments passed to Seurat::DimPlot
#' @return A ggplot object from Seurat::DimPlot of the metacell object in the active hdWGCNA experiment.
#' @keywords scRNA-seq
#' @export
DimPlotMetacells <- function(seurat_obj, ...) {
  Seurat::DimPlot(seurat_obj@misc[[seurat_obj@misc$active_wgcna]]$wgcna_metacell_obj, ...)
}


# Default overlap allowed between two metacells: k / 5 (10 for k = 50, 5 for k = 25).
default_max_shared <- function(k) {
  floor(k / 5)
}

# One-line report of how many metacells each group produced, naming groups that
# produced few, so it is clear when a population needs a smaller k.
metacell_summary <- function(run_stats, k, few = 10) {
  n <- run_stats$n
  out <- paste0(
    'Constructed ', sum(n), ' metacells (k = ', k, ') in ', length(n), ' group(s); ',
    'per group: median ', stats::median(n), ', range ', min(n), '-', max(n), '.'
  )
  small <- run_stats$name[n < few]
  if (length(small) > 0) {
    shown <- utils::head(small, 10)
    more <- if (length(small) > 10) paste0(' and ', length(small) - 10, ' more') else ''
    out <- paste0(
      out, '\n', length(small), ' group(s) produced fewer than ', few,
      ' metacells; consider a smaller k for these populations: ',
      paste(gsub('#', ' / ', shown), collapse = ', '), more, '.'
    )
  }
  out
}
