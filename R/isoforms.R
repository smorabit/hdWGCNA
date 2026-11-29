#' FindMajorIsoforms
#'
#' Finds the set of "major isoforms" for each gene in each cell population. The set of
#' major isoforms consists of the isoforms accounting for a desired proportion of a gene's
#' expression. Pseudobulk replicates in each sample and cell population are used for this calculation.
#'
#' @return A named list with a character vector of major isoforms for each cell population. If \code{cluster_markers} is supplied, a list with elements \code{major} (all major isoforms) and \code{marker} (major isoforms of marker genes only).
#'
#' @param seurat_obj A Seurat object
#' @param group.by column in seurat_obj@meta.data containing grouping info, ie clusters or celltypes
#' @param replicate_col column in seurat_obj@meta.data denoting each replicate / sample
#' @param isoform_delim Regular expression separating the gene name from the isoform identifier in the feature names. Default = \code{'[.]'}, a literal dot.
#' @param proportion_thresh desired proportion of expression to define the set of major isoforms. Default = 0.8.
#' @param low_thresh Isoforms with this many pseudobulk counts or fewer (summed over replicates) are never part of the major isoform set.
#' @param assay Assay in seurat_obj containing isoform expression information.
#' @param layer Layer of the assay to use, default 'counts'.
#' @param slot Deprecated, use `layer`.
#' @param cluster_markers Cell population marker gene table from Seurat FindAllMarkers for the same cell populations specified in group.by. Optional parameter, will exclude isoforms that are not from marker genes.
#' @param wgcna_name The name of the hdWGCNA experiment in the seurat_obj@misc slot
#' @details
#' FindMajorIsoforms computes the set of major isoforms in a given Seurat object that contains isoform-level
#' expression information. First, pseudobulk replicates are computed for the given cell populations and samples
#' present in the Seurat object. For each gene in each cell population, we rank the gene's isoforms by expression
#' level and take the top expressing isoforms that make up the desired proportion of the gene's total expression,
#' making sure to exclude any very lowly expressed isoforms.
#'
#' Optionally, the user may supply a marker gene table for each cell population (formatted like the output of Seurat
#' FindAllMarkers), and then the algorithm will only return major isoforms of the given marker genes.
#' @export
FindMajorIsoforms <- function(
  seurat_obj,
  group.by,
  replicate_col,
  isoform_delim = '[.]',
  proportion_thresh = 0.8,
  low_thresh = 25,
  assay = 'iso',
  layer = 'counts',
  slot = NULL,
  cluster_markers = NULL,
  wgcna_name = NULL
) {
  # `slot` is deprecated (defunct in SeuratObject 5); use `layer`
  if (!is.null(slot)) {
    warning('The slot argument is deprecated, please use layer instead.', call. = FALSE)
    layer <- slot
  }

  # set as active assay if wgcna_name is not given
  if (is.null(wgcna_name)) {
    wgcna_name <- seurat_obj@misc$active_wgcna
  }
  CheckWGCNAName(seurat_obj, wgcna_name)

  # check that selected assay is in the seurat object
  if (!(assay %in% Assays(seurat_obj))) {
    stop(paste0('Invalid choice of assay: ', assay, ' not found in Assays(seurat_obj).'))
  }

  # check that layer is valid
  if (!(layer %in% c('counts', 'data', 'scale.data'))) {
    stop('Invalid choice of layer. Valid choices are counts, data, or scale.data.')
  }

  # check that group.by is valid
  if (!(group.by %in% names(seurat_obj@meta.data))) {
    stop(paste0(group.by, ' not found in seurat_obj@meta.data.'))
  }
  if (!(class(seurat_obj@meta.data[, group.by]) %in% c('character', 'factor'))) {
    stop('Selected group.by must be a character or a factor, but ', group.by, ' is a ', class(seurat_obj@meta.data[, group.by]), '.')
  }

  # check that replicate_col is valid
  if (!(class(seurat_obj@meta.data[, replicate_col]) %in% c('character', 'factor'))) {
    stop('Selected replicate_col must be a character or a factor, but ', replicate_col, ' is a ', class(seurat_obj@meta.data[, replicate_col]), '.')
  }

  # check that the current assay is the selected assay:
  if (DefaultAssay(seurat_obj) != assay) {
    stop('DefaultAssay(seurat_obj) is not ', assay, ' please switch the default assay to the desired assay before running this function.')
  }

  # check the marker gene table:
  if (!is.null(cluster_markers)) {
    # check columns
    if (!all(c('p_val', 'avg_log2FC', 'pct.1', 'pct.2', 'p_val_adj', 'cluster', 'gene') %in% colnames(cluster_markers))) {
      stop('Invalid format for cluster_markers table. Expecting a table from Seurat FindAllMarkers, must have the following columns present in the table: p_val, avg_log2FC, pct.1, pct.2, p_val_adj, cluster, gene.')
    }

    # check the clusters:
    if (!all(as.character(unique(seurat_obj@meta.data[, group.by])) %in% as.character(unique(cluster_markers$cluster)))) {
      stop('Groups in group.by must also be present in cluster_markers$cluster')
    }
  }

  # create dataframe to map isoforms to gene names
  iso_names <- rownames(seurat_obj)
  gene_names <- do.call(rbind, strsplit(iso_names, isoform_delim))[, 1]
  iso_df <- data.frame(
    iso = iso_names,
    gene = gene_names
  )
  if (max(table(iso_df$iso)) > 1) {
    stop('Each isoform must only appear once in iso_df. There is likely an issue with the isoform_delim.')
  }

  # get counts matrix:
  X <- SeuratObject::LayerData(seurat_obj, assay = assay, layer = layer)

  # get pseudobulk replicates
  message('Constructing pseudobulks...')
  pseudobulks <- pseudobulk_by_group(
    X,
    meta = seurat_obj@meta.data,
    replicate_col = replicate_col,
    group_col = group.by,
    min_cells = 3
  )
  message('Done!')

  # initialize progress bar
  message('Finding major isoforms...')
  pb <- utils::txtProgressBar(min = 0, max = length(pseudobulks), style = 3, width = 50, char = '=')
  pb_counter <- 1

  # loop through each group to find the major isoforms
  major_list <- list()
  for (cur_group in names(pseudobulks)) {
    # print(cur_group)
    cur_pb <- pseudobulks[[cur_group]]
    cur_pb_genes <- do.call(rbind, strsplit(rownames(cur_pb), isoform_delim))[, 1]

    # loop through each gene:
    major_isos <- sapply(unique(iso_df$gene), function(cur_gene) {
      cur_iso_df <- subset(iso_df, gene == cur_gene)
      if (nrow(cur_iso_df) == 1) {
        return(cur_iso_df$iso)
      }

      # get the pseudobulk expression for all the isoforms in this gene
      cur_iso_pb <- cur_pb[cur_pb_genes == cur_gene, , drop = FALSE]
      major_isoforms(rowSums(cur_iso_pb), proportion_thresh, low_thresh)
    })
    major_list[[cur_group]] <- as.character(unlist(major_isos))

    # update progress bar
    setTxtProgressBar(pb, pb_counter)
    pb_counter <- pb_counter + 1
  }

  # close progress bar
  close(pb)
  message('Done!')

  # return here if the cluster marker table isn't specified
  if (is.null(cluster_markers)) {
    return(major_list)
  }

  # intersect with the markers table if it's provided:
  major_marker_list <- lapply(names(major_list), function(cur_group) {
    cur_isos <- major_list[[cur_group]]
    cur_genes <- unique(do.call(rbind, strsplit(cur_isos, isoform_delim))[, 1])
    cur_genes <- subset(cluster_markers, cluster == cur_group & gene %in% cur_genes) %>% .$gene
    subset(iso_df, gene %in% cur_genes & iso %in% cur_isos) %>% .$iso
  })
  names(major_marker_list) <- names(major_list)

  # return major isoforms intersected with the marker gene table
  list('major' = major_list, 'marker' = major_marker_list)
}


# Major isoforms of one gene from the total counts of its isoforms: drop isoforms with
# low_thresh counts or fewer, then keep the most expressed isoforms until together they hold
# proportion_thresh of the gene's counts (or all remaining isoforms if they never do).
major_isoforms <- function(iso_sum, proportion_thresh, low_thresh) {
  iso_prop <- iso_sum / sum(iso_sum)
  iso_prop <- iso_prop[iso_sum > low_thresh]
  if (length(iso_prop) == 0) {
    return(NULL)
  }
  iso_prop <- sort(iso_prop, decreasing = TRUE)
  reached <- which(cumsum(iso_prop) >= proportion_thresh)
  n_keep <- if (length(reached) > 0) min(reached) else length(iso_prop)
  # ties with the last kept isoform are kept too
  names(iso_prop)[iso_prop >= iso_prop[n_keep]]
}
