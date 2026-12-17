# hdWGCNA (development version)

Work towards hdWGCNA 1.0.0 (CRAN release).

## Breaking changes
- **Module eigengenes are now corrected for sequencing depth by default**
  (`ModuleEigengenes(depth_correct = TRUE)`), so they, and everything computed from them
  (kME, hub genes, DMEs, module trait correlations), differ from earlier versions. Set
  `depth_correct = FALSE` to reproduce earlier results. A warning says so the first time per
  session the correction is applied by default.

  In log-normalized data, cells sequenced more deeply show higher expression of many genes for
  technical reasons, and eigengenes followed depth within cell populations. The correction
  thins a subset of cells in silico (`depth_calib_cells`, default 5,000) to lower depths,
  re-normalizes them, fits how each module's eigengene changes with log depth as a smooth
  curve and removes that change from every cell (every PC of each module's PCA is corrected,
  so Harmony works on depth-corrected input). Because the calibration compares the same
  cells with fewer molecules, biological differences between cells, including cells that hold
  more RNA, are kept, and every module gets its own correction. On 8 networks from three
  public atlases (HIHA, AIDA, SEA-AD; 118 modules) it removed the technical depth effect of
  every module in a binomial thinning test, and the corrected eigengenes correlated 0.95-0.99
  with the uncorrected ones. It adds a few seconds per dataset (about 2-30 s on 10,000-200,000
  cells).

  It needs the counts layer and `LogNormalize` data. When these are missing (for example
  SCTransform data), or with `vars.to.regress`, a non-linear `scale.model.use` or extra
  `RunPCA()` arguments, eigengenes are computed without it and a message says why; an explicit
  `depth_correct = TRUE` gives an error instead. It works with Harmony (`group.by.vars`) and
  `ProjectModules()`; whether it was applied is stored in
  `seurat_obj@misc[[wgcna_name]]$ME_params`. It replaces the experimental
  `background_correct` option, which overcorrected on real data and now gives an error.
- **`ModuleTraitCorrelation()` now tests sample-level traits on pseudobulks**, with samples
  rather than cells as the replicates. Previously it correlated every cell's eigengene with
  the metadata, so for a trait measured per donor (age, sex, diagnosis) each cell counted as
  an independent observation and the p-values were far too small (pseudoreplication).
  - `mode = 'pseudobulk'` (chosen automatically for the MultiAssayExperiment from
    `PseudobulkModuleScores()`) correlates the module scores with colData traits across
    pseudobulks within each cell type. It supports `covariates` (partial correlation) and
    `block` (several samples per donor, as in `FindPseudobulkDMEs()`). Without covariates
    the result equals `cor.test()` per cell type.
  - `mode = 'cells'` (chosen automatically for a Seurat object) is for traits that vary
    between the cells of a sample (pseudotime, other programs, QC metrics). It needs the new
    `sample_col` argument, computes the correlation within each sample and combines the
    samples (mean Fisher z, t-test across samples). The correlation over all cells is kept
    as `r_pooled`, without a p-value. Traits that are constant within every sample give an
    error that points to `mode = 'pseudobulk'`.
  - Factor levels are no longer converted to numbers. Two-level traits give a point-biserial
    correlation with the contrast stated (`'disease vs control'`); traits with more levels
    give eta squared and an F-test.
  - `cor_method = 'kendall'` is no longer offered (`'pearson'` or `'spearman'`).
  - Results are a single data frame (group, trait, module, r, p_val, p_val_adj, n_samples,
    ...) instead of lists of `cor` / `pval` / `fdr` matrices. FDR is Benjamini-Hochberg
    within each group. `GetModuleTraitCorrelation()` and `PlotModuleTraitCorrelation()`
    accept the Seurat object, the pseudobulk object or the data frame; results stored by
    earlier versions must be recomputed.
- **Pseudobulk ulm scores compare each module with the grey genes of its network** by default
  (`PseudobulkModuleScores(background = 'grey')`), so scores differ from decoupleR's
  `run_ulm()`; `background = 'all'` reproduces it. With all genes as background, a module
  that goes up in a condition raises the background of every other module, which then looks
  lower: in a simulation where one module of 50 genes (5% of genes) rose 2.5-fold, two
  unchanged modules came out as significant DMEs (p = 4e-4 and 0.01); leaving the other
  modules out of the background removed this (p = 0.09 and 0.5). On real pseudobulks (four
  datasets, one module raised 2-fold) the unchanged modules were significant in 10% of tests
  with all genes, 9% with `background = 'non_module'` (all genes outside the network's
  modules) and 5% with the grey genes. Networks with fewer than 200 grey genes in the data,
  or module tables without grey genes, use `'non_module'` instead, with a message. Advanced
  users can pass their own background as a character vector of gene names.
- `FindPseudobulkDMEs()` no longer applies limma's empirical Bayes moderation: with few
  modules there is little to borrow across them, and the tests now match
  `ModuleTraitCorrelation(mode = 'pseudobulk')` (a binary trait gets the same p-value from
  both). The output gains a `df` column. With `ident.1 = NULL`, a categorical condition is
  tested across all its levels with an F-test (columns `F`, `df1`, `df2`, `eta2`); the new
  `FindAllPseudobulkDMEs()` tests each level against the rest. `min_samples` now defaults to
  3 per compared group (was 2).
- New `PseudobulkConnectivity()` computes module connectivity (kME) across pseudobulk
  samples, within each cell type by default (bicor by default), with p-values and a combined
  estimate across cell types; `GetPseudobulkConnectivity()` returns it. The combined kMEs can
  weight genes in `PseudobulkModuleScores(weight_col = 'kME')`, for networks built on
  pseudobulks. It warns for groups with fewer than 30 pseudobulks (`min_samples`): on SEA-AD,
  kMEs from 30 donors correlated about 0.85 with those from all 84.
- `AggregatePseudobulk()` gains `min_umis` (default NULL) to drop pseudobulks with few counts,
  and reports how many pseudobulks have fewer than 100,000 counts, whose module scores are
  dominated by sequencing depth.
- `FindPseudobulkDMEs()` and `ModuleTraitCorrelation(mode = 'pseudobulk')` gain
  `depth_covariate` (default FALSE), which adds `log10(nUMI)` of each pseudobulk to the
  covariates. On real data with depth differing between groups, it cut false positives from
  18-50% to 9-13% without loss of power.
- `NormalizeCounts()` gains `method = 'TMM'` (edgeR TMM factors, computed within each cell
  type by default via `split.by`), which corrects the related effect of library-size
  normalization on eigengene and mean-expression scores (the CPM of all other genes drops
  when one gene set gains counts). `'logCPM'` remains the recommended default. edgeR is a
  new suggested package.
- Requires Seurat >= 5.0.0 (Seurat 5 and 6 are supported) and R >= 4.1.0.
- `library(hdWGCNA)` now only attaches Seurat. Packages that were previously attached
  (WGCNA, dplyr, igraph, ggraph, UCell, GenomicRanges, enrichR, ...) must be loaded
  explicitly if you use their functions directly.
- Packages needed only by optional features are no longer installed automatically
  (UCell, enrichR, GeneOverlap, DESeq2, NetRep, xgboost, motifmatchr, ensembldb,
  GenomicRanges, ggseqlogo, ggrastr, tidyr, SingleCellExperiment).
  Functions that need them stop with a message explaining how to install them.
- `MetacellsByGroups()` has new defaults, matching typical use (metacells built per
  cell population x sample on the integrated embedding):
  - `group.by` and `reduction` are now required (previously `'seurat_clusters'` and
    `'pca'`), e.g. `group.by = c('cell_type', 'Sample'), reduction = 'harmony'`.
  - `k = 50` (was 25), `max_shared = k / 5` (was 15), `target_metacells = 100` per
    group (was 1000).
  - `mode = 'sum'` (was `'average'`): metacell counts are the summed counts of their
    cells.
  - `ident.group` defaults to the first `group.by` column.
  - Prints a summary of how many metacells each group produced and names groups with
    fewer than 10, which usually need a smaller `k`.
  `ConstructMetacells()` uses the same defaults. To reproduce earlier results, pass
  `k = 25, max_shared = 15, target_metacells = 1000, mode = 'average'`.
- `PlotDendrogram()` returns a ggplot (patchwork) object instead of drawing with base
  graphics. Use `engine = 'base'` for the classic `WGCNA::plotDendroAndColors()` figure.
  The ggplot version renders a 30,000-gene dendrogram in under a second.
- `ModuleCorrelogram()` returns a ggplot instead of drawing with corrplot, which is no
  longer used by hdWGCNA. `method` is now `'circle'` or `'tile'`, `order` is
  `'original'` or `'hclust'`, and significance stars use `sig.level`
  (default `c(0.001, 0.01, 0.05)`).
- Network plots return ggplot objects built with ggraph instead of drawing with igraph:
  `ModuleNetworkPlot()`, `HubGeneNetworkPlot()`, `ModuleUMAPPlot()` and
  `ModuleCorrNetwork()`. `return_graph = TRUE` still returns the igraph object.
  `ModuleCorrNetwork()` no longer needs qgraph and now uses the cluster centroids
  in `reduction` as the starting layout, as documented.
- `ModuleNetworkPlot()`, `EnrichrBarPlot()` and `MotifOverlapBarPlot()` return a named
  list of plots, one per module, instead of writing PDFs. Their `outdir` argument is
  deprecated; save plots with the new `SavePlotList()`.
- `HubGeneNetworkPlot()`: `...` is passed only to `igraph::layout_with_fr()`.
- `ModuleRadarPlot()` is drawn with plain ggplot2 and no longer needs the GitHub-only
  ggradar package. Group means are now scaled to each module's maximum, so the
  highest-expressing group reaches the outer ring (values were previously unscaled).
- Internal helpers are no longer exported: `CheckSeurat5()`, `CheckWGCNAName()`,
  `corSparse()`, `ConstructMetacells()`, `ConstructMetaspots()` and
  `SelectNetworkGenes()` (use `MetacellsByGroups()`, `MetaspotsByGroups()` and
  `SetupForWGCNA()`). `shuffle_points()` was removed.

## Deprecated
- `ModuleCorrelogram()` and `DoHubGeneHeatmap()` are deprecated and will be removed in the
  next release.
- `ConstructPseudobulk()`: use `AggregatePseudobulk()`, `NormalizeCounts()` and
  `SetDatExpr(mat = se)` instead. It still works but now pseudobulks with
  `AggregatePseudobulk()`: pseudobulk samples with fewer than 3 cells are dropped
  individually (previously the whole group was dropped), and samples are named
  `group:replicate`.
- `slot` arguments of `FindMajorIsoforms()` and `ConstructPseudobulk()`: use `layer`.

## Changes
- `ConstructNetwork()` is about 10x faster for single-dataset networks (the usual case). The
  WGCNA steps (TOM, clustering, Dynamic Tree Cut, kME-based trimming and reassignment, merging)
  are run directly instead of through `WGCNA::blockwiseConsensusModules()`, whose repeated
  garbage collection scanned the whole R session, Seurat object included. Modules, dendrogram and
  TOM are identical (tested across network types, correlation types and tree-cut settings).
  Consensus networks, user-defined `blocks`, networks larger than `maxBlockSize` and
  `blockwiseConsensusModules()` arguments the direct path does not support still use
  `blockwiseConsensusModules()`; `options(hdWGCNA.blockwise = TRUE)` forces it.
- `MetacellsByGroups()` is 10-30x faster (20 s to 1 s on 16,000 cells). It works on cell indices
  instead of subsetting the Seurat object per group, aggregates all metacells with one sparse
  product and builds a single metacell object instead of merging one per group. The overlap
  checks use the cells' memberships instead of comparing every pair of metacells, so raising
  `target_metacells` no longer slows it down quadratically. Given the same random numbers, the
  metacells, counts, metadata and statistics are identical to before. However, subsetting a
  Seurat object draws random numbers, so the old code's metacells for a given `set.seed()`
  depended on these hidden draws; the same seed now gives a different (equally valid) set of
  metacells than hdWGCNA 0.4, and downstream modules can change slightly.
- The metacell object's `orig.ident` is now always the metacell's full group (the `group.by`
  values joined by `#`, for example `CD4_T#donor1`). It was left to Seurat, which cut the
  name at the first `_` (`CD4`) and, with one metacell object for all groups, gave
  `SeuratProject` to every metacell when there were more than 100 groups.
- `ConstructNetwork(saveConsensusTOMs = FALSE, store_tom_in_seurat = TRUE)` keeps the TOM in the
  Seurat object without writing it to disk (single-dataset networks).
- New `CutNetwork()` re-detects modules with different `deepSplit`, `minModuleSize`,
  `mergeCutHeight`, `detectCutHeight` or `pamStage` without recomputing the network: it reuses the
  TOM and the dendrogram, and gives the modules `ConstructNetwork()` would give with those settings, in
  seconds. Results computed for the previous modules are removed, or the re-cut modules can go to
  a new hdWGCNA experiment (`wgcna_name_new`) to compare with the original ones.
- `ModuleEigengenes()` (and `ProjectModules()`) is much faster: about 100x on 4,000 cells. The
  module scaling and PCA are computed directly instead of building a Seurat object per module
  and running `ScaleData()` + `RunPCA()`, whose irlba solver was asked for nearly all components
  of each module. Module eigengenes and loadings are unchanged (to numerical precision). The Seurat
  functions are still used with `vars.to.regress`, a non-linear `scale.model.use`, or extra
  `RunPCA()` arguments. Harmonized eigengenes differ only by Harmony's random initialization,
  which now uses a local seed: `ModuleEigengenes()` no longer resets the global random seed
  (`RunPCA()` called `set.seed(42)` for every module).
- `ModuleEigengenes()` stores the proportion of variance that each module's eigengene and the
  next PCs explain (`GetMEVarExplained()`; a low value, or a second PC almost as strong as the
  first, points to a heterogeneous module), and with `n_pcs` the first PCs of every module's
  PCA with their gene loadings, and harmonized PCs with `group.by.vars` (`GetModulePCs()`).
- New `PseudobulkModuleScores()` scores modules (or any weighted gene sets) in each
  pseudobulk with a univariate linear model (`'ulm'`, the default, kME-weighted; computed
  natively and identical to `decoupleR::run_ulm()`), the other decoupleR methods (`'mlm'`,
  `'wmean'`, ...; decoupleR is in Suggests), module eigengenes computed on the pseudobulk expression
  (`'eigengene'`, optionally within each cell type), or the average of the single-cell
  eigengenes (`'average_ME'`). Returns a MultiAssayExperiment holding the pseudobulk
  expression (`RNA`) and a `modules` experiment with one assay per scoring method. Modules
  from several networks can be scored together.
- New `FindPseudobulkDMEs()` tests differential module activity across samples with limma
  on pseudobulk module scores (`score ~ condition + covariates`), within each cell type,
  with optional covariates, numeric conditions and repeated measures (`block`, via
  `limma::duplicateCorrelation()`). Samples rather than cells are the replicates, so unlike
  `FindDMEs()` the p-values are not inflated by pseudoreplication. The effect size column
  is `effect` (difference in mean score), not a log fold change.
- `ModulePreservationNetRep()` rewritten around the NetRep workflow used in practice:
  module statistics can be computed on different data than the networks were built on
  (for example pseudobulks, via `data_ref` / `data_query`), and the stored result gains a
  `summary` table with per-statistic Z-scores, `Z_density` (mean Z of the density statistics
  avg.weight and coherence), the number of significant statistics (after a
  Benjamini-Hochberg adjustment across modules, `p_adjust`) and a preservation status
  (Strong: all seven significant; Moderate: at least four; Weak: at least two; Moderate and
  Weak both need avg.weight or coherence among them; None otherwise). The rule was set on
  SEA-AD: the five correlation-pattern statistics were significant for almost every random
  gene set of module size (in other donors and in other cell types), while avg.weight and
  coherence were significant for 1-5%. Counting any two statistics called 98% of random gene
  sets Weak; the rule above calls 6% anything, and 96% of modules tested in an independent
  half of the donors. The default `n_permutations` is 1,000 (was 10,000): calls were the
  same at both, and 1,000 permutations already took 1-3 h on 14,000-gene networks.
  `PlotModulePreservationLollipop()` shows the mean FDR of the density statistics for NetRep
  results by default (`features = 'density'`; `'average'` over all seven, as before, is still
  available). New plots:
  `PlotModulePreservationOverlap()` (pairwise module gene overlap of two networks with
  preservation bar plots in both directions) and `PlotModuleTOMComparison()` (TOM heatmaps
  of each module in the reference and query networks).
- Pseudobulk quality control: `PseudobulkPCA()` and `PlotPseudobulkPCA()` (color by a
  categorical or numeric covariate or a gene); `PCRegression()` and `PlotPCRegression()`
  show how much of each principal component each covariate (condition, batch, nUMI,
  nCells, ...) explains; `FindPseudobulkOutliers()` flags unusual pseudobulks within each
  cell type by WGCNA's standardized sample connectivity (robust version) and low
  depth / cell number, with thresholds calibrated on simulated data. On SEA-AD the defaults
  flag about 1% of pseudobulks and catch grossly abnormal profiles, but not low depth (real
  depth varies over 1,000-fold); use `AggregatePseudobulk(min_umis = )` for that.
- `PlotDMEsVolcano()` and `PlotDMEsLollipop()` accept both `FindDMEs()` results
  (`avg_log2FC`) and `FindPseudobulkDMEs()` results (`effect`), labelling the axis to
  match (new `effect` argument to choose the column). With pseudobulk results the Seurat
  object is optional: colors and module sizes come from the results table.
- limma and MultiAssayExperiment are now required dependencies (Imports); decoupleR is
  optional (Suggests).
- `FindMajorIsoforms()` builds pseudobulks with `AggregatePseudobulk()`.
- Internal `to_pseudobulk()` and `check_inputs()` (adapted from Libra) were removed.
- New simulated example dataset `hdw_sim` with ground-truth modules `hdw_sim_modules`.
- `AggregatePseudobulk()`: `group_col` is now optional (one pseudobulk per replicate when
  NULL), and the result records how it was built and which pseudobulk each cell went into
  in `metadata(se)$pseudobulk`. The documentation now matches the `min_cells` rule
  (pseudobulks with at least `min_cells` cells are kept).
- `NormalizeCounts()` gains `remove_zero_var = TRUE`, which drops genes that are constant
  across the pseudobulks (for example after subsetting) before normalizing.
- The built pkgdown website (`docs/`, about 214 MB, mostly tutorial images) is no longer
  kept in the repository; the site will be built by CI and deployed from the `gh-pages`
  branch. This shrinks the package source downloaded by `remotes::install_github()` from
  about 220 MB to under 10 MB.

## Bug fixes
- `ConstructNetwork()` with `soft_power = NULL`: when no power above `min_power` reached a
  scale-free fit of 0.8, the selected power was `min()` of an empty set (`Inf`, with a
  warning) and the network failed. It now uses the power with the best fit and warns,
  pointing to `PlotSoftPowers()`. The same applies per dataset in consensus networks.
- `FindDifferentialRegulons()`: the TF expression p-value column (`p_val_deg`) was always
  empty, and the expression results were copied back by row position, so they could be
  attached to the wrong TF; they are now matched by gene.
- `RegulonScores(target_type = 'negative')` used `Cor < cor_thresh`, which included weakly
  positive targets; negative targets now need `Cor < -cor_thresh`.
- `FindMajorIsoforms()`: `low_thresh` did not exclude low-count isoforms from the major set.
- `ProjectModules()`: the default `wgcna_name_proj = NULL` failed (now `'projected'`), and the
  "seurat_ref or modules must be provided" check ran too late.
- `ModuleConnectivity()` warns that `corFnc`, `corOptions` and `...` are ignored with the
  default `sparse = TRUE` (Pearson kMEs); use `sparse = FALSE` for them.
- `SelectNetworkGenes()` / `SetupForWGCNA()`: `gene_select = 'fraction'` split genes into
  chunks using the number of cells, and gene names (also for `'variable'`, `'all'` and
  `'custom'`) came from the default assay instead of `assay`.
- `SetMultiExpr()`: `mat_group_delim` is now the delimiter it was documented to be (default
  `':'`), with the new `mat_group_field` (default 1) choosing the group field (a numeric
  `mat_group_delim` still works, with a deprecation warning); gene names could be misaligned
  with the data columns after the good-genes filter.
- `ResetModuleColors()` relied on partial `$` matching and accepted unknown module names.
- `ModuleEigengenes()`: extra arguments are routed by name to `Seurat::RunPCA()` or
  `harmony::RunHarmony()` instead of being passed to both.
- `ModulePreservationNetRep()`: NetRep received |cor| (via `WGCNA::adjacency()`) instead of
  the signed correlation it expects, `gene_mapping` renamed the query data but not the query
  TOM, and the query data was read from the TOM experiment's `datExpr` regardless of the
  genes kept. `ref_power` / `query_power` are deprecated and ignored; `n_threads` now
  defaults to 1.
- `ResetModuleNames()` failed when called before `ModuleConnectivity()` (no kME columns).
- `PlotModulePreservationLollipop()` recognises NetRep results that carry extra elements.
- `FindMajorIsoforms()`, `MetaspotsByGroups()`: no longer use the defunct `slot`
  argument of `GetAssayData()`.
- `ConstructMetaspots()`: no longer errors for tissue blocks with fewer than two spots.
- `MotifScan()`, `ModuleRegulatoryHeatmap()`, `TestSoftPowers()` and others no longer
  depend on packages being attached.
- Removed deprecated ggplot2 and igraph calls.
- `RunEnrichr()` and `RunEnrichrRegulons()` work without `library(enrichR)`.
- `OverlapDotPlot()` and `OverlapBarPlot()`: `neglog = TRUE` now gives `-log(x)` in both
  (the dot plot only flipped the sign, the bar plot applied log twice with
  `logscale = TRUE`), and `OverlapBarPlot()` no longer errors for `plot_var` other
  than `'odds_ratio'` or `'fdr'`.
- `PlotSoftPowers()` falls back to the best-fitting power when none reaches a
  scale-free fit of 0.8 (previously `Inf`).
- `PlotLollipop()` uses its `avg_log2FC` column argument.
- `DoHubGeneHeatmap()` accepts character `group.by` columns, and the module color bar
  follows the order of `module_names`.
- `PlotKMEs()` no longer warns about the removed `label.size` ggplot2 parameter.
- `MotifOverlapBarPlot()` looked up motif logos by motif name although the overlap table
  holds motif IDs, so it could not plot `MotifScan()` results.
- `ModuleEigengenes()`: module eigengene loadings (`GetMELoadings()`) are now a
  numeric vector and are replaced, not appended to, when MEs are recomputed.
- Every exported function now documents all of its arguments and its return value.

# hdWGCNA 0.4.13 (2026-11-26)
## Changes
- Compatibility with Seurat 6: `CheckSeurat5()` now checks for Seurat >= 5.0.0. Previously it
  only recognised Seurat 5.x, so with Seurat 6 hdWGCNA used its Seurat v4 code paths, which
  fail with "The `slot` argument of `GetAssayData()` was deprecated in SeuratObject 5.0.0 and
  is now defunct".
- `MetaspotsByGroups`: use the `layer` argument instead of the defunct `slot` argument of
  `GetAssayData()`.

# hdWGCNA 0.4.12 (2026-06-15)
## Added
- `SetTOM`: new setter function to store the topological overlap matrix (TOM) directly within the Seurat object.
- `ConstructNetwork`: new `store_tom_in_seurat` parameter (default `FALSE`) to optionally store the TOM in the Seurat object in addition to writing it to disk.

## Changes
- `GetTOM`: updated to first check for an in-object TOM (stored via `SetTOM` or `ConstructNetwork(store_tom_in_seurat=TRUE)`) before falling back to loading from the `.rda` file on disk.
- Testthat: fixed pre-existing Seurat v5 compatibility issue in `test-Metacells.R` (`GetAssayData(slot=)` replaced with `CheckSeurat5()` branch).

# hdWGCNA 0.4.11 (2026-03-13)
## Added
- None

## Changes
- BugFix in `ConsructTFNetwork` regarding XGBoost version

# hdWGCNA 0.4.10 (2026-02-12)
## Added
- `AggregatePseudobulk` function to replace the older and slower `ConstructPseudobulk` function.

## Changes
- BugFix in `ModuleTraitCorrelation`
- Updated the pseudobulk vignette to include the new function.
- Updated `SetDatExpr` and `SetMultiExpr` to accept the new pseudobulk format with `SummarizedExperiment` objects.

# hdWGCNA 0.4.09 (2026-01-06)
## Added
- None

## Changes
- Improved error handling in the function `ModuleTraitCorrelation`
- Updated the installation instructions in README.md to fix conda environment creation command.
- Bugfix in `ProjectModules` when using a user-defined modules table rather than a reference seurat object.
- Bugfix in MetacellsByGroups when using Seurat v5. 

# hdWGCNA 0.4.08 (2025-10-23)
## Added
- None

## Changes
- Improved error handling in the function `EnrichrDotPlot`.

# hdWGCNA 0.4.07 (2025-09-04)
## Added
- None

## Changes
- Update to `ReassignModules` to add the option of automatically re-assigning selected genes to the module with the highest kME. Helpful in particular cases where some gene(s) of interest were assigned to the grey module. 

# hdWGCNA 0.4.06 (2025-06-02)
## Added
- None

## Changes
- Fixed issue with `ModuleRadarPlot` when `group.by` is a factor.
- Fixed an internal issue with `ModulePreservationNetRep`.
- Updated some typos in the Visium HD tutorial.

# hdWGCNA 0.4.05 (2025-03-10)
## Added
- None

## Changes
- Fixed compatibility issue causing an error in `ModuleEigengenes` when using `SCTransform` datasets in `Seurat v5`.

# hdWGCNA 0.4.04 (2025-02-21)
## Added
- None

## Changes
- Updated `MotifScan` to handle cases where one gene name corresponds to multiple motifs.
- Updated `ConstructTFNetwork` for compatible with multiple versions of `xgboost`.

# hdWGCNA 0.4.03 (2025-01-27)
## Added
- New tutorial titled "Integrating co-expression and protein-protein interaction networks".

## Changes
- None.

# hdWGCNA 0.4.02 (2025-01-23)
## Added
- `RunEnrichrRegulons`. This should have been included previously but there was a problem with the export.

## Changes
- Bugfix in `PlotModuleTrajectory` 

# hdWGCNA 0.4.01 (2025-01-10)
## Added
- New section in the enrichment tutorial for GSEA analysis.

## Changes
- New options in `EnrichrDotPlot` and `EnrichrBarPlot`.
- Updated `EnrichrDotPlot`.

# hdWGCNA 0.4.00 (2024-10-09)
## Added
- Transcription Factor Regulatory Network Analysis functionality.

# hdWGCNA 0.3.03 (2024-06-07)
## Added
- `ModuleRadarPlot` function to visualize expression levels of each module.

## Changes
- Bugfix in `PlotModuleTraitCorrelation`
- Update to basics to tutorial to include `ModuleRadarPlot`

# hdWGCNA 0.3.02 (2024-05-28)
## Added
New functionality and methods for module preservation analysis using the [NetRep method from Ritchie et al 2016](https://github.com/sritchie73/NetRep).
- `ModuleTopologyHeatmap` function.
- `ModuleTopologyBarplot` function.
- `ModulePreservationNetrep` function.
- `PlotModulePreservationLollipop` function.

## Changes
- Update to module preservation tutorial to demonstrate how to perform module preservation analysis using NetRep.

# hdWGCNA 0.3.01 (2024-03-07)
## Added
- None

## Changes
- Bugfix in `ModulePreservation`
- Update to module preservation tutorial and project modules tutorial.

# hdWGCNA 0.3.00 (2024-02-27)
## Added
- First version with support for Seurat v5.
- Updated the network visualization tutorial with a tutorial for making custom networks.

## Changes
- Changed `FindDMEs` and `FindAllDMEs` to perform differential testing with module expression scores.


# hdWGCNA 0.2.27 (2024-01-29)
## Added
- New option to `MetacellsByGroups` to specify `dims`.

## Changes
- Fixed `HubGeneNetworkPlot` to allow selecting specific modules.
- `GetHubGenes` now returns genes in order from highest to lowest kME in each module.

# hdWGCNA 0.2.26 (2023-12-05)
## Added
- None 

## Changes
- New options for changing colors in `EnrichrBarPlot`.
- `ConstructNetwork` naming of temporary files updated.

# hdWGCNA 0.2.25 (2023-11-28)
## Added
- None 

## Changes
- Requires Seurat version 4. Will update to support v5 in the future.

# hdWGCNA 0.2.24 (2023-09-28)
## Added
- None 

## Changes
- Update call to Harmony in ModuleEigengenes function

# hdWGCNA 0.2.23 (2023-09-10)
## Added
- None 

## Changes
- Fixed bug in SetDatExpr

# hdWGCNA 0.2.22 (2023-09-08)
## Added
- New tutorial for hdWGCNA with pseudobulk data, including some new functions like `ConstructPseudobulk`. 

## Changes
- Updated `SetDatExpr` and `SetMultiExpr` to use a pseudobulk expression matrix.

# hdWGCNA 0.2.21 (2023-08-31)
## Added
- Additional checks for wgcna_name in several functions.
- New section to the DME tutorial to show how to run it in a loop for multiple clusters.

## Changes
- None.

# hdWGCNA 0.2.20 (2023-08-17)
## Added
- None.

## Changes
- Dependency for tester pacakge.

# hdWGCNA 0.2.19 (2023-06-13)
## Added
- None.

## Changes
- Updated README to include publication, and fixed several igraph function calls.


# hdWGCNA 0.2.18 (2023-04-14)
## Added
- None.

## Changes
- We noticed on rare occasion that EnrichR would give duplicated results for different modules, so we added a new option in `RunEnrichr` to wait in between sending requests to the EnrichR server (default is 5 seconds).

# hdWGCNA 0.2.17 (2023-03-27)
## Added
- None.

## Changes
- New error checks in `SetupForWGCNA` and `SelectNetworkGenes`

# hdWGCNA 0.2.16 (2023-03-20)
## Added
- `PlotDMEsLollipop` function to visualize differential module eigengenes.

## Changes
- New error checks in `MetacellsByGroups`


# hdWGCNA 0.2.15 (2023-03-02)
## Added
- None

## Changes
- Bugfix to allow `ResetModuleNames` and `ResetModuleColors` to work when a grey module is not present.


# hdWGCNA 0.2.14 (2023-02-14)
## Added
- None

## Changes
- Fixed a bug in `SetDatExpr` that would throw an error when group.by=NULL was selected.


# hdWGCNA 0.2.13 (2023-02-13)
## Added
- None

## Changes
- Fixed a bug in `ReassignModules` that cause some modules assignments to be NA for some genes.

# hdWGCNA 0.2.12 (2023-02-04)
## Added
- Module eigengene dynamics with pseudotime tutorial
- `PlotModuleTrajectory` function.

## Changes
- None.

# hdWGCNA 0.2.11 (2023-01-30)
## Added
- MAS-Seq tutorial (still under construction)

## Changes
- Bugfix in `ModuleConnectivity` and `ReassignModules`.

# hdWGCNA 0.2.1 (2023-01-24)
## Added
- `ReassignModules` function.

## Changes
- New option in `ModuleConnectivity` to use `corSparse` to compute the correlation, which greatly reduces runtime and memory usage.
- New option in `ModuleConnectivity` to automatically reassign features to different modules if kME is negative.

# hdWGCNA 0.2.03 (2022-12-15)
## Added
- None

## Changes
- Fixed a bug in `ResetModuleNames`.

# hdWGCNA 0.2.03 (2022-11-10)
## Added
- None

## Changes
- New error checking in `MetaspotsByGroups`
- `MetacellsByGroups` now keeps track of which cells were merged.


# hdWGCNA 0.2.02 (2022-11-01)
## Added
- None

## Changes
- New warning in `SetupForWGCNA` if the user selects a very small number of genes.
- `MetaspotsByGroups` uses sparse matrix format internally.


# hdWGCNA 0.2.01 (2022-10-06)
## Added
- None

## Changes
- Bugfix in `MetaspotsByGroups`.


# hdWGCNA 0.2.00 (2022-09-23)
## Added
- `MetaspotsByGroups` to aggregate neighboring ST spots prior to network analysis.
- Tutorial for applying hdWGCNA to spatial transcriptomics datasets.

## Changes
- None

# hdWGCNA 0.1.2.0001 (2022-09-19)
## Added
- None

## Changes
- networkType option in `TestSoftPowers`.

# hdWGCNA 0.1.2.0000 (2022-09-08)
## Added
- Differential Module Eigengene (DME) tutorial
- FindDMEs function
- FindAllDMEs function
- PlotDMEsVolcano function

## Changes
- None

# hdWGCNA 0.1.1.9015 (2022-09-06)
## Added
- None

## Changes
- New data format check in `MetacellsByGroups` to ensure that the selected slot is present in the selected assay.
- `SetDatExpr` now backs up to the full dataset if the metacell dataset isn't found.
- Changed some text to clarify some points in the Module Preservation tutorial.


# hdWGCNA 0.1.1.9014 (2022-08-26)
## Added
- None

## Changes
- Bugfix in `ModuleConnectivity` that caused kMEs to be out of order.

# hdWGCNA 0.1.1.9013 (2022-08-25)
## Added
- Tutorial for using SCTransform normalized data.

## Changes
- None


# hdWGCNA 0.1.1.9012 (2022-08-24)
## Added
- None

## Changes
- Now includes options for other types of correlations in `ModuleConnectivity`.


# hdWGCNA 0.1.1.9011 (2022-08-17)
## Added
- None

## Changes
- Reverted the `exclude_grey` flag back to doing nothing in the `ModuleEigengenes` function because it messed up some downstream tasks, will resolve in a future update.
- `ProjectModules` now excludes modules with too many missing genes in the query dataset,
tunable by the `overlap_proportion` parameter.


# hdWGCNA 0.1.1.9010 (2022-07-30)
## Added
- None

## Changes
- By default, `ModuleEigengenes` does not compute MEs for the grey module. User can change behavior with the `exclude_grey` flag.


# hdWGCNA 0.1.1.9009 (2022-07-23)
## Added
- None

## Changes
- Bugfix in `ProjectModules`.
- Bugfix in `MetacellsByGroups`

# hdWGCNA 0.1.1.9008 (2022-07-21)
## Added
- New tutorial for consensus co-expression network analysis.

## Changes
- `ModuleNetworkPlot` and `RunModuleUMAP` now checks if `ModuleConnectivity` has been computed in order to throw a more informative error.
- `GetTOM` checks if the TOM file exists in order to throw a more informative error.


# hdWGCNA 0.1.1.9007 (2022-07-20)
## Added
- None

## Changes
- New warning message in `MetacellsByGroups` if there are any groups that are excluded by `min_cells`.
- Assay in Metacell seurat object is now the same as the assay supplied to `MetacellsByGroups`, instead of the default "RNA".
- `ModuleEigengenes` takes `assay` as an argument, clears up some issues with `RunHarmony`.
- `ModuleEigengenes` doesn't require a "counts" slot to be present in the given assay, but now it throws an error if the normalized data slot is missing.

# hdWGCNA 0.1.1.9006 (2022-07-14)
## Added
- None

## Changes
- `ConstructNetwork` now checks if the TOM file already exists, and whether the user wants to overwrite the existing TOM.

# hdWGCNA 0.1.1.9005 (2022-06-17)
## Added
- None

## Changes
- Added new arguments to `MetacellsByGroups` and `ConstructMetacells` to exclude very small groups (`min_cells`), to reach a target number of metacells (`target_metacells`), and to exclude metacells with too much overlap (`max_shared`).

# hdWGCNA 0.1.1.9004 (2022-6-13)
## Added
- None

## Changes
- Bug fix so `ModuleTraitCorrelation` can be run with a single trait.

# hdWGCNA 0.1.1.9003 (2022-6-11)
## Added
- `GetHubGenes` function to extract the top hub genes from the module assignment table.

## Changes
- `ConstructMetacells` stores run statistics as a table, and has a new option to exclude metacells that overlap with each other.

# hdWGCNA 0.1.1.9002 (2022-5-24)
## Added
- `ModuleEigengenes` checks to make sure the data has been scaled.

## Changes
- None

# hdWGCNA 0.1.1.9001 (2022-05-09)
## Added
- Wrote docstring for `PlotKMEs` so it would actually be included in the package.

## Changes
- None

# hdWGCNA 0.1.1.9000 (2022-05-05)
## Added
- `PlotKMEs` function to visualize the genes in a module ranked by kME.

## Changes
- Changed the name of the package from scWGCNA to hdWGCNA, since we plan to accommodate data types beyond single cell alone.
- Updated tutorial to recommend computing kMEs in a specific cell population.

# scWGCNA 0.0.0.9000 (2021-07-15)

- The original (and now unsupported) version of scWGCNA included released in [Nature Genetics paper](https://doi.org/10.1038/s41588-021-00894-z).
