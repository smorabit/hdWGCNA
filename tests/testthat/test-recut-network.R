blockwise_network <- function(so, ...) {
  withr::local_options(hdWGCNA.blockwise = TRUE)
  suppressWarnings(ConstructNetwork(so, tom_outdir = withr::local_tempdir(.local_envir = parent.frame(2)), verbose = 0, ...))
}

test_that('the single-dataset path gives the modules of blockwiseConsensusModules', {
  skip_on_cran()
  so <- sim_wgcna('powers')
  for (args in list(
    list(minModuleSize = 20),
    list(minModuleSize = 15, deepSplit = 2, mergeCutHeight = 0.3),
    list(minModuleSize = 20, networkType = 'unsigned', TOMType = 'unsigned', soft_power = 6),
    list(minModuleSize = 20, corType = 'bicor', pamStage = TRUE)
  )) {
    ref <- do.call(blockwise_network, c(list(so), args))
    new <- suppressWarnings(do.call(ConstructNetwork, c(list(so, tom_outdir = withr::local_tempdir(), verbose = 0), args)))
    a <- GetNetworkData(ref)
    b <- GetNetworkData(new)
    expect_identical(unname(b$colors), unname(a$colors))
    expect_identical(unname(b$unmergedColors), unname(a$unmergedColors))
    expect_identical(b$dendrograms[[1]]$merge, a$dendrograms[[1]]$merge)
    expect_equal(b$dendrograms[[1]]$height, a$dendrograms[[1]]$height)
    expect_equal(GetTOM(new), GetTOM(ref))
    expect_equal(GetModules(new), GetModules(ref))
  }
})

test_that('arguments only blockwiseConsensusModules supports use the blockwise path', {
  so <- sim_wgcna('powers')
  local_mocked_bindings(construct_network_single = function(...) stop('single-dataset path used'))
  expect_error(ConstructNetwork(so, tom_outdir = withr::local_tempdir(), minModuleSize = 20, verbose = 0), 'single-dataset path used')
  res <- suppressWarnings(ConstructNetwork(
    so, tom_outdir = withr::local_tempdir(), minModuleSize = 20, verbose = 0, networkCalibration = 'single quantile'
  ))
  expect_true(length(GetModules(res)$module) > 0)
})

test_that('RecutNetwork gives the modules ConstructNetwork gives with the same settings', {
  skip_on_cran()
  so <- sim_wgcna('powers')
  base <- ConstructNetwork(so, tom_outdir = withr::local_tempdir(), minModuleSize = 20, verbose = 0)
  for (args in list(
    list(deepSplit = 2, minModuleSize = 30),
    list(mergeCutHeight = 0.4),
    list(minModuleSize = 10, deepSplit = 1, detectCutHeight = 0.99),
    list(pamStage = TRUE, minKMEtoStay = 0.3)
  )) {
    recut <- suppressMessages(do.call(RecutNetwork, c(list(base), args)))
    full_args <- utils::modifyList(list(minModuleSize = 20), args)
    direct <- do.call(ConstructNetwork, c(list(so, tom_outdir = withr::local_tempdir(), verbose = 0), full_args))
    expect_identical(GetModules(recut)$module, GetModules(direct)$module)
    expect_identical(unname(GetNetworkData(recut)$unmergedColors), unname(GetNetworkData(direct)$unmergedColors))
    expect_equal(GetWGCNAParams(recut)[names(args)[names(args) %in% names(GetWGCNAParams(recut))]],
                 args[names(args) %in% names(GetWGCNAParams(recut))])
  }
})

test_that('RecutNetwork removes stale results or writes to a new experiment', {
  skip_on_cran()
  so <- sim_wgcna('kmes')
  expect_message(
    recut <- RecutNetwork(so, deepSplit = 1, minModuleSize = 40),
    'run ModuleEigengenes'
  )
  expect_null(recut@misc$sim$MEs)
  expect_false(any(grepl('^kME_', colnames(GetModules(recut)))))
  expect_message(recut <- ModuleEigengenes(recut, verbose = FALSE), NA)
  expect_setequal(colnames(GetMEs(recut, FALSE)), levels(GetModules(recut)$module))

  both <- suppressMessages(RecutNetwork(so, deepSplit = 1, minModuleSize = 40, wgcna_name_new = 'sim_coarse'))
  expect_equal(both@misc$active_wgcna, 'sim_coarse')
  expect_equal(GetModules(both, 'sim'), GetModules(so, 'sim'))
  expect_equal(GetMEs(both, FALSE, 'sim'), GetMEs(so, FALSE, 'sim'))
  expect_identical(GetModules(both, 'sim_coarse')$module, GetModules(recut)$module)
  expect_equal(GetDatExpr(both, 'sim_coarse'), GetDatExpr(so, 'sim'))

  expect_error(RecutNetwork(so, nope = 1), 'Unsupported arguments: nope')
  expect_error(RecutNetwork(sim_wgcna('powers')), 'Run ConstructNetwork first')
})
