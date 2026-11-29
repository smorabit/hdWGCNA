test_that('ModuleConnectivity warns that corFnc is ignored with sparse = TRUE', {
  so <- sim_wgcna('mes')
  expect_warning(
    ModuleConnectivity(so, group.by = 'cell_type', group_name = 'A', corFnc = 'cor'),
    'ignored with sparse = TRUE'
  )
  # no warning with the defaults
  expect_no_warning(ModuleConnectivity(so, group.by = 'cell_type', group_name = 'A'))
  # sparse = FALSE uses corFnc
  dense <- ModuleConnectivity(
    so, group.by = 'cell_type', group_name = 'A', sparse = FALSE, corFnc = 'cor', corOptions = "use='p'"
  )
  sparse <- ModuleConnectivity(so, group.by = 'cell_type', group_name = 'A')
  kme <- grep('^kME_', colnames(GetModules(sparse)), value = TRUE)
  expect_equal(GetModules(dense)[, kme], GetModules(sparse)[, kme], tolerance = 1e-6)
})
