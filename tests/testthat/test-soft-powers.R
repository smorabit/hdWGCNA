test_that('TestSoftPowers stores a power table with the requested powers', {
  so <- sim_wgcna('datexpr')
  so <- suppressWarnings(TestSoftPowers(so, powers = c(4, 6, 8), corFnc = 'cor'))
  pt <- GetPowerTable(so)
  expect_equal(pt$Power, c(4, 6, 8))
  expect_true(all(c('SFT.R.sq', 'mean.k.') %in% colnames(pt)))
})

test_that('PlotSoftPowers returns one ggplot per statistic', {
  plots <- PlotSoftPowers(sim_wgcna('powers'))
  expect_type(plots, 'list')
  expect_true(all(vapply(plots, inherits, logical(1), what = 'ggplot')))
})

test_that('pick_soft_power falls back to the best fit when none reaches 0.8', {
  pt <- data.frame(Power = 1:4, SFT.R.sq = c(0.2, 0.85, 0.9, 0.7))
  expect_equal(pick_soft_power(pt), 2)
  pt$SFT.R.sq <- c(0.2, 0.5, 0.6, 0.4)
  expect_message(expect_equal(pick_soft_power(pt), 3), 'best fit')
})

test_that('pick_soft_power respects min_power and can warn', {
  pt <- data.frame(Power = 1:6, SFT.R.sq = c(0.9, 0.5, 0.6, 0.85, 0.9, 0.7))
  expect_equal(pick_soft_power(pt, min_power = 3), 4)
  pt$SFT.R.sq <- c(0.9, 0.5, 0.6, 0.4, 0.7, 0.65)
  # best fit among powers above min_power, not power 1
  expect_warning(expect_equal(pick_soft_power(pt, min_power = 3, warn = TRUE), 5), 'best fit: 5')
  # no power above min_power: all powers are candidates (power 1 reaches 0.8)
  expect_no_message(expect_equal(pick_soft_power(pt, min_power = 10), 1))
  pt$SFT.R.sq[1] <- 0.3
  expect_message(expect_equal(pick_soft_power(pt, min_power = 10), 5), 'best fit')
})
