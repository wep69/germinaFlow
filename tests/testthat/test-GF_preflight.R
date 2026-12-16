test_that("preflight flags plateau, none-ever and replication", {
  pf <- GF_preflight(make_small())
  ## A-1 trailing zeros = 1 (<2), A-2 = 4, A-3 = 0, B units = 1: no plateau
  expect_false(pf$summary$assay_plateau)
  expect_true("no_final_plateau" %in% pf$flags$flag)
  expect_true("no_germination_ever" %in% pf$flags$flag)
  expect_true("few_units_bootstrap" %in% pf$flags$flag)
  expect_true("few_units_sandwich" %in% pf$flags$flag)
  expect_equal(pf$summary$n_none_ever, 1L)
  expect_equal(pf$recommendation$model, "time_to_event")
  u <- pf$by_unit[pf$by_unit$unit_id == "A-1", ]
  expect_equal(u$final_frac, 0.6)
  expect_equal(u$censored_frac, 0.4)
})

test_that("complete at first inspection and single-unit cell are flagged", {
  df <- do.call(rbind, list(
    data.frame(unit_id = "u1", treatment = "A", time = 1:3,
               count = c(10, 0, 0), n_seeds = 10),
    data.frame(unit_id = "u2", treatment = "B", time = 1:3,
               count = c(1, 2, 0), n_seeds = 10),
    data.frame(unit_id = "u3", treatment = "B", time = 1:3,
               count = c(0, 3, 0), n_seeds = 10)))
  pf <- GF_preflight(GF_data(df, design = ~ treatment))
  expect_true("complete_at_first_inspection" %in% pf$flags$flag)
  expect_true("cell_below_2_units" %in% pf$flags$flag)
  expect_equal(pf$summary$n_complete_at_first, 1L)
  expect_equal(pf$by_cell$n_units[pf$by_cell$cell == "A"], 1L)
})

test_that("plateau present and low censoring recommends indices", {
  df <- do.call(rbind, lapply(1:6, function(u)
    data.frame(unit_id = paste0("u", u), treatment = rep(c("A", "B"), each = 3)[u],
               time = 1:5, count = c(2, 5, 2, 0, 0), n_seeds = 10)))
  pf <- GF_preflight(GF_data(df, design = ~ treatment))
  expect_true(pf$summary$assay_plateau)
  expect_equal(pf$recommendation$model, "indices")
})

test_that("still germinating at the end means no plateau", {
  df <- do.call(rbind, lapply(1:4, function(u)
    data.frame(unit_id = paste0("u", u), treatment = "A", time = 1:4,
               count = c(0, 1, 2, 3), n_seeds = 20)))
  pf <- GF_preflight(GF_data(df, design = ~ treatment))
  expect_false(pf$summary$assay_plateau)
  expect_gt(pf$summary$events_at_last_inspection, 0)
  expect_equal(pf$recommendation$model, "time_to_event")
})

test_that("varying psi covariate recommends hydrothermal time", {
  df <- do.call(rbind, lapply(1:6, function(u)
    data.frame(unit_id = paste0("u", u), treatment = "A",
               psi = c(0, -0.2, -0.4)[(u - 1) %% 3 + 1],
               time = 1:4, count = c(1, 2, 1, 0), n_seeds = 10)))
  pf <- GF_preflight(GF_data(df, design = ~ treatment))
  expect_equal(pf$recommendation$model, "hydrothermal_time")
})
