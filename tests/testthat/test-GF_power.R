## Phase 5: GF_power() -- known-truth simulation, decision rules,
## failure accounting, reproducibility, guards.

test_that("unit_t power increases with units and is reproducible", {
  pw <- GF_power(d = 0.7, e = 5, b = 3, delta_d = 0.15,
                 units_per_cell = c(4, 12), seeds_per_unit = 25,
                 duration = 14, sd_logit_d = 0.5,
                 method = "unit_t", NREP = 200, seed = 42)
  expect_s3_class(pw, "germinaFlow_power")
  expect_equal(nrow(pw$table), 2L)
  expect_gt(pw$table$power[2], pw$table$power[1])
  expect_true(all(pw$table$mc_lower <= pw$table$power &
                  pw$table$power <= pw$table$mc_upper))
  expect_equal(pw$table$n_success + pw$table$n_failed,
               rep(200L, 2))
  pw2 <- GF_power(d = 0.7, e = 5, b = 3, delta_d = 0.15,
                  units_per_cell = c(4, 12), seeds_per_unit = 25,
                  duration = 14, sd_logit_d = 0.5,
                  method = "unit_t", NREP = 200, seed = 42)
  expect_identical(pw$table$power, pw2$table$power)
  expect_identical(pw$table$n_reject, pw2$table$n_reject)
})

test_that("sandwich decision rule: null near alpha, effect higher", {
  skip_if_not_installed("drcte")
  pw_null <- suppressWarnings(GF_power(
    d = 0.7, e = 5, b = 3, delta_d = 0, estimand = "d",
    units_per_cell = 8, seeds_per_unit = 50, duration = 14,
    sd_logit_d = 0.5, method = "sandwich", NREP = 40, seed = 11))
  expect_lt(pw_null$table$power, 0.25)
  expect_equal(pw_null$table$mean_estimate, 0, tolerance = 0.1)
  pw_eff <- GF_power(d = 0.55, e = 5, b = 3, delta_d = 0.3,
                     units_per_cell = 8, seeds_per_unit = 50,
                     duration = 14, sd_logit_d = 0.5,
                     method = "sandwich", NREP = 40, seed = 11)
  expect_gt(pw_eff$table$power, pw_null$table$power)
  expect_equal(pw_eff$table$mean_estimate, 0.3, tolerance = 0.1)
  expect_equal(pw_eff$cost$total_fits_implied, 40L)
})

test_that("failures are counted and headline power uses NREP", {
  skip_if_not_installed("drcte")
  ## very short assay, low d: some fits fail or are degenerate
  pw <- suppressWarnings(GF_power(
    d = 0.1, e = 20, b = 2, delta_d = 0.05, estimand = "d",
    units_per_cell = 3, seeds_per_unit = 10, duration = 3,
    sd_logit_d = 0.5, method = "sandwich", NREP = 30, seed = 5))
  expect_equal(pw$table$n_success + pw$table$n_failed, 30L)
  expect_equal(pw$table$power, pw$table$n_reject / 30)
  if (pw$table$n_success > 0)
    expect_equal(pw$table$power_conditional,
                 pw$table$n_reject / pw$table$n_success)
  expect_true(grepl("non-rejections", pw$decision$failure_rule))
})

test_that("precision criterion and recommendation", {
  skip_if_not_installed("drcte")
  pw <- GF_power(d = 0.8, e = 4, b = 3.5, delta_d = 0.05,
                 units_per_cell = c(4, 16), seeds_per_unit = 50,
                 duration = 14, sd_logit_d = 0.3,
                 criterion = "precision", target_halfwidth = 0.1,
                 target_power = 0.5,
                 method = "sandwich", NREP = 30, seed = 7)
  expect_true(all(pw$table$power >= 0 & pw$table$power <= 1))
  expect_true(is.finite(pw$table$mean_halfwidth[1]))
  if (!is.na(pw$recommendation$units_per_cell))
    expect_true(pw$recommendation$power >= 0.5)
})

test_that("truth from a GF_tte fit, with heterogeneity estimated", {
  skip_if_not_installed("drcte")
  gf <- make_diag()
  fit <- suppressWarnings(GF_tte(gf, B = 0))
  pw <- suppressWarnings(GF_power(
    fit = fit, use_fitted_difference = TRUE,
    units_per_cell = 6, seeds_per_unit = 50, duration = 12,
    method = "unit_t", NREP = 50, seed = 2))
  expect_true(grepl("GF_tte", pw$truth$source))
  expect_true(is.finite(pw$truth$sd_logit_d))
  expect_equal(pw$truth$d_comp - pw$truth$d_ref, pw$truth$delta_d,
               tolerance = 1e-10)
})

test_that("guards: effects, estimands, grid", {
  expect_error(GF_power(d = 0.9, e = 5, b = 3, delta_d = 0.2,
                        method = "unit_t", NREP = 10),
               "outside \\(0, 1\\)")
  expect_error(GF_power(d = 0.7, e = 5, b = 3, method = "unit_t",
                        NREP = 10),
               "Declare an effect")
  expect_error(GF_power(d = 0.7, e = 5, b = 3, delta_d = 0.1,
                        estimand = "P(t)", method = "unit_t",
                        NREP = 10),
               "t_eval")
  expect_error(GF_power(d = 0.7, e = 5, b = 3, delta_d = 0.1,
                        units_per_cell = 1, method = "unit_t",
                        NREP = 10),
               "units_per_cell")
  expect_error(GF_power(delta_d = 0.1, method = "unit_t",
                        NREP = 10),
               "Declare the reference truth")
})

test_that("bootstrap decision rule runs and records cost", {
  skip_if_not_installed("drcte")
  pw <- GF_power(d = 0.6, e = 5, b = 3, delta_d = 0.25,
                 units_per_cell = 6, seeds_per_unit = 50,
                 duration = 14, sd_logit_d = 0.4,
                 method = "bootstrap", NREP = 10, B = 29, seed = 3)
  expect_equal(pw$cost$fits_per_replicate, 30L)
  expect_equal(pw$table$n_success + pw$table$n_failed, 10L)
  expect_true(pw$table$power >= 0 && pw$table$power <= 1)
})
