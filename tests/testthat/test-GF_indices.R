test_that("indices match hand-computed values for unit A-1", {
  idx <- GF_indices(make_small(), method = "none")
  u <- idx$by_unit[idx$by_unit$unit_id == "A-1", ]
  expect_equal(u$grp, 60)
  expect_equal(u$gsi, 1 + 3 / 2 + 2 / 3)
  expect_equal(u$timson, (10 + 40 + 60 + 60) / 4)
  expect_equal(u$mgt, 13 / 6)
  expect_equal(u$mgr, 6 / 13)
  expect_equal(u$var_time, 2.8333333333 / 5, tolerance = 1e-8)
  expect_equal(u$sd_time, sqrt(2.8333333333 / 5), tolerance = 1e-8)
  expect_equal(u$cv_time, 100 * sqrt(2.8333333333 / 5) / (13 / 6),
               tolerance = 1e-8)
  expect_equal(u$cvg, 600 / 13)
  expect_equal(u$t10, 0.6)
  expect_equal(u$t50, 1 + 2 / 3)
  expect_equal(u$t90, 2.7)
  expect_equal(u$uniformity, 2.1)
  expect_equal(u$t50_of_denominator, 2.5)
  expect_equal(u$synchrony, 4 / 15)
  f <- c(1, 3, 2) / 6
  expect_equal(u$uncertainty, -sum(f * log2(f)))
})

test_that("unit with no germination: NA with reason, never disguised zero", {
  idx <- GF_indices(make_small(), method = "none")
  u <- idx$by_unit[idx$by_unit$unit_id == "A-2", ]
  expect_equal(u$grp, 0)
  expect_equal(u$gsi, 0)
  for (nm in c("mgt", "mgr", "var_time", "cvg", "t50", "synchrony",
               "uncertainty", "t50_of_denominator"))
    expect_true(is.na(u[[nm]]), info = nm)
  und <- idx$undefined[idx$undefined$unit_id == "A-2", ]
  expect_true(all(c("mgt", "t50", "synchrony", "uncertainty") %in% und$index))
  expect_true(all(grepl("no germination", und$reason)))
  ## summary reports how many units contributed
  s <- idx$summary[idx$summary$cell == "A" & idx$summary$index == "mgt", ]
  expect_equal(s$n_units, 3L)
  expect_equal(s$n_defined, 2L)
})

test_that("T50 basis matters and denominator basis can be undefined", {
  ## final germinability 40% (< 50%): denominator-basis T50 undefined
  df <- do.call(rbind, lapply(1:4, function(u)
    data.frame(unit_id = paste0("u", u), treatment = "A", time = 1:4,
               count = c(1, 2, 1, 0), n_seeds = 10)))
  gf <- GF_data(df, design = ~ treatment)
  idx <- GF_indices(gf, method = "none")
  expect_true(all(is.na(idx$by_unit$t50_of_denominator)))
  expect_true(all(!is.na(idx$by_unit$t50)))  # final-germinated basis
  idx2 <- GF_indices(gf, method = "none", quantile_basis = "denominator")
  expect_true(all(is.na(idx2$by_unit$t50)))
  expect_true(any(grepl("below 50%", idx2$undefined$reason)))
})

test_that("bootstrap is reproducible with seed and records bookkeeping", {
  gf <- make_small()
  a <- suppressWarnings(GF_indices(gf, method = "bootstrap", B = 199, seed = 42))
  b <- suppressWarnings(GF_indices(gf, method = "bootstrap", B = 199, seed = 42))
  expect_identical(a$summary$ci_lower, b$summary$ci_lower)
  expect_identical(a$summary$ci_upper, b$summary$ci_upper)
  expect_true(all(a$summary$B == 199L))
  expect_true(all(a$summary$B.used + a$summary$B.failed == 199L))
  expect_true(all(a$summary$seed == 42L))
})

test_that("bootstrap resamples units, not seeds", {
  ## Two units at the extremes (0% and 100%): a unit bootstrap of the
  ## mean can only give 0, 50 or 100, so the percentile interval spans
  ## the full range. A (wrong) seed-level bootstrap would give a narrow
  ## interval around 50 and fail this test.
  df <- rbind(
    data.frame(unit_id = "u1", treatment = "A", time = 1:2,
               count = c(0, 0), n_seeds = 100),
    data.frame(unit_id = "u2", treatment = "A", time = 1:2,
               count = c(50, 50), n_seeds = 100))
  gf <- GF_data(df, design = ~ treatment)
  idx <- suppressWarnings(GF_indices(gf, method = "bootstrap", B = 999, seed = 1))
  s <- idx$summary[idx$summary$index == "grp", ]
  expect_equal(s$mean, 50)
  expect_equal(s$ci_lower, 0)
  expect_equal(s$ci_upper, 100)
})

test_that("small cells warn for bootstrap; t interval is symmetric", {
  expect_warning(GF_indices(make_small(), method = "bootstrap", B = 99, seed = 1),
                 "fewer than 5 experimental units")
  df <- do.call(rbind, lapply(c(4, 5, 6, 6, 7, 8), function(g)
    data.frame(unit_id = paste0("u", g, "-", sample.int(1e6, 1)),
               treatment = "A", time = 1:2, count = c(g, 0), n_seeds = 10)))
  df$unit_id <- rep(paste0("u", 1:6), each = 2)
  gf <- GF_data(df, design = ~ treatment)
  idx <- GF_indices(gf, method = "t")
  s <- idx$summary[idx$summary$index == "grp", ]
  expect_equal(s$mean, 60)
  expect_lt(s$ci_lower, 60)
  expect_gt(s$ci_upper, 60)
  expect_equal(s$mean - s$ci_lower, s$ci_upper - s$mean)
  idxb <- GF_indices(gf, method = "bootstrap", B = 999, seed = 5)
  sb <- idxb$summary[idxb$summary$index == "grp", ]
  expect_lte(sb$ci_lower, 60)
  expect_gte(sb$ci_upper, 60)
})
