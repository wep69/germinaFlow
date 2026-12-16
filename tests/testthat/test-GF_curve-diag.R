test_that("GF_curve is descriptive, warns, and recovers roughly", {
  gf <- make_diag()
  expect_warning(fit <- GF_curve(gf), "descriptive only")
  expect_true(grepl("ignores interval censoring", fit$caveat))
  expect_equal(fit$estimands$d, c(0.60, 0.90), tolerance = 0.08)
  expect_equal(fit$estimands$e, c(4, 7), tolerance = 1.0)
  expect_true(all(fit$estimands$converged))
})

test_that("GF_curve cell with no germination is NA with reason", {
  df <- do.call(rbind, lapply(c("A", "B"), function(tr)
    do.call(rbind, lapply(1:3, function(u)
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:6,
                 count = if (tr == "A") c(0, 2, 3, 2, 1, 0) else rep(0, 6),
                 n_seeds = 10)))))
  fit <- suppressWarnings(GF_curve(GF_data(df, design = ~ treatment)))
  row_b <- fit$estimands[fit$estimands$cell == "B", ]
  expect_true(is.na(row_b$d))
  expect_true(grepl("no germination", row_b$reason))
})

test_that("GF_curve bootstrap intervals are reproducible", {
  gf <- make_diag()
  f1 <- suppressWarnings(GF_curve(gf, B = 49, seed = 2))
  f2 <- suppressWarnings(GF_curve(gf, B = 49, seed = 2))
  expect_equal(f1$estimands$d_lower, f2$estimands$d_lower)
  expect_true(all(f1$estimands$d_lower <= f1$estimands$d_upper))
})

test_that("GF_tte_diag Turnbull matches final fraction; AFT has no cure", {
  gf <- make_diag()
  dg <- GF_tte_diag(gf)
  expect_equal(dg$summary$turnbull_F_end, dg$summary$final_frac,
               tolerance = 0.02)
  expect_equal(dg$summary$turnbull_F_end, c(0.60, 0.90), tolerance = 0.08)
  ## AFT without cure inflates the median of the d=0.60 treatment
  ## beyond the model median of the germinable fraction (4 d)
  expect_true(dg$summary$aft_median[1] > 5.5)
  expect_true(grepl("no never-germinating fraction", dg$caveat))
  expect_true(all(dg$turnbull$F_turnbull >= 0 &
                    dg$turnbull$F_turnbull <= 1))
})
