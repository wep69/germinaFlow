# Fase G: Bayesian opt-in (grid Beta-binomial partial pooling).
# GF_bayes() exported since 0.7.0 (approved 2026-12-28).

gf_faseG_data <- function() {
  set.seed(7)
  df <- do.call(rbind, lapply(c(A = 0.6, B = 0.9), function(d)
    do.call(rbind, lapply(1:6, function(u) {
      g <- rbinom(1, 50, d)
      tt <- ceiling(rlnorm(g, log(4), 0.35))
      data.frame(unit = u, time = 1:10,
                 count = tabulate(tt[tt <= 10], nbins = 10),
                 n_seeds = 50)
    }))))
  df$treatment <- rep(c("A", "B"), each = 60)
  df$unit_id <- paste(df$treatment, df$unit, sep = "-")
  GF_data(df[, c("unit_id", "treatment", "time", "count", "n_seeds")],
          design = ~ treatment)
}

test_that("partial pooling shrinks toward cell mean, priors declared", {
  f <- germinaFlow:::.gf_bayes_pool(gf_faseG_data())
  expect_s3_class(f, "germinaFlow_bayes_pool")
  expect_identical(f$prior, "physiological")
  expect_true(all(f$cells$ci_lo < f$cells$mu_mean &
                  f$cells$mu_mean < f$cells$ci_hi))
  # pooled closer to cell mean than raw, on average
  m <- merge(f$units, f$cells[, c("cell", "mu_mean")], by = "cell")
  expect_lt(mean(abs(m$pooled - m$mu_mean)),
            mean(abs(m$raw - m$mu_mean)))
  expect_true(grepl("never replaces the frequentist", f$note))
})

test_that("prior sensitivity is reported for three declared priors", {
  s <- germinaFlow:::.gf_bayes_sensitivity(gf_faseG_data())
  expect_identical(sort(unique(s$prior)),
                   c("flat", "physiological", "weak"))
  expect_true(all(is.finite(s$mu_mean)))
})

test_that("calibration: planted truth recovered, pooling beats raw MSE", {
  set.seed(42)
  pr <- germinaFlow:::.gf_bayes_priors("physiological")
  cov <- 0; mse_raw <- mse_pool <- 0; R <- 60
  for (r in seq_len(R)) {
    p <- rbeta(6, 0.7 * 15, 0.3 * 15); y <- rbinom(6, 50, p)
    f <- germinaFlow:::.gf_bayes_cell(y, rep(50, 6), pr)
    cov <- cov + (f$ci[1] <= 0.7 && 0.7 <= f$ci[2])
    mse_raw <- mse_raw + mean((y / 50 - p)^2)
    mse_pool <- mse_pool + mean((f$pooled - p)^2)
  }
  expect_gt(cov / R, 0.85)
  expect_lt(mse_pool, mse_raw)
})

test_that("brms route errors clearly when engines absent", {
  skip_if(requireNamespace("brms", quietly = TRUE) &&
          requireNamespace("posterior", quietly = TRUE) &&
          requireNamespace("loo", quietly = TRUE))
  expect_error(germinaFlow:::.gf_bayes_brms(), "not installed")
  expect_error(GF_bayes(gf_faseG_data(), engine = "brms"),
               "not installed")
})

test_that("GF_bayes() public wrapper: sensitivity, engine, print", {
  expect_true("GF_bayes" %in% getNamespaceExports("germinaFlow"))
  expect_identical(names(formals(GF_bayes)),
                   c("x", "prior", "conf.level", "sensitivity", "engine"))
  f <- GF_bayes(gf_faseG_data())
  expect_s3_class(f, "germinaFlow_bayes_pool")
  expect_identical(f$engine, "grid")
  expect_identical(sort(unique(f$sensitivity$prior)),
                   c("flat", "physiological", "weak"))
  expect_true(all(is.finite(f$sensitivity$mu_mean)))
  expect_true(grepl("GF_bayes", f$note, fixed = TRUE))
  f2 <- GF_bayes(gf_faseG_data(), prior = "weak", conf.level = 0.90,
                 sensitivity = FALSE)
  expect_null(f2$sensitivity)
  expect_identical(f2$prior, "weak")
  expect_equal(f2$conf.level, 0.90)
  expect_output(print(f), "Beta-binomial partial pooling")
  expect_error(GF_bayes(gf_faseG_data(), conf.level = 1.5),
               "conf.level")
  expect_error(GF_bayes(list()), "germinaFlow_data")
})
