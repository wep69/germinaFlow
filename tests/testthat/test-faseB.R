## Fase B (0.6.0.9002): few-blocks warning, B.failed columns,
## quartiles, multi-start retry, identifiability propagation,
## GF_tte(ci_method=). API additive; percentile default unchanged.

make_blocked <- function(n_blocks = 5L, seed = 7) {
  set.seed(seed)
  agro <- do.call(rbind, lapply(seq_len(n_blocks), function(b)
    do.call(rbind, lapply(c("lotA", "lotB"), function(lot) {
      d <- if (lot == "lotA") 0.92 else 0.78
      g <- rbinom(1, 50, d)
      tt <- ceiling(rlnorm(g, log(4), 0.35))
      data.frame(unit_id = paste(b, lot, sep = "-"), block = b,
                 lot = lot, time = 1:10,
                 count = tabulate(tt[tt <= 10], nbins = 10),
                 n_seeds = 50)
    }))))
  GF_data(agro, design = ~ block + lot)
}

test_that("few-blocks warning: GF_bootstrap blocks and auto, recorded", {
  idx <- suppressWarnings(
    GF_indices(make_blocked(5L), B = 99, seed = 1))
  expect_warning(
    boot <- GF_bootstrap(idx, context = "auto", B = 49, seed = 1,
                         estimands = "grp"),
    "< 8")
  expect_true(any(grepl("< 8", boot$warnings)))
  expect_warning(
    GF_bootstrap(idx, context = "blocks", B = 49, seed = 1,
                 estimands = "grp"),
    "< 8")
  idx8 <- suppressWarnings(
    GF_indices(make_blocked(8L), B = 99, seed = 1))
  expect_no_warning(
    GF_bootstrap(idx8, context = "auto", B = 49, seed = 1,
                 estimands = "grp"))
})

test_that("few-blocks warning: GF_tte auto and GF_compare paths", {
  skip_if_not_installed("drcte")
  gf <- make_blocked(5L)
  w <- character()
  fit <- withCallingHandlers(GF_tte(gf, B = 29, seed = 1),
    warning = function(c) { w <<- c(w, conditionMessage(c))
                            invokeRestart("muffleWarning") })
  expect_true(any(grepl("< 8", w)))
  expect_true(any(grepl("< 8", fit$warnings)))
  ## stored bootstrap distribution: compare warns and records it
  cmp <- suppressWarnings(GF_compare(fit, estimands = "P(10)"))
  expect_true(any(grepl("< 8", cmp$warnings)))
  ## fresh bootstrap drawn by GF_compare: recorded exactly once
  idx <- suppressWarnings(GF_indices(gf, B = 99, seed = 1))
  cmp2 <- suppressWarnings(
    GF_compare(idx, estimands = "grp", B = 49, seed = 1))
  expect_equal(sum(grepl("< 8", cmp2$warnings)), 1L)
})

test_that("quartiles t25/t75: hand values, basis, definitions", {
  idx <- GF_indices(make_small(), method = "none")
  u <- idx$by_unit[idx$by_unit$unit_id == "A-1", ]
  ## cum counts 1,4,6,6 of G=6: t25 target 1.5, t75 target 4.5
  expect_equal(u$t25, 1 + 0.5 / 3)
  expect_equal(u$t75, 2.25)
  expect_true(all(c("t25", "t75") %in% idx$definitions$index))
  expect_true(all(c("t25", "t75") %in% idx$summary$index))
  ## denominator basis: 40% final -> t75 undefined with reason
  df <- do.call(rbind, lapply(1:4, function(u)
    data.frame(unit_id = paste0("u", u), treatment = "A", time = 1:4,
               count = c(1, 2, 1, 0), n_seeds = 10)))
  idx2 <- GF_indices(GF_data(df, design = ~ treatment),
                     method = "none", quantile_basis = "denominator")
  expect_true(all(is.na(idx2$by_unit$t75)))
  expect_true(all(!is.na(idx2$by_unit$t25)))
  expect_true(any(grepl("below 75%", idx2$undefined$reason)))
})

test_that("quartiles T25/T75 in GF_tte; P(t) column not shifted", {
  skip_if_not_installed("drcte")
  fit <- suppressWarnings(GF_tte(make_diag(), B = 29, seed = 1))
  est <- fit$estimands
  expect_true(all(c("T25", "T75") %in% est$estimand))
  for (cell in c("A", "B")) {
    z <- est[est$cell == cell, ]
    get <- function(nm) z$estimate[z$estimand == nm]
    expect_true(get("T10") < get("T25") && get("T25") < get("T50") &&
                get("T50") < get("T75") && get("T75") < get("T90"))
    ## log-logistic quartile of the germinable fraction
    expect_equal(get("T25"), get("e") * (0.25 / 0.75)^(1 / get("b")),
                 tolerance = 1e-8)
    expect_equal(get("T75"), get("e") * (0.75 / 0.25)^(1 / get("b")),
                 tolerance = 1e-8)
    ## P(12) = d * G(12), G from (b, e): the P(t) offset survived
    ## the insertion of T25/T75 before it
    g12 <- plogis(get("b") * (log(12) - log(get("e"))))
    expect_equal(get("P(12)"), get("d") * g12, tolerance = 1e-8)
    expect_equal(z$model_G_at_end[1], g12, tolerance = 1e-8)
  }
})

test_that("B.failed column in GF_table tte/compare, even when zero", {
  skip_if_not_installed("drcte")
  fit <- suppressWarnings(GF_tte(make_diag(), B = 29, seed = 1))
  tab <- GF_table(fit)
  expect_true(all(c("B.used", "B.failed") %in% names(tab)))
  expect_true(all(tab$B.failed == 0L))
  expect_true(all(c("model_G_at_end", "model_remaining",
                    "extrapolated") %in% names(tab)))
  cmp <- suppressWarnings(
    GF_compare(fit, estimands = c("d", "T25", "T75")))
  expect_true("B.failed" %in% names(cmp$contrasts))
  expect_true("B.failed" %in% names(cmp$estimands))
  for (what in c("contrasts", "estimands")) {
    t2 <- GF_table(cmp, what = what)
    expect_true("B.failed" %in% names(t2), info = what)
    expect_true(all(t2$B.failed == 0L), info = what)
  }
})

test_that("multi-start retry: failure and non-finite trigger, counted", {
  skip_if_not_installed("drcte")
  fit <- suppressWarnings(GF_tte(make_diag(), B = 0))
  refit <- germinaFlow:::.gf_tte_refit
  formulas <- fit$param_formulas
  ## first start unusable (NA): engine-default retry rescues it
  out <- refit(fit$adapter_data, formulas, fit$dist, pure_cell = TRUE,
               cells = c("A", "B"), start = rep(NA_real_,
                                                 length(fit$coef)))
  expect_true(out$ok)
  expect_equal(out$retries, 1L)
  expect_true(all(is.finite(out$coef)))
  ## validator rejects everything (non-finite estimand analogue):
  ## default + 4 perturbed starts are all tried and counted
  out2 <- refit(fit$adapter_data, formulas, fit$dist,
                pure_cell = TRUE, cells = c("A", "B"),
                start = fit$coef, validate = function(cf) NULL)
  expect_false(out2$ok)
  expect_equal(out2$retries, 5L)
  ## perturbed starts are deterministic scalings of the start
  ps <- germinaFlow:::.gf_tte_perturbed_starts(c(2, 0.5, 4))
  expect_equal(length(ps), 4L)
  expect_equal(ps[[1]], c(2, 0.5, 4) * 0.75)
  ## retry bookkeeping fields exist on the fit/bootstrap objects
  fitb <- suppressWarnings(GF_tte(make_diag(), B = 29, seed = 1))
  expect_true(fitb$boot$retry_count >= 0L)
  expect_true(fitb$boot$retry_resamples >= 0L)
  boot <- suppressWarnings(
    GF_bootstrap(fitb, B = 29, seed = 2, estimands = "d"))
  expect_true(boot$retry_count >= 0L)
})

test_that("identifiability per custom profile, propagated everywhere", {
  skip_if_not_installed("drcte")
  set.seed(11)
  df <- do.call(rbind, lapply(c(0, 1, 2, 4), function(dose)
    do.call(rbind, lapply(1:6, function(u) {
      g <- rbinom(1, 50, 0.85)
      tt <- ceiling(rlnorm(g, log(7 - dose), 0.4))
      data.frame(unit_id = paste(dose, u, sep = "-"), dose = dose,
                 treatment = factor(dose), time = 1:6,
                 count = tabulate(tt[tt <= 6], nbins = 6),
                 n_seeds = 50)
    }))))
  gf <- GF_data(df, design = ~ treatment)
  fit <- suppressWarnings(GF_tte(
    gf, B = 29, seed = 1, param_formulas = list(b = ~1, d = ~1,
                                               e = ~dose),
    profiles = data.frame(dose = c(0, 2, 4))))
  ip <- fit$identifiability_profiles
  expect_equal(nrow(ip), 3L)
  expect_true(all(is.finite(ip$model_G_at_end)))
  expect_false(any(is.na(ip$d_identified)))
  expect_equal(ip$d_identified, ip$model_G_at_end >= 0.90)
  ## short assay at dose 0: T50 and T90 extrapolated
  est <- fit$estimands
  expect_true(est$extrapolated[est$profile == 1 &
                                 est$estimand == "T90"])
  expect_true(est$extrapolated[est$profile == 1 &
                                 est$estimand == "T50"])
  expect_false(est$identified[est$profile == 1 &
                                est$estimand == "d"])
  tab <- GF_table(fit)
  expect_true(any(grepl("not identified", tab$flag)))
  expect_true(any(grepl("extrapolated", tab$flag)))
  ## GF_compare guard applies per custom profile
  cmp <- suppressWarnings(GF_compare(fit, estimands = c("d", "P(6)")))
  expect_true(nrow(cmp$excluded) >= 1L)
  expect_true(all(cmp$contrasts$estimand == "P(6)"))
  ## GF_bootstrap carries the guard
  boot <- suppressWarnings(
    GF_bootstrap(fit, B = 29, seed = 2, estimands = c("d", "T90")))
  expect_false(is.null(boot$identifiability))
  expect_true(all(is.finite(boot$summary$model_G_at_end)))
  expect_false(boot$summary$identified[boot$summary$label == "0" &
                                         boot$summary$estimand == "d"])
  expect_true(boot$summary$extrapolated[boot$summary$label == "0" &
                                          boot$summary$estimand == "T90"])
  tabb <- GF_table(boot)
  expect_true(any(grepl("not identified", tabb$flag)))
})

test_that("extrapolated flag thresholds", {
  f <- germinaFlow:::.gf_extrapolated_flag
  expect_true(f("T90", 0.89, 14)); expect_false(f("T90", 0.90, 14))
  expect_true(f("T75", 0.74, 14)); expect_false(f("T75", 0.75, 14))
  expect_true(f("T50", 0.49, 14)); expect_true(f("e", 0.49, 14))
  expect_false(f("P(14)", 0.3, 14)); expect_true(f("P(21)", 0.3, 14))
  expect_true(is.na(f("d", 0.3, 14)))
  expect_true(is.na(f("T90", NA_real_, 14)))
})

test_that("GF_tte ci_method: t default (Fase C), percentile opt-in narrower", {
  skip_if_not_installed("drcte")
  gf <- make_diag()
  f_def <- suppressWarnings(GF_tte(gf, B = 99, seed = 1))
  f_pct <- suppressWarnings(
    GF_tte(gf, B = 99, seed = 1, ci_method = "percentile"))
  f_t <- suppressWarnings(GF_tte(gf, B = 99, seed = 1,
                                 ci_method = "t"))
  expect_identical(f_def$ci_method, "t")
  expect_identical(f_def$estimands$ci_lower, f_t$estimands$ci_lower)
  expect_identical(f_def$estimands$ci_upper, f_t$estimands$ci_upper)
  expect_identical(f_t$ci_method, "t")
  expect_true(all(f_t$estimands$ci_method == "t"))
  w_pct <- f_pct$estimands$ci_upper - f_pct$estimands$ci_lower
  w_t <- f_t$estimands$ci_upper - f_t$estimands$ci_lower
  expect_true(all(w_t > w_pct))
  expect_true(all(f_t$estimands$ci_lower <= f_t$estimands$estimate &
                  f_t$estimands$estimate <= f_t$estimands$ci_upper))
  tab <- GF_table(f_t)
  expect_true(all(grepl("t-inflated", tab$ci_method)))
})
