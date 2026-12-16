## Tolerances declared before the checks:
## - equivalence with drmte() called directly on the same table and
##   bounds: max |coef difference| <= 1e-4 (optimizer tolerance);
## - known-truth recovery (seed 99, 8 x 50 per treatment): d within
##   0.06, e within 0.7 days, b within 0.9 of the truth;
## - drcSeedGerm dataset regression vs drmte() direct: <= 1e-4.

test_that("GF_tte recovers known d/e/b under daily interval censoring", {
  skip_if_not_installed("drcte")
  fit <- suppressWarnings(GF_tte(make_diag(), dist = "lognormal", B = 0))
  p <- fit$params
  expect_equal(p$d, c(0.60, 0.90), tolerance = 0.06)
  expect_equal(p$e, c(4, 7), tolerance = 0.7)
  expect_true(all(abs(p$b - 1 / 0.35) < 0.9))
  est <- fit$estimands
  expect_true(all(c("d", "e", "b", "T10", "T50", "T90", "P(12)") %in%
                    est$estimand))
  t50 <- est$estimate[est$estimand == "T50"]
  expect_equal(t50, p$e, tolerance = 1e-8)
  pend <- est$estimate[est$estimand == "P(12)"]
  expect_true(all(pend <= p$d + 1e-8))
})

test_that("GF_tte is numerically equivalent to drmte() direct", {
  skip_if_not_installed("drcte")
  gf <- make_diag()
  fit <- suppressWarnings(GF_tte(gf, B = 0))  # loglogistic, d+e by cell
  dat <- gf$intervals
  dat$cell <- factor(dat$treatment)
  direct <- drcte::drmte(
    count ~ t_start + t_end, curveid = cell,
    pmodels = data.frame(b = 1, d = dat$cell, e = dat$cell),
    fct = drcte::loglogistic(), lowerl = c(0, 0, 0),
    upperl = c(NA, 1, NA), data = dat)
  expect_equal(unname(coef(fit$fit)), unname(coef(direct)),
               tolerance = 1e-4)
  ## saturated model equals curveid-only fit
  fit_sat <- suppressWarnings(
    GF_tte(gf, params_by = c("b", "d", "e"), B = 0))
  direct_sat <- drcte::drmte(
    count ~ t_start + t_end, curveid = cell,
    fct = drcte::loglogistic(), lowerl = c(0, 0, 0),
    upperl = c(NA, 1, NA), data = dat)
  expect_equal(unname(coef(fit_sat$fit)), unname(coef(direct_sat)),
               tolerance = 1e-4)
})

test_that("regression against drcSeedGerm datasets (rape/hordeum/phalaris/barley)", {
  skip_if_not_installed("drcte")
  skip_if_not_installed("drcSeedGerm")
  cases <- list(
    rape = make_drcseedgerm("rape", quote(Psi %in% c(-0.8, -0.9)), "Psi",
                            50, "rape-"),
    hordeum = make_drcseedgerm("hordeum",
                               quote(temp == 20 & water %in% c(-0.3, -0.6)),
                               "water", 20, "hord-"),
    phalaris = make_drcseedgerm("phalaris",
                                quote(temp == 20 & water %in% c(0, -0.4)),
                                "water", 25, "phal-"),
    barley = make_drcseedgerm("barley", quote(Temp %in% c(25, 30)),
                              "Temp", 50, "barl-"))
  for (nm in names(cases)) {
    gf <- cases[[nm]]
    fit <- suppressWarnings(
      GF_tte(gf, params_by = c("b", "d", "e"), B = 0))
    dat <- gf$intervals
    dat$cell <- factor(dat$treatment)
    direct <- drcte::drmte(
      count ~ t_start + t_end, curveid = cell,
      fct = drcte::loglogistic(), lowerl = c(0, 0, 0),
      upperl = c(NA, 1, NA), data = dat)
    expect_equal(unname(coef(fit$fit)), unname(coef(direct)),
                 tolerance = 1e-4, label = nm)
    expect_true(all(fit$params$d >= 0 & fit$params$d <= 1), label = nm)
  }
})

test_that("short assay: d flagged not identified, P(t_end) offered", {
  skip_if_not_installed("drcte")
  gf <- make_diag(days = 5)  # B median is 7: assay ends too early
  expect_warning(fit <- GF_tte(gf, B = 0), "not identified")
  d_rows <- fit$estimands[fit$estimands$estimand == "d", ]
  expect_true(any(!d_rows$identified))
  expect_true("P(5)" %in% fit$estimands$estimand)
  expect_true(any(grepl("not identified", fit$warnings)))
})

test_that("graceful degradation message when the engine is absent", {
  expect_error(
    germinaFlow:::.gf_require_engine("germinaFlowNoSuchPkg", "GF_tte"),
    "install.packages")
  expect_error(
    germinaFlow:::.gf_require_engine("germinaFlowNoSuchPkg", "GF_tte"),
    "GF_indices.*work without it")
})

test_that("bootstrap is reproducible, records failures, restores RNG", {
  skip_if_not_installed("drcte")
  gf <- make_diag()
  set.seed(123); before <- .Random.seed
  f1 <- suppressWarnings(GF_tte(gf, B = 39, seed = 7))
  expect_identical(.Random.seed, before)
  f2 <- suppressWarnings(GF_tte(gf, B = 39, seed = 7))
  expect_equal(f1$estimands$ci_lower, f2$estimands$ci_lower)
  expect_equal(f1$boot$B, 39L)
  expect_equal(f1$boot$B.used + f1$boot$B.failed, 39L)
  expect_equal(f1$boot$context, "units")
  expect_true(all(is.finite(f1$estimands$ci_lower)))
  expect_true(all(f1$estimands$ci_lower <= f1$estimands$ci_upper))
})

test_that("sandwich only in the saturated cell model", {
  skip_if_not_installed("drcte")
  gf <- make_diag()
  sat <- suppressWarnings(GF_tte(gf, params_by = c("b", "d", "e"), B = 0))
  expect_true(all(is.finite(sat$estimands$se_sandwich)))
  expect_true(all(sat$estimands$se_sandwich > 0))
  expect_false(is.null(sat$vcov_sandwich))
  restr <- suppressWarnings(GF_tte(gf, params_by = c("d", "e"), B = 0,
                                   sandwich = "yes"))
  expect_true(any(grepl("sandwich", restr$warnings)))
  expect_true(all(is.na(restr$estimands$se_sandwich)))
  expect_true(grepl("absurd", restr$sandwich_note))
})

test_that("LRT selection records candidates and keeps d+e here", {
  skip_if_not_installed("drcte")
  fit <- suppressWarnings(
    GF_tte(make_diag(), dist = "lognormal", select = "lrt", B = 0))
  expect_equal(nrow(fit$lrt), 5L)
  expect_true(all(c("d", "e") %in% fit$params_by))
  expect_equal(sum(fit$lrt$selected), 1L)
})

test_that("weibull T50 uses the scale correction, not e", {
  skip_if_not_installed("drcte")
  fit <- suppressWarnings(GF_tte(make_diag(), dist = "weibull", B = 0))
  t50 <- fit$estimands$estimate[fit$estimands$estimand == "T50"]
  expect_equal(t50, fit$params$e * log(2)^(1 / fit$params$b),
               tolerance = 1e-8)
  expect_true(all(fit$params$d <= 1))
})

test_that("block fixed effect on e with whole-block bootstrap", {
  skip_if_not_installed("drcte")
  set.seed(7)
  agro <- do.call(rbind, lapply(1:5, function(b)
    do.call(rbind, lapply(c("lotA", "lotB"), function(lot)
      do.call(rbind, lapply(c("untreated", "primed"), function(tr) {
        d <- if (lot == "lotA") 0.92 else 0.78
        if (tr == "primed") d <- min(0.99, d + 0.05)
        g <- rbinom(1, 50, d)
        tt <- ceiling(rlnorm(g, log(if (tr == "primed") 3 else 4.5), 0.35))
        data.frame(unit_id = paste(b, lot, tr, sep = "-"), block = b,
                   lot = lot, treatment = tr, time = 1:10,
                   count = tabulate(tt[tt <= 10], nbins = 10), n_seeds = 50)
      }))))))
  gf <- GF_data(agro, design = ~ block + lot * treatment)
  fit <- suppressWarnings(GF_tte(gf, B = 19, seed = 1))
  expect_equal(fit$block_effect, "fixed_e")
  expect_equal(fit$boot$context, "blocks")
  expect_equal(length(coef(fit$fit)), 13L)  # b + 4 d + (4 cell + 4 block) e
  expect_true(all(is.finite(fit$params$d)))
})

test_that("continuous covariate via param_formulas (identity scale)", {
  skip_if_not_installed("drcte")
  set.seed(20261214)
  sim_ll <- function(n, d, e, b) {
    g <- rbinom(1, n, d); u <- runif(g)
    ceiling(e * (u / (1 - u))^(1 / b))
  }
  dat <- do.call(rbind, lapply(0:3, function(x)
    do.call(rbind, lapply(1:8, function(u) {
      tt <- sim_ll(50, 0.90 - 0.10 * x, 3 + x, 4)
      data.frame(unit_id = paste0("x", x, "-", u),
                 treatment = factor(x), dose = x, time = 1:14,
                 count = tabulate(tt[tt <= 14], nbins = 14), n_seeds = 50)
    }))))
  gf <- GF_data(dat, design = ~ treatment)
  fit <- suppressWarnings(GF_tte(
    gf, param_formulas = list(b = ~1, d = ~dose, e = ~dose),
    profiles = data.frame(dose = 0:3), B = 0))
  expect_equal(fit$params$d, c(0.90, 0.80, 0.70, 0.60), tolerance = 0.06)
  expect_equal(fit$params$e, c(3, 4, 5, 6), tolerance = 0.7)
})

test_that("removals rule is declared and changes d as spike predicts", {
  skip_if_not_installed("drcte")
  set.seed(5)
  dat <- do.call(rbind, lapply(1:8, function(u) {
    g <- rbinom(1, 50, 0.8)
    tt <- ceiling(rlnorm(g, log(5), 0.3))
    cnt <- tabulate(tt[tt <= 14], nbins = 14)
    data.frame(unit_id = paste0("u", u), treatment = "A", time = 1:14,
               count = cnt, removed = ifelse(1:14 == 3, 8, 0),
               n_seeds = 58)
  }))
  gf <- GF_data(dat, design = ~ treatment, removed = "removed")
  f_censor <- suppressWarnings(GF_tte(gf, removals = "censor", B = 0))
  f_dead <- suppressWarnings(
    GF_tte(gf, removals = "nongerminated", B = 0))
  expect_true(any(grepl("removed", f_censor$warnings)))
  ## counting removals as never-germinated lowers d vs censoring them
  expect_true(f_dead$params$d < f_censor$params$d)
  ## censoring expands removal rows (t_start = 3, t_end = Inf)
  ad <- f_censor$adapter_data
  expect_true(any(ad$t_start == 3 & !is.finite(ad$t_end) & ad$count == 8))
})
