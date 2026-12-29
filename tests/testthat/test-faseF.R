# Fase F: optional parallel replicates (base `parallel`, opt-in) with
# per-replicate seeds pre-generated in the master, plus cross-engine
# validation (drmte direct, germinationmetrics parity). The contract
# under test: serial and parallel with the same seed are identical()
# at replicate level; elapsed-time columns are the only exception.

gf_faseF_data <- function() {
  set.seed(1)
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

skip_if_no_parallel <- function() {
  skip_on_cran()
  cores <- parallel::detectCores(logical = FALSE)
  if (is.na(cores) || cores < 2L)
    skip("fewer than 2 physical cores")
  if (.Platform$OS.type == "windows")
    skip("PSOCK path needs the installed package; validated separately")
}

test_that("parallel spec validation is explicit, never silently serial", {
  spec <- germinaFlow:::.gf_parallel_spec
  expect_identical(spec(FALSE, NULL)$backend, "serial")
  expect_identical(spec(TRUE, 1L)$backend, "serial")
  expect_error(spec(FALSE, 2L), "needs `parallel = TRUE`")
  expect_error(spec(TRUE, 0L), "single integer >= 1")
  expect_error(spec(TRUE, 1.5), "single integer >= 1")
  expect_error(spec(NA, NULL), "must be TRUE or FALSE")
  expect_error(spec("yes", NULL), "must be TRUE or FALSE")
  if (.Platform$OS.type != "windows")
    expect_identical(spec(TRUE, 2L)$backend, "mclapply")
})

test_that("replicate seeds are distinct and reproducible from the seed", {
  set.seed(123); a <- germinaFlow:::.gf_replicate_seeds(50L)
  set.seed(123); b <- germinaFlow:::.gf_replicate_seeds(50L)
  expect_identical(a, b)
  expect_identical(anyDuplicated(a), 0L)
  ## map: result of replicate i depends only on its own seed
  fun <- function(i) runif(3)
  ser <- germinaFlow:::.gf_map_replicates(
    a, fun, germinaFlow:::.gf_parallel_spec(FALSE, NULL))
  set.seed(a[7]); expect_identical(ser[[7]]$value, runif(3))
})

test_that("GF_bootstrap indices: serial identical to parallel", {
  skip_if_no_parallel()
  idx <- GF_indices(gf_faseF_data(), B = 99, seed = 1)
  b1 <- GF_bootstrap(idx, B = 99, seed = 42,
                     estimands = c("grp", "mgt"))
  b2 <- GF_bootstrap(idx, B = 99, seed = 42,
                     estimands = c("grp", "mgt"),
                     parallel = TRUE, workers = 2)
  expect_identical(b1$replicates, b2$replicates)
  expect_identical(b1$summary, b2$summary)
  expect_identical(b1$replicate_seeds, b2$replicate_seeds)
  expect_identical(b1$parallel$backend, "serial")
  expect_identical(b2$parallel$workers, 2L)
  expect_identical(anyDuplicated(b1$replicate_seeds), 0L)
  ## BCa jackknife mapped the same way
  c1 <- GF_bootstrap(idx, B = 99, seed = 42, estimands = "grp",
                     method = "bca")
  c2 <- GF_bootstrap(idx, B = 99, seed = 42, estimands = "grp",
                     method = "bca", parallel = TRUE, workers = 2)
  expect_identical(c1$summary, c2$summary)
  ## caller's RNG state is restored when seed is given
  set.seed(999); before <- .Random.seed
  invisible(GF_bootstrap(idx, B = 20, seed = 5, estimands = "grp"))
  expect_identical(.Random.seed, before)
  ## workers without parallel is an error at the public API too
  expect_error(GF_bootstrap(idx, B = 20, workers = 2),
               "needs `parallel = TRUE`")
})

test_that("GF_bootstrap TTE refits: serial identical to parallel", {
  skip_if_no_parallel()
  skip_if_not_installed("drcte")
  fit <- GF_tte(gf_faseF_data(), B = 0, seed = 1)
  b1 <- GF_bootstrap(fit, B = 20, seed = 3, estimands = c("d", "e"))
  b2 <- GF_bootstrap(fit, B = 20, seed = 3, estimands = c("d", "e"),
                     parallel = TRUE, workers = 2)
  expect_identical(b1$replicates, b2$replicates)
  expect_identical(b1$summary, b2$summary)
  expect_identical(b1$retry_count, b2$retry_count)
  expect_identical(b1$B.used, b2$B.used)
})

test_that("GF_power: serial identical to parallel (unit_t and sandwich)", {
  skip_if_no_parallel()
  strip <- function(t)
    t[, setdiff(names(t), c("elapsed_secs", "secs_per_rep")),
      drop = FALSE]
  args <- list(d = 0.6, e = 4, b = 3, delta_d = 0.15,
               units_per_cell = 4, seeds_per_unit = 25, duration = 10,
               sd_logit_d = 0.5, NREP = 50, seed = 7)
  p1 <- suppressWarnings(do.call(GF_power,
                                 c(args, method = "unit_t")))
  p2 <- suppressWarnings(do.call(
    GF_power, c(args, method = "unit_t", parallel = TRUE,
                workers = 2)))
  expect_identical(strip(p1$table), strip(p2$table))
  expect_identical(p1$replicate_seeds, p2$replicate_seeds)
  expect_identical(dim(p1$replicate_seeds), c(1L, 50L))
  expect_identical(anyDuplicated(as.vector(p1$replicate_seeds)), 0L)
  expect_error(suppressWarnings(do.call(
    GF_power, c(args, method = "unit_t", workers = 2))),
    "needs `parallel = TRUE`")

  skip_if_not_installed("drcte")
  args$NREP <- 20
  s1 <- suppressWarnings(do.call(GF_power,
                                 c(args, method = "sandwich")))
  s2 <- suppressWarnings(do.call(
    GF_power, c(args, method = "sandwich", parallel = TRUE,
                workers = 2)))
  expect_identical(strip(s1$table), strip(s2$table))
})

test_that("GF_tte coefficients equal direct drcte::drmte (same model)", {
  skip_if_not_installed("drcte")
  fit <- GF_tte(gf_faseF_data(), params_by = c("b", "d", "e"),
                B = 0, seed = 1)
  dat <- fit$adapter_data
  pm <- data.frame(b = dat$cell, d = dat$cell, e = dat$cell)
  fct <- drcte::loglogistic()
  direct <- suppressWarnings(suppressMessages(
    drcte::drmte(count ~ t_start + t_end, curveid = cell,
                 pmodels = pm, fct = fct, data = dat,
                 lowerl = c(0, 0, 0), upperl = c(NA, 1, NA))))
  expect_equal(unname(coef(direct)), unname(fit$coef),
               tolerance = 1e-8)
  expect_equal(as.numeric(logLik(direct)),
               as.numeric(logLik(fit$fit)), tolerance = 1e-8)
})

test_that("germinationmetrics parity where definitions coincide", {
  ok <- tryCatch({
    loadNamespace("germinationmetrics"); TRUE
  }, error = function(e) FALSE)
  skip_if(!ok, "germinationmetrics not loadable in this environment")
  gm <- function(nm) getExportedValue("germinationmetrics", nm)
  ## one hand-checkable unit: partial counts 1,3,2,0 at t = 1:4, D = 10
  n <- c(1, 3, 2, 0); t <- 1:4; D <- 10
  df <- data.frame(unit_id = rep(c("u1", "u2"), each = 4),
                   treatment = "A", time = rep(t, 2),
                   count = c(n, n), n_seeds = D)
  idx <- GF_indices(GF_data(df, design = ~ treatment), B = 0)
  bu <- idx$by_unit[1, ]
  expect_equal(bu$grp, gm("GermPercent")(germ.counts = n,
                                         total.seeds = D,
                                         partial = TRUE))
  expect_equal(bu$gsi, gm("GermSpeed")(n, t, partial = TRUE))
  expect_equal(bu$mgt, gm("MeanGermTime")(n, t, partial = TRUE))
  expect_equal(bu$mgr, gm("MeanGermRate")(n, t, partial = TRUE))
  expect_equal(bu$var_time, gm("VarGermTime")(n, t, partial = TRUE))
  expect_equal(bu$cvg, gm("CVG")(n, t, partial = TRUE))
  expect_equal(bu$synchrony,
               gm("GermSynchrony")(n, t, partial = TRUE))
  expect_equal(bu$uncertainty,
               gm("GermUncertainty")(n, t, partial = TRUE))
  ## t50 on the final-germinated basis = Farooq et al. interpolation
  expect_equal(bu$t50, gm("t50")(n, t, partial = TRUE,
                                 method = "farooq"))
  ## Documented divergences (definition, not error; see
  ## inst/validation/cross-validation-faseF.md):
  ## Timson: germinationmetrics sums cumulative %; GF divides by t_last
  expect_equal(gm("TimsonsIndex")(n, t, partial = TRUE,
                                  total.seeds = D, max = max(t)),
               bu$timson * max(t))
  ## CV of germination time: proportion there, percent here
  expect_equal(gm("CVGermTime")(n, t, partial = TRUE) * 100,
               bu$cv_time)
  ## Coolbear t50 is a different interpolation from Farooq/GF
  expect_false(isTRUE(all.equal(
    gm("t50")(n, t, partial = TRUE, method = "coolbear"), bu$t50)))
})
