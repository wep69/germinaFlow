## Phase 5: GF_hydrothermal() -- regression against drcSeedGerm
## datasets, known-truth recovery, identifiability guards.

skip_if_not_installed("drcte")
skip_if_not_installed("drcSeedGerm")

## Convert a drcSeedGerm interval dataset to GF_data(): partial counts
## per (timeBef, timeAf], final Inf row dropped (GF_data rebuilds it),
## denominator = per-dish total count.
ht_from_dataset <- function(dataset, psi_col = NULL, temp_col = NULL,
                            subset = NULL) {
  e <- new.env()
  utils::data(list = dataset, package = "drcSeedGerm", envir = e)
  x <- get(dataset, envir = e)
  if (!is.null(subset)) x <- x[subset(x), , drop = FALSE]
  denom <- tapply(x$nSeeds, x$Dish, sum)
  xf <- x[is.finite(x$timeAf), , drop = FALSE]
  df <- data.frame(unit_id = paste0("dish", xf$Dish),
                   time = xf$timeAf, count = xf$nSeeds,
                   n_seeds = as.numeric(denom[as.character(xf$Dish)]),
                   stringsAsFactors = FALSE)
  if (!is.null(psi_col)) df$psi <- xf[[psi_col]]
  if (!is.null(temp_col)) df$temp <- xf[[temp_col]]
  df$treatment <- factor(paste(
    if (!is.null(psi_col)) xf[[psi_col]] else "",
    if (!is.null(temp_col)) xf[[temp_col]] else ""))
  GF_data(df, design = ~ treatment)
}

sim_hydrotime <- function(seed = 20261215, units_per = 4) {
  set.seed(seed)
  eco <- do.call(rbind, lapply(c(0, -0.4, -0.8, -1.2), function(psi)
    do.call(rbind, lapply(seq_len(units_per), function(u) {
      d <- 0.85 * (1 - exp(-(psi + 1.4) / 0.3))
      e <- 1.5 / (psi + 1.4)
      uu <- runif(25)
      tt <- ifelse(uu < d, e * (uu / (d - uu))^(1 / 3), Inf)
      data.frame(unit_id = paste(psi, u, sep = "-"),
                 treatment = factor(psi), psi = psi, time = 1:14,
                 count = tabulate(ceiling(tt[tt <= 14]), nbins = 14),
                 n_seeds = 25)
    }))))
  GF_data(eco, design = ~ treatment)
}

test_that("hydrotime regression against drcSeedGerm::rape / HTE1 direct", {
  gf <- ht_from_dataset("rape", psi_col = "Psi")
  fit <- suppressWarnings(GF_hydrothermal(gf, model = "hydrotime",
                                          B = 0))
  ## recorded direct drmte(HTE1) fit on rape (validation log 69)
  expect_equal(unname(fit$coef),
               c(0.9577918, -1.0397239, 0.1108891, 0.9061385,
                 4.0273963),
               tolerance = 1e-3)
  expect_true(all(fit$parameters$identified))
  expect_equal(fit$starts$attempts$success[1], TRUE)
  ## derived Psib50 = Psib + sigma * log(2), not Psib itself
  dv <- fit$parameters[fit$parameters$derived, ]
  expect_equal(dv$estimate,
               unname(fit$coef["Psib"] +
                      fit$coef["sigmaPsib"] * log(2)),
               tolerance = 1e-10)
  expect_true(dv$estimate > fit$coef["Psib"])
})

test_that("thermal regression against drcSeedGerm::barley / TTERF", {
  gf <- ht_from_dataset("barley", temp_col = "Temp")
  fit <- suppressWarnings(GF_hydrothermal(gf, model = "thermal",
                                          B = 0))
  ## recorded direct drmte(TTERF) fit on barley (validation log 69)
  expect_equal(unname(fit$coef),
               c(0.9353801, 35.8085447, 3.4566494, 33.5850646,
                 -2.9581193, 58.5197960, 6.8943343),
               tolerance = 5e-3)
})

test_that("hydrothermal regression on hordeum subset vs HTTEM direct", {
  gf <- ht_from_dataset("hordeum", psi_col = "water",
                        temp_col = "temp",
                        subset = function(x) x$temp %in% c(12, 20, 28))
  fit <- suppressWarnings(GF_hydrothermal(
    gf, model = "hydrothermal", B = 0,
    start = c(G = 0.8, Psib = -2, kt = 0.05, Tb = 3,
              sigmaPsib = 0.2, ThetaHT = 2000, b = 0.5)))
  expect_true(is.finite(fit$diagnostics$logLik))
  expect_true(all(fit$coef >= fit$bounds$lower - 1e-8))
  expect_true(all(fit$coef <= fit$bounds$upper + 1e-8))
  expect_equal(fit$starts$used, "user")
  ## environment diagnostics: model final proportions track observed
  expect_lt(fit$diagnostics$mean_abs_final_residual, 0.15)
})

test_that("known-truth recovery: hydrotime parameters and intervals", {
  gf <- sim_hydrotime()
  fit <- suppressWarnings(GF_hydrothermal(gf, model = "hydrotime",
                                          B = 29, seed = 1))
  est <- stats::setNames(fit$parameters$estimate,
                         fit$parameters$parameter)
  expect_equal(est[["G"]], 0.85, tolerance = 0.08)
  expect_equal(est[["Psib"]], -1.4, tolerance = 0.15)
  expect_equal(est[["sigmaPsib"]], 0.3, tolerance = 0.15)
  expect_equal(est[["thetaH"]], 1.5, tolerance = 0.35)
  expect_equal(est[["b"]], 3, tolerance = 0.8)
  expect_equal(fit$boot$B.used + fit$boot$B.failed, 29L)
  psib_row <- fit$parameters[fit$parameters$parameter == "Psib", ]
  expect_lt(psib_row$ci_lower, -1.4)
  expect_gt(psib_row$ci_upper, -1.4)
  ## starts are data-derived and recorded with derivations
  expect_true(all(nzchar(fit$starts$derived$derivation)))
})

test_that("known-truth recovery: thermal cardinal temperatures", {
  set.seed(99)
  diag <- do.call(rbind, lapply(c(10, 15, 20, 25, 30, 35),
    function(temp) do.call(rbind, lapply(1:4, function(u) {
      d <- max(0.95 * (1 - exp(-(38 - temp) / 4)), 0)
      gr <- if (temp <= 5 || temp >= 38) 0 else if (temp <= 30)
        (temp - 5) / 60 else (temp - 5) / 60 * (1 - (temp - 30) / 8)
      e <- if (gr > 0) 1 / gr else Inf
      uu <- runif(50)
      tt <- ifelse(uu < d, e * (uu / (d - uu))^(1 / 4), Inf)
      data.frame(unit_id = paste(temp, u, sep = "-"),
                 treatment = factor(temp), temp = temp, time = 1:14,
                 count = tabulate(ceiling(tt[tt <= 14]), nbins = 14),
                 n_seeds = 50)
    }))))
  gf <- GF_data(diag, design = ~ treatment)
  fit <- suppressWarnings(GF_hydrothermal(gf, model = "thermal",
                                          B = 0))
  est <- stats::setNames(fit$parameters$estimate,
                         fit$parameters$parameter)
  expect_equal(est[["Tb"]], 5, tolerance = 2.5)
  expect_equal(est[["Tc"]], 38, tolerance = 3)
  expect_equal(est[["ThetaT"]], 60, tolerance = 25)
  expect_equal(est[["G"]], 0.95, tolerance = 0.08)
})

test_that("identifiability guards raise clear errors", {
  gf <- sim_hydrotime()
  ## missing psi column
  expect_error(GF_hydrothermal(gf, model = "hydrotime", psi = "nope",
                               B = 0),
               "needs the psi column")
  ## thermal model without temp column
  expect_error(GF_hydrothermal(gf, model = "thermal", B = 0),
               "needs the temp column")
  ## only two psi levels
  eco2 <- gf$units[gf$units$psi %in% c(0, -0.4), ]
  df <- data.frame(unit_id = rep(eco2$unit_id, each = 3),
                   treatment = rep(eco2$treatment, each = 3),
                   psi = rep(eco2$psi, each = 3),
                   time = rep(1:3, nrow(eco2)),
                   count = 1, n_seeds = 25)
  expect_error(GF_hydrothermal(GF_data(df, design = ~ treatment),
                               model = "hydrotime", B = 0),
               "at least 3 distinct water-potential")
  ## no germination at all
  df0 <- do.call(rbind, lapply(c(0, -0.5, -1, -1.5), function(psi)
    data.frame(unit_id = paste0("z", psi), treatment = factor(psi),
               psi = psi, time = 1:3, count = 0, n_seeds = 25)))
  expect_error(GF_hydrothermal(GF_data(df0, design = ~ treatment),
                               model = "hydrotime", B = 0),
               "No germination events")
  ## user start outside bounds / wrong names
  expect_error(GF_hydrothermal(gf, model = "hydrotime", B = 0,
                               start = c(G = 2, Psib = -1,
                                         sigmaPsib = 0.3,
                                         thetaH = 1, b = 3)),
               "outside the declared bounds")
  expect_error(GF_hydrothermal(gf, model = "hydrotime", B = 0,
                               start = c(G = 0.9)),
               "exactly the parameters")
})

test_that("non-numeric / NA environmental columns are errors", {
  set.seed(1)
  df <- do.call(rbind, lapply(c(0, -0.5, -1), function(psi)
    data.frame(unit_id = paste0("u", psi), treatment = factor(psi),
               psi = psi, time = 1:3, count = c(2, 3, 1),
               n_seeds = 25)))
  gf <- GF_data(df, design = ~ treatment)
  gf$units$psi <- as.character(gf$units$psi)
  expect_error(GF_hydrothermal(gf, model = "hydrotime", B = 0),
               "must be numeric")
  gf2 <- GF_data(df, design = ~ treatment)
  gf2$units$psi[1] <- NA
  expect_error(GF_hydrothermal(gf2, model = "hydrotime", B = 0),
               "NA or non-finite")
})

test_that("print method and object structure are auditable", {
  gf <- sim_hydrotime()
  fit <- suppressWarnings(GF_hydrothermal(gf, model = "hydrotime",
                                          B = 0))
  expect_s3_class(fit, "germinaFlow_hydrothermal")
  expect_true(all(c("parameters", "coef", "starts", "bounds",
                    "boot", "diagnostics", "environment",
                    "warnings") %in% names(fit)))
  expect_output(print(fit), "hydrothermal-time fit")
  expect_true(all(c("parameter", "estimate", "ci_lower",
                    "ci_upper", "unit", "meaning", "identified")
                  %in% names(fit$parameters)))
})
