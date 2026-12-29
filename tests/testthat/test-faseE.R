test_that("Ellis-Roberts + Mead-Gray cV recovers planted truth", {
  set.seed(42); Ki <- 1.8; sigma <- 120; cV <- 0.92
  p <- c(0, 30, 60, 90, 120, 180, 240); n <- rep(400, length(p))
  viable <- rbinom(length(p), n, cV * pnorm(Ki - p / sigma))
  fit <- germinaFlow:::gf_viability_fit(p, viable, n)
  expect_lt(abs(fit$Ki - Ki), 0.35)
  expect_lt(abs(fit$sigma - sigma) / sigma, 0.35)
  expect_lt(abs(fit$cV - cV), 0.06)
  expect_true(any(grepl("Dormancy", fit$warnings)))
  expect_equal(germinaFlow:::gf_viability_sigma(8, 4, 0.03, 0.0004, 10, 20),
               10^(8 - 4 * 1 - 0.6 - 0.16))
})
test_that("halotime recovers planted truth", {
  set.seed(7); theta <- 0.6; cb <- 0.45; sg <- 0.08
  rows <- do.call(rbind, lapply(c(0, .1, .2, .3), function(C)
    do.call(rbind, lapply(1:6, function(u) {
      tt <- 1:10; pr <- 1 - pnorm((C + theta / tt - cb) / sg)
      cum <- rbinom(1, 50, max(pr)) # placeholder replaced below
      cnt <- diff(c(0, round(50 * pr)))
      data.frame(time_end = tt, count = pmax(cnt, 0), denom = 50, salt = C)
    }))))
  fit <- germinaFlow:::gf_halotime_fit(rows$time_end, rows$count,
                                       rows$denom, rows$salt)
  expect_lt(abs(fit$Cb50 - cb), 0.12)
  expect_lt(abs(fit$theta_halo - theta) / theta, 0.6)
})
test_that("thermoinhibition ceiling explicit", {
  expect_equal(germinaFlow:::gf_thermoinhibition_ceiling(-1, 0.1, 25, 0), 35)
  expect_true(is.infinite(
    germinaFlow:::gf_thermoinhibition_ceiling(-1, 0, 25, 0)))
})

test_that("GF_viability() public wrapper: class, constants, predict", {
  expect_true("GF_viability" %in% getNamespaceExports("germinaFlow"))
  expect_identical(names(formals(GF_viability)),
                   c("p", "viable", "n", "cV", "constants", "moisture",
                     "temp"))
  set.seed(42); Ki <- 1.8; sigma <- 120; cV <- 0.92
  p <- c(0, 30, 60, 90, 120, 180, 240); n <- rep(400, length(p))
  viable <- rbinom(length(p), n, cV * pnorm(Ki - p / sigma))
  ## dormancy warning is signalled, not only recorded
  expect_warning(fit <- GF_viability(p, viable, n), "Dormancy")
  expect_s3_class(fit, "germinaFlow_viability")
  expect_lt(abs(fit$Ki - Ki), 0.35)
  expect_null(fit$sigma_constants)
  expect_output(print(fit), "Ellis-Roberts viability")
  expect_equal(predict(fit, p_new = 0), fit$cV * pnorm(fit$Ki))
  expect_equal(predict(fit, newdata = c(0, 60)),
               predict(fit, p_new = c(0, 60)))
  expect_warning(predict(fit, p_new = 999), "extrapolation")
  ## constants + moisture + temp => sigma_constants (user-supplied)
  fit2 <- suppressWarnings(GF_viability(
    p, viable, n,
    constants = c(KE = 8, CW = 4, CH = 0.03, CQ = 0.0004),
    moisture = 10, temp = 20))
  expect_equal(fit2$sigma_constants, 10^(8 - 4 * 1 - 0.6 - 0.16))
  expect_identical(names(fit2$constants), c("KE", "CW", "CH", "CQ"))
  ## partial constants/moisture/temp is an error, never silent
  expect_error(GF_viability(p, viable, n,
                            constants = c(KE = 8, CW = 4, CH = 0.03,
                                          CQ = 0.0004)),
               "supplied together")
  expect_error(suppressWarnings(GF_viability(
    p, viable, n, constants = c(KE = 8, CW = 4, CH = 0.03),
    moisture = 10, temp = 20)), "exactly")
  expect_error(GF_viability(p, viable, n, moisture = 10),
               "supplied together")
  expect_error(GF_viability(p, viable, n, cV = 1.5), "cV")
  ## fixed cV route
  fit3 <- suppressWarnings(GF_viability(p, viable, n, cV = 0.92))
  expect_equal(fit3$cV, 0.92)
})

test_that("GF_viability() warns on p50 extrapolation", {
  ## viability barely declines: p50 far beyond observed storage
  p <- c(0, 10, 20, 30); n <- rep(400, length(p))
  viable <- c(368, 366, 365, 364)
  expect_warning(GF_viability(p, viable, n), "extrapolates")
})
