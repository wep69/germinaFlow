## Phase H: exploratory wavelet on increments. GF_wavelet() exported
## since 0.7.0 (approved 2026-12-28); API is 19 exports.

gf_wavelet_planted <- function() {
  set.seed(1)
  n <- 240; tt <- 0:(n - 1)
  driver <- sin(2 * pi * tt / 24) + rnorm(n, 0, 0.3)
  inc <- pmax(0, round(6 + 4 * sin(2 * pi * (tt - 3) / 24) +
                         rnorm(n, 0, 1)))  # driver leads by 3 h
  list(inc = inc, driver = driver)
}

test_that("cumulative input is blocked, short series descriptive", {
  expect_error(germinaFlow:::gf_wavelet(cumsum(rep(2, 40))), "Cumulative")
  expect_error(germinaFlow:::gf_wavelet(1:40, input = "cumulative"), "Cumulative")
  set.seed(2)
  expect_warning(germinaFlow:::gf_wavelet(pmax(0, round(rnorm(20, 5, 2)))),
                 "descriptive")
  expect_error(germinaFlow:::gf_wavelet(1:10), "at least 16")
})

test_that("contour only under a named null", {
  d <- gf_wavelet_planted()
  expect_error(germinaFlow:::gf_wavelet(d$inc, d$driver, contour = TRUE),
               "named null")
  expect_error(germinaFlow:::gf_wavelet(d$inc, contour = TRUE, null = "ar1"),
               "driver")
})

test_that("planted 24 h cycle and 3 h lead are recovered", {
  skip_if_not_installed("S7")
  d <- gf_wavelet_planted()
  w <- germinaFlow:::gf_wavelet(d$inc, d$driver, dt = 1, unit = "hours",
                  null = "ar1", contour = TRUE, n_surrogates = 99)
  glob <- rowMeans(ifelse(w$cwt$coi_valid, w$cwt$power, NA),
                   na.rm = TRUE)
  peak <- w$cwt$periods[which.max(glob)]
  expect_true(abs(log2(peak / 24)) < 0.15)
  j <- which.min(abs(w$cwt$periods - 24)); v <- w$cwt$coi_valid[j, ]
  expect_gt(mean(w$coherence$rsq[j, v]), 0.9)
  phase_deg <- atan2(mean(sin(w$coherence$phase[j, v])),
                     mean(cos(w$coherence$phase[j, v]))) * 180 / pi
  expect_true(abs(phase_deg - (-45)) < 15)  # driver leads 3/24 cycle
  expect_true(any(w$coherence$rsq > w$contour_level & w$cwt$coi_valid))
  expect_match(w$provenance$contour, "ar1 null")
  expect_true(inherits(w$spec, "S7_object"))
  expect_identical(w$spec@null, "ar1")
})

test_that("four-panel figure: COI, arrows, colour argument, alt text", {
  skip_if_not_installed("S7")
  skip_if(utils::packageVersion("ggplot2") < "4.0.5")
  d <- gf_wavelet_planted()
  w <- germinaFlow:::gf_wavelet(d$inc, d$driver, dt = 1, unit = "hours")
  fig <- germinaFlow:::gf_wavelet_plot(w)
  expect_length(fig$panels, 4L)
  expect_true(all(vapply(fig$panels, inherits, logical(1), "ggplot")))
  expect_match(fig$alt_text, "cone of influence")
  expect_match(fig$alt_text, "magma power")
  expect_match(fig$alt_text, "no significance contour")
  ## single colour and modern palette both work; categorical palette
  ## as a continuous ramp is refused (monotone-luminance safeguard)
  expect_match(germinaFlow:::gf_wavelet_plot(w, color = "red")$alt_text, "single colour red")
  expect_match(germinaFlow:::gf_wavelet_plot(w, color = "#D55E00")$alt_text, "single colour")
  expect_match(germinaFlow:::gf_wavelet_plot(w, color = "viridis")$alt_text, "viridis")
  expect_error(germinaFlow:::gf_wavelet_plot(w, color = "okabe_ito"), "monotone")
  ## coherence scale fixed to [0, 1]
  fills <- Filter(function(l) inherits(l$geom, "GeomTile"),
                  fig$panels[[3]]$layers)
  expect_true(length(fills) >= 1L)
  sc <- fig$panels[[3]]$scales$get_scales("fill")
  expect_identical(sc$limits, c(0, 1))
  ## 600 dpi save with alt sidecar
  f <- tempfile(fileext = ".png")
  out <- germinaFlow:::gf_wavelet_save(fig, f)
  expect_true(file.exists(out[["file"]]) && file.size(out[["file"]]) > 10000)
  expect_match(paste(readLines(out[["alt"]]), collapse = " "),
               "Four-panel")
})

test_that("GF_wavelet() public wrapper: figure on/off, print, exports", {
  skip_if_not_installed("S7")
  expect_true("GF_wavelet" %in% getNamespaceExports("germinaFlow"))
  expect_length(getNamespaceExports("germinaFlow"), 19L)
  expect_identical(names(formals(GF_wavelet)),
                   c("increments", "driver", "dt", "unit", "input",
                     "null", "contour", "n_surrogates", "seed", "color",
                     "phase_min_coherence", "max_arrows", "figure", "ci", "B_ci",
                     "ci_level", "ci_band", "block_length", "unit_series"))
  d <- gf_wavelet_planted()
  w0 <- GF_wavelet(d$inc, d$driver, dt = 1, unit = "hours",
                   figure = FALSE)
  expect_s3_class(w0, "germinaFlow_wavelet")
  expect_true("figure" %in% names(w0))
  expect_null(w0$figure)
  expect_output(print(w0), "exploratory wavelet")
  expect_error(GF_wavelet(cumsum(rep(2, 40)), figure = FALSE),
               "Cumulative")
  skip_if(utils::packageVersion("ggplot2") < "4.0.5")
  w <- GF_wavelet(d$inc, d$driver, dt = 1, unit = "hours")
  expect_s3_class(w, "germinaFlow_wavelet")
  expect_s3_class(w$figure, "germinaFlow_wavelet_figure")
  expect_length(w$figure$panels, 4L)
  expect_true(all(vapply(w$figure$panels, inherits, logical(1),
                         "ggplot")))
  expect_output(print(w), "Four-panel figure")
})

test_that("GF_wavelet(ci=TRUE): block and unit bootstrap CIs", {
  skip_if_not_installed("S7")
  d <- gf_wavelet_planted()
  w <- GF_wavelet(d$inc, d$driver, dt = 1, figure = FALSE, ci = TRUE,
                  B_ci = 99, seed = 1)
  expect_true(all(c("peak_period", "max_coherence", "lead_at_peak") %in%
                    w$ci$table$estimand))
  expect_true(all(w$ci$table$ci_lower <= w$ci$table$ci_upper))
  expect_match(w$ci$method, "moving-block")
  units <- t(replicate(6, rpois(length(d$inc), pmax(d$inc, 0.1))))
  w2 <- GF_wavelet(colSums(units), d$driver, dt = 1, figure = FALSE,
                   ci = TRUE, B_ci = 99, seed = 1, unit_series = units)
  expect_match(w2$ci$method, "experimental-unit")
  expect_error(GF_wavelet(d$inc, figure = FALSE, ci = TRUE, B_ci = 10),
               "B_ci")
})
