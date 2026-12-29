## Calibration: unit bootstrap CI coverage, planted period 4 d, lead 0.75 d
for (f in list.files("R", full.names = TRUE)) source(f)
one <- function(seed) {
  set.seed(seed); n <- 96; dt <- 0.25; tt <- seq_len(n)
  driver <- 22 + 3 * sin(2 * pi * tt / 16) + rnorm(n, sd = 0.4)
  env <- 26 * dlnorm(tt, log(40), 0.45) / max(dlnorm(tt, log(40), 0.45))
  lam <- pmax(env * (1 + 0.55 * sin(2 * pi * (tt - 3) / 16)), 0.05)
  units <- t(replicate(8, rpois(n, lam / 8)))
  w <- GF_wavelet(colSums(units), driver, dt = dt, figure = FALSE,
                  ci = TRUE, B_ci = 99, ci_band = c(2, 8),
                  unit_series = units, seed = seed)
  tb <- w$ci$table
  c(peak_cov = tb$ci_lower[1] <= 4 && 4 <= tb$ci_upper[1],
    lead_cov = tb$ci_lower[6] <= 0.75 && 0.75 <= tb$ci_upper[6],
    peak_est = tb$estimate[1], lead_est = tb$estimate[6],
    lead_width = tb$ci_upper[6] - tb$ci_lower[6])
}
res <- t(sapply(1:60, one))
print(round(colMeans(res), 3)); print(round(apply(res, 2, sd), 3))
