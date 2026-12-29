## Wavelet exploratory module (Phase H, frontier) ---------------------------
## GF_wavelet() is exported since 0.7.0 (approved by Walter,
## 2026-12-28) as a documented wrapper over gf_wavelet() /
## gf_wavelet_plot() below. The graphics follow Walter's 2026-12-28
## decision and the
## agriWaveInfer pattern: newest ggplot2 (>= 4.0.5, checked at runtime
## for this module only) plus an S7 specification object carrying every
## declared choice (band, COI, null, thresholds, seed, colour); the
## result carries what the figure may assert. Colour accepts a single
## colour (name/hex) or classic/modern palettes via the Phase D
## safeguards: no silent recycling, monotone luminance on continuous
## ramps, coherence on a fixed [0, 1] scale, colour never the only
## encoding (COI shading + boundary, black phase arrows, black
## significance contour, text declarations), and the choice recorded in
## the spec/audit attribute and declared in the alt text.
##
## Domain guardrails: wavelet analysis runs on germination *increments*
## (germinated per inspection interval) or another high-frequency
## series, never on a short cumulative curve -- cumulative input is an
## error asking for increments. Series with fewer than 32 intervals are
## descriptive only (warning; significance contours refused). Phase
## arrows are mandatory on paired coherence, drawn only inside the cone
## of influence (COI) and only where coherence reaches the declared
## threshold. A significance contour exists only under a named null
## model (AR(1) surrogates or phase-randomised surrogates, pointwise
## level, multiplicity declared); without a named null it is refused,
## never drawn from an unnamed default. Association/precedence is never
## reported as a causal effect.
##
## Engine: Morlet (omega0 = 6) continuous wavelet transform by FFT
## convolution (Torrence & Compo 1998), implemented in base R so the
## module is reproducible without a compiled backend; coherence uses
## time-and-scale smoothing of the cross-spectrum (Grinsted et al.
## 2004). No biwavelet/waveslim dependency is claimed or required.

.gf_wavelet_env <- new.env(parent = emptyenv())

#' S7 specification for the wavelet module
#'
#' @keywords internal
#' @noRd
gf_wavelet_spec <- function(dt = 1, dj = 0.125, omega0 = 6,
                            null = c("none", "ar1", "phase_randomized"),
                            seed = 20261228L,
                            phase_min_coherence = 0.5,
                            max_arrows = 400L,
                            color = NULL) {
  if (!requireNamespace("S7", quietly = TRUE))
    stop("The wavelet module needs the 'S7' package (>= 0.2.2, in ",
         "Suggests) for its specification object; install it or do ",
         "not use the wavelet route. No silent fallback is offered.",
         call. = FALSE)
  null <- match.arg(null)
  if (is.null(.gf_wavelet_env$spec_class)) {
    .gf_wavelet_env$spec_class <- S7::new_class(
      "gf_wavelet_spec",
      properties = list(
        dt = S7::class_double, dj = S7::class_double,
        omega0 = S7::class_double, mother = S7::class_character,
        null = S7::class_character, seed = S7::class_integer,
        phase_min_coherence = S7::class_double,
        max_arrows = S7::class_integer,
        color_label = S7::class_character),
      validator = function(self) {
        if (self@dt <= 0) return("`dt` must be positive.")
        if (self@dj <= 0 || self@dj > 0.5) return("`dj` in (0, 0.5].")
        if (self@phase_min_coherence < 0 || self@phase_min_coherence > 1)
          return("`phase_min_coherence` in [0, 1].")
        if (self@max_arrows < 1L || self@max_arrows > 10000L)
          return("`max_arrows` in [1, 10000].")
        NULL
      })
  }
  spec <- gf_color_spec(color)
  color_label <- if (is.null(color))
    "magma power + blue coherence ramp (default)" else spec$label
  .gf_wavelet_env$spec_class(
    dt = as.numeric(dt), dj = as.numeric(dj), omega0 = as.numeric(omega0),
    mother = "Morlet", null = null, seed = as.integer(seed),
    phase_min_coherence = as.numeric(phase_min_coherence),
    max_arrows = as.integer(max_arrows), color_label = color_label)
}

#' Guardrails on wavelet input series
#' @keywords internal
#' @noRd
gf_wavelet_check_series <- function(x, driver = NULL,
                                    input = c("increments", "cumulative")) {
  input <- match.arg(input)
  if (!is.numeric(x) || length(x) < 16L || anyNA(x) ||
      !is.finite(stats::sd(x)) || stats::sd(x) == 0)
    stop("Wavelet input must be a numeric series of at least 16 finite, ",
         "non-constant increments.", call. = FALSE)
  looks_cumulative <- all(diff(x) >= 0) && x[length(x)] > x[1L] &&
    sum(diff(x) > 0) >= 3L
  if (input == "cumulative" || looks_cumulative)
    stop("Cumulative germination curves are not wavelet input: a short ",
         "monotone cumulative series has no defensible time-frequency ",
         "structure. Supply increments (germinated per inspection ",
         "interval), e.g. diff(cumulative), or a high-frequency ",
         "driver/residual series.", call. = FALSE)
  if (!is.null(driver) &&
      (!is.numeric(driver) || length(driver) != length(x) ||
       anyNA(driver) || stats::sd(driver) == 0))
    stop("`driver` must be a numeric series of the same length as the ",
         "increments, finite and non-constant.", call. = FALSE)
  descriptive <- length(x) < 32L
  if (descriptive)
    warning("Only ", length(x), " intervals (< 32): wavelet output is ",
            "descriptive/exploratory only; no significance contour ",
            "will be drawn.", call. = FALSE)
  invisible(descriptive)
}

#' Morlet CWT by FFT convolution (Torrence & Compo 1998)
#' @keywords internal
#' @noRd
gf_cwt_morlet <- function(x, dt = 1, dj = 0.125, omega0 = 6) {
  n <- length(x)
  x <- (x - mean(x)) / stats::sd(x)
  npad <- 2^ceiling(log2(n))
  xhat <- stats::fft(c(x, rep(0, npad - n)))
  k <- (2 * pi / (npad * dt)) * c(0:(npad / 2), -(npad / 2 - 1):-1)
  period_min <- 2 * dt
  period_max <- n * dt / 3
  periods <- period_min * 2^(seq(0, floor(log2(period_max / period_min) / dj)) * dj)
  ## Fourier period for Morlet: lambda = 4*pi*s / (omega0 + sqrt(2+omega0^2))
  scales <- periods * (omega0 + sqrt(2 + omega0^2)) / (4 * pi)
  wave <- matrix(NA_complex_, nrow = length(scales), ncol = n)
  for (j in seq_along(scales)) {
    s <- scales[j]
    psi_hat <- numeric(npad)
    pos <- k > 0
    psi_hat[pos] <- pi^(-0.25) * sqrt(2 * pi * s / dt) *
      exp(-(s * k[pos] - omega0)^2 / 2)
    wave[j, ] <- stats::fft(xhat * Conj(psi_hat), inverse = TRUE)[seq_len(n)] / npad
  }
  power <- Mod(wave)^2
  ## COI: e-folding time sqrt(2)*s from each edge (Morlet).
  edge <- pmin(seq_len(n) - 1, n - seq_len(n)) * dt
  coi_valid <- outer(scales, edge, function(s, e) e >= sqrt(2) * s)
  list(wave = wave, power = power, periods = periods, scales = scales,
       coi_valid = coi_valid, n = n, dt = dt, dj = dj, omega0 = omega0,
       padding = sprintf("zero-padded to %d points", npad))
}

#' Boxcar smoothing along time (rows = scales) + 3-point scale smoothing
#' @keywords internal
#' @noRd
gf_smooth_wave <- function(m, scales, dt) {
  out <- m
  for (j in seq_len(nrow(m))) {
    w <- max(1L, round(scales[j] / dt))
    if (w %% 2L == 0L) w <- w + 1L
    if (w > 1L) {
      ## boxcar via cumulative sums (stats::filter drops imaginary
      ## parts); window shrinks at the edges instead of NA
      cs <- c(0, cumsum(Re(m[j, ]))); ci <- c(0, cumsum(Im(m[j, ])))
      half <- (w - 1L) / 2L; idx <- seq_along(m[j, ])
      lo <- pmax(1L, idx - half); hi <- pmin(length(idx), idx + half)
      out[j, ] <- ((cs[hi + 1L] - cs[lo]) +
                   1i * (ci[hi + 1L] - ci[lo])) / (hi - lo + 1L)
    }
  }
  if (nrow(out) >= 3L) {
    sm <- out
    for (j in 2:(nrow(out) - 1L))
      sm[j, ] <- 0.25 * out[j - 1L, ] + 0.5 * out[j, ] + 0.25 * out[j + 1L, ]
    out <- sm
  }
  out
}

#' Wavelet coherence + phase between increments and a driver
#' @keywords internal
#' @noRd
gf_wavelet_coherence <- function(cx, cy) {
  s_inv <- 1 / cx$scales
  cross <- gf_smooth_wave(s_inv * (cx$wave * Conj(cy$wave)), cx$scales, cx$dt)
  px <- Re(gf_smooth_wave(s_inv * cx$power, cx$scales, cx$dt))
  py <- Re(gf_smooth_wave(s_inv * cy$power, cx$scales, cx$dt))
  rsq <- Mod(cross)^2 / pmax(px * py, .Machine$double.eps)
  rsq <- pmin(pmax(rsq, 0), 1)
  list(rsq = rsq, phase = atan2(Im(cross), Re(cross)))
}

#' Surrogate series under a named null
#' @keywords internal
#' @noRd
gf_wavelet_surrogate <- function(x, null) {
  n <- length(x)
  if (null == "ar1") {
    rho <- max(min(stats::cor(x[-n], x[-1L]), 0.99), -0.99)
    e <- stats::rnorm(n, sd = sqrt(max(1 - rho^2, 0.01)))
    y <- numeric(n); y[1L] <- e[1L]
    for (i in 2:n) y[i] <- rho * y[i - 1L] + e[i]
    return(y * stats::sd(x) + mean(x))
  }
  ## phase-randomised: same periodogram, random phases
  fh <- stats::fft(x - mean(x))
  ph <- stats::runif(n, 0, 2 * pi)
  ph[1L] <- 0
  if (n %% 2L == 0L) ph[n / 2L + 1L] <- 0
  idx <- 2:n
  ph[idx] <- ifelse(idx <= n / 2, ph[idx], -ph[n - idx + 2L])
  Re(stats::fft(Mod(fh) * exp(1i * ph), inverse = TRUE)) / n + mean(x)
}

#' Internal wavelet analysis of increments (exploratory, Phase H)
#'
#' @keywords internal
#' @noRd
gf_wavelet <- function(increments, driver = NULL, dt = 1,
                       unit = "intervals",
                       input = c("increments", "cumulative"),
                       null = c("none", "ar1", "phase_randomized"),
                       contour = FALSE, n_surrogates = 199L,
                       seed = 20261228L, color = NULL,
                       phase_min_coherence = 0.5, max_arrows = 400L) {
  null <- match.arg(null)
  descriptive <- gf_wavelet_check_series(increments, driver, input)
  if (contour && null == "none")
    stop("A significance contour requires a named null model: set ",
         "null = \"ar1\" or \"phase_randomized\". Contours are never ",
         "drawn from an unnamed default.", call. = FALSE)
  if (contour && descriptive)
    stop("No significance contour on a descriptive series (< 32 ",
         "intervals), even under a named null.", call. = FALSE)
  if (contour && is.null(driver))
    stop("The Phase H contour is defined for paired coherence; supply ",
         "a `driver` series.", call. = FALSE)
  spec <- gf_wavelet_spec(dt = dt, null = null, seed = seed,
                          phase_min_coherence = phase_min_coherence,
                          max_arrows = max_arrows, color = color)
  cx <- gf_cwt_morlet(increments, dt = dt)
  out <- list(spec = spec, increments = increments, driver = driver,
              unit = unit, cwt = cx, descriptive = descriptive,
              coherence = NULL, contour_level = NULL,
              provenance = list(
                mother = "Morlet", omega0 = 6, dt = dt, dj = cx$dj,
                period_range = range(cx$periods), padding = cx$padding,
                coi = "grey shading + boundary; arrows/contour only inside COI",
                null = null, seed = seed,
                phase_convention = paste0(
                  "cross = W(increments) * conj(W(driver)); arrow right ",
                  "= in phase, left = antiphase, up = driver leads ",
                  "increments (arrow drawn at -phase), down = increments lead driver"),
                colour = spec@color_label,
                exploratory = TRUE))
  if (!is.null(driver)) {
    cy <- gf_cwt_morlet(driver, dt = dt)
    out$coherence <- gf_wavelet_coherence(cx, cy)
    if (contour) {
      if (n_surrogates < 99L)
        stop("`n_surrogates` >= 99 for a pointwise 95% contour.",
             call. = FALSE)
      set.seed(seed)
      qs <- array(NA_real_, dim = c(dim(out$coherence$rsq), n_surrogates))
      for (b in seq_len(n_surrogates)) {
        sb <- gf_wavelet_surrogate(increments, null)
        cb <- gf_cwt_morlet(sb, dt = dt)
        qs[, , b] <- gf_wavelet_coherence(cb, cy)$rsq
      }
      out$contour_level <- apply(qs, c(1L, 2L), stats::quantile,
                                 probs = 0.95, names = FALSE)
      out$provenance$contour <- sprintf(
        paste0("pointwise 95%% coherence contour under %s null ",
               "(%d surrogates, seed %d); pointwise level, no ",
               "family-wise correction"), null, n_surrogates, seed)
    }
  }
  class(out) <- "germinaFlow_wavelet"
  out
}


#' Wavelet estimands for bootstrap CIs
#' @keywords internal
#' @noRd
gf_wavelet_estimands <- function(increments, driver, dt, band,
                                 fixed_period = NULL) {
  cx <- gf_cwt_morlet(increments, dt = dt)
  glob <- rowMeans(ifelse(cx$coi_valid, cx$power, NA), na.rm = TRUE)
  peak <- cx$periods[which.max(glob)]
  out <- c(peak_period = peak, max_coherence = NA_real_,
           period_at_max = NA_real_, coherence_at_peak = NA_real_,
           phase_at_peak = NA_real_, lead_at_peak = NA_real_)
  if (!is.null(driver)) {
    cy <- gf_cwt_morlet(driver, dt = dt)
    coh <- gf_wavelet_coherence(cx, cy)
    rsq <- coh$rsq; rsq[!cx$coi_valid] <- NA_real_
    if (!is.null(band)) rsq[cx$periods < band[1] | cx$periods > band[2], ] <- NA_real_
    if (any(is.finite(rsq))) {
      ij <- which(rsq == max(rsq, na.rm = TRUE), arr.ind = TRUE)[1, ]
      out["max_coherence"] <- rsq[ij[1], ij[2]]
      out["period_at_max"] <- cx$periods[ij[1]]
    }
    ## Phase/lead at the (fixed) peak scale: coherence-weighted
    ## circular mean over COI cells within +-0.25 log2 period of the
    ## peak scale -- stable under resampling, unlike the single
    ## maximum cell, whose time location is not resampling-invariant.
    fp <- if (is.null(fixed_period)) peak else fixed_period
    sel <- cx$coi_valid & abs(log2(cx$periods / fp)) <= 0.25
    if (any(sel)) {
      w <- coh$rsq[sel]; ph <- coh$phase[sel]
      out["coherence_at_peak"] <- mean(w)
      out["phase_at_peak"] <- atan2(sum(w * sin(ph)), sum(w * cos(ph)))
      out["lead_at_peak"] <- -out["phase_at_peak"] / (2 * pi) * fp
    }
  }
  out
}

#' Bootstrap CIs for wavelet estimands
#'
#' Circular moving-block bootstrap resampling increments and driver
#' jointly (same blocks), preserving their phase relation; or, when
#' `unit_series` (units x time matrix) is supplied, resampling whole
#' experimental units with replacement and analysing the unit mean
#' (driver fixed). Percentile intervals. Peak period is discrete on
#' the period grid, so its interval is a grid interval.
#' @keywords internal
#' @noRd
gf_wavelet_ci <- function(increments, driver, dt, band = NULL,
                          B = 199L, level = 0.95, seed = 20261228L,
                          block_length = NULL, unit_series = NULL) {
  if (B < 99L) stop("`B_ci` >= 99 for bootstrap CIs.", call. = FALSE)
  if (level <= 0 || level >= 1) stop("`ci_level` in (0, 1).", call. = FALSE)
  if (!is.null(band) && (length(band) != 2L || band[1] <= 0 || band[2] <= band[1]))
    stop("`ci_band` must be c(lower, upper) periods, lower < upper.", call. = FALSE)
  n <- length(increments)
  method <- "circular moving-block bootstrap (increments+driver jointly)"
  if (!is.null(unit_series)) {
    unit_series <- as.matrix(unit_series)
    if (ncol(unit_series) != n || nrow(unit_series) < 3L || anyNA(unit_series))
      stop("`unit_series` must be a units x time matrix with ",
           ">= 3 units and one column per interval.", call. = FALSE)
    method <- paste0("experimental-unit bootstrap (whole units, driver ",
                   "fixed; percentile interval t-inflated, df = units - 1)")
  } else if (is.null(block_length)) {
    block_length <- max(4L, round(n^(1/3)) * 2L)
  }
  if (is.null(unit_series) &&
      (block_length < 2L || block_length > n))
    stop("`block_length` in [2, length(increments)].", call. = FALSE)
  est <- gf_wavelet_estimands(increments, driver, dt, band)
  old <- if (exists(".Random.seed", envir = .GlobalEnv))
    get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = .GlobalEnv),
          add = TRUE)
  set.seed(seed)
  reps <- matrix(NA_real_, B, length(est), dimnames = list(NULL, names(est)))
  failed <- 0L
  for (b in seq_len(B)) {
    rb <- tryCatch({
      if (!is.null(unit_series)) {
        idx <- sample.int(nrow(unit_series), replace = TRUE)
        inc_b <- colMeans(unit_series[idx, , drop = FALSE]); drv_b <- driver
      } else {
        starts <- sample.int(n, ceiling(n / block_length), replace = TRUE)
        idx <- as.integer(unlist(lapply(starts, function(st)
          ((st - 1L + seq_len(block_length) - 1L) %% n) + 1L)))[seq_len(n)]
        inc_b <- increments[idx]
        drv_b <- if (is.null(driver)) NULL else driver[idx]
      }
      if (stats::sd(inc_b) == 0) stop("constant replicate")
      gf_wavelet_estimands(inc_b, drv_b, dt, band,
                                 fixed_period = est[["peak_period"]])
    }, error = function(e) NULL)
    if (is.null(rb)) failed <- failed + 1L else reps[b, ] <- rb
  }
  a <- (1 - level) / 2
  lo <- apply(reps, 2, stats::quantile, a, na.rm = TRUE, names = FALSE)
  hi <- apply(reps, 2, stats::quantile, 1 - a, na.rm = TRUE, names = FALSE)
  if (!is.null(unit_series)) {  # t-inflation, as in GF_indices/GF_tte
    infl <- stats::qt(1 - a, df = nrow(unit_series) - 1L) /
      stats::qnorm(1 - a)
    lo <- est - (est - lo) * infl; hi <- est + (hi - est) * infl
    lo[names(est) == "max_coherence"] <-
      pmax(lo[names(est) == "max_coherence"], 0)
    hi[names(est) == "max_coherence"] <-
      pmin(hi[names(est) == "max_coherence"], 1)
  }
  tab <- data.frame(
    estimand = names(est), estimate = unname(est),
    ci_lower = lo, ci_upper = hi,
    B = B, B_failed = failed, level = level,
    row.names = NULL, stringsAsFactors = FALSE)
  list(table = tab, replicates = reps, method = method,
       block_length = if (is.null(unit_series)) block_length else NA_integer_,
       band = band, seed = seed)
}

#' Four-panel standard wavelet figure (ggplot2 >= 4.0.5 + S7 spec)
#' @keywords internal
#' @noRd
gf_wavelet_plot <- function(x, color = NULL) {
  if (!inherits(x, "germinaFlow_wavelet"))
    stop("`x` must be a germinaFlow_wavelet object.", call. = FALSE)
  if (utils::packageVersion("ggplot2") < "4.0.5")
    stop("Wavelet figures require ggplot2 >= 4.0.5 (agriWaveInfer ",
         "pattern); installed: ", utils::packageVersion("ggplot2"), ".",
         call. = FALSE)
  spec <- x$spec
  if (!is.null(color)) {  # re-validate + record the figure-level choice
    spec <- gf_wavelet_spec(dt = spec@dt, dj = spec@dj, null = spec@null,
                            seed = spec@seed,
                            phase_min_coherence = spec@phase_min_coherence,
                            max_arrows = spec@max_arrows, color = color)
    x$provenance$colour <- spec@color_label
  }
  power_cols <- if (is.null(color))
    gf_continuous_palette(64L, "magma")
  else gf_continuous_palette(64L, color)
  coh_cols <- if (is.null(color))
    grDevices::colorRampPalette(
      c("#F2F7FB", "#D6EAF5", "#A9D3EC", "#56B4E9", "#0072B2", "#004E7A"))(64L)
  else gf_continuous_palette(64L, color)
  n <- x$cwt$n; tt <- (seq_len(n) - 1) * spec@dt
  per <- x$cwt$periods
  surf <- function(mat, value) {
    data.frame(time = rep(tt, each = length(per)),
               period = rep(per, times = n),
               value = as.numeric(mat),
               coi = as.logical(x$cwt$coi_valid))
  }
  coi_layer <- function(d) {
    bad <- d[!d$coi, ]
    list(ggplot2::geom_tile(data = bad, ggplot2::aes(x = time, y = period),
                            fill = "#999999", alpha = 0.45),
         ggplot2::geom_contour(data = transform(d, coi_num = as.numeric(coi)),
                               ggplot2::aes(x = time, y = period, z = coi_num),
                               breaks = 0.5, colour = "#333333",
                               linewidth = 0.7, inherit.aes = FALSE))
  }
  yscale <- ggplot2::scale_y_continuous(
    trans = "log2", breaks = per[seq(1L, length(per), by = 4L)],
    labels = function(z) format(round(z, 1L), trim = TRUE))
  d1 <- data.frame(time = tt, increments = x$increments)
  p1 <- ggplot2::ggplot(d1, ggplot2::aes(x = time, y = increments)) +
    ggplot2::geom_col(fill = "#0072B2", width = spec@dt * 0.8) +
    ggplot2::labs(title = "1. Germination increments",
                  x = sprintf("Time (%s)", x$unit),
                  y = "Germinated per interval") +
    gf_theme_publication()
  dp <- surf(x$cwt$power, "power")
  p2 <- ggplot2::ggplot(dp, ggplot2::aes(x = time, y = period, fill = value)) +
    ggplot2::geom_tile() + coi_layer(dp) +
    ggplot2::scale_fill_gradientn(colours = power_cols,
                                  name = "Normalised\npower") +
    yscale +
    ggplot2::labs(title = "2. CWT power of increments (Morlet)",
                  x = sprintf("Time (%s)", x$unit),
                  y = sprintf("Period (%s, log2)", x$unit),
                  caption = "Grey = outside cone of influence (COI).") +
    gf_theme_publication()
  if (!is.null(x$coherence)) {
    dc <- surf(x$coherence$rsq, "rsq")
    p3 <- ggplot2::ggplot(dc, ggplot2::aes(x = time, y = period, fill = value)) +
      ggplot2::geom_tile() + coi_layer(dc) +
      ggplot2::scale_fill_gradientn(colours = coh_cols, limits = c(0, 1),
                                    breaks = c(0, 0.25, 0.5, 0.75, 1),
                                    name = "Coherence\nR2") +
      yscale
    if (!is.null(x$contour_level)) {
      dct <- dc; dct$sig <- as.numeric(dc$value > as.numeric(x$contour_level) & dc$coi)
      if (any(dct$sig == 1) && any(dct$sig == 0))
        p3 <- p3 + ggplot2::geom_contour(
          data = dct, ggplot2::aes(x = time, y = period, z = sig),
          breaks = 0.5, colour = "black", linewidth = 0.8,
          inherit.aes = FALSE)
    }
    ## mandatory phase arrows: COI-valid, coherence >= declared threshold
    ph <- surf(x$coherence$phase, "phase"); ph$rsq <- dc$value
    ar <- ph[ph$coi & ph$rsq >= spec@phase_min_coherence, ]
    if (nrow(ar) > spec@max_arrows)
      ar <- ar[round(seq(1, nrow(ar), length.out = spec@max_arrows)), ]
    if (nrow(ar)) {
      len_t <- (max(tt) - min(tt)) / 60; len_p <- 0.09  # in log2 period
      ar$xend <- ar$time + len_t * cos(ar$value)
      ar$yend <- ar$period * 2^(-len_p * sin(ar$value))  # driver lead = up
      p3 <- p3 + ggplot2::geom_segment(
        data = ar,
        ggplot2::aes(x = time, y = period, xend = xend, yend = yend),
        colour = "black", linewidth = 0.55,
        arrow = ggplot2::arrow(length = ggplot2::unit(0.09, "inches")))
    }
    cap <- paste0("Arrows: phase, only inside COI and R2 >= ",
                  spec@phase_min_coherence,
                  " (right = in phase; up = driver leads). ",
                  if (!is.null(x$contour_level))
                    x$provenance$contour else
                    "No significance contour (no named null).",
                  " Association, not a causal effect.")
    p3 <- p3 + ggplot2::labs(
      title = "3. Coherence: increments x driver",
      x = sprintf("Time (%s)", x$unit),
      y = sprintf("Period (%s, log2)", x$unit),
      caption = paste(strwrap(cap, width = 62), collapse = "\n")) +
      gf_theme_publication()
  } else {
    p3 <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5,
                        label = "No driver supplied:\ncoherence panel empty") +
      ggplot2::labs(title = "3. Coherence: increments x driver") +
      gf_theme_publication()
  }
  glob <- rowMeans(ifelse(x$cwt$coi_valid, x$cwt$power, NA), na.rm = TRUE)
  d4 <- data.frame(period = per, power = glob)
  peak <- per[which.max(glob)]
  p4 <- ggplot2::ggplot(d4, ggplot2::aes(x = period, y = power)) +
    ggplot2::geom_line(colour = "#0072B2", linewidth = 0.8) +
    ggplot2::geom_point(colour = "#0072B2", size = 1.4) +
    ggplot2::scale_x_continuous(trans = "log2") +
    ggplot2::labs(title = "4. Global spectrum (COI-valid mean power)",
                  x = sprintf("Period (%s, log2)", x$unit),
                  y = "Mean normalised power",
                  caption = sprintf("Peak period: %s %s.", format(round(peak, 2L)), x$unit)) +
    gf_theme_publication()
  alt <- sprintf(paste0(
    "Four-panel exploratory wavelet figure of germination increments ",
    "(n = %d intervals, dt = %s %s, Morlet omega0 = 6). Panel 1: ",
    "increments. Panel 2: CWT power, period %s-%s %s on a log2 axis, ",
    "grey cone of influence. Panel 3: %s. Panel 4: global spectrum, ",
    "peak period %s %s. Colour: %s; colour is never the only ",
    "encoding (COI shading and boundary, black arrows/contour, text ",
    "declarations). %s"),
    n, format(spec@dt), x$unit, format(round(min(per), 2L)),
    format(round(max(per), 2L)), x$unit,
    if (is.null(x$coherence)) "no driver, coherence panel empty"
    else sprintf("coherence on fixed [0, 1] scale with phase arrows inside the COI where R2 >= %s%s",
                 spec@phase_min_coherence,
                 if (is.null(x$contour_level)) ", no significance contour (no named null)"
                 else sprintf(", black pointwise 95%% contour under the %s null", spec@null)),
    format(round(peak, 2L)), x$unit, spec@color_label,
    if (x$descriptive) "Descriptive only: fewer than 32 intervals."
    else "Exploratory: association is not a causal effect.")
  fig <- list(panels = list(p1, p2, p3, p4), alt_text = alt,
              provenance = x$provenance, spec = spec, peak_period = peak)
  class(fig) <- "germinaFlow_wavelet_figure"
  attr(fig, "gf_alt_text") <- alt
  attr(fig, "gf_plot_info") <- list(colour = spec@color_label,
                                    provenance = x$provenance)
  fig
}

#' @keywords internal
#' @noRd
#' @export
print.germinaFlow_wavelet_figure <- function(x, ...) {
  grid::grid.newpage()
  vp <- function(r, c) grid::viewport(layout.pos.row = r, layout.pos.col = c)
  grid::pushViewport(grid::viewport(
    layout = grid::grid.layout(2L, 2L)))
  print(x$panels[[1L]], vp = vp(1L, 1L)); print(x$panels[[2L]], vp = vp(1L, 2L))
  print(x$panels[[3L]], vp = vp(2L, 1L)); print(x$panels[[4L]], vp = vp(2L, 2L))
  grid::popViewport()
  invisible(x)
}

#' Save the wavelet figure at 600 dpi with an alt-text sidecar
#' @keywords internal
#' @noRd
gf_wavelet_save <- function(fig, file, width = 10, height = 7.5,
                            dpi = 600) {
  grDevices::png(file, width = width, height = height, units = "in",
                 res = dpi, bg = "white")
  on.exit(grDevices::dev.off())
  print(fig)
  sidecar <- sub("\\.png$", ".alt.txt", file)
  writeLines(fig$alt_text, sidecar)
  invisible(c(file = file, alt = sidecar))
}

#' Exploratory wavelet analysis of germination increments
#'
#' Morlet continuous wavelet transform (CWT) of germination
#' \strong{increments} (germinated per inspection interval) and,
#' when a \code{driver} series is supplied, wavelet coherence and
#' phase between increments and driver. This is an exploratory,
#' descriptive time--frequency route for high-frequency series; it
#' complements, and never replaces, the design-aware inference in
#' [GF_indices()]/[GF_tte()].
#'
#' @details
#' Domain guardrails are enforced, not advisory. Cumulative
#' germination curves are not wavelet input: a short monotone
#' cumulative series has no defensible time--frequency structure, so
#' \code{input = "cumulative"} -- and any series that looks
#' cumulative -- is an error asking for increments (e.g.
#' \code{diff(cumulative)}). Series with fewer than 32 intervals are
#' descriptive only (warning; significance contours refused). A
#' significance contour exists only under a named null model
#' (\code{null = "ar1"} or \code{"phase_randomized"}, pointwise 95\%
#' from surrogates, multiplicity declared in the provenance); without
#' a named null it is refused, never drawn from an unnamed default.
#' Association/precedence is never reported as a causal effect.
#'
#' The engine is a Morlet (\eqn{\omega_0 = 6}) CWT by FFT convolution
#' (Torrence & Compo 1998) in base R; coherence uses time-and-scale
#' smoothing of the cross-spectrum (Grinsted et al. 2004). The
#' specification (dt, null, seed, phase threshold, colour) is carried
#' in an S7 object, so the \pkg{S7} package (>= 0.2.2, in
#' \code{Suggests}) is required; its absence is a clear error, with
#' no silent fallback. With \code{figure = TRUE} (default) the
#' standard four-panel figure (increments; CWT power; coherence with
#' mandatory phase arrows inside the cone of influence where
#' \eqn{R^2} reaches \code{phase_min_coherence}; global spectrum) is
#' built in the agriWaveInfer graphics pattern -- \pkg{ggplot2}
#' >= 4.0.5 checked at runtime for this module, period on a log2 axis
#' limited to \eqn{[2\,dt, n\,dt/3]}, COI always shaded with boundary,
#' alt text generated from what is drawn -- and returned as
#' \code{$figure}; print it with \code{print(fit$figure)}. Colour
#' accepts a single colour (name/hex) or classic/modern palettes
#' under the [GF_plot()] safeguards (no silent recycling,
#' monotone luminance, coherence fixed to [0, 1], colour never the
#' only encoding, choice recorded and declared in the alt text);
#' the default is magma power + blue coherence ramp.
#'
#' @param increments Numeric series of germination increments
#'   (germinated per inspection interval) or another high-frequency
#'   series; at least 16 finite, non-constant values.
#' @param driver Optional numeric driver series (e.g. temperature)
#'   of the same length, for coherence/phase.
#' @param dt Sampling interval between successive values, in
#'   \code{unit}s (default 1).
#' @param unit Time unit label for axes/provenance
#'   (default \code{"intervals"}).
#' @param input Declared input kind: \code{"increments"} (default)
#'   or \code{"cumulative"} (an error: supply increments instead).
#' @param null Named null model for the significance contour:
#'   \code{"none"} (default), \code{"ar1"} or
#'   \code{"phase_randomized"}.
#' @param contour Draw/compute the pointwise 95\% coherence
#'   significance contour; requires a named \code{null}, a
#'   \code{driver} and at least 32 intervals.
#' @param n_surrogates Number of surrogate series for the contour
#'   (>= 99; default 199).
#' @param seed Seed for surrogate generation (recorded in the
#'   provenance; default 20261228).
#' @param color Single colour (name/hex) or palette name for the
#'   figure, under the [GF_plot()] colour safeguards;
#'   \code{NULL} (default) is magma power + blue coherence ramp.
#' @param phase_min_coherence Minimum coherence \eqn{R^2} for phase
#'   arrows to be drawn inside the COI (default 0.5).
#' @param max_arrows Maximum number of phase arrows drawn
#'   (default 400).
#' @param ci If \code{TRUE}, add bootstrap confidence intervals
#'   (\code{$ci}) for the global-spectrum peak period and, with a
#'   driver, max coherence inside the COI (in \code{ci_band} when
#'   declared), its period, phase and implied lead. Circular
#'   moving-block bootstrap resampling increments and driver jointly
#'   (same blocks, phase preserved), or whole experimental units when
#'   \code{unit_series} is supplied. Percentile intervals; the peak
#'   period interval is on the discrete period grid. Default
#'   \code{FALSE} (0.7.0 behaviour).
#' @param B_ci Bootstrap replicates for \code{ci} (>= 99; default 199).
#' @param ci_level Confidence level (default 0.95).
#' @param ci_band Optional declared period band \code{c(lower, upper)}
#'   (in \code{unit}s) restricting the max-coherence estimand.
#' @param block_length Moving-block length in intervals; default
#'   \code{max(4, 2 * round(n^(1/3)))}.
#' @param unit_series Optional units x time matrix of per-unit
#'   increments; when supplied, whole units are resampled and the
#'   unit mean analysed (driver fixed) instead of time blocks.
#' @param figure If \code{TRUE} (default), build the four-panel
#'   figure and return it as \code{$figure}; if \code{FALSE},
#'   \code{$figure} is \code{NULL} and no \pkg{ggplot2} version
#'   check is made.
#'
#' @return An object of class \code{germinaFlow_wavelet}: list with
#'   \code{spec} (S7 specification), \code{increments},
#'   \code{driver}, \code{unit}, \code{cwt} (wavelet coefficients,
#'   power, periods, scales, COI validity), \code{descriptive}
#'   (fewer than 32 intervals), \code{coherence} (\eqn{R^2} and phase,
#'   or \code{NULL} without a driver), \code{contour_level}
#'   (pointwise 95\% level under the named null, or \code{NULL}),
#'   \code{provenance} (mother, period range, padding, COI, null,
#'   seed, phase convention, colour, exploratory flag) and
#'   \code{ci} (bootstrap CI table/replicates/method, or \code{NULL}),
#'   \code{figure} (a \code{germinaFlow_wavelet_figure} with four
#'   \pkg{ggplot2} \code{panels}, \code{alt_text} and
#'   \code{peak_period}, or \code{NULL} when \code{figure = FALSE}).
#'
#' @references
#' Torrence, C. & Compo, G. P. (1998). A practical guide to wavelet
#' analysis. \emph{Bulletin of the American Meteorological Society}
#' 79(1): 61--78.
#'
#' Grinsted, A., Moore, J. C. & Jevrejeva, S. (2004). Application of
#' the cross wavelet transform and wavelet coherence to geophysical
#' time series. \emph{Nonlinear Processes in Geophysics} 11(5/6):
#' 561--566.
#'
#' @examples
#' ## Planted 24 h cycle, driver leading increments by 3 h.
#' ## figure = FALSE keeps the example fast; the default
#' ## figure = TRUE returns the four-panel figure in $figure.
#' if (requireNamespace("S7", quietly = TRUE)) {
#'   set.seed(1)
#'   tt <- 0:239
#'   driver <- sin(2 * pi * tt / 24) + rnorm(240, 0, 0.3)
#'   inc <- pmax(0, round(6 + 4 * sin(2 * pi * (tt - 3) / 24) +
#'                          rnorm(240, 0, 1)))
#'   w <- GF_wavelet(inc, driver, dt = 1, unit = "hours",
#'                   figure = FALSE)
#'   w
#' }
#'
#' @export
GF_wavelet <- function(increments, driver = NULL, dt = 1,
                       unit = "intervals",
                       input = c("increments", "cumulative"),
                       null = c("none", "ar1", "phase_randomized"),
                       contour = FALSE, n_surrogates = 199L,
                       seed = 20261228L, color = NULL,
                       phase_min_coherence = 0.5, max_arrows = 400L,
                       figure = TRUE, ci = FALSE, B_ci = 199L,
                       ci_level = 0.95, ci_band = NULL,
                       block_length = NULL, unit_series = NULL) {
  if (!is.logical(figure) || length(figure) != 1L || is.na(figure))
    stop("`figure` must be TRUE or FALSE.", call. = FALSE)
  out <- gf_wavelet(increments, driver = driver, dt = dt, unit = unit,
                    input = input, null = null, contour = contour,
                    n_surrogates = n_surrogates, seed = seed,
                    color = color,
                    phase_min_coherence = phase_min_coherence,
                    max_arrows = max_arrows)
  out["ci"] <- list(if (isTRUE(ci))
    gf_wavelet_ci(increments, driver, dt, band = ci_band, B = B_ci,
                  level = ci_level, seed = seed,
                  block_length = block_length,
                  unit_series = unit_series) else NULL)
  if (isTRUE(ci)) out$provenance$ci <- out$ci$method
  out["figure"] <- list(if (figure) gf_wavelet_plot(out, color = color)
                        else NULL)
  out
}

#' @export
print.germinaFlow_wavelet <- function(x, ...) {
  cat("germinaFlow exploratory wavelet (Morlet CWT of increments)\n")
  cat(sprintf("  n = %d intervals | dt = %g %s | period range %g-%g %s\n",
              x$cwt$n, x$spec@dt, x$unit,
              min(x$cwt$periods), max(x$cwt$periods), x$unit))
  glob <- rowMeans(ifelse(x$cwt$coi_valid, x$cwt$power, NA),
                   na.rm = TRUE)
  cat(sprintf("  global-spectrum peak period: %g %s\n",
              x$cwt$periods[which.max(glob)], x$unit))
  cat(sprintf("  driver/coherence: %s | null: %s | contour: %s\n",
              if (is.null(x$coherence)) "none" else "yes",
              x$provenance$null,
              if (is.null(x$contour_level)) "none" else
                "pointwise 95% (named null)"))
  if (isTRUE(x$descriptive))
    cat("  DESCRIPTIVE ONLY: fewer than 32 intervals.\n")
  if (!is.null(x$ci)) {
    cat(sprintf("  bootstrap CIs (%s, B = %d):\n", x$ci$method, x$ci$table$B[1]))
    for (i in seq_len(nrow(x$ci$table)))
      cat(sprintf("    %s = %g [%g, %g]\n", x$ci$table$estimand[i],
                  x$ci$table$estimate[i], x$ci$table$ci_lower[i],
                  x$ci$table$ci_upper[i]))
  }
  cat(sprintf("  colour: %s\n", x$provenance$colour))
  cat(if (!is.null(x$figure))
    "  Four-panel figure in $figure (print(x$figure) to draw).\n"
  else "  No figure (figure = FALSE).\n")
  cat("  Exploratory: association is not a causal effect.\n")
  invisible(x)
}
