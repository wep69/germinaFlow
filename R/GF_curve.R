#' Descriptive four-parameter Hill curve (least squares, with caveat)
#'
#' Fits the four-parameter Hill/log-logistic curve
#' \eqn{y(t) = c + (d-c)/(1+\exp(-b(\log t - \log e)))} by least
#' squares to the mean cumulative germination proportion of each
#' design cell, for comparability with the older literature (e.g. the
#' Hill fit in \pkg{germinationmetrics}).
#'
#' @details
#' \strong{This is description, not inference.} Least squares on
#' cumulative totals ignores interval censoring and the
#' never-germinating fraction as a censoring mechanism: cumulative
#' points contain the previous ones, so they are not independent
#' observations, residuals are correlated, and \eqn{d} here is a curve
#' asymptote fitted to what was seen, not an identified germinable
#' fraction. A warning to that effect is issued on every call and the
#' caveat is recorded in the object. For inference use [GF_tte()]
#' (interval-censored time-to-event with a cure fraction) and
#' [GF_indices()] for classical indices with between-unit intervals.
#'
#' Fitting uses \code{\link[stats]{nls}} (port algorithm, bounded:
#' \eqn{0 \le c \le 0.5}, \eqn{0 \le d \le 1}, \eqn{b > 0},
#' \eqn{e > 0}) on cell-mean cumulative proportions (equal weight per
#' experimental unit), from several starting values; the best
#' converged fit by residual sum of squares is kept. A cell with no
#' germination, or where no start converges, returns \code{NA}
#' estimands with a recorded reason instead of a fabricated curve.
#' Optional bootstrap intervals resample experimental units within the
#' cell and refit; they describe between-unit variation of the
#' descriptive curve, not censoring-correct uncertainty.
#'
#' @param x A \code{germinaFlow_data} object from [GF_data()].
#' @param B Bootstrap resamples for descriptive intervals (default 0:
#'   point description only).
#' @param seed Optional bootstrap seed; recorded, RNG state restored.
#' @param conf.level Confidence level for bootstrap intervals.
#'
#' @return An object of class \code{germinaFlow_curve}: list with
#'   \code{estimands} (per cell: lower asymptote \code{c}, upper
#'   asymptote \code{d}, slope \code{b}, midpoint \code{e} -- the time
#'   at which the curve reaches \eqn{(c+d)/2} -- fitted
#'   \eqn{P(t_{end})}, RSS, convergence and failure reason, plus
#'   bootstrap intervals when requested), \code{curves} (observed
#'   cell-mean cumulative proportions and fitted values),
#'   \code{caveat} (the recorded descriptive-only warning),
#'   \code{boot} bookkeeping and \code{design}.
#'
#' @references
#' El-Kassaby, Y. A. et al. (2008). Seed germination: mathematical
#' representation and parameters extraction. (Hill function fitting
#' as used by \pkg{germinationmetrics}; see that package's
#' documentation.)
#'
#' Onofri, A., Gresta, F. & Tei, F. (2010). A new method for the
#' analysis of germination and emergence data of weed species.
#' \emph{Weed Research} 50(3): 187--198.
#' \doi{10.1111/j.1365-3180.2010.00776.x}
#'
#' @examples
#' ## ---- Example 1 (ecological / dormancy): descriptive Hill curves
#' ## per treatment; compare with GF_tte() for inference on d.
#' set.seed(20261214)
#' eco <- do.call(rbind, lapply(
#'   c(control = 0.25, scarified = 0.80, GA = 0.65), function(d)
#'   do.call(rbind, lapply(1:6, function(u) {
#'     g <- rbinom(1, 25, d)
#'     tt <- ceiling(rlnorm(g, log(5), 0.4))
#'     data.frame(unit = u, time = 1:14,
#'                count = tabulate(tt[tt <= 14], nbins = 14), n_seeds = 25)
#'   }))))
#' eco$treatment <- rep(c("control", "scarified", "GA"), each = 6 * 14)
#' eco$unit_id <- paste(eco$treatment, eco$unit, sep = "-")
#' gf_eco <- GF_data(eco[, c("unit_id", "treatment", "time", "count",
#'                           "n_seeds")], design = ~ treatment)
#' GF_curve(gf_eco)
#'
#' ## ---- Example 2 (agronomic): lots x treatment factorial in blocks;
#' ## one descriptive curve per design cell, bootstrap over the 5
#' ## block units of each cell (descriptive intervals only).
#' set.seed(7)
#' agro <- do.call(rbind, lapply(1:5, function(b)
#'   do.call(rbind, lapply(c("lotA", "lotB"), function(lot)
#'     do.call(rbind, lapply(c("untreated", "primed"), function(tr) {
#'       d <- if (lot == "lotA") 0.92 else 0.78
#'       if (tr == "primed") d <- min(0.99, d + 0.05)
#'       g <- rbinom(1, 50, d)
#'       tt <- ceiling(rlnorm(g, log(if (tr == "primed") 3 else 4.5), 0.35))
#'       data.frame(unit_id = paste(b, lot, tr, sep = "-"), block = b,
#'                  lot = lot, treatment = tr, time = 1:10,
#'                  count = tabulate(tt[tt <= 10], nbins = 10),
#'                  n_seeds = 50)
#'     }))))))
#' GF_curve(GF_data(agro, design = ~ block + lot * treatment),
#'          B = 99, seed = 1)
#'
#' ## ---- Example 3 (diagnostic, known truth): A: d = 0.60, median
#' ## 4 d; B: d = 0.90, median 7 d. The descriptive asymptote and
#' ## midpoint should be near the truth here because the assay is
#' ## long enough to plateau -- in a short assay they would not be,
#' ## which is exactly the recorded caveat.
#' set.seed(99)
#' diag <- do.call(rbind, lapply(list(A = c(0.60, 4), B = c(0.90, 7)),
#'   function(p) do.call(rbind, lapply(1:8, function(u) {
#'     g <- rbinom(1, 50, p[1])
#'     tt <- ceiling(rlnorm(g, log(p[2]), 0.35))
#'     data.frame(unit = u, time = 1:12,
#'                count = tabulate(tt[tt <= 12], nbins = 12), n_seeds = 50)
#'   }))))
#' diag$treatment <- rep(c("A", "B"), each = 8 * 12)
#' diag$unit_id <- paste(diag$treatment, diag$unit, sep = "-")
#' GF_curve(GF_data(diag[, c("unit_id", "treatment", "time", "count",
#'                           "n_seeds")], design = ~ treatment))
#'
#' @export
GF_curve <- function(x, B = 0L, seed = NULL, conf.level = 0.95) {
  .gf_assert_data(x, "GF_curve")
  if (conf.level <= 0 || conf.level >= 1)
    stop("`conf.level` must be in (0, 1).", call. = FALSE)
  if (length(B) != 1L || is.na(B) || B < 0)
    stop("`B` must be a single non-negative integer.", call. = FALSE)
  B <- as.integer(B)
  caveat <- paste0(
    "GF_curve() is descriptive only: least squares on cumulative ",
    "totals ignores interval censoring and the never-germinating ",
    "fraction, cumulative points are not independent, and the ",
    "asymptote d is not an identified germinable fraction. ",
    "Use GF_tte() for inference.")
  warning(caveat, call. = FALSE)

  units <- x$units; treatment <- x$design$treatment
  cells <- x$design$cells$cell
  last_time <- max(x$meta$inspection_times)
  cum_prop <- .gf_cum_prop_by_unit(x)

  fit_cell <- function(unit_ids) {
    sub <- cum_prop[cum_prop$unit_id %in% unit_ids, , drop = FALSE]
    agg <- stats::aggregate(prop ~ time, data = sub, FUN = mean)
    names(agg) <- c("t", "y")
    list(agg = agg, fit = .gf_hill_fit(agg$t, agg$y, last_time))
  }

  if (B > 0L && !is.null(seed)) {
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      old_seed <- get(".Random.seed", envir = .GlobalEnv)
      on.exit(assign(".Random.seed", old_seed, envir = .GlobalEnv),
              add = TRUE)
    } else on.exit(rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
    set.seed(seed)
  }

  est_rows <- list(); curve_rows <- list(); boot_failed <- 0L
  for (cell in cells) {
    ids <- units$unit_id[units$cell == cell]
    res <- fit_cell(ids)
    f <- res$fit
    row <- x$design$cells[x$design$cells$cell == cell, , drop = FALSE]
    row$c <- f$par[["c"]]; row$d <- f$par[["d"]]
    row$b <- f$par[["b"]]; row$e <- f$par[["e"]]
    row$P_end <- if (is.finite(f$par[["d"]]))
      .gf_hill(last_time, f$par) else NA_real_
    row$rss <- f$rss; row$n_points <- nrow(res$agg)
    row$n_units <- length(ids)
    row$converged <- f$converged; row$reason <- f$reason
    for (nm in c("d", "e", "b")) {
      row[[paste0(nm, "_lower")]] <- NA_real_
      row[[paste0(nm, "_upper")]] <- NA_real_
    }
    if (B > 0L && f$converged && length(ids) >= 2L) {
      reps <- matrix(NA_real_, B, 3L, dimnames = list(NULL, c("d", "e", "b")))
      for (i in seq_len(B)) {
        drawn <- sample(ids, length(ids), replace = TRUE)
        ## duplicated units must count multiply: rebuild with weights
        sub <- do.call(rbind, lapply(drawn, function(u)
          cum_prop[cum_prop$unit_id == u, , drop = FALSE]))
        agg <- stats::aggregate(prop ~ time, data = sub, FUN = mean)
        fb <- .gf_hill_fit(agg$time, agg$prop, last_time, start_par = f$par)
        if (fb$converged) reps[i, ] <- fb$par[c("d", "e", "b")]
      }
      boot_failed <- boot_failed + sum(!stats::complete.cases(reps))
      ok <- stats::complete.cases(reps)
      if (sum(ok) >= 20L) {
        a <- (1 - conf.level) / 2
        for (nm in c("d", "e", "b")) {
          qs <- quantile(reps[ok, nm], probs = c(a, 1 - a),
                         names = FALSE, type = 7)
          row[[paste0(nm, "_lower")]] <- qs[1]
          row[[paste0(nm, "_upper")]] <- qs[2]
        }
      }
    }
    est_rows[[length(est_rows) + 1L]] <- row
    cr <- data.frame(cell = cell, t = res$agg$t, observed = res$agg$y,
                     fitted = if (f$converged) .gf_hill(res$agg$t, f$par)
                              else NA_real_,
                     stringsAsFactors = FALSE)
    curve_rows[[length(curve_rows) + 1L]] <- cr
  }
  estimands <- do.call(rbind, est_rows); rownames(estimands) <- NULL
  curves <- do.call(rbind, curve_rows); rownames(curves) <- NULL
  structure(
    list(estimands = estimands, curves = curves, caveat = caveat,
         boot = list(B = B, seed = seed, conf.level = conf.level,
                     B.failed = boot_failed),
         denominator = x$denominator, design = x$design,
         last_time = last_time, call = match.call()),
    class = "germinaFlow_curve")
}

#' @export
print.germinaFlow_curve <- function(x, ...) {
  cat("germinaFlow descriptive Hill curve (least squares on cumulative",
      " proportions)\n")
  cols <- intersect(c("cell", "c", "d", "b", "e", "P_end", "rss",
                      "converged", "d_lower", "d_upper", "e_lower",
                      "e_upper"), names(x$estimands))
  print(x$estimands[, cols, drop = FALSE], row.names = FALSE)
  cat("  CAVEAT:", x$caveat, "\n")
  invisible(x)
}

## ---- internal -----------------------------------------------------------

.gf_cum_prop_by_unit <- function(x) {
  finite <- x$intervals[is.finite(x$intervals$t_end), , drop = FALSE]
  do.call(rbind, lapply(split(finite, finite$unit_id), function(z) {
    z <- z[order(z$t_end), , drop = FALSE]
    denom <- x$units$denominator_n[x$units$unit_id == z$unit_id[1L]]
    data.frame(unit_id = z$unit_id, time = z$t_end,
               prop = cumsum(z$count) / denom, stringsAsFactors = FALSE)
  }))
}

.gf_hill <- function(t, par)
  par[["c"]] + (par[["d"]] - par[["c"]]) /
    (1 + exp(-par[["b"]] * (log(t) - log(par[["e"]]))))

.gf_hill_fit <- function(t, y, last_time, start_par = NULL) {
  fail <- function(reason) list(
    par = c(c = NA_real_, d = NA_real_, b = NA_real_, e = NA_real_),
    rss = NA_real_, converged = FALSE, reason = reason)
  if (length(t) < 4L) return(fail("fewer than four inspection times"))
  if (max(y) <= 0) return(fail("no germination in this cell"))
  d0 <- min(max(max(y), 0.05), 0.99)
  e0 <- t[which(y >= 0.5 * max(y))[1L]]
  if (!is.finite(e0) || e0 <= 0) e0 <- stats::median(t)
  best <- NULL
  starts <- if (!is.null(start_par) && all(is.finite(start_par)))
    list(c(b = start_par[["b"]], e = start_par[["e"]],
           d = start_par[["d"]], c0 = start_par[["c"]]))
  else lapply(c(1, 2, 4), function(b0) NULL) # placeholder, expanded below
  if (is.null(start_par) || !all(is.finite(start_par))) {
    starts <- list()
    for (b0 in c(1, 2, 4)) for (ee in unique(c(e0, e0 / 2, e0 * 1.5)))
      starts[[length(starts) + 1L]] <- c(b = b0, e = ee, d = d0, c0 = 0)
  }
  for (st in starts) { b0 <- st[["b"]]; ee <- st[["e"]]
    fit <- tryCatch(
      stats::nls(y ~ c0 + (d - c0) / (1 + exp(-b * (log(t) - log(e)))),
                 start = list(c0 = st[["c0"]], d = st[["d"]], b = b0, e = ee),
                 lower = c(c0 = 0, d = 0, b = 0.01, e = min(t) / 10),
                 upper = c(c0 = 0.5, d = 1, b = 50, e = last_time * 10),
                 algorithm = "port",
                 control = stats::nls.control(maxiter = 200,
                                              warnOnly = TRUE)),
      error = function(e) NULL)
    if (is.null(fit)) next
    rss <- sum(stats::residuals(fit)^2)
    if (is.null(best) || rss < best$rss)
      best <- list(par = c(c = unname(coef(fit)[["c0"]]),
                           d = unname(coef(fit)[["d"]]),
                           b = unname(coef(fit)[["b"]]),
                           e = unname(coef(fit)[["e"]])),
                   rss = rss, converged = isTRUE(fit$convInfo$isConv),
                   reason = "")
  }
  if (is.null(best))
    return(fail("nls did not converge from any starting value"))
  if (!best$converged) best$reason <- "nls stopped without full convergence"
  best
}
