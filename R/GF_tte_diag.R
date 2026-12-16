#' Independent diagnostic: Turnbull NPMLE and no-cure AFT via survival
#'
#' Cross-checks a germination assay with two engines that share no
#' code with [GF_tte()]'s \pkg{drcte} fit: the Turnbull nonparametric
#' maximum likelihood estimator (NPMLE) for interval-censored data
#' and a parametric accelerated failure time (AFT) model, both from
#' \pkg{survival} (an \code{Imports} dependency, so this diagnostic
#' works even when the suggested \pkg{drcte} is absent). It is a
#' diagnostic, not a replacement analysis.
#'
#' @details
#' Per design cell: the Turnbull estimator
#' (\code{\link[survival]{survfit}} on
#' \code{Surv(t_start, t_end, type = "interval2")} with counts as
#' weights) gives a model-free cumulative germination curve; its value
#' at the last inspection and its median (when the curve crosses 50\%
#' of the denominator) are reported. The AFT model
#' (\code{\link[survival]{survreg}}, cluster-robust by experimental
#' unit) has \strong{no never-germinating fraction}: its curve tends
#' to 1 as \eqn{t \to \infty}, so when a real cure fraction exists it
#' must compromise -- typically inflating the median and scale to
#' accommodate the plateau, and it cannot estimate \eqn{d} at all.
#' Comparing its implied \eqn{P(t_{end})} and median against the
#' Turnbull curve and against [GF_tte()]'s \eqn{d}, \eqn{e} and
#' \eqn{P(t_{end})} is the point: agreement supports the parametric
#' cure model; a Turnbull plateau well below 1 with an AFT median far
#' beyond the assay is the signature of a cure fraction the AFT is
#' absorbing into its tail.
#'
#' Removals follow the same declared rule as [GF_tte()]
#' (\code{removals = "censor"} default).
#'
#' @param x A \code{germinaFlow_data} object from [GF_data()].
#' @param dist AFT distribution: \code{"lognormal"} (default),
#'   \code{"loglogistic"} or \code{"weibull"}.
#' @param times Times at which to report the Turnbull curve (default:
#'   all inspection times).
#' @param removals Meaning of removed seeds, as in [GF_tte()].
#'
#' @return An object of class \code{germinaFlow_tte_diag}: list with
#'   \code{summary} (per cell: observed final fraction, Turnbull
#'   \eqn{F(t_{end})} and median, AFT median, scale and
#'   \eqn{P(t_{end})}, with the no-cure caveat), \code{turnbull}
#'   (curve values at \code{times}), the per-cell \code{survfit} and
#'   \code{survreg} objects, \code{caveat} and \code{design}.
#'
#' @references
#' Turnbull, B. W. (1976). The empirical distribution function with
#' arbitrarily grouped, censored and truncated data. \emph{Journal of
#' the Royal Statistical Society B} 38(3): 290--295.
#' \doi{10.1111/j.2517-6161.1976.tb01597.x}
#'
#' Therneau, T. M. (2024). \pkg{survival}: Survival Analysis. R package.
#'
#' @examples
#' ## ---- Example 1 (ecological / dormancy): the control plateaus
#' ## near 25% -- Turnbull shows it, the no-cure AFT cannot.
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
#' GF_tte_diag(gf_eco)
#'
#' ## ---- Example 2 (agronomic): lots x treatment factorial in
#' ## blocks; diagnostic per design cell (blocks pooled here -- this
#' ## is a cross-check, the design-aware fit is GF_tte()).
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
#' GF_tte_diag(GF_data(agro, design = ~ block + lot * treatment),
#'             dist = "loglogistic")
#'
#' ## ---- Example 3 (diagnostic, known truth): A: d = 0.60, median
#' ## 4 d; B: d = 0.90, median 7 d. Turnbull F(end) should be near
#' ## 0.60/0.90; the no-cure AFT median for A is inflated because it
#' ## must reach 100% eventually.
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
#' dg <- GF_tte_diag(GF_data(diag[, c("unit_id", "treatment", "time",
#'                                    "count", "n_seeds")],
#'                           design = ~ treatment))
#' dg
#' dg$turnbull[dg$turnbull$time %in% c(4, 7, 12), ]
#'
#' @export
GF_tte_diag <- function(x, dist = c("lognormal", "loglogistic", "weibull"),
                        times = NULL,
                        removals = c("censor", "nongerminated", "exclude")) {
  .gf_assert_data(x, "GF_tte_diag")
  dist <- match.arg(dist); removals <- match.arg(removals)
  units <- x$units; cells <- x$design$cells$cell
  last_time <- max(x$meta$inspection_times)
  if (is.null(times)) times <- x$meta$inspection_times
  caveat <- paste0(
    "AFT has no never-germinating fraction: its curve tends to 1, ",
    "so with a real cure fraction it inflates median/scale and ",
    "cannot estimate d. Turnbull is model-free but pools units ",
    "within cell. Diagnostic only; see GF_tte() for inference.")
  dat <- .gf_tte_adapter_data(x, units, units$unit_id, removals)
  dat <- dat[dat$count > 0, , drop = FALSE]
  ## restore original unit ids for clustering (adapter renames u1..un
  ## in units order)
  dat$unit_orig <- units$unit_id[as.integer(sub("^u", "", dat$unit_id))]

  summary_rows <- list(); turnbull_rows <- list()
  survfits <- list(); survregs <- list()
  for (cell in cells) {
    sub <- dat[as.character(dat$cell) == cell, , drop = FALSE]
    row <- x$design$cells[x$design$cells$cell == cell, , drop = FALSE]
    ids <- units$unit_id[units$cell == cell]
    row$n_units <- length(ids)
    row$final_frac <- mean(units$n_germinated[units$cell == cell] /
                             units$denominator_n[units$cell == cell])
    sf <- tryCatch(
      survival::survfit(survival::Surv(t_start, t_end, type = "interval2") ~ 1,
                        data = sub, weights = count),
      error = function(e) NULL)
    survfits[[cell]] <- sf
    if (!is.null(sf)) {
      s <- summary(sf, times = sort(unique(c(times, last_time))),
                   extend = TRUE)
      turnbull_rows[[length(turnbull_rows) + 1L]] <- data.frame(
        cell = cell, time = s$time, F_turnbull = 1 - s$surv,
        stringsAsFactors = FALSE)
      row$turnbull_F_end <- 1 - s$surv[s$time == last_time][1L]
      med <- tryCatch(stats::quantile(sf, probs = 0.5)$quantile,
                      error = function(e) NA_real_)
      row$turnbull_median <- if (length(med)) unname(med[1L]) else NA_real_
    } else {
      row$turnbull_F_end <- NA_real_; row$turnbull_median <- NA_real_
    }
    aft <- tryCatch(
      survival::survreg(
        survival::Surv(t_start, t_end, type = "interval2") ~ 1 +
          survival::cluster(unit_orig),
        data = sub, weights = count, dist = dist),
      error = function(e) NULL)
    survregs[[cell]] <- aft
    if (!is.null(aft)) {
      mu <- unname(coef(aft)[1L]); scale <- aft$scale
      row$aft_median <- exp(mu)
      row$aft_scale <- scale
      row$aft_P_end <- .gf_aft_cdf(last_time, mu, scale, dist)
      row$aft_loglik <- aft$loglik[2L]
    } else {
      row$aft_median <- NA_real_; row$aft_scale <- NA_real_
      row$aft_P_end <- NA_real_; row$aft_loglik <- NA_real_
    }
    summary_rows[[length(summary_rows) + 1L]] <- row
  }
  summary_df <- do.call(rbind, summary_rows); rownames(summary_df) <- NULL
  turnbull <- do.call(rbind, turnbull_rows); rownames(turnbull) <- NULL
  structure(
    list(summary = summary_df, turnbull = turnbull,
         survfit = survfits, survreg = survregs, dist = dist,
         removals = removals, caveat = caveat,
         denominator = x$denominator, design = x$design,
         last_time = last_time, call = match.call()),
    class = "germinaFlow_tte_diag")
}

#' @export
print.germinaFlow_tte_diag <- function(x, ...) {
  cat("germinaFlow time-to-event diagnostic (Turnbull NPMLE + no-cure AFT,",
      x$dist, ")\n")
  cols <- intersect(c("cell", "n_units", "final_frac", "turnbull_F_end",
                      "turnbull_median", "aft_median", "aft_scale",
                      "aft_P_end"), names(x$summary))
  print(x$summary[, cols, drop = FALSE], row.names = FALSE)
  cat("  CAVEAT:", x$caveat, "\n")
  invisible(x)
}

.gf_aft_cdf <- function(t, mu, scale, dist) {
  z <- (log(t) - mu) / scale
  switch(dist, lognormal = pnorm(z), loglogistic = plogis(z),
         weibull = 1 - exp(-exp(z)))
}
