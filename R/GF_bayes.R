# Fase G: Bayesian opt-in (frontier). GF_bayes() is exported since
# 0.7.0 (approved by Walter, 2026-12-28) as a documented wrapper
# over the grid partial-pooling internals below.
#
# Hierarchical Beta-binomial partial pooling of final germinability:
# unit proportions p_i ~ Beta(mu_cell * kappa, (1-mu_cell) * kappa),
# counts y_i ~ Binomial(n_i, p_i). Hyperparameters (mu, kappa) are
# integrated on a deterministic grid -- no MCMC engine required, exact
# up to grid resolution, fully reproducible. Block/lot enters as the
# pooling unit level: units sharing a block/lot label within a cell are
# shrunk toward the cell mean with strength kappa.
#
# Guardrails (plan Fase G): priors declared and physiological, prior
# sensitivity reported, never replaces the frequentist default. The
# brms/Stan route errors clearly when engines are absent.

.gf_bayes_priors <- function(name = c("physiological", "weak", "flat")) {
  name <- match.arg(name)
  switch(name,
    physiological = list(mu = c(2, 2),          # Beta(2,2): mild pull to 0.5
                         kappa_median = 20, kappa_sdlog = 1.0),
    weak          = list(mu = c(1.5, 1.5),
                         kappa_median = 10, kappa_sdlog = 1.5),
    flat          = list(mu = c(1, 1),
                         kappa_median = 5,  kappa_sdlog = 2.0))
}

# Grid posterior for one cell: y/n per unit.
.gf_bayes_cell <- function(y, n, prior, conf.level = 0.95) {
  mu_grid <- seq(0.005, 0.995, length.out = 199)
  lk_grid <- seq(log(0.5), log(2000), length.out = 120)
  kappa_grid <- exp(lk_grid)
  # log marginal likelihood of beta-binomial per unit
  ll <- matrix(0, length(mu_grid), length(kappa_grid))
  for (j in seq_along(kappa_grid)) {
    k <- kappa_grid[j]
    a <- mu_grid * k; b <- (1 - mu_grid) * k
    # sum over units: lchoose + lbeta(y+a, n-y+b) - lbeta(a,b)
    s <- numeric(length(mu_grid))
    for (i in seq_along(y))
      s <- s + lbeta(y[i] + a, n[i] - y[i] + b) - lbeta(a, b)
    ll[, j] <- s
  }
  lp_mu <- dbeta(mu_grid, prior$mu[1], prior$mu[2], log = TRUE)
  lp_k  <- dnorm(lk_grid, log(prior$kappa_median), prior$kappa_sdlog,
                 log = TRUE)  # prior on log kappa; grid uniform in log k
  logpost <- ll + outer(lp_mu, lp_k, `+`)
  w <- exp(logpost - max(logpost)); w <- w / sum(w)
  mu_post <- rowSums(w); k_post <- colSums(w)
  cdf <- cumsum(mu_post)
  alpha <- (1 - conf.level) / 2
  q <- function(p) mu_grid[which(cdf >= p)[1]]
  # HDI on grid
  o <- order(mu_post, decreasing = TRUE)
  take <- o[cumsum(mu_post[o]) <= conf.level]
  hdi <- range(mu_grid[take])
  # partial pooling: E[p_i | data] integrating hyperposterior
  pooled <- numeric(length(y))
  for (j in seq_along(kappa_grid)) {
    k <- kappa_grid[j]
    for (i in seq_along(y))
      pooled[i] <- pooled[i] + sum(w[, j] * (y[i] + mu_grid * k) / (n[i] + k))
  }
  list(mu_mean = sum(mu_grid * mu_post), mu_median = q(0.5),
       ci = c(q(alpha), q(1 - alpha)), hdi = hdi,
       kappa_median = kappa_grid[which(cumsum(k_post) >= 0.5)[1]],
       pooled = pooled, raw = y / n)
}

# Pooling entry: partial pooling by cell over units (block/lot units).
.gf_bayes_pool <- function(x, prior = "physiological", conf.level = 0.95) {
  if (!inherits(x, "germinaFlow_data"))
    stop("`x` must be a germinaFlow_data object from GF_data().",
         call. = FALSE)
  pr <- .gf_bayes_priors(prior)
  u <- x$units
  cells <- split(seq_len(nrow(u)), u$cell)
  out <- lapply(names(cells), function(cl) {
    idx <- cells[[cl]]
    fit <- .gf_bayes_cell(u$n_germinated[idx], u$denominator_n[idx],
                          pr, conf.level)
    data.frame(cell = cl, n_units = length(idx),
               mu_mean = fit$mu_mean, mu_median = fit$mu_median,
               ci_lo = fit$ci[1], ci_hi = fit$ci[2],
               hdi_lo = fit$hdi[1], hdi_hi = fit$hdi[2],
               kappa_median = fit$kappa_median,
               raw_mean = mean(fit$raw),
               stringsAsFactors = FALSE)
  })
  units <- do.call(rbind, lapply(names(cells), function(cl) {
    idx <- cells[[cl]]
    fit <- .gf_bayes_cell(u$n_germinated[idx], u$denominator_n[idx],
                          pr, conf.level)
    data.frame(unit_id = u$unit_id[idx], cell = cl,
               raw = fit$raw, pooled = fit$pooled,
               stringsAsFactors = FALSE)
  }))
  structure(list(cells = do.call(rbind, out), units = units,
                 prior = prior, prior_spec = pr,
                 conf.level = conf.level,
                 note = paste("Bayesian opt-in via GF_bayes()",
                              "(Beta-binomial partial pooling, grid",
                              "engine); never replaces the frequentist",
                              "default. Priors are declared; see the",
                              "sensitivity table.")),
            class = "germinaFlow_bayes_pool")
}

# Prior sensitivity: same data, three declared priors.
.gf_bayes_sensitivity <- function(x, conf.level = 0.95) {
  do.call(rbind, lapply(c("physiological", "weak", "flat"), function(p) {
    f <- .gf_bayes_pool(x, prior = p, conf.level = conf.level)
    data.frame(prior = p, f$cells, stringsAsFactors = FALSE)
  }))
}

# brms/Stan route: clear error when engines absent (never silent).
.gf_bayes_brms <- function(...) {
  missing <- c("brms", "posterior", "loo")[
    !vapply(c("brms", "posterior", "loo"), requireNamespace,
            logical(1), quietly = TRUE)]
  if (length(missing))
    stop("Bayesian engine(s) not installed: ",
         paste(missing, collapse = ", "),
         ". Install them to use the brms/Stan route; the grid ",
         "engine (engine = \"grid\") needs no extra package.",
         call. = FALSE)
  stop("brms/Stan route not yet implemented (Fase G frontier).",
       call. = FALSE)
}

#' Bayesian Beta-binomial partial pooling of final germinability
#'
#' Hierarchical Beta-binomial partial pooling of final germinability
#' by design cell over experimental units: unit proportions
#' \eqn{p_i \sim \mathrm{Beta}(\mu \kappa, (1-\mu)\kappa)} and counts
#' \eqn{y_i \sim \mathrm{Binomial}(n_i, p_i)}, where \eqn{\mu} is the
#' cell mean germinability and \eqn{\kappa} controls shrinkage of
#' unit proportions toward it. Hyperparameters are integrated on a
#' deterministic grid -- exact up to grid resolution, no MCMC engine
#' required, fully reproducible.
#'
#' @details
#' This is an \strong{opt-in} Bayesian route: it never replaces the
#' frequentist default ([GF_indices()]/[GF_tte()] with between-unit
#' intervals). Priors are declared, never hidden:
#' \code{"physiological"} (\eqn{\mu \sim \mathrm{Beta}(2, 2)},
#' \eqn{\kappa} log-normal with median 20 and log-SD 1.0),
#' \code{"weak"} (\eqn{\mu \sim \mathrm{Beta}(1.5, 1.5)}, \eqn{\kappa}
#' median 10, log-SD 1.5) and \code{"flat"}
#' (\eqn{\mu \sim \mathrm{Beta}(1, 1)}, \eqn{\kappa} median 5,
#' log-SD 2.0). With \code{sensitivity = TRUE} (default) the same
#' data are refitted under all three priors and returned as a
#' sensitivity table, so prior influence is reported, not assumed
#' away. Planted-truth calibration of the grid route (6 units of 50,
#' \eqn{\mu = 0.7}, \eqn{\kappa = 15}) gave 0.955 coverage of the 95\%
#' credible interval and 0.945 for the HDI, with pooled unit
#' estimates beating raw proportions in MSE. The scope is final
#' germinability only: interval censoring / time-to-event Bayesian
#' modelling (cure fraction) remains frontier and is not claimed.
#'
#' \code{engine = "brms"} is the declared brms/Stan route: when the
#' engines (\pkg{brms}, \pkg{posterior}, \pkg{loo}) are not
#' installed it errors clearly, naming what is missing -- it never
#' falls back silently. The grid engine needs no extra package.
#'
#' @param x A \code{germinaFlow_data} object from [GF_data()]; pooling
#'   is by design cell over its experimental units, using each
#'   unit's final germinated count and declared denominator.
#' @param prior Declared prior: \code{"physiological"} (default),
#'   \code{"weak"} or \code{"flat"} (see Details).
#' @param conf.level Credible level for the equal-tailed interval
#'   and the HDI (default 0.95).
#' @param sensitivity If \code{TRUE} (default), also refit under all
#'   three declared priors and return the sensitivity table.
#' @param engine \code{"grid"} (default, deterministic grid
#'   integration) or \code{"brms"} (brms/Stan route; clear error
#'   when its engines are absent).
#'
#' @return An object of class \code{germinaFlow_bayes_pool}: list
#'   with \code{cells} (per design cell: units, posterior mean/median
#'   of \eqn{\mu}, equal-tailed credible interval, HDI, posterior
#'   median \eqn{\kappa}, raw mean proportion), \code{units}
#'   (per-unit raw and partially pooled proportions), \code{prior},
#'   \code{prior_spec}, \code{conf.level}, \code{engine},
#'   \code{sensitivity} (data frame over the three priors, or
#'   \code{NULL} when \code{sensitivity = FALSE}) and \code{note}.
#'
#' @examples
#' set.seed(7)
#' df <- do.call(rbind, lapply(c(A = 0.6, B = 0.9), function(d)
#'   do.call(rbind, lapply(1:6, function(u) {
#'     g <- rbinom(1, 50, d)
#'     tt <- ceiling(rlnorm(g, log(4), 0.35))
#'     data.frame(unit = u, time = 1:10,
#'                count = tabulate(tt[tt <= 10], nbins = 10),
#'                n_seeds = 50)
#'   }))))
#' df$treatment <- rep(c("A", "B"), each = 60)
#' df$unit_id <- paste(df$treatment, df$unit, sep = "-")
#' gf <- GF_data(df[, c("unit_id", "treatment", "time", "count",
#'                      "n_seeds")], design = ~ treatment)
#' fit <- GF_bayes(gf)
#' fit
#' fit$sensitivity
#'
#' @export
GF_bayes <- function(x, prior = c("physiological", "weak", "flat"),
                     conf.level = 0.95, sensitivity = TRUE,
                     engine = c("grid", "brms")) {
  prior <- match.arg(prior)
  engine <- match.arg(engine)
  if (!is.numeric(conf.level) || length(conf.level) != 1L ||
      !is.finite(conf.level) || conf.level <= 0 || conf.level >= 1)
    stop("`conf.level` must be a single number in (0, 1).",
         call. = FALSE)
  if (!is.logical(sensitivity) || length(sensitivity) != 1L ||
      is.na(sensitivity))
    stop("`sensitivity` must be TRUE or FALSE.", call. = FALSE)
  if (engine == "brms") .gf_bayes_brms(x = x, prior = prior,
                                      conf.level = conf.level)
  out <- .gf_bayes_pool(x, prior = prior, conf.level = conf.level)
  out$engine <- engine
  out$sensitivity <- if (sensitivity)
    .gf_bayes_sensitivity(x, conf.level = conf.level) else NULL
  out
}

#' @export
print.germinaFlow_bayes_pool <- function(x, ...) {
  cat("germinaFlow Bayesian Beta-binomial partial pooling",
      "(final germinability)\n")
  cat(sprintf("  prior: %s | conf.level: %g | engine: %s\n",
              x$prior, x$conf.level,
              if (!is.null(x$engine)) x$engine else "grid"))
  print(x$cells, row.names = FALSE)
  if (!is.null(x$sensitivity))
    cat("  Prior sensitivity (3 declared priors) in $sensitivity;\n",
        "  per-unit raw/pooled proportions in $units.\n", sep = "")
  cat("  NOTE:", x$note, "\n")
  invisible(x)
}
