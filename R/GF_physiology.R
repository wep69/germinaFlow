## Phase E physiology: Ellis-Roberts viability/longevity and halotime.
## GF_viability() is exported since 0.7.0 (approved by Walter,
## 2026-12-28) as a documented wrapper over gf_viability_fit(); the
## halotime/thermoinhibition helpers remain internal.

## Ellis & Roberts (1980): v = Ki - p/sigma (probit viability),
## log10(sigma) = KE - CW*log10(m) - CH*t - CQ*t^2 (species constants
## KE/CW/CH/CQ supplied by the user -- never invented here).
## Mead & Gray (1999): observed viability = cV * Phi(v), cV in (0,1]
## the proportion of respondent seeds (control viability).
gf_viability_fit <- function(p, viable, n, cV = NULL) {
  stopifnot(length(p) == length(viable), length(p) == length(n),
            all(n > 0), all(viable >= 0), all(viable <= n), all(p >= 0))
  fit_cV <- is.null(cV)
  if (!fit_cV && (cV <= 0 || cV > 1)) stop("`cV` must be in (0, 1].")
  nll <- function(th) {
    Ki <- th[1]; sigma <- exp(th[2])
    cv <- if (fit_cV) stats::plogis(th[3]) else cV
    pr <- pmin(pmax(cv * stats::pnorm(Ki - p / sigma), 1e-10), 1 - 1e-10)
    -sum(stats::dbinom(viable, n, pr, log = TRUE))
  }
  p0 <- viable / n
  Ki0 <- stats::qnorm(min(max(p0[which.min(p)], .01), .99))
  th0 <- c(Ki0, log(max(stats::median(p[p > 0]), 1)))
  if (fit_cV) th0 <- c(th0, stats::qlogis(min(max(max(p0), .5), .999)))
  o <- stats::optim(th0, nll, hessian = TRUE)
  Ki <- o$par[1]; sigma <- exp(o$par[2])
  cv <- if (fit_cV) stats::plogis(o$par[3]) else cV
  warns <- character()
  p50 <- Ki * sigma  # time to 50% of respondent viability (v = 0)
  if (p50 > max(p)) warns <- c(warns, sprintf(
    "p50 (%.1f) extrapolates beyond the longest observed storage period (%.1f); treat as model extrapolation, not observation.",
    p50, max(p)))
  warns <- c(warns,
    "Dormancy can confound viability: ungerminated viable seeds depress observed viability; confirm with a tetrazolium/viability test before interpreting Ki/cV as longevity.")
  structure(list(Ki = Ki, sigma = sigma, cV = cv, p50 = p50,
                 logLik = -o$value, convergence = o$convergence,
                 p_range = range(p), warnings = warns,
                 predict = function(p_new)
                   cv * stats::pnorm(Ki - p_new / sigma)),
            class = "germinaFlow_viability_internal")
}

## Sigma from species constants (Ellis-Roberts improved equation).
## Constants must be supplied from the literature for the species.
gf_viability_sigma <- function(KE, CW, CH, CQ, moisture, temp) {
  if (any(moisture <= 0)) stop("`moisture` (%) must be positive.")
  10^(KE - CW * log10(moisture) - CH * temp - CQ * temp^2)
}

## Halotime (Bakhshandeh et al. 2020), normal base salt concentration:
## P(t) = 1 - Phi((C + theta_halo/t - Cb50)/sigma_Cb).
## Interval-censored binomial MLE on partial counts.
gf_halotime_fit <- function(time_end, count, denom, salt) {
  ## rows: inspection intervals per unit; count germinated in interval,
  ## denom seeds at risk at start (declared denominator), salt constant.
  stopifnot(length(time_end) == length(count),
            length(time_end) == length(salt), all(salt >= 0))
  ## aggregate cumulative by salt x time for a stable likelihood
  key <- paste(salt, time_end)
  cum <- tapply(count, key, sum)
  parts <- strsplit(names(cum), " ", fixed = TRUE)
  C <- as.numeric(vapply(parts, `[`, "", 1))
  tt <- as.numeric(vapply(parts, `[`, "", 2))
  ## cumulative within salt
  ord <- order(C, tt); C <- C[ord]; tt <- tt[ord]; cum <- cum[ord]
  cum <- ave(cum, C, FUN = cumsum)
  dn <- tapply(denom, key, sum)[ord]
  dn <- ave(dn, C, FUN = function(z) z[1])
  nll <- function(th) {
    theta <- exp(th[1]); cb <- th[2]; sg <- exp(th[3])
    pr <- 1 - stats::pnorm((C + theta / tt - cb) / sg)
    pr <- pmin(pmax(pr, 1e-10), 1 - 1e-10)
    -sum(stats::dbinom(round(cum), round(dn), pr, log = TRUE))
  }
  o <- stats::optim(c(log(1), max(C), log(0.1)), nll, hessian = TRUE)
  structure(list(theta_halo = exp(o$par[1]), Cb50 = o$par[2],
                 sigma_Cb = exp(o$par[3]), logLik = -o$value,
                 convergence = o$convergence,
                 predict = function(t, C_new)
                   1 - stats::pnorm((C_new + exp(o$par[1]) / t -
                                       o$par[2]) / exp(o$par[3]))),
            class = "germinaFlow_halotime_internal")
}

## Thermoinhibition (Alvarado & Bradford 2002): above To, Psib(50)
## shifts linearly with temperature at rate Kt. The existing
## hydrothermal_normal_bs engine already implements this shift;
## this helper makes the implied ceiling explicit for diagnostics:
## Tc(g) solves Psib50 + Kt*(Tc-To) = psi for the median fraction.
gf_thermoinhibition_ceiling <- function(Psib50, Kt, To, psi = 0) {
  if (Kt <= 0) return(Inf)  # no supra-optimal inhibition implied
  To + (psi - Psib50) / Kt
}

#' Ellis--Roberts seed viability/longevity with Mead & Gray cV
#'
#' Fits the Ellis & Roberts (1980) viability equation
#' \eqn{v = K_i - p/\sigma} (probit viability \eqn{v} after storage
#' period \eqn{p}) with the Mead & Gray (1999) modification
#' \eqn{\mathrm{observed\ viability} = c_V \Phi(v)}, where
#' \eqn{c_V \in (0, 1]} is the proportion of respondent seeds
#' (control viability). Counts are modelled as binomial, so each
#' storage period contributes \code{viable} out of \code{n} seeds.
#'
#' @details
#' \eqn{K_i} (initial viability on the probit scale), \eqn{\sigma}
#' (the standard deviation of seed deaths in time, in the same units
#' as \code{p}) and, unless fixed through \code{cV}, \eqn{c_V} are
#' estimated by binomial maximum likelihood. \code{p50 = Ki * sigma}
#' is the storage period at which viability falls to half of the
#' respondent fraction (\eqn{v = 0}).
#'
#' The improved Ellis--Roberts equation
#' \eqn{\log_{10}(\sigma) = K_E - C_W \log_{10}(m) - C_H t - C_Q t^2}
#' relates \eqn{\sigma} to seed moisture content \eqn{m} (\%) and
#' storage temperature \eqn{t} (degrees C) through species constants
#' \eqn{K_E, C_W, C_H, C_Q}. Those constants are species-specific and
#' are \strong{never invented or defaulted here}: supply them from
#' the literature for your species via \code{constants}, together
#' with \code{moisture} and \code{temp}, and the implied
#' \code{sigma_constants} is returned alongside the fitted
#' \code{sigma} for comparison. Supplying only part of
#' \code{constants}/\code{moisture}/\code{temp} is an error rather
#' than a silent partial calculation.
#'
#' Two guardrails are always recorded in \code{$warnings} and also
#' signalled with \code{\link[base]{warning}}: (i) dormancy can
#' confound viability -- ungerminated viable seeds depress observed
#' viability, so confirm with a tetrazolium/viability test before
#' interpreting \eqn{K_i}/\eqn{c_V} as longevity; (ii) a \code{p50}
#' beyond the longest observed storage period is model
#' extrapolation, not observation. \code{predict()} likewise warns
#' when asked to extrapolate beyond the observed range of \code{p}.
#'
#' @param p Numeric vector of storage periods (>= 0), in any declared
#'   time unit (e.g. days); \code{sigma} and \code{p50} inherit it.
#' @param viable Numeric vector of viable (e.g. germinated or
#'   tetrazolium-positive) seed counts at each \code{p}.
#' @param n Numeric vector of seeds tested at each \code{p}
#'   (\code{viable <= n}).
#' @param cV Optional fixed respondent proportion in (0, 1], e.g.
#'   from a control viability test. \code{NULL} (default) estimates
#'   it jointly with \eqn{K_i} and \eqn{\sigma}.
#' @param constants Optional named numeric vector (or list) with
#'   exactly the Ellis--Roberts species constants \code{KE},
#'   \code{CW}, \code{CH} and \code{CQ}, supplied by the user from
#'   the literature. Requires \code{moisture} and \code{temp}.
#' @param moisture Seed moisture content (\%, single positive
#'   number); required with \code{constants}.
#' @param temp Storage temperature (degrees C, single number);
#'   required with \code{constants}.
#'
#' @return An object of class \code{germinaFlow_viability}: list with
#'   \code{Ki}, \code{sigma}, \code{cV}, \code{p50}, \code{logLik},
#'   \code{convergence} (\code{\link[stats]{optim}} code),
#'   \code{p_range}, \code{warnings} (recorded guardrails),
#'   \code{data} (observed counts with fitted viability),
#'   \code{constants}, \code{moisture}, \code{temp} and
#'   \code{sigma_constants} (the \eqn{\sigma} implied by the supplied
#'   constants/moisture/temperature, or \code{NULL}), and a
#'   \code{predict} closure. Use \code{predict()} on the object for
#'   fitted viability at new storage periods.
#'
#' @references
#' Ellis, R. H. & Roberts, E. H. (1980). Improved equations for the
#' prediction of seed longevity. \emph{Annals of Botany} 45(1):
#' 13--30.
#'
#' Mead, A. & Gray, D. (1999). Prediction of seed longevity: a
#' modification of the viability equation to account for the initial
#' seed quality. \emph{Seed Science Research} 9(1): 63--73.
#'
#' @examples
#' ## Simulated storage experiment, known truth Ki = 1.8,
#' ## sigma = 120 days, cV = 0.92 (a dormancy warning is expected).
#' set.seed(42)
#' p <- c(0, 30, 60, 90, 120, 180, 240); n <- rep(400, length(p))
#' viable <- rbinom(length(p), n, 0.92 * pnorm(1.8 - p / 120))
#' fit <- suppressWarnings(GF_viability(p, viable, n))
#' fit
#' predict(fit, p_new = c(0, 60, 120))
#'
#' ## Species constants are user-supplied, never defaulted: with
#' ## constants + moisture + temp the implied sigma is also returned.
#' fit2 <- suppressWarnings(GF_viability(
#'   p, viable, n,
#'   constants = c(KE = 8, CW = 4, CH = 0.03, CQ = 0.0004),
#'   moisture = 10, temp = 20))
#' fit2$sigma_constants
#'
#' @export
GF_viability <- function(p, viable, n, cV = NULL, constants = NULL,
                         moisture = NULL, temp = NULL) {
  if (!is.numeric(p) || !is.numeric(viable) || !is.numeric(n) ||
      length(p) != length(viable) || length(p) != length(n) ||
      length(p) < 2L || anyNA(p) || anyNA(viable) || anyNA(n) ||
      any(!is.finite(p)) || any(p < 0) || any(n <= 0) ||
      any(viable < 0) || any(viable > n))
    stop("`p`, `viable` and `n` must be numeric vectors of equal ",
         "length >= 2, finite, with p >= 0, n > 0 and ",
         "0 <= viable <= n.", call. = FALSE)
  if (!is.null(cV) &&
      (!is.numeric(cV) || length(cV) != 1L || !is.finite(cV) ||
       cV <= 0 || cV > 1))
    stop("`cV` must be a single number in (0, 1], or NULL to ",
         "estimate it.", call. = FALSE)
  sigma_constants <- NULL
  if (!is.null(constants) || !is.null(moisture) || !is.null(temp)) {
    if (is.null(constants) || is.null(moisture) || is.null(temp))
      stop("`constants`, `moisture` and `temp` must be supplied ",
           "together: sigma_constants needs the user-supplied ",
           "species constants (KE/CW/CH/CQ) and the storage ",
           "moisture/temperature.", call. = FALSE)
    constants <- as.list(constants)
    need <- c("KE", "CW", "CH", "CQ")
    if (!setequal(names(constants), need) ||
        !all(vapply(constants, function(z)
          is.numeric(z) && length(z) == 1L && is.finite(z),
          logical(1))))
      stop("`constants` must be a named numeric vector/list with ",
           "exactly the finite species constants KE, CW, CH and CQ ",
           "(user-supplied from the literature; never defaulted).",
           call. = FALSE)
    constants <- stats::setNames(
      vapply(need, function(k) as.numeric(constants[[k]]), numeric(1)),
      need)
    if (!is.numeric(moisture) || length(moisture) != 1L ||
        !is.finite(moisture) || moisture <= 0)
      stop("`moisture` (%) must be a single positive number.",
           call. = FALSE)
    if (!is.numeric(temp) || length(temp) != 1L || !is.finite(temp))
      stop("`temp` (degrees C) must be a single finite number.",
           call. = FALSE)
    sigma_constants <- gf_viability_sigma(
      constants[["KE"]], constants[["CW"]], constants[["CH"]],
      constants[["CQ"]], moisture, temp)
  }
  fit <- gf_viability_fit(p, viable, n, cV = cV)
  warns <- fit$warnings
  if (!identical(as.integer(fit$convergence), 0L))
    warns <- c(warns, sprintf(
      "optim() convergence code %d (not 0); estimates may be unreliable.",
      fit$convergence))
  out <- structure(
    list(Ki = fit$Ki, sigma = fit$sigma, cV = fit$cV, p50 = fit$p50,
         logLik = fit$logLik, convergence = fit$convergence,
         p_range = fit$p_range, warnings = warns,
         data = data.frame(p = p, viable = viable, n = n,
                           observed = viable / n,
                           fitted = fit$predict(p)),
         constants = constants, moisture = moisture, temp = temp,
         sigma_constants = sigma_constants,
         predict = fit$predict),
    class = "germinaFlow_viability")
  for (w in warns) warning(w, call. = FALSE)
  out
}

#' @export
print.germinaFlow_viability <- function(x, ...) {
  cat("germinaFlow Ellis-Roberts viability (Mead & Gray cV)\n")
  cat(sprintf("  Ki = %.4f | sigma = %.4g | cV = %.4f | p50 = %.4g\n",
              x$Ki, x$sigma, x$cV, x$p50))
  cat(sprintf("  observed storage range: %g to %g | logLik = %.3f\n",
              x$p_range[1L], x$p_range[2L], x$logLik))
  if (!is.null(x$sigma_constants))
    cat(sprintf(paste0("  sigma_constants = %.4g (KE/CW/CH/CQ ",
                       "user-supplied; moisture = %g%%, temp = %g C)\n"),
                x$sigma_constants, x$moisture, x$temp))
  for (w in x$warnings) cat("  WARNING:", w, "\n")
  invisible(x)
}

#' Predict viability at new storage periods
#'
#' @param object A \code{germinaFlow_viability} object from
#'   [GF_viability()].
#' @param p_new Numeric vector of storage periods (>= 0) at which to
#'   predict observed viability \eqn{c_V \Phi(K_i - p/\sigma)}.
#'   Defaults to the observed storage periods. Values outside the
#'   observed range warn as extrapolation.
#' @param newdata Alias for \code{p_new} (the conventional
#'   \code{predict()} argument name); supply only one of the two.
#' @param ... Ignored.
#'
#' @return Numeric vector of predicted viability proportions.
#'
#' @examples
#' set.seed(42)
#' p <- c(0, 30, 60, 90, 120, 180, 240); n <- rep(400, length(p))
#' viable <- rbinom(length(p), n, 0.92 * pnorm(1.8 - p / 120))
#' fit <- suppressWarnings(GF_viability(p, viable, n))
#' predict(fit, p_new = c(0, 60, 120))
#'
#' @export
predict.germinaFlow_viability <- function(object, p_new = NULL,
                                          newdata = NULL, ...) {
  if (!is.null(p_new) && !is.null(newdata))
    stop("Supply only one of `p_new` and `newdata`.", call. = FALSE)
  if (is.null(p_new)) p_new <- newdata
  if (is.null(p_new)) p_new <- object$data$p
  if (!is.numeric(p_new) || anyNA(p_new) || any(!is.finite(p_new)) ||
      any(p_new < 0))
    stop("`p_new` must be numeric, finite and >= 0.", call. = FALSE)
  if (any(p_new < object$p_range[1L] | p_new > object$p_range[2L]))
    warning("Predicting outside the observed storage range (",
            object$p_range[1L], " to ", object$p_range[2L],
            "): model extrapolation, not observation.", call. = FALSE)
  object$cV * stats::pnorm(object$Ki - p_new / object$sigma)
}
