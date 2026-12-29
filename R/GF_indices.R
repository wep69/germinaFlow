#' Classical germination indices with between-unit uncertainty
#'
#' Computes the classical germination indices for every experimental unit
#' and summarises them by design cell (combination of treatment factors)
#' with the mean, the between-unit standard deviation, the number of
#' units contributing to each index, and a confidence interval that
#' incorporates variation \strong{between experimental units} -- the
#' layer missing from index calculators such as \pkg{GerminaR},
#' \pkg{SeedCalc} and \pkg{germinationmetrics}, which return point
#' estimates per replicate (Phase 1 gap L2).
#'
#' @details
#' Notation per unit: \eqn{n_i} seeds germinated in interval \eqn{i}
#' ending at inspection time \eqn{t_i}; \eqn{G = \sum n_i} total
#' germinated; \eqn{D} the declared denominator (seeds sown or viable,
#' see [GF_data()]); \eqn{C_i = \sum_{j \le i} n_j} cumulative count.
#' Indices (formula and reference also stored in
#' \code{result$definitions}):
#' \describe{
#'   \item{\code{grp}}{Germinability (\%): \eqn{100 G / D}.}
#'   \item{\code{gsi}}{Maguire speed index (IVG/GSI):
#'     \eqn{\sum n_i / t_i} (Maguire 1962).}
#'   \item{\code{timson}}{Timson index:
#'     \eqn{\sum_i (100 C_i / D) / t_{last}}, the sum of cumulative
#'     germination percentages over inspections divided by the total
#'     assay duration (Timson 1965; modified form of Khan & Ungar).
#'     Variants dividing each term by its own \eqn{t_i} exist in the
#'     literature and give different values; the definition used here
#'     is recorded in the object.}
#'   \item{\code{mgt}}{Mean germination time (TMG):
#'     \eqn{\sum n_i t_i / G} (Labouriau 1983; Ranal & Santana 2006).}
#'   \item{\code{mgr}}{Mean germination rate: \eqn{1 / \mathrm{mgt}}.}
#'   \item{\code{var_time}, \code{sd_time}}{Variance and SD of
#'     germination time: \eqn{\sum n_i (t_i - \mathrm{mgt})^2 / (G - 1)}
#'     (sample denominator, as in Ranal & Santana 2006, \pkg{SeedCalc}
#'     and \pkg{GerminaR}; a population denominator \eqn{G} variant
#'     exists and differs by the factor \eqn{(G-1)/G}).}
#'   \item{\code{cv_time}}{Coefficient of variation of germination time
#'     (\%): \eqn{100 \, \mathrm{sd\_time} / \mathrm{mgt}}. Note the
#'     naming collision in \pkg{GerminaR}, where \code{ger_CVG} computes
#'     this quantity and \code{ger_GSP} computes Kotowski's CVG.}
#'   \item{\code{cvg}}{Kotowski coefficient of velocity (\%):
#'     \eqn{100 G / \sum n_i t_i = 100 / \mathrm{mgt}}.}
#'   \item{\code{t10}, \code{t25}, \code{t50}, \code{t75},
#'     \code{t90}}{Descriptive interpolated
#'     times to 10/25/50/75/90\% (the quartiles \code{t25}/\code{t75}
#'     included) by linear interpolation on the cumulative
#'     curve through \eqn{(0,0)} (Farooq et al. 2005). The basis is
#'     declared by \code{quantile_basis}: \code{"final_germinated"}
#'     (default; percent of the seeds that eventually germinated, the
#'     SeedCalc/Farooq convention) or \code{"denominator"} (percent of
#'     sown/viable seeds). The two T50s answer different questions and
#'     differ whenever final germinability is below 100\%;
#'     \code{t50_of_denominator} is always reported as well. These are
#'     descriptive interpolations, not the model T50 of a time-to-event
#'     fit.}
#'   \item{\code{uniformity}}{\eqn{t90 - t10} on the declared basis.}
#'   \item{\code{synchrony}}{Synchrony \eqn{Z =
#'     \sum_i \binom{n_i}{2} / \binom{G}{2}} (Primack 1980; Ranal &
#'     Santana 2006): probability that two germinated seeds germinated
#'     in the same inspection interval.}
#'   \item{\code{uncertainty}}{Uncertainty \eqn{U = -\sum_i f_i
#'     \log_2 f_i} in bits, \eqn{f_i = n_i / G} (Labouriau & Valadares
#'     1976).}
#' }
#'
#' \strong{Undefined indices} are \code{NA} with a recorded reason in
#' \code{result$undefined} -- never disguised zeros. Examples: a unit
#' with no germination has undefined \code{mgt}/\code{t50}/
#' \code{synchrony}/\code{uncertainty} (but \code{grp = 0} and
#' \code{gsi = 0} are defined); \code{t50} on the denominator basis is
#' undefined when final germinability is below 50\%; synchrony needs at
#' least two germinated seeds; \code{var_time} needs at least two.
#'
#' \strong{Confidence intervals.} Default \code{method = "t"}:
#' between-unit t interval (see below), switched from the percentile
#' bootstrap default after the coverage simulation in the NEWS
#' (percentile undercovers at small replication).
#' \code{method = "bootstrap"} gives the percentile interval from
#' resampling \emph{experimental units} within
#' the design cell (never seeds within a unit -- that would be
#' pseudoreplication and would understate uncertainty), recomputing the
#' cell mean of the index over units where it is defined. \code{B},
#' \code{seed}, \code{conf.level}, \code{B.used} and \code{B.failed}
#' (resamples where the index was defined for no resampled unit) are
#' recorded per cell and index. A warning is issued when a cell has
#' fewer than 5 units, where percentile bootstrap intervals are fragile.
#' \code{method = "t"} gives the between-unit t interval
#' \eqn{\bar{x} \pm t_{1-\alpha/2,\,n-1} s / \sqrt{n}} over defined
#' units, a documented small-sample alternative; \code{method = "none"}
#' suppresses intervals.
#'
#' @param x A \code{germinaFlow_data} object from [GF_data()].
#' @param method Interval method: \code{"t"} (default, between-unit
#'   t), \code{"bootstrap"} (percentile, documented opt-in deprecated
#'   as default) or \code{"none"}.
#' @param B Number of bootstrap resamples.
#' @param seed Optional integer seed for the bootstrap; recorded in the
#'   result. The caller's RNG state is restored.
#' @param conf.level Confidence level.
#' @param quantile_basis Basis for the interpolated quantile times
#'   \code{t10}/\code{t25}/\code{t50}/\code{t75}/\code{t90} (the
#'   declared basis applies to the quartiles exactly as to
#'   \code{t50}):
#'   \code{"final_germinated"} (default) or \code{"denominator"}.
#'
#' @return An object of class \code{germinaFlow_indices}: a list with
#'   \code{by_unit} (one row per unit, design factors plus indices),
#'   \code{summary} (long format: one row per design cell x index with
#'   mean, between-unit SD, \code{n_units}, \code{n_defined}, interval
#'   and bootstrap bookkeeping), \code{definitions},
#'   \code{undefined} (unit, index, reason for every \code{NA}),
#'   \code{quantile_basis}, \code{denominator} and \code{design}.
#'
#' @references
#' Ranal, M. A. & Santana, D. G. de (2006). How and why to measure the
#' germination process? \emph{Revista Brasileira de Botanica} 29(1):
#' 1--11. \doi{10.1590/S0100-84042006000100002}
#'
#' Maguire, J. D. (1962). Speed of germination. \emph{Crop Science}
#' 2(2): 176--177. \doi{10.2135/cropsci1962.0011183X000200020033x}
#'
#' Timson, J. (1965). New method of recording germination data.
#' \emph{Nature} 207(4993): 216--217. \doi{10.1038/207216a0}
#'
#' Primack, R. B. (1980). Variation in the phenology of natural
#' populations of montane shrubs in New Zealand. \emph{Journal of
#' Ecology} 68(3): 849--862. \doi{10.2307/2259460}
#'
#' Farooq, M. et al. (2005). Thermal hardening: a new seed vigor
#' enhancement tool in rice. \emph{Journal of Integrative Plant
#' Biology} 47(2): 187--193. \doi{10.1111/j.1744-7909.2005.00031.x}
#'
#' Labouriau, L. G. & Valadares, M. E. B. (1976). On the germination of
#' seeds of \emph{Calotropis procera}. \emph{Anais da Academia
#' Brasileira de Ciencias} 48: 263--284 (no DOI located).
#'
#' @examples
#' ## ---- Example 1 (ecological / dormancy): CRD, high cure fraction in
#' ## the control. Note T50 on the denominator basis is undefined there
#' ## (final germinability < 50%) while the final-germinated basis is not.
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
#' idx_eco <- GF_indices(gf_eco, B = 499, seed = 42)
#' idx_eco
#' head(idx_eco$undefined)
#'
#' ## ---- Example 2 (agronomic): lots x treatment factorial in blocks;
#' ## summaries are per design cell (lot x treatment), intervals between
#' ## the 5 block units of each cell.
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
#' idx_agro <- GF_indices(GF_data(agro, design = ~ block + lot * treatment),
#'                        B = 499, seed = 1)
#' idx_agro$summary[idx_agro$summary$index %in% c("grp", "mgt", "t50"), ]
#'
#' ## ---- Example 3 (diagnostic, known truth): A: d = 0.60, median 4 d;
#' ## B: d = 0.90, median 7 d (log-normal sigma 0.35, 8 dishes x 50).
#' ## Descriptive T50 (final-germinated basis) should recover roughly
#' ## 4 vs 7 days; grp should recover roughly 60% vs 90%.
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
#' idx_diag <- GF_indices(
#'   GF_data(diag[, c("unit_id", "treatment", "time", "count", "n_seeds")],
#'           design = ~ treatment),
#'   B = 499, seed = 3)
#' idx_diag$summary[idx_diag$summary$index %in% c("grp", "t50"), ]
#'
#' @export
GF_indices <- function(x, method = c("t", "bootstrap", "none"),
                       B = 999L, seed = NULL, conf.level = 0.95,
                       quantile_basis = c("final_germinated",
                                          "denominator")) {
  .gf_assert_data(x, "GF_indices")
  method <- match.arg(method)
  quantile_basis <- match.arg(quantile_basis)
  if (conf.level <= 0 || conf.level >= 1)
    stop("`conf.level` must be in (0, 1).", call. = FALSE)
  if (method == "bootstrap" && (length(B) != 1L || is.na(B) || B < 10))
    stop("`B` must be a single integer >= 10 for the bootstrap.",
         call. = FALSE)

  units <- x$units; intervals <- x$intervals
  treatment <- x$design$treatment
  finite <- intervals[is.finite(intervals$t_end), , drop = FALSE]

  per_unit <- lapply(units$unit_id, function(u) {
    z <- finite[finite$unit_id == u, , drop = FALSE]
    z <- z[order(z$t_end), , drop = FALSE]
    denom <- units$denominator_n[units$unit_id == u]
    .gf_unit_indices(z$t_end, z$count, denom, quantile_basis)
  })
  index_names <- names(per_unit[[1L]]$values)
  by_unit <- units[, c("unit_id", treatment,
                       if (!is.null(x$design$block)) x$design$block,
                       "cell", "n_seeds", "n_viable", "denominator_n"),
                   drop = FALSE]
  for (nm in index_names)
    by_unit[[nm]] <- vapply(per_unit, function(p) p$values[[nm]], numeric(1))
  rownames(by_unit) <- NULL

  undefined <- do.call(rbind, lapply(seq_along(per_unit), function(i) {
    r <- per_unit[[i]]$reasons
    if (!length(r)) return(NULL)
    data.frame(unit_id = units$unit_id[i], index = names(r),
               reason = unname(r), stringsAsFactors = FALSE)
  }))
  if (is.null(undefined))
    undefined <- data.frame(unit_id = character(), index = character(),
                            reason = character(), stringsAsFactors = FALSE)
  rownames(undefined) <- NULL

  cells <- unique(by_unit$cell)
  cell_n <- table(by_unit$cell)
  if (method == "bootstrap" && any(cell_n < 5L))
    warning("Design cell(s) with fewer than 5 experimental units (min ",
            min(cell_n), "): percentile bootstrap intervals resampling ",
            "units will be fragile; interpret with that caveat or use ",
            "method = \"t\".", call. = FALSE)

  alpha <- 1 - conf.level
  if (!is.null(seed)) {
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      old_seed <- get(".Random.seed", envir = .GlobalEnv)
      on.exit(assign(".Random.seed", old_seed, envir = .GlobalEnv),
              add = TRUE)
    } else {
      on.exit(rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
    }
    set.seed(seed)
  }

  summary_rows <- list()
  for (cell in cells) {
    sub <- by_unit[by_unit$cell == cell, , drop = FALSE]
    for (nm in index_names) {
      vals <- sub[[nm]]
      defined <- vals[!is.na(vals)]
      n_def <- length(defined)
      m <- if (n_def) mean(defined) else NA_real_
      s <- if (n_def >= 2L) sd(defined) else NA_real_
      lo <- hi <- NA_real_; b_used <- 0L; b_failed <- 0L
      if (method == "t" && n_def >= 2L) {
        half <- qt(1 - alpha / 2, df = n_def - 1L) * s / sqrt(n_def)
        lo <- m - half; hi <- m + half
      } else if (method == "bootstrap" && n_def >= 1L && nrow(sub) >= 2L) {
        reps <- replicate(B, {
          v <- vals[sample.int(length(vals), length(vals), replace = TRUE)]
          v <- v[!is.na(v)]
          if (!length(v)) NA_real_ else mean(v)
        })
        b_failed <- sum(is.na(reps)); b_used <- B - b_failed
        if (b_used >= 10L) {
          qs <- quantile(reps[!is.na(reps)],
                         probs = c(alpha / 2, 1 - alpha / 2),
                         names = FALSE, type = 7)
          lo <- qs[1L]; hi <- qs[2L]
        }
      }
      row <- sub[1L, treatment, drop = FALSE]
      row$cell <- cell; row$index <- nm; row$mean <- m; row$sd <- s
      row$n_units <- nrow(sub); row$n_defined <- n_def
      row$ci_lower <- lo; row$ci_upper <- hi
      row$conf.level <- conf.level; row$method <- method
      row$B <- if (method == "bootstrap") as.integer(B) else 0L
      row$B.used <- as.integer(b_used); row$B.failed <- as.integer(b_failed)
      row$seed <- if (is.null(seed)) NA_integer_ else as.integer(seed)
      summary_rows[[length(summary_rows) + 1L]] <- row
    }
  }
  summary_df <- do.call(rbind, summary_rows)
  rownames(summary_df) <- NULL

  structure(
    list(by_unit = by_unit, summary = summary_df,
         definitions = .gf_index_definitions(quantile_basis),
         undefined = undefined, quantile_basis = quantile_basis,
         denominator = x$denominator, design = x$design,
         method = method, B = if (method == "bootstrap") as.integer(B) else 0L,
         seed = seed, conf.level = conf.level, data = x),
    class = "germinaFlow_indices")
}

#' @export
print.germinaFlow_indices <- function(x, ...) {
  cat("germinaFlow classical indices (denominator:", x$denominator,
      "; T-quantile basis:", x$quantile_basis,
      "; intervals:", x$method, ")\n")
  show <- x$summary[x$summary$index %in%
                      c("grp", "gsi", "mgt", "t50", "synchrony",
                        "uncertainty"), , drop = FALSE]
  print(show[, c("cell", "index", "mean", "sd", "n_units", "n_defined",
                 "ci_lower", "ci_upper")], row.names = FALSE)
  cat("Full summary in $summary; per-unit values in $by_unit;",
      nrow(x$undefined), "undefined index value(s) with reasons in",
      "$undefined.\n")
  invisible(x)
}

## ---- internal: per-unit indices ----------------------------------------

.gf_unit_indices <- function(t, n, denom, quantile_basis) {
  G <- sum(n); cum <- cumsum(n)
  values <- list(); reasons <- character()
  set <- function(nm, v, reason = NULL) {
    if (is.null(v) || length(v) != 1L || is.na(v)) {
      values[[nm]] <<- NA_real_
      reasons[nm] <<- if (is.null(reason)) "undefined" else reason
    } else values[[nm]] <<- v
  }
  no_germ <- "no germination in this unit"
  set("grp", 100 * G / denom)
  set("gsi", sum(n / t))
  set("timson", sum(100 * cum / denom) / max(t))
  mgt <- if (G > 0) sum(n * t) / G else NA_real_
  set("mgt", mgt, no_germ)
  set("mgr", if (G > 0) 1 / mgt else NA_real_, no_germ)
  var_time <- if (G >= 2) sum(n * (t - mgt)^2) / (G - 1) else NA_real_
  set("var_time", var_time,
      if (G == 0) no_germ else "fewer than two germinated seeds")
  set("sd_time", if (G >= 2) sqrt(var_time) else NA_real_,
      if (G == 0) no_germ else "fewer than two germinated seeds")
  set("cv_time", if (G >= 2) 100 * sqrt(var_time) / mgt else NA_real_,
      if (G == 0) no_germ else "fewer than two germinated seeds")
  set("cvg", if (G > 0) 100 * G / sum(n * t) else NA_real_, no_germ)

  basis_total <- if (quantile_basis == "final_germinated") G else denom
  tq <- function(q, total) .gf_interp_time(t, cum, q * total)
  for (q in c(0.1, 0.25, 0.5, 0.75, 0.9)) {
    nm <- paste0("t", q * 100)
    if (G == 0) set(nm, NA_real_, no_germ)
    else if (q * basis_total > G)
      set(nm, NA_real_,
          sprintf("final germinability below %g%% of the denominator",
                  q * 100))
    else set(nm, tq(q, basis_total))
  }
  set("uniformity",
      if (!is.na(values$t10) && !is.na(values$t90))
        values$t90 - values$t10 else NA_real_,
      if (G == 0) no_germ else "t10 or t90 undefined on the declared basis")
  if (G == 0) set("t50_of_denominator", NA_real_, no_germ)
  else if (0.5 * denom > G)
    set("t50_of_denominator", NA_real_,
        "final germinability below 50% of the denominator")
  else set("t50_of_denominator", tq(0.5, denom))

  set("synchrony",
      if (G >= 2) sum(choose(n, 2)) / choose(G, 2) else NA_real_,
      if (G == 0) no_germ else "fewer than two germinated seeds")
  f <- n[n > 0] / G
  set("uncertainty", if (G > 0) -sum(f * log2(f)) else NA_real_, no_germ)
  list(values = values, reasons = reasons)
}

.gf_interp_time <- function(t, cum, target) {
  if (target <= 0) return(0)
  i <- which(cum >= target)[1L]
  if (is.na(i)) return(NA_real_)
  t0 <- if (i == 1L) 0 else t[i - 1L]
  c0 <- if (i == 1L) 0 else cum[i - 1L]
  if (cum[i] == c0) return(t[i])
  t0 + (target - c0) * (t[i] - t0) / (cum[i] - c0)
}

.gf_index_definitions <- function(quantile_basis) {
  data.frame(
    index = c("grp", "gsi", "timson", "mgt", "mgr", "var_time",
              "sd_time", "cv_time", "cvg", "t10", "t25", "t50", "t75",
              "t90",
              "uniformity", "t50_of_denominator", "synchrony",
              "uncertainty"),
    label = c("Germinability (%)", "Maguire speed index (IVG/GSI)",
              "Timson index", "Mean germination time (TMG)",
              "Mean germination rate", "Variance of germination time",
              "SD of germination time",
              "CV of germination time (%)",
              "Kotowski velocity coefficient CVG (%)",
              "Time to 10%", "Time to 25% (first quartile)",
              "Time to 50%", "Time to 75% (third quartile)",
              "Time to 90%",
              "Uniformity (t90 - t10)",
              "Time to 50% of denominator",
              "Synchrony Z", "Uncertainty U (bits)"),
    formula = c("100 * G / D", "sum(n_i / t_i)",
                "sum(100 * C_i / D) / t_last", "sum(n_i * t_i) / G",
                "1 / mgt", "sum(n_i * (t_i - mgt)^2) / (G - 1)",
                "sqrt(var_time)", "100 * sd_time / mgt",
                "100 * G / sum(n_i * t_i)",
                sprintf("linear interpolation, basis: %s", quantile_basis),
                sprintf("linear interpolation, basis: %s", quantile_basis),
                sprintf("linear interpolation, basis: %s", quantile_basis),
                sprintf("linear interpolation, basis: %s", quantile_basis),
                sprintf("linear interpolation, basis: %s", quantile_basis),
                "t90 - t10",
                "linear interpolation, basis: denominator",
                "sum(choose(n_i, 2)) / choose(G, 2)",
                "-sum(f_i * log2(f_i)), f_i = n_i / G"),
    reference = c("Ranal & Santana 2006", "Maguire 1962", "Timson 1965",
                  "Labouriau 1983; Ranal & Santana 2006",
                  "Labouriau 1983", "Ranal & Santana 2006",
                  "Ranal & Santana 2006", "Ranal & Santana 2006",
                  "Kotowski 1926 via Ranal & Santana 2006",
                  "Farooq et al. 2005", "Farooq et al. 2005",
                  "Farooq et al. 2005", "Farooq et al. 2005",
                  "Farooq et al. 2005", "Farooq et al. 2005",
                  "Farooq et al. 2005",
                  "Primack 1980; Ranal & Santana 2006",
                  "Labouriau & Valadares 1976"),
    stringsAsFactors = FALSE)
}
