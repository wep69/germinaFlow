#' Declare a germination assay: canonical data structure and design
#'
#' Builds the canonical \pkg{germinaFlow} data object from a long data
#' frame with one row per experimental unit x inspection time. The object
#' holds three linked pieces (Phase 1 architecture, section 6.2):
#' \enumerate{
#'   \item a \strong{unit table} (one row per experimental unit:
#'     \code{unit_id}, design factors, block, \code{n_seeds} sown,
#'     \code{n_viable} when a viability test exists, the declared
#'     denominator, and any extra unit-level covariates);
#'   \item a \strong{long unit x interval table} (\code{unit_id},
#'     \code{t_start}, \code{t_end}, partial \code{count},
#'     \code{removed}, plus the design factors), including
#'     \emph{obligatorily} the final row \code{t_end = Inf} carrying the
#'     seeds that did not germinate -- the format interval-censored
#'     time-to-event engines consume, which makes right censoring
#'     auditable instead of implicit;
#'   \item the \strong{design specification} as an object (type: CRD,
#'     RCBD or factorial, optionally in blocks; roles: treatment, block,
#'     unit), which later functions use for cell summaries, bootstrap
#'     resampling and degrees of freedom.
#' }
#'
#' @details
#' \strong{Counts.} Input counts are either partial (new germinations at
#' each inspection) or cumulative, and must be declared with
#' \code{counts}. Cumulative counts are converted to partial counts with
#' a monotonicity check: a decreasing cumulative series is an error, not
#' silently repaired. The internal representation is always partial.
#'
#' \strong{Denominator.} Germinability and the censored fraction are
#' relative to a declared denominator: seeds sown
#' (\code{denominator = "sown"}, default) or viable seeds
#' (\code{denominator = "viable"}, requires the \code{viable} column).
#' The two answer different questions -- performance of the seed lot as
#' sown versus performance of the seeds capable of germinating -- and the
#' choice is stored in the object and reported by every print method.
#'
#' \strong{Removals.} Seeds removed during the assay (e.g. identified dead
#' or contaminated seeds taken out of the dish) are supported through the
#' optional \code{removed} column: the number removed \emph{at} each
#' inspection, after counting germinations in that interval. Removed
#' seeds leave the risk set at that inspection: they are neither counted
#' as germinated nor included in the final \code{t_end = Inf} censored
#' row, and they are carried in their own column of the interval table so
#' a time-to-event engine can treat them as right-censored at the removal
#' time. For the classical indices the denominator is unchanged, so a
#' removed seed counts as not germinated; if removals are many, prefer
#' the time-to-event analysis (later phase) and say so in the report.
#' The validation \code{germinated + removed <= denominator} is enforced
#' per unit.
#'
#' \strong{Validation.} Clear errors are raised for: missing design,
#' unit, time, count or denominator columns; design factors or
#' denominators that vary within a unit; non-integer or negative counts;
#' duplicated or non-increasing inspection times within a unit;
#' non-positive inspection times; units without a denominator; total
#' germinated (plus removed) exceeding the denominator; decreasing
#' cumulative counts; and extra columns that vary within a unit (declare
#' them as design factors, removals, or drop them).
#'
#' @param data A data frame in long format: one row per experimental
#'   unit x inspection time.
#' @param design Design specification: a one-sided formula such as
#'   \code{~ treatment} (CRD), \code{~ block + treatment} (RCBD) or
#'   \code{~ block + lot * treatment} (factorial in blocks), or a list
#'   with elements \code{treatment} (character vector of column names)
#'   and optionally \code{block} (single column name). In a formula, the
#'   block column must be named by \code{block} (default \code{"block"})
#'   if present; all other variables are treatment factors.
#' @param unit Name of the experimental-unit identifier column.
#' @param time Name of the inspection-time column (numeric, > 0, in the
#'   assay's time unit, typically days).
#' @param count Name of the count column (partial or cumulative, see
#'   \code{counts}).
#' @param seeds Name of the column with the number of seeds sown per
#'   unit (constant within unit).
#' @param viable Optional name of the column with the number of viable
#'   seeds per unit (constant within unit).
#' @param denominator Declared denominator: \code{"sown"} (default) or
#'   \code{"viable"}.
#' @param counts Declared input count type: \code{"partial"} (default) or
#'   \code{"cumulative"}.
#' @param block Name of the block column in a formula design, or
#'   \code{NULL} for no blocks. Ignored when \code{design} is a list
#'   (use its \code{block} element).
#' @param removed Optional name of the column with removals at each
#'   inspection (see Details).
#'
#' @return An object of class \code{germinaFlow_data}: a list with
#'   \code{units} (unit table), \code{intervals} (long unit x interval
#'   table including the final \code{Inf} row per unit), \code{design}
#'   (design specification object), \code{denominator},
#'   \code{counts_input}, \code{surv_intervals} (the intervals as a
#'   \code{\link[survival]{Surv}} interval-censored object, ready for
#'   diagnostic use), \code{call} and \code{meta}.
#'
#' @references
#' Ranal, M. A. & Santana, D. G. de (2006). How and why to measure the
#' germination process? \emph{Revista Brasileira de Botanica} 29(1):
#' 1--11. \doi{10.1590/S0100-84042006000100002}
#'
#' Onofri, A., Mesgaran, M. B. & Ritz, C. (2022). A unified framework for
#' the analysis of germination, emergence, and other time-to-event data
#' in weed science. \emph{Weed Science} 70(3): 259--271.
#' \doi{10.1017/wsc.2022.8}
#'
#' @examples
#' ## ---- Example 1 (ecological / dormancy): native species, dormancy-
#' ## breaking treatments, CRD with dishes, high never-germinating
#' ## fraction in the control. Simulated data, seed recorded.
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
#'                           "n_seeds")],
#'                   design = ~ treatment)
#' gf_eco
#' head(gf_eco$intervals[gf_eco$intervals$t_end == Inf, ])
#'
#' ## ---- Example 2 (agronomic): seed lots x seed treatment, factorial
#' ## in randomized complete blocks (5 blocks, 50 seeds per roll).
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
#' gf_agro <- GF_data(agro, design = ~ block + lot * treatment)
#' gf_agro
#'
#' ## ---- Example 3 (diagnostic, known truth): two treatments with known
#' ## germinable fraction d and median germination time of the
#' ## germinable fraction: A: d = 0.60, median 4 d; B: d = 0.90,
#' ## median 7 d; log-normal sigma = 0.35; 8 dishes x 50 seeds, daily
#' ## inspections to day 12. Cumulative input counts, declared.
#' set.seed(99)
#' diag <- do.call(rbind, lapply(list(A = c(0.60, 4), B = c(0.90, 7)),
#'   function(p) do.call(rbind, lapply(1:8, function(u) {
#'     g <- rbinom(1, 50, p[1])
#'     tt <- ceiling(rlnorm(g, log(p[2]), 0.35))
#'     data.frame(unit = u, time = 1:12,
#'                count = cumsum(tabulate(tt[tt <= 12], nbins = 12)),
#'                n_seeds = 50)
#'   }))))
#' diag$treatment <- rep(c("A", "B"), each = 8 * 12)
#' diag$unit_id <- paste(diag$treatment, diag$unit, sep = "-")
#' gf_diag <- GF_data(diag[, c("unit_id", "treatment", "time", "count",
#'                             "n_seeds")],
#'                    design = ~ treatment, counts = "cumulative")
#' gf_diag
#' ## The final Inf row carries the right-censored seeds:
#' gf_diag$intervals[gf_diag$intervals$t_end == Inf, ]
#'
#' @export
GF_data <- function(data, design, unit = "unit_id", time = "time",
                    count = "count", seeds = "n_seeds", viable = NULL,
                    denominator = c("sown", "viable"),
                    counts = c("partial", "cumulative"),
                    block = "block", removed = NULL) {
  denominator <- match.arg(denominator)
  counts <- match.arg(counts)
  call <- match.call()
  if (!is.data.frame(data))
    stop("`data` must be a data frame in long format (one row per unit x inspection).",
         call. = FALSE)
  if (nrow(data) == 0L)
    stop("`data` has no rows.", call. = FALSE)

  ## ---- design specification -------------------------------------------
  spec <- .gf_parse_design(design, block)
  treatment <- spec$treatment
  block_col <- spec$block

  needed <- c(unit, time, count, seeds, viable, removed, treatment, block_col)
  missing_cols <- setdiff(needed, names(data))
  if (length(missing_cols))
    stop("Column(s) not found in `data`: ",
         paste(missing_cols, collapse = ", "), ".", call. = FALSE)
  if (denominator == "viable" && is.null(viable))
    stop("denominator = \"viable\" requires the `viable` column name.",
         call. = FALSE)

  uid <- as.character(data[[unit]])
  if (anyNA(uid) || any(uid == ""))
    stop("Unit identifiers must not be NA or empty.", call. = FALSE)
  tm <- data[[time]]; ct <- data[[count]]
  if (!is.numeric(tm) || anyNA(tm) || any(!is.finite(tm)) || any(tm <= 0))
    stop("Inspection times must be finite numbers > 0.", call. = FALSE)
  .gf_check_counts(ct, "count")
  rem <- if (is.null(removed)) rep(0, nrow(data)) else data[[removed]]
  .gf_check_counts(rem, "removed")

  unit_ids <- unique(uid)
  rows_by_unit <- split(seq_len(nrow(data)), factor(uid, levels = unit_ids))

  ## ---- per-unit constant columns --------------------------------------
  const_cols <- c(seeds, viable, treatment, block_col)
  extra_cols <- setdiff(names(data),
                        c(unit, time, count, removed, const_cols))
  unit_rows <- vector("list", length(unit_ids))
  interval_rows <- vector("list", length(unit_ids))

  for (i in seq_along(unit_ids)) {
    idx <- rows_by_unit[[i]]
    u <- unit_ids[i]
    for (cc in c(const_cols, extra_cols)) {
      vals <- unique(data[[cc]][idx])
      if (length(vals) > 1L) {
        if (cc %in% extra_cols)
          stop("Column `", cc, "` varies within unit `", u, "`. Extra ",
               "columns must be unit-level covariates (constant within ",
               "unit); declare design factors in `design`, removals in ",
               "`removed`, or drop the column.", call. = FALSE)
        stop("Column `", cc, "` varies within unit `", u,
             "`; design factors and denominators must be constant ",
             "within an experimental unit.", call. = FALSE)
      }
      if (length(vals) == 1L && is.na(vals) && cc %in% c(treatment, block_col))
        stop("Design factor `", cc, "` is NA for unit `", u, "`.",
             call. = FALSE)
    }
    n_seeds <- data[[seeds]][idx[1L]]
    n_viable <- if (is.null(viable)) NA_real_ else data[[viable]][idx[1L]]
    .gf_check_denominator(n_seeds, "n_seeds", u)
    if (!is.null(viable)) {
      .gf_check_denominator(n_viable, "n_viable", u)
      if (n_viable > n_seeds)
        stop("Unit `", u, "`: n_viable (", n_viable, ") exceeds n_seeds (",
             n_seeds, ").", call. = FALSE)
    }
    denom_n <- if (denominator == "sown") n_seeds else n_viable

    o <- order(tm[idx])
    idx <- idx[o]
    tt <- tm[idx]; cc <- ct[idx]; rr <- rem[idx]
    if (anyDuplicated(tt))
      stop("Unit `", u, "`: duplicated inspection times.", call. = FALSE)
    if (is.unsorted(tt, strictly = TRUE))
      stop("Unit `", u, "`: inspection times are not strictly increasing.",
           call. = FALSE)
    partial <- if (counts == "cumulative") {
      if (any(diff(cc) < 0))
        stop("Unit `", u, "`: cumulative counts decrease (",
             paste(cc, collapse = ", "),
             "); cumulative counts must be non-decreasing. If these are ",
             "partial counts, declare counts = \"partial\".", call. = FALSE)
      diff(c(0, cc))
    } else cc
    n_germ <- sum(partial); n_rem <- sum(rr)
    if (n_germ + n_rem > denom_n)
      stop("Unit `", u, "`: germinated (", n_germ, ") + removed (", n_rem,
           ") exceeds the declared denominator (", denom_n, ", ",
           denominator, ").", call. = FALSE)
    n_cens <- denom_n - n_germ - n_rem

    urow <- data.frame(unit_id = u, stringsAsFactors = FALSE)
    for (f in treatment) urow[[f]] <- as.character(data[[f]][idx[1L]])
    if (!is.null(block_col))
      urow[[block_col]] <- as.character(data[[block_col]][idx[1L]])
    urow$n_seeds <- n_seeds
    urow$n_viable <- n_viable
    urow$denominator_n <- denom_n
    urow$n_germinated <- n_germ
    urow$n_removed <- n_rem
    urow$n_censored <- n_cens
    for (ec in extra_cols) urow[[ec]] <- data[[ec]][idx[1L]]
    unit_rows[[i]] <- urow

    irow <- data.frame(unit_id = u,
                       t_start = c(0, tt),
                       t_end = c(tt, Inf),
                       count = c(partial, n_cens),
                       removed = c(rr, 0),
                       stringsAsFactors = FALSE)
    for (f in treatment) irow[[f]] <- as.character(data[[f]][idx[1L]])
    if (!is.null(block_col))
      irow[[block_col]] <- as.character(data[[block_col]][idx[1L]])
    interval_rows[[i]] <- irow
  }

  units <- do.call(rbind, unit_rows)
  intervals <- do.call(rbind, interval_rows)
  rownames(units) <- NULL; rownames(intervals) <- NULL
  for (f in c(treatment, block_col)) {
    units[[f]] <- factor(units[[f]])
    intervals[[f]] <- factor(intervals[[f]], levels = levels(units[[f]]))
  }
  units$cell <- .gf_cell_id(units, treatment)

  design_obj <- list(
    type = .gf_design_type(treatment, block_col),
    treatment = treatment, block = block_col, unit = unit,
    formula = spec$formula,
    cells = unique(units[, c(treatment, "cell"), drop = FALSE])
  )
  rownames(design_obj$cells) <- NULL

  structure(
    list(units = units, intervals = intervals, design = design_obj,
         denominator = denominator, counts_input = counts,
         surv_intervals = Surv(intervals$t_start, intervals$t_end,
                               type = "interval2"),
         call = call,
         meta = list(package_version =
                       as.character(utils::packageVersion("germinaFlow")),
                     n_units = nrow(units),
                     inspection_times = sort(unique(tm)))),
    class = "germinaFlow_data")
}

#' @export
print.germinaFlow_data <- function(x, ...) {
  d <- x$design
  cat("germinaFlow data (declared design)\n")
  cat("  design:      ", d$type, "\n", sep = "")
  cat("  treatment:   ", paste(d$treatment, collapse = " x "), "\n", sep = "")
  if (!is.null(d$block)) cat("  block:       ", d$block, "\n", sep = "")
  cat("  units:       ", nrow(x$units), " experimental units in ",
      nrow(d$cells), " design cell(s)\n", sep = "")
  cat("  inspections: ", length(x$meta$inspection_times),
      " time(s), last at ", max(x$meta$inspection_times), "\n", sep = "")
  cat("  denominator: ", x$denominator, " (",
      if (x$denominator == "sown") "seeds sown" else "viable seeds",
      "); input counts: ", x$counts_input, "\n", sep = "")
  cat("  germinated:  ", sum(x$units$n_germinated), " of ",
      sum(x$units$denominator_n), " (",
      sprintf("%.1f%%", 100 * sum(x$units$n_germinated) /
                sum(x$units$denominator_n)),
      "); removed: ", sum(x$units$n_removed),
      "; right-censored (t_end = Inf): ", sum(x$units$n_censored), "\n",
      sep = "")
  invisible(x)
}

## ---- internal helpers ---------------------------------------------------

.gf_parse_design <- function(design, block) {
  if (inherits(design, "formula")) {
    vars <- all.vars(design)
    if (!length(vars))
      stop("`design` formula has no variables.", call. = FALSE)
    block_col <- if (!is.null(block) && block %in% vars) block else NULL
    treatment <- setdiff(vars, block_col)
    if (!length(treatment))
      stop("`design` must declare at least one treatment factor.",
           call. = FALSE)
    list(treatment = treatment, block = block_col, formula = design)
  } else if (is.list(design) && !is.null(design$treatment)) {
    list(treatment = as.character(design$treatment),
         block = if (is.null(design$block)) NULL else as.character(design$block),
         formula = NULL)
  } else {
    stop("`design` must be a one-sided formula (e.g. ~ block + lot * ",
         "treatment) or a list(treatment = ..., block = ...).",
         call. = FALSE)
  }
}

.gf_design_type <- function(treatment, block_col) {
  base <- if (length(treatment) == 1L) {
    if (is.null(block_col)) "CRD (completely randomized design)"
    else "RCBD (randomized complete block design)"
  } else {
    if (is.null(block_col)) "factorial CRD"
    else "factorial RCBD (factorial in randomized complete blocks)"
  }
  base
}

.gf_cell_id <- function(units, treatment) {
  if (length(treatment) == 1L) return(as.character(units[[treatment]]))
  apply(units[, treatment, drop = FALSE], 1L,
        function(r) paste(r, collapse = ":"))
}

.gf_check_counts <- function(v, what) {
  if (!is.numeric(v) || anyNA(v) || any(!is.finite(v)))
    stop("`", what, "` must be finite numeric counts without NA.",
         call. = FALSE)
  if (any(v < 0))
    stop("`", what, "` contains negative counts.", call. = FALSE)
  if (any(abs(v - round(v)) > 1e-8))
    stop("`", what, "` contains non-integer counts; germination counts ",
         "are counts of seeds.", call. = FALSE)
  invisible(TRUE)
}

.gf_check_denominator <- function(v, what, u) {
  if (length(v) != 1L || is.na(v) || !is.finite(v) || v <= 0 ||
      abs(v - round(v)) > 1e-8)
    stop("Unit `", u, "`: ", what, " must be a positive integer ",
         "(the unit has no valid denominator).", call. = FALSE)
  invisible(TRUE)
}

.gf_assert_data <- function(x, fn) {
  if (!is(x, "germinaFlow_data"))
    stop("`x` must be a germinaFlow_data object from GF_data() for ",
         fn, "().", call. = FALSE)
  invisible(TRUE)
}
