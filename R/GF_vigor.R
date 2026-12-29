#' Seedling vigor connected to the germination assay, by experimental unit
#'
#' Aggregates seedling lengths (shoot, root and/or total) to the
#' experimental unit -- never treating seedlings within a unit as
#' inferential replicates -- computes growth, uniformity and vigor
#' indices per unit with between-unit uncertainty per design cell,
#' and, when the germination objects are supplied, joins capacity,
#' speed, uniformity and vigor in one table per cell/lot with
#' trait correlations estimated \emph{between units} (Phase 1 gap
#' L7: vigor disconnected from germination).
#'
#' @details
#' \strong{Indices per experimental unit} (lengths in the declared
#' \code{length_unit}, typically cm; means over measured seedlings
#' with non-\code{NA} lengths):
#' \describe{
#'   \item{\code{mean_shoot}, \code{mean_root}, \code{mean_total},
#'     \code{median_total}, \code{sd_total}, \code{cv_total}}{
#'     Mean/median/SD/CV of shoot, root and total (shoot + root, or
#'     the declared total) length.}
#'   \item{\code{root_shoot_ratio}}{Mean root / mean shoot.}
#'   \item{\code{growth_index}}{Sako et al. (2001) growth index as
#'     implemented in \pkg{SeedCalc}:
#'     \eqn{100 [w_r \bar{R} + (1 - w_r) \bar{S}]} with root weight
#'     \code{wr} (default 0.9).}
#'   \item{\code{uniformity_1}}{Sako/Castan uniformity index 1 as
#'     implemented in \pkg{SeedCalc}:
#'     \eqn{[1 - \sum|L_i - \bar{L}| / (n_{alive} \bar{L}_{alive})]
#'     \times 1000 - n_{dead} \times 50 / n}, where \eqn{L} is total
#'     length, alive seedlings have \eqn{L > 0} and dead/non-growing
#'     rows (\eqn{L = 0}) enter only through the penalty term. The
#'     formula is reproduced exactly, including its use of the
#'     all-seedling mean in the numerator deviations.}
#'   \item{\code{uniformity_2}}{Uniformity index 2 as implemented in
#'     \pkg{SeedCalc}:
#'     \eqn{1000 - [0.75\,SD(S) + 0.5\,SD(R) + 2.5\,SD(L) +
#'     50\,SD(R/S)]}, with \eqn{R/S = 0} when \eqn{S = 0}.}
#'   \item{\code{vigor_index}}{Sako et al. (2001) vigor index:
#'     \eqn{w_g \times Growth + (1 - w_g) \times Uniformity} with
#'     growth weight \code{wg} (default 0.7) and the uniformity
#'     variant declared by \code{uniformity}.}
#' }
#' These are the published Sako/Castan indices in the exact form
#' \pkg{SeedCalc} implements them (cross-checked numerically in the
#' validation scripts); no home-made formula is labelled as a
#' published index. Because \code{growth_index} scales with the
#' length unit, \code{vigor_index} values are comparable only within
#' the same length unit and weights -- both are recorded in the
#' object. Seedlings are measured individuals, not replicates:
#' uncertainty is between experimental units.
#'
#' \strong{Undefined values.} A unit with no measured seedlings
#' (including units of the [GF_data()] object absent from
#' \code{seedlings}) gets \code{NA} for every index with the reason
#' recorded in \code{$undefined} -- never a disguised zero. The same
#' applies to SD/CV/uniformity-2 with one seedling, root/shoot ratio
#' with mean shoot zero, and growth/uniformity-2/vigor when only
#' total length was supplied. \code{NA} lengths are excluded and
#' counted (\code{n_na}); negative or infinite lengths are errors.
#'
#' \strong{Joint germination x vigor table.} Supply \code{data}
#' (the [GF_data()] object) and optionally \code{tte} ([GF_tte()])
#' and/or \code{indices} ([GF_indices()]) from the same assay:
#' \code{$joint} then has one row per design cell with capacity
#' (\code{d} from the time-to-event fit and/or germinability from
#' the indices), speed (\code{e}/T50 and/or mean germination time),
#' uniformity (\code{b} and/or synchrony) and vigor (growth,
#' uniformity, vigor index, mean total length), each with its
#' interval from its own object. \code{$correlations} estimates
#' Pearson correlations between unit-level traits (vigor indices and
#' germination traits per unit) \emph{between experimental units},
#' pooled and after centring within design cell (the centred version
#' removes the treatment/lot effect that otherwise manufactures
#' correlation), with the number of units and a Fisher-z interval.
#' Correlations between seedlings would be pseudoreplication and are
#' never computed.
#'
#' \strong{Comparison.} The object can be passed to [GF_compare()]
#' for pairwise cell contrasts on vigor estimands (log scale for
#' positive lengths/growth, identity for uniformity/vigor indices,
#' which can be negative), reusing the declared family, Holm
#' adjustment and unit/block bootstrap, and to [GF_bootstrap()]
#' (units/blocks/strata/permutation contexts). If every defined unit
#' in a cell has the same index value, the bootstrap interval is
#' degenerate (zero width); this is warned about and recorded rather
#' than presented as precise knowledge.
#'
#' @param seedlings Data frame with one row per measured seedling:
#'   unit identifier, shoot and root lengths (and/or total length),
#'   optionally a seedling identifier and, when \code{data} is not
#'   supplied, the design columns.
#' @param data Optional \code{germinaFlow_data} object from
#'   [GF_data()] for the same assay. Units in \code{seedlings} must
#'   belong to it; units without seedlings are retained as \code{NA}
#'   with reason.
#' @param tte Optional \code{germinaFlow_tte} object from [GF_tte()]
#'   on \code{data}.
#' @param indices Optional \code{germinaFlow_indices} object from
#'   [GF_indices()] on \code{data}.
#' @param design Design specification as in [GF_data()] (formula or
#'   list), required when \code{data} is not supplied; the design
#'   columns must then be present in \code{seedlings} and constant
#'   within unit.
#' @param unit,seedling Names of the unit-identifier and optional
#'   seedling-identifier columns. Duplicated seedling identifiers
#'   within a unit are an error (repeated measures must be resolved
#'   before analysis).
#' @param shoot,root,total Names of the shoot, root and total length
#'   columns. Supply \code{shoot} + \code{root}, or \code{total}
#'   alone (growth/uniformity-2/vigor then undefined with reason),
#'   or all three (total must equal shoot + root within tolerance).
#' @param wr,wg Root weight in the growth index and growth weight in
#'   the vigor index, each in [0, 1] (defaults 0.9 and 0.7, the
#'   Sako/\pkg{SeedCalc} defaults).
#' @param uniformity Uniformity variant entering \code{vigor_index}:
#'   \code{"unif_1"} (default) or \code{"unif_2"}.
#' @param B,seed Bootstrap replicates/seed for cell-summary intervals
#'   (resampling units within cell, or whole blocks in blocked
#'   designs; 0 suppresses intervals).
#' @param conf.level Confidence level.
#' @param ci_method \code{"t"} (default, t-inflated bootstrap SD,
#'   consistent with [GF_compare()]) or \code{"percentile"}.
#' @param length_unit Declared length unit (recorded; indices are
#'   comparable only within it).
#'
#' @return An object of class \code{germinaFlow_vigor}: list with
#'   \code{by_unit} (one row per experimental unit: design, cell,
#'   counts measured/alive/NA, all indices), \code{summary} (per cell
#'   x index: mean, between-unit SD, numbers of units/defined,
#'   interval, \code{B.used}/\code{B.failed}), \code{definitions},
#'   \code{undefined} (unit, index, reason), \code{joint} (joint
#'   germination x vigor table per cell, or \code{NULL}),
#'   \code{correlations} (between-unit trait correlations, pooled
#'   and cell-centred, with n units and interval), \code{design},
#'   \code{data}, weights, \code{warnings} and \code{call}.
#'
#' @references
#' Sako, Y., McDonald, M. B., Fujimura, K., Evans, A. F. & Bennett,
#' M. A. (2001). A system for automated seed vigour assessment.
#' \emph{Seed Science and Technology} 29(3): 625--636. (No DOI
#' located in the Phase 1 verification; cited without DOI.)
#'
#' Castan, D. O. C., Gomes-Junior, F. G. & Marcos-Filho, J. (2018).
#' Vigor-S, a new system for evaluating the physiological potential
#' of maize seeds. \emph{Scientia Agricola} 75(2): 167--172.
#' \doi{10.1590/1678-992X-2016-0401}
#'
#' @examples
#' ## ---- Example 1 (ecological / dormancy): scarification improves
#' ## both germination and seedling vigor; joint table and
#' ## between-unit correlation. Simulated, seed recorded.
#' set.seed(20261215)
#' eco <- do.call(rbind, lapply(
#'   list(control = c(0.35, 3.5), scarified = c(0.85, 6)),
#'   function(p) do.call(rbind, lapply(1:6, function(u) {
#'     g <- rbinom(1, 25, p[1])
#'     tt <- ceiling(rlnorm(g, log(5), 0.4))
#'     data.frame(unit = u, time = 1:14,
#'                count = tabulate(tt[tt <= 14], nbins = 14),
#'                n_seeds = 25, g = g, len = p[2])
#'   }))))
#' eco$treatment <- rep(c("control", "scarified"), each = 6 * 14)
#' eco$unit_id <- paste(eco$treatment, eco$unit, sep = "-")
#' gf_eco <- GF_data(eco[, c("unit_id", "treatment", "time", "count",
#'                           "n_seeds")], design = ~ treatment)
#' units_eco <- unique(eco[, c("unit_id", "g", "len")])
#' seed_eco <- do.call(rbind, lapply(seq_len(nrow(units_eco)),
#'   function(i) {
#'     n <- units_eco$g[i]
#'     if (n == 0) return(NULL)
#'     total <- rlnorm(n, log(units_eco$len[i]), 0.25)
#'     frac <- 0.38 + 0.02 * ((seq_len(n) + i) %% 3)
#'     data.frame(unit_id = units_eco$unit_id[i],
#'                shoot = total * frac, root = total * (1 - frac))
#'   }))
#' vig_eco <- GF_vigor(seed_eco, data = gf_eco,
#'                     indices = GF_indices(gf_eco, B = 99, seed = 1),
#'                     B = 199, seed = 1)
#' vig_eco
#' vig_eco$joint
#'
#' ## ---- Example 2 (agronomic): seed lots in blocks, vigor only
#' ## (no germination objects); whole-block bootstrap intervals.
#' set.seed(7)
#' seed_agro <- do.call(rbind, lapply(1:5, function(b)
#'   do.call(rbind, lapply(c("lotA", "lotB"), function(lot) {
#'     n <- 20
#'     total <- rlnorm(n, log(if (lot == "lotA") 12 else 9), 0.2)
#'     frac <- 0.43 + 0.02 * ((seq_len(n) + b) %% 3)
#'     data.frame(unit_id = paste(b, lot, sep = "-"), block = b,
#'                lot = lot, shoot = total * frac,
#'                root = total * (1 - frac))
#'   }))))
#' vig_agro <- GF_vigor(seed_agro, design = ~ block + lot,
#'                      B = 199, seed = 2)
#' vig_agro$summary[vig_agro$summary$index %in%
#'                  c("growth_index", "vigor_index"), ]
#'
#' ## ---- Example 3 (diagnostic, known truth): hand-checkable unit
#' ## plus a unit with no seedlings (NA with reason, never zero).
#' seed_diag <- data.frame(
#'   unit_id = c(rep("A-1", 4), rep("A-2", 4), rep("B-1", 4),
#'               rep("B-2", 4)),
#'   treatment = rep(c("A", "B"), each = 8),
#'   shoot = c(2, 3, 4, 5, 2, 3, 4, 6, 1, 1, 1, 1, 2, 2, 2, 2),
#'   root = c(6, 7, 8, 9, 6, 7, 8, 10, 3, 3, 3, 3, 4, 4, 4, 4))
#' ## A units: mean shoot 3.5, mean root 7.5, mean total 11,
#' ## growth = 100*(0.9*7.5 + 0.1*3.5) = 710.
#' vig_diag <- GF_vigor(seed_diag, design = ~ treatment,
#'                      B = 99, seed = 3)
#' vig_diag$by_unit[, c("unit_id", "mean_shoot", "mean_root",
#'                      "mean_total", "growth_index", "vigor_index")]
#' ## A unit without seedlings, via the germination object:
#' germ_diag <- data.frame(
#'   unit_id = rep(c("A-1", "A-2", "A-3", "B-1", "B-2"), each = 3),
#'   treatment = rep(c("A", "A", "A", "B", "B"), each = 3),
#'   time = rep(1:3, 5), count = c(1, 2, 1, 1, 2, 1, 0, 0, 0,
#'                                 2, 1, 1, 2, 1, 1),
#'   n_seeds = 10)
#' gf_diag <- GF_data(germ_diag, design = ~ treatment)
#' vig_diag2 <- GF_vigor(seed_diag, data = gf_diag, B = 99, seed = 3)
#' vig_diag2$by_unit[vig_diag2$by_unit$unit_id == "A-3",
#'                   c("unit_id", "n_measured", "vigor_index")]
#' head(vig_diag2$undefined)
#'
#' @export
GF_vigor <- function(seedlings, data = NULL, tte = NULL,
                     indices = NULL, design = NULL,
                     unit = "unit_id", seedling = NULL,
                     shoot = "shoot", root = "root", total = NULL,
                     wr = 0.9, wg = 0.7,
                     uniformity = c("unif_1", "unif_2"),
                     B = 499L, seed = NULL, conf.level = 0.95,
                     ci_method = c("t", "percentile"),
                     length_unit = "cm") {
  uniformity <- match.arg(uniformity)
  ci_method <- match.arg(ci_method)
  call <- match.call()
  if (!is.data.frame(seedlings) || !nrow(seedlings))
    stop("`seedlings` must be a non-empty data frame with one row ",
         "per measured seedling.", call. = FALSE)
  if (!unit %in% names(seedlings))
    stop("Unit column `", unit, "` not found in `seedlings` ",
         "(columns: ", paste(names(seedlings), collapse = ", "), ").",
         call. = FALSE)
  if (length(wr) != 1L || !is.finite(wr) || wr < 0 || wr > 1)
    stop("`wr` (root weight) must be a single number in [0, 1].",
         call. = FALSE)
  if (length(wg) != 1L || !is.finite(wg) || wg < 0 || wg > 1)
    stop("`wg` (growth weight) must be a single number in [0, 1].",
         call. = FALSE)
  if (conf.level <= 0 || conf.level >= 1)
    stop("`conf.level` must be in (0, 1).", call. = FALSE)
  if (length(B) != 1L || is.na(B) || B < 0)
    stop("`B` must be a single non-negative integer.", call. = FALSE)
  B <- as.integer(B)
  warns <- character()

  has_shoot <- shoot %in% names(seedlings)
  has_root <- root %in% names(seedlings)
  has_total <- !is.null(total) && total %in% names(seedlings)
  if (!is.null(total) && !has_total)
    stop("Total-length column `", total, "` not found in ",
         "`seedlings`.", call. = FALSE)
  if (xor(has_shoot, has_root))
    stop("Supply both shoot (`", shoot, "`) and root (`", root,
         "`) columns, or total length alone; only one of shoot/root ",
         "was found.", call. = FALSE)
  if (!has_shoot && !has_total)
    stop("No length columns found: expected shoot (`", shoot,
         "`) + root (`", root, "`) or a declared `total` column.",
         call. = FALSE)
  check_len <- function(v, nm) {
    if (!is.numeric(v))
      stop("Length column `", nm, "` must be numeric.", call. = FALSE)
    if (any(is.infinite(v)))
      stop("Length column `", nm, "` contains infinite values.",
           call. = FALSE)
    if (any(v < 0, na.rm = TRUE))
      stop("Length column `", nm, "` contains negative lengths ",
           "(min ", min(v, na.rm = TRUE), "); lengths cannot be ",
           "negative -- check units and data entry.", call. = FALSE)
    as.numeric(v)
  }
  shoot_v <- if (has_shoot) check_len(seedlings[[shoot]], shoot)
  root_v <- if (has_root) check_len(seedlings[[root]], root)
  total_v <- if (has_total) check_len(seedlings[[total]], total)
  if (has_shoot && has_total) {
    both <- is.finite(shoot_v) & is.finite(root_v) &
      is.finite(total_v)
    if (any(abs(total_v[both] - shoot_v[both] - root_v[both]) >
            1e-6 * pmax(1, total_v[both])))
      stop("Declared total length does not equal shoot + root for ",
           sum(abs(total_v[both] - shoot_v[both] - root_v[both]) >
               1e-6 * pmax(1, total_v[both])),
           " seedling(s); resolve which measurement is authoritative ",
           "before analysis.", call. = FALSE)
  }
  uid <- as.character(seedlings[[unit]])
  if (anyNA(uid) || any(uid == ""))
    stop("Unit identifiers in `seedlings` must not be NA or empty.",
         call. = FALSE)
  if (!is.null(seedling)) {
    if (!seedling %in% names(seedlings))
      stop("Seedling column `", seedling, "` not found.",
           call. = FALSE)
    sid <- as.character(seedlings[[seedling]])
    if (anyNA(sid) || any(sid == ""))
      stop("Seedling identifiers must not be NA or empty.",
           call. = FALSE)
    dup <- duplicated(paste(uid, sid, sep = "\r"))
    if (any(dup))
      stop("Duplicated seedling identifier(s) within unit: ",
           paste(unique(paste(uid[dup], sid[dup], sep = "/")),
                 collapse = ", "),
           ". Repeated measures on the same seedling must be ",
           "resolved (one declared measurement occasion) before ",
           "analysis; seedlings are not replicates.", call. = FALSE)
  }

  ## ---- unit table / design ---------------------------------------------
  if (!is.null(data)) {
    .gf_assert_data(data, "GF_vigor")
    design_obj <- data$design
    units <- data$units
    unknown <- setdiff(unique(uid), units$unit_id)
    if (length(unknown))
      stop("Seedling unit(s) not in the GF_data() object: ",
           paste(unknown, collapse = ", "),
           ". Unit identifiers must match the germination assay ",
           "exactly.", call. = FALSE)
    ## design columns supplied in seedlings must agree with data
    for (f in c(design_obj$treatment, design_obj$block)) {
      if (f %in% names(seedlings)) {
        declared <- as.character(units[[f]][match(uid, units$unit_id)])
        given <- as.character(seedlings[[f]])
        if (any(given != declared))
          stop("Design column `", f, "` in `seedlings` disagrees ",
               "with the GF_data() object for unit(s) ",
               paste(unique(uid[given != declared]),
                     collapse = ", "), ".", call. = FALSE)
      }
    }
    unit_table <- units[, c("unit_id", design_obj$treatment,
                            if (!is.null(design_obj$block))
                              design_obj$block,
                            "cell", "n_seeds", "denominator_n",
                            "n_germinated"), drop = FALSE]
  } else {
    if (is.null(design))
      stop("Supply either `data` (a GF_data() object) or `design` ",
           "with the design columns present in `seedlings`.",
           call. = FALSE)
    spec <- .gf_parse_design(design, "block")
    treatment <- spec$treatment; block_col <- spec$block
    missing_cols <- setdiff(c(treatment, block_col), names(seedlings))
    if (length(missing_cols))
      stop("Design column(s) not found in `seedlings`: ",
           paste(missing_cols, collapse = ", "), ".", call. = FALSE)
    unit_ids <- unique(uid)
    rows <- lapply(unit_ids, function(u) {
      ii <- which(uid == u)
      row <- data.frame(unit_id = u, stringsAsFactors = FALSE)
      for (f in c(treatment, block_col)) {
        vals <- unique(as.character(seedlings[[f]][ii]))
        if (length(vals) > 1L)
          stop("Design column `", f, "` varies within unit `", u,
               "`; design factors are unit-level.", call. = FALSE)
        if (is.na(vals))
          stop("Design column `", f, "` is NA for unit `", u, "`.",
               call. = FALSE)
        row[[f]] <- vals
      }
      row
    })
    unit_table <- do.call(rbind, rows); rownames(unit_table) <- NULL
    for (f in c(treatment, block_col))
      unit_table[[f]] <- factor(unit_table[[f]])
    unit_table$cell <- .gf_cell_id(unit_table, treatment)
    unit_table$n_seeds <- NA_real_
    unit_table$denominator_n <- NA_real_
    unit_table$n_germinated <- NA_real_
    design_obj <- list(
      type = .gf_design_type(treatment, block_col),
      treatment = treatment, block = block_col, unit = unit,
      formula = spec$formula,
      cells = unique(unit_table[, c(treatment, "cell"), drop = FALSE]))
    rownames(design_obj$cells) <- NULL
  }
  if (!is.null(tte) && !inherits(tte, "germinaFlow_tte"))
    stop("`tte` must be a germinaFlow_tte object from GF_tte().",
         call. = FALSE)
  if (!is.null(indices) && !inherits(indices, "germinaFlow_indices"))
    stop("`indices` must be a germinaFlow_indices object from ",
         "GF_indices().", call. = FALSE)
  if ((!is.null(tte) || !is.null(indices)) && is.null(data))
    stop("`tte`/`indices` need the matching `data` GF_data() object ",
         "so units and cells can be verified.", call. = FALSE)

  ## ---- per-unit indices ---------------------------------------------------
  index_names <- c("mean_shoot", "mean_root", "mean_total",
                   "median_total", "sd_total", "cv_total",
                   "root_shoot_ratio", "growth_index",
                   "uniformity_1", "uniformity_2", "vigor_index")
  per_unit <- lapply(unit_table$unit_id, function(u) {
    ii <- which(uid == u)
    s <- if (has_shoot) shoot_v[ii] else rep(NA_real_, length(ii))
    r <- if (has_root) root_v[ii] else rep(NA_real_, length(ii))
    tot <- if (has_shoot) s + r else total_v[ii]
    .gf_vigor_unit(s, r, tot, has_shoot, wr, wg, uniformity)
  })
  by_unit <- unit_table
  by_unit$n_measured <- vapply(per_unit, function(p) p$n_measured,
                               integer(1))
  by_unit$n_alive <- vapply(per_unit, function(p) p$n_alive,
                            integer(1))
  by_unit$n_na <- vapply(per_unit, function(p) p$n_na, integer(1))
  for (nm in index_names)
    by_unit[[nm]] <- vapply(per_unit, function(p) p$values[[nm]],
                            numeric(1))
  rownames(by_unit) <- NULL
  undefined <- do.call(rbind, lapply(seq_along(per_unit), function(i) {
    r <- per_unit[[i]]$reasons
    if (!length(r)) return(NULL)
    data.frame(unit_id = unit_table$unit_id[i], index = names(r),
               reason = unname(r), stringsAsFactors = FALSE)
  }))
  if (is.null(undefined))
    undefined <- data.frame(unit_id = character(),
                            index = character(),
                            reason = character(),
                            stringsAsFactors = FALSE)
  rownames(undefined) <- NULL
  if (!is.null(data)) {
    over <- by_unit$n_measured > by_unit$n_germinated
    if (any(over, na.rm = TRUE))
      warns <- c(warns, sprintf(
        "%d unit(s) have more measured seedlings than germinated seeds in the GF_data() object (%s); check that the germination criterion and the seedling sampling refer to the same event.",
        sum(over, na.rm = TRUE),
        paste(by_unit$unit_id[over], collapse = ", ")))
    none <- by_unit$n_measured == 0L
    if (any(none))
      warns <- c(warns, sprintf(
        "%d unit(s) have no measured seedlings (%s); their vigor indices are NA with recorded reasons, and cell means use the remaining units.",
        sum(none), paste(by_unit$unit_id[none], collapse = ", ")))
  }

  ## ---- cell summary with between-unit bootstrap ---------------------------
  cells <- design_obj$cells$cell
  block_col <- design_obj$block
  context <- if (!is.null(block_col)) "blocks" else "units"
  alpha <- 1 - conf.level
  df_t <- if (context == "blocks")
    length(unique(by_unit[[block_col]])) - 1L else
    min(table(factor(by_unit$cell, levels = cells))) - 1L
  reps <- NULL
  if (B > 0L && context == "blocks") {
    w_fb <- .gf_few_blocks_warning(.gf_n_blocks(by_unit, block_col))
    if (!is.null(w_fb)) warns <- c(warns, w_fb)
  }
  if (B > 0L) {
    restore <- .gf_seed_guard(seed)
    on.exit(restore(), add = TRUE)
    reps <- matrix(NA_real_, B, length(cells) * length(index_names))
    for (i in seq_len(B)) {
      idx <- if (context == "blocks") {
        blocks <- unique(by_unit[[block_col]])
        drawn <- sample(blocks, length(blocks), replace = TRUE)
        unlist(lapply(drawn, function(bl)
          which(by_unit[[block_col]] == bl)), use.names = FALSE)
      } else {
        unlist(lapply(split(seq_len(nrow(by_unit)),
                            factor(by_unit$cell, levels = cells)),
                      function(ii) sample(ii, length(ii),
                                          replace = TRUE)),
               use.names = FALSE)
      }
      sub <- by_unit[idx, , drop = FALSE]
      for (ei in seq_along(index_names)) for (pi in seq_along(cells)) {
        v <- sub[[index_names[ei]]][sub$cell == cells[pi]]
        v <- v[!is.na(v)]
        reps[i, (ei - 1L) * length(cells) + pi] <-
          if (length(v)) mean(v) else NA_real_
      }
    }
  }
  summary_rows <- list()
  for (cell in cells) {
    sub <- by_unit[by_unit$cell == cell, , drop = FALSE]
    for (ei in seq_along(index_names)) {
      nm <- index_names[ei]
      vals <- sub[[nm]]; defined <- vals[!is.na(vals)]
      m <- if (length(defined)) mean(defined) else NA_real_
      s <- if (length(defined) >= 2L) sd(defined) else NA_real_
      lo <- hi <- NA_real_; b_used <- 0L; b_failed <- 0L
      if (!is.null(reps)) {
        v <- reps[, (ei - 1L) * length(cells) +
                    match(cell, cells)]
        v <- v[is.finite(v)]; b_used <- length(v)
        b_failed <- B - b_used
        if (b_used >= 10L && is.finite(m)) {
          if (ci_method == "t") {
            crit <- if (is.finite(df_t) && df_t >= 1L)
              qt(1 - alpha / 2, df_t) else qnorm(1 - alpha / 2)
            lo <- m - crit * sd(v); hi <- m + crit * sd(v)
          } else {
            qs <- quantile(v, c(alpha / 2, 1 - alpha / 2),
                           names = FALSE, type = 7)
            lo <- qs[1L]; hi <- qs[2L]
          }
        }
      }
      row <- sub[1L, design_obj$treatment, drop = FALSE]
      row$cell <- cell; row$index <- nm; row$mean <- m; row$sd <- s
      row$n_units <- nrow(sub); row$n_defined <- length(defined)
      row$ci_lower <- lo; row$ci_upper <- hi
      row$conf.level <- conf.level; row$ci_method <- ci_method
      row$context <- context
      row$B <- B; row$B.used <- as.integer(b_used)
      row$B.failed <- as.integer(b_failed)
      row$seed <- if (is.null(seed)) NA_integer_ else as.integer(seed)
      summary_rows[[length(summary_rows) + 1L]] <- row
    }
  }
  summary_df <- do.call(rbind, summary_rows)
  rownames(summary_df) <- NULL
  degenerate <- summary_df$B.used >= 10L &
    is.finite(summary_df$ci_lower) & is.finite(summary_df$ci_upper) &
    summary_df$ci_lower == summary_df$ci_upper
  if (any(degenerate)) {
    deg <- summary_df[degenerate, , drop = FALSE]
    shown <- paste(sprintf("%s/%s", deg$cell, deg$index),
                   collapse = ", ")
    if (nrow(deg) > 8L)
      shown <- paste0(paste(sprintf("%s/%s", deg$cell[1:8],
                                    deg$index[1:8]),
                            collapse = ", "), ", ...")
    warns <- c(warns, sprintf(
      "Degenerate bootstrap interval(s) (zero width) for %d cell x index summary row(s): %s. Every defined experimental unit in the cell has the same value, so the bootstrap cannot estimate between-unit uncertainty; do not read the zero-width interval as precision.",
      nrow(deg), shown))
  }

  ## ---- joint table and between-unit correlations --------------------------
  joint <- NULL; correlations <- NULL
  if (!is.null(data)) {
    joint <- .gf_vigor_joint(by_unit, summary_df, cells, data, tte,
                             indices)
    correlations <- .gf_vigor_correlations(by_unit, data, indices)
  }

  for (w in warns) warning(w, call. = FALSE)
  structure(
    list(by_unit = by_unit, summary = summary_df,
         definitions = .gf_vigor_definitions(wr, wg, uniformity,
                                             length_unit),
         undefined = undefined, joint = joint,
         correlations = correlations,
         design = design_obj, data = data,
         weights = list(wr = wr, wg = wg, uniformity = uniformity),
         length_unit = length_unit,
         has_shoot_root = has_shoot,
         B = B, seed = seed, conf.level = conf.level,
         ci_method = ci_method, context = context,
         warnings = warns, call = call),
    class = "germinaFlow_vigor")
}

#' @export
print.germinaFlow_vigor <- function(x, ...) {
  cat("germinaFlow seedling vigor (", nrow(x$by_unit),
      " experimental units, ", length(unique(x$by_unit$cell)),
      " cell(s); lengths in ", x$length_unit,
      "; wr = ", x$weights$wr, ", wg = ", x$weights$wg,
      ", uniformity = ", x$weights$uniformity, ")\n", sep = "")
  show <- x$summary[x$summary$index %in%
                    c("mean_total", "growth_index", "uniformity_1",
                      "vigor_index"), , drop = FALSE]
  print(show[, c("cell", "index", "mean", "sd", "n_units",
                 "n_defined", "ci_lower", "ci_upper")],
        row.names = FALSE)
  cat("  seedlings are measured individuals, not replicates;",
      "uncertainty is between units (", x$context,
      " bootstrap, B = ", x$B, ").\n", sep = "")
  if (!is.null(x$joint))
    cat("  Joint germination x vigor table per cell in $joint;",
        "between-unit correlations in $correlations.\n")
  if (nrow(x$undefined))
    cat(" ", nrow(x$undefined),
        "undefined index value(s) with reasons in $undefined.\n")
  if (length(x$warnings)) {
    cat("  warnings:\n")
    for (w in x$warnings) cat("    -", w, "\n")
  }
  invisible(x)
}

## ---- internal -------------------------------------------------------------

.gf_vigor_unit <- function(shoot, root, total, has_shoot_root,
                           wr, wg, uniformity) {
  values <- list(); reasons <- character()
  set <- function(nm, v, reason = NULL) {
    if (is.null(v) || length(v) != 1L || !is.finite(v)) {
      values[[nm]] <<- NA_real_
      reasons[nm] <<- if (is.null(reason)) "undefined" else reason
    } else values[[nm]] <<- v
  }
  keep <- is.finite(total)
  n_na <- sum(!keep)
  s <- shoot[keep]; r <- root[keep]; tot <- total[keep]
  n <- length(tot); alive <- tot > 0
  no_seed <- "no measured seedlings in this unit"
  total_only <- "only total length supplied (shoot/root needed)"
  if (n == 0L) {
    for (nm in c("mean_shoot", "mean_root", "mean_total",
                 "median_total", "sd_total", "cv_total",
                 "root_shoot_ratio", "growth_index",
                 "uniformity_1", "uniformity_2", "vigor_index"))
      set(nm, NA_real_, no_seed)
    return(list(values = values, reasons = reasons, n_measured = 0L,
                n_alive = 0L, n_na = as.integer(n_na)))
  }
  if (has_shoot_root) {
    set("mean_shoot", mean(s)); set("mean_root", mean(r))
  } else {
    set("mean_shoot", NA_real_, total_only)
    set("mean_root", NA_real_, total_only)
  }
  set("mean_total", mean(tot))
  set("median_total", stats::median(tot))
  if (n >= 2L) {
    set("sd_total", sd(tot))
    set("cv_total", if (mean(tot) > 0) 100 * sd(tot) / mean(tot)
        else NA_real_, "mean total length is zero")
  } else {
    set("sd_total", NA_real_, "fewer than two measured seedlings")
    set("cv_total", NA_real_, "fewer than two measured seedlings")
  }
  if (!has_shoot_root) {
    set("root_shoot_ratio", NA_real_, total_only)
    set("growth_index", NA_real_, total_only)
  } else {
    set("root_shoot_ratio",
        if (mean(s) > 0) mean(r) / mean(s) else NA_real_,
        "mean shoot length is zero")
    set("growth_index", 100 * (wr * mean(r) + (1 - wr) * mean(s)))
  }
  ## uniformity 1 (Sako/Castan via SeedCalc, exact form)
  if (sum(alive) == 0L) {
    set("uniformity_1", NA_real_,
        "no seedling with positive total length")
  } else {
    desv <- sum(abs(tot[alive] - mean(tot)))
    penalty <- sum(!alive) * (50 / n)
    set("uniformity_1",
        (1 - desv / (sum(alive) * mean(tot[alive]))) * 1000 - penalty)
  }
  if (!has_shoot_root) {
    set("uniformity_2", NA_real_, total_only)
  } else if (n < 2L) {
    set("uniformity_2", NA_real_,
        "fewer than two measured seedlings")
  } else {
    ratio <- ifelse(s > 0, r / s, 0)
    set("uniformity_2",
        1000 - (0.75 * sd(s) + 0.5 * sd(r) + 2.5 * sd(tot) +
                50 * sd(ratio)))
  }
  unif_nm <- if (uniformity == "unif_1") "uniformity_1"
             else "uniformity_2"
  if (is.finite(values$growth_index) && is.finite(values[[unif_nm]]))
    set("vigor_index",
        wg * values$growth_index + (1 - wg) * values[[unif_nm]])
  else
    set("vigor_index", NA_real_,
        if (!has_shoot_root) total_only
        else paste("growth or", unif_nm, "undefined in this unit"))
  list(values = values, reasons = reasons,
       n_measured = as.integer(n),
       n_alive = as.integer(sum(alive)),
       n_na = as.integer(n_na))
}

.gf_vigor_definitions <- function(wr, wg, uniformity, length_unit) {
  data.frame(
    index = c("mean_shoot", "mean_root", "mean_total",
              "median_total", "sd_total", "cv_total",
              "root_shoot_ratio", "growth_index", "uniformity_1",
              "uniformity_2", "vigor_index"),
    label = c("Mean shoot length", "Mean root length",
              "Mean total length", "Median total length",
              "SD of total length (within unit)",
              "CV of total length within unit (%)",
              "Root/shoot ratio (means)",
              "Growth index (Sako)",
              "Uniformity index 1 (Sako/Castan)",
              "Uniformity index 2 (Sako/Castan)",
              "Vigor index (Sako)"),
    formula = c("mean(shoot)", "mean(root)", "mean(shoot + root)",
                "median(total)", "sd(total)",
                "100 * sd(total) / mean(total)",
                "mean(root) / mean(shoot)",
                sprintf("100 * (%.2f*mean(root) + %.2f*mean(shoot))",
                        wr, 1 - wr),
                "(1 - sum|L_alive - mean(L)|/(n_alive*mean(L_alive)))*1000 - n_dead*50/n",
                "1000 - (0.75*sd(shoot) + 0.5*sd(root) + 2.5*sd(total) + 50*sd(root/shoot))",
                sprintf("%.2f*growth_index + %.2f*%s", wg, 1 - wg,
                        if (uniformity == "unif_1") "uniformity_1"
                        else "uniformity_2")),
    unit = c(length_unit, length_unit, length_unit, length_unit,
             length_unit, "%", "ratio",
             paste0("100 x ", length_unit), "index (0-1000 scale)",
             "index (0-1000 scale)", "index"),
    reference = c(rep("unit summary", 7L),
                  "Sako et al. 2001 via SeedCalc",
                  "Sako et al. 2001; Castan et al. 2018 via SeedCalc",
                  "Sako et al. 2001; Castan et al. 2018 via SeedCalc",
                  "Sako et al. 2001 via SeedCalc"),
    stringsAsFactors = FALSE)
}

.gf_vigor_joint <- function(by_unit, summary_df, cells, data, tte,
                            indices) {
  get_summary <- function(nm, col) {
    vapply(cells, function(cell) {
      z <- summary_df[summary_df$cell == cell &
                      summary_df$index == nm, ]
      if (nrow(z)) z[[col]][1L] else NA_real_
    }, numeric(1))
  }
  out <- data.frame(cell = cells, stringsAsFactors = FALSE)
  out$n_units <- as.integer(table(factor(by_unit$cell,
                                         levels = cells)))
  out$n_units_vigor <- vapply(cells, function(cell)
    sum(by_unit$n_measured[by_unit$cell == cell] > 0), integer(1))
  if (!is.null(tte)) {
    est <- tte$estimands
    grab <- function(nm, col) vapply(cells, function(cell) {
      z <- est[est$estimand == nm & "cell" %in% names(est) &
               as.character(est$cell) == cell, ]
      if (nrow(z)) z[[col]][1L] else NA_real_
    }, numeric(1))
    out$capacity_d <- grab("d", "estimate")
    out$capacity_d_ci_lower <- grab("d", "ci_lower")
    out$capacity_d_ci_upper <- grab("d", "ci_upper")
    out$speed_e_T50 <- grab("e", "estimate")
    out$uniformity_b <- grab("b", "estimate")
    p_nm <- paste0("P(", format(tte$last_time, trim = TRUE), ")")
    out$P_t_end <- grab(p_nm, "estimate")
  }
  if (!is.null(indices)) {
    sm <- indices$summary
    grab_i <- function(nm, col = "mean") vapply(cells, function(cell) {
      z <- sm[sm$cell == cell & sm$index == nm, ]
      if (nrow(z)) z[[col]][1L] else NA_real_
    }, numeric(1))
    out$germinability_pct <- grab_i("grp")
    out$germinability_ci_lower <- grab_i("grp", "ci_lower")
    out$germinability_ci_upper <- grab_i("grp", "ci_upper")
    out$mean_germ_time <- grab_i("mgt")
    out$maguire_gsi <- grab_i("gsi")
    out$synchrony <- grab_i("synchrony")
  }
  if (is.null(tte) && is.null(indices)) {
    units <- data$units
    out$germinability_pct <- vapply(cells, function(cell) {
      ii <- units$cell == cell
      100 * sum(units$n_germinated[ii]) /
        sum(units$denominator_n[ii])
    }, numeric(1))
  }
  for (nm in c("mean_total", "growth_index", "uniformity_1",
               "vigor_index")) {
    out[[nm]] <- get_summary(nm, "mean")
    out[[paste0(nm, "_ci_lower")]] <- get_summary(nm, "ci_lower")
    out[[paste0(nm, "_ci_upper")]] <- get_summary(nm, "ci_upper")
  }
  rownames(out) <- NULL
  out
}

.gf_vigor_correlations <- function(by_unit, data, indices) {
  traits <- by_unit[, c("unit_id", "cell", "mean_total",
                        "growth_index", "uniformity_1",
                        "vigor_index"), drop = FALSE]
  units <- data$units
  traits$germinability_pct <-
    100 * units$n_germinated[match(traits$unit_id, units$unit_id)] /
    units$denominator_n[match(traits$unit_id, units$unit_id)]
  if (!is.null(indices)) {
    bu <- indices$by_unit
    m <- match(traits$unit_id, bu$unit_id)
    traits$mean_germ_time <- bu$mgt[m]
    traits$maguire_gsi <- bu$gsi[m]
    traits$synchrony <- bu$synchrony[m]
  }
  trait_names <- setdiff(names(traits), c("unit_id", "cell"))
  rows <- list()
  for (pair in utils::combn(trait_names, 2L, simplify = FALSE)) {
    for (scope in c("pooled", "cell_centred")) {
      x <- traits[[pair[1L]]]; y <- traits[[pair[2L]]]
      if (scope == "cell_centred") {
        centre <- function(v) v - ave(v, traits$cell,
          FUN = function(z) mean(z, na.rm = TRUE))
        x <- centre(x); y <- centre(y)
      }
      ok <- is.finite(x) & is.finite(y)
      n <- sum(ok)
      r <- lo <- hi <- NA_real_
      if (n >= 4L && sd(x[ok]) > 0 && sd(y[ok]) > 0) {
        r <- stats::cor(x[ok], y[ok])
        if (is.finite(r) && abs(r) < 1) {
          z <- atanh(r)
          df_adj <- if (scope == "cell_centred")
            length(unique(traits$cell[ok])) else 0L
          se <- 1 / sqrt(max(n - df_adj - 3L, 1L))
          lo <- tanh(z - qnorm(0.975) * se)
          hi <- tanh(z + qnorm(0.975) * se)
        }
      }
      rows[[length(rows) + 1L]] <- data.frame(
        trait_1 = pair[1L], trait_2 = pair[2L], scope = scope,
        method = "Pearson between experimental units",
        n_units = n, correlation = r, ci_lower = lo, ci_upper = hi,
        stringsAsFactors = FALSE)
    }
  }
  out <- do.call(rbind, rows); rownames(out) <- NULL
  out
}
