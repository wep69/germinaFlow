## Known-truth diagnostic assay: A d=0.60 median 4; B d=0.90 median 7;
## log-normal sigma 0.35 (b = 1/0.35 = 2.857), 8 dishes x 50, days 1:12.
make_diag <- function(seed = 99, days = 12) {
  set.seed(seed)
  diag <- do.call(rbind, lapply(list(A = c(0.60, 4), B = c(0.90, 7)),
    function(p) do.call(rbind, lapply(1:8, function(u) {
      g <- rbinom(1, 50, p[1])
      tt <- ceiling(rlnorm(g, log(p[2]), 0.35))
      data.frame(unit = u, time = seq_len(days),
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = 50)
    }))))
  diag$treatment <- rep(c("A", "B"), each = 8 * days)
  diag$unit_id <- paste(diag$treatment, diag$unit, sep = "-")
  GF_data(diag[, c("unit_id", "treatment", "time", "count", "n_seeds")],
          design = ~ treatment)
}

## Convert a drcSeedGerm interval dataset subset to GF_data.
## Datasets are already partial counts per (timeBef, timeAf] with a
## final Inf row; denominator is the per-dish total.
make_drcseedgerm <- function(dataset, subset_expr, treatment_col,
                             denom, unit_prefix) {
  e <- new.env()
  utils::data(list = dataset, package = "drcSeedGerm", envir = e)
  x <- get(dataset, envir = e)
  x <- x[eval(subset_expr, envir = x), , drop = FALSE]
  x <- x[is.finite(x$timeAf), , drop = FALSE]
  df <- data.frame(
    unit_id = paste0(unit_prefix, x$Dish),
    treatment = factor(x[[treatment_col]]),
    time = x$timeAf, count = x$nSeeds, n_seeds = denom,
    stringsAsFactors = FALSE)
  GF_data(df, design = ~ treatment)
}
