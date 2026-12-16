## Small hand-checkable assay: 2 treatments x 3 units, times 1:4, 10 seeds.
## Unit A-1 partial counts 1,3,2,0 (G=6); A-2: 0,0,0,0 (none);
## A-3: 2,2,2,2 (G=8); B units all 0,5,5,0 (G=10).
make_small <- function(counts = c("partial", "cumulative")) {
  counts <- match.arg(counts)
  partial <- list("A-1" = c(1, 3, 2, 0), "A-2" = c(0, 0, 0, 0),
                  "A-3" = c(2, 2, 2, 2), "B-1" = c(0, 5, 5, 0),
                  "B-2" = c(0, 5, 5, 0), "B-3" = c(0, 5, 5, 0))
  df <- do.call(rbind, lapply(names(partial), function(u) {
    v <- partial[[u]]
    data.frame(unit_id = u, treatment = substr(u, 1, 1), time = 1:4,
               count = if (counts == "cumulative") cumsum(v) else v,
               n_seeds = 10, stringsAsFactors = FALSE)
  }))
  GF_data(df, design = ~ treatment, counts = counts)
}
