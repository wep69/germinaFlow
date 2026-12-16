library(germinaFlow)
sim <- function(seed = 1, d = c(A = 0.60, B = 0.85), med = c(A = 4, B = 6),
                units = 6, seeds = 25, days = 14) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(1:units, function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = 1:days,
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- GF_data(sim(), design = ~ treatment)
a <- GF_indices(gf, B = 99, seed = 1,
                quantile_basis = "final_germinated")$summary
b <- GF_indices(gf, B = 99, seed = 1,
                quantile_basis = "denominator")$summary
rbind(final = a[a$index == "t50", c("cell", "mean")],
      denom = b[b$index == "t50", c("cell", "mean")])
