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
gf <- GF_data(sim(units = 8, seeds = 50), design = ~ treatment)
fit <- GF_tte(gf, dist = "lognormal", params_by = c("d", "e", "b"),
              B = 49, seed = 2)
GF_table(fit)[, c("cell", "estimand", "estimate", "ci_lower",
                  "ci_upper")]
