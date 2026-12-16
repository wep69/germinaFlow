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
dat <- sim()
gf <- GF_data(dat, design = ~ treatment)
set.seed(3)
units <- unique(dat$unit_id)
seedlings <- do.call(rbind, lapply(units, function(u) {
  n <- sum(dat$count[dat$unit_id == u])
  if (n == 0) return(NULL)
  total <- rlnorm(n, log(if (startsWith(u, "A")) 8 else 11), 0.25)
  data.frame(unit_id = u, shoot = total * 0.4, root = total * 0.6)
}))
vig <- GF_vigor(seedlings, data = gf,
                indices = GF_indices(gf, B = 99, seed = 1),
                B = 199, seed = 1)
vig$joint
GF_table(vig, what = "correlations")
