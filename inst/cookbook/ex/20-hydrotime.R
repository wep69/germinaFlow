library(germinaFlow)
set.seed(20261215)
eco <- do.call(rbind, lapply(c(0, -0.4, -0.8, -1.2), function(psi)
  do.call(rbind, lapply(1:4, function(u) {
    d <- 0.85 * (1 - exp(-(psi + 1.4) / 0.3))
    e <- 1.5 / (psi + 1.4)
    uu <- runif(25)
    tt <- ifelse(uu < d, e * (uu / (d - uu))^(1 / 3), Inf)
    data.frame(unit_id = paste(psi, u, sep = "-"),
               treatment = factor(psi), psi = psi, time = 1:14,
               count = tabulate(ceiling(tt[tt <= 14]), nbins = 14),
               n_seeds = 25)
  }))))
gf <- GF_data(eco, design = ~ treatment)
fit <- GF_hydrothermal(gf, model = "hydrotime", B = 19, seed = 1)
fit$parameters[, c("parameter", "estimate", "ci_lower", "ci_upper",
                   "identified")]
