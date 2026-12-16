library(germinaFlow)
set.seed(7)
agro <- do.call(rbind, lapply(c(15, 20, 25), function(temp)
  do.call(rbind, lapply(c(0, -0.4, -0.8, -1.2), function(psi)
    do.call(rbind, lapply(1:3, function(u) {
      d <- 0.95 * (1 - exp(-(psi + 1.6 - 0.03 * (temp - 5)) / 0.3))
      d <- max(d, 0)
      gr <- max(psi + 1.6 - 0.03 * (temp - 5), 0) * (temp - 5) / 25
      e <- if (gr > 0) 1 / gr else Inf
      uu <- runif(50)
      tt <- ifelse(uu < d, e * (uu / (d - uu))^(1 / 3.5), Inf)
      data.frame(unit_id = paste(temp, psi, u, sep = "-"),
                 treatment = factor(paste(temp, psi)),
                 temp = temp, psi = psi, time = 1:14,
                 count = tabulate(ceiling(tt[tt <= 14]), nbins = 14),
                 n_seeds = 50)
    }))))))
gf <- GF_data(agro, design = ~ treatment)
fit <- GF_hydrothermal(gf, model = "hydrothermal", B = 19, seed = 2)
fit$parameters[, c("parameter", "estimate", "ci_lower", "ci_upper",
                   "identified")]
