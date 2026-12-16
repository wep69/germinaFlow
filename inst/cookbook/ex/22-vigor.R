library(germinaFlow)
set.seed(7)
seed_agro <- do.call(rbind, lapply(1:5, function(b)
  do.call(rbind, lapply(c("lotA", "lotB"), function(lot) {
    n <- 20
    total <- rlnorm(n, log(if (lot == "lotA") 12 else 9), 0.2)
    frac <- 0.43 + 0.02 * ((seq_len(n) + b) %% 3)
    data.frame(unit_id = paste(b, lot, sep = "-"), block = b,
               lot = lot, shoot = total * frac,
               root = total * (1 - frac))
  }))))
vig <- GF_vigor(seed_agro, design = ~ block + lot, B = 199, seed = 2)
vig$summary[vig$summary$index %in% c("growth_index", "vigor_index"), ]
