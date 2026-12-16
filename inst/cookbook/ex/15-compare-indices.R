library(germinaFlow)
set.seed(7)
agro <- do.call(rbind, lapply(1:5, function(b)
  do.call(rbind, lapply(c("lotA", "lotB"), function(lot)
    do.call(rbind, lapply(c("untreated", "primed"), function(tr) {
      d <- if (lot == "lotA") 0.92 else 0.78
      if (tr == "primed") d <- min(0.99, d + 0.05)
      g <- rbinom(1, 50, d)
      tt <- ceiling(rlnorm(g, log(if (tr == "primed") 3 else 4.5), 0.35))
      data.frame(unit_id = paste(b, lot, tr, sep = "-"), block = b,
                 lot = lot, treatment = tr, time = 1:10,
                 count = tabulate(tt[tt <= 10], nbins = 10), n_seeds = 50)
    }))))))
idx <- GF_indices(GF_data(agro, design = ~ block + lot * treatment),
                  B = 99, seed = 1)
cmp <- GF_compare(idx, estimands = c("grp", "mgt"), B = 199, seed = 2,
                  adjust = "holm", family_scope = "per_estimand")
head(cmp$contrasts, 8)
