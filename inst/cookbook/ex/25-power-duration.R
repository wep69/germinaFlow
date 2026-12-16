library(germinaFlow)
pow <- GF_power(d = 0.7, e = 5, b = 3, delta_d = 0, estimand = "d",
                units_per_cell = 6, seeds_per_unit = 50,
                duration = c(7, 14), sd_logit_d = 0.5,
                NREP = 40, seed = 3)
pow$table[, c("duration", "power", "mc_lower", "mc_upper",
              "mean_estimate", "n_failed")]
