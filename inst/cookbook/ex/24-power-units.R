library(germinaFlow)
pow <- GF_power(d = 0.9, e = 4.5, b = 3.5, ratio_e = 0.75,
                estimand = "e", units_per_cell = c(4, 6, 8),
                seeds_per_unit = c(25, 50), duration = 10,
                sd_logit_d = 0.4, sd_log_e = 0.15,
                method = "unit_t", NREP = 200, seed = 2)
pow$table[, c("units_per_cell", "seeds_per_unit", "power",
              "mc_lower", "mc_upper", "n_failed")]
pow$recommendation
