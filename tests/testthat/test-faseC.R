test_that("Fase C: t-inflated is the default, percentile opt-in", {
  expect_identical(eval(formals(GF_tte)$ci_method), c("t", "percentile"))
  expect_identical(eval(formals(GF_indices)$method),
                   c("t", "bootstrap", "none"))
  expect_identical(eval(formals(GF_bootstrap)$method)[1], "t")
  expect_identical(eval(formals(GF_compare)$ci_method)[1], "t")
})

test_that("Fase C: journal table spec copies canonical numbers", {
  set.seed(1)
  eco <- do.call(rbind, lapply(c(a = 0.8, b = 0.5), function(d)
    do.call(rbind, lapply(1:6, function(u) {
      g <- rbinom(1, 25, d); tt <- ceiling(rlnorm(g, log(5), 0.4))
      data.frame(unit_id = paste0(u), treatment = "x", time = 1:14,
                 count = tabulate(tt[tt <= 14], nbins = 14),
                 n_seeds = 25)
    }))))
  eco$treatment <- rep(c("a", "b"), each = 6 * 14)
  eco$unit_id <- paste(eco$treatment, eco$unit_id, sep = "-")
  gf <- GF_data(eco, design = ~ treatment)
  idx <- GF_indices(gf, B = 99, seed = 1)
  df <- GF_table(idx, estimands = c("grp", "t25", "t50", "t75"))
  expect_true(all(c("t25", "t50", "t75") %in% df$estimand))
  expect_true(any(grepl("between-unit t|t interval", df$ci_method)) ||
              all(df$ci_method != "bootstrap percentile"))
  for (eng in c("tinytable", "flextable", "gt")) {
    skip_if_not_installed(eng)
    tab <- GF_table(idx, estimands = c("grp", "t50"), engine = eng,
                    style = "journal", caption = "Table 1")
    expect_false(is.data.frame(tab))
    spec <- attr(tab, "gf_spec")
    expect_identical(spec$canonical$estimate,
                     GF_table(idx, estimands = c("grp", "t50"))$estimate)
    expect_true(any(grepl("experimental units", spec$footnotes)))
    expect_true(nzchar(spec$interpretation))
  }
  expect_identical(GF_table(idx, estimands = "grp"),
                   GF_table(idx, estimands = "grp",
                            engine = "data.frame"))
})
