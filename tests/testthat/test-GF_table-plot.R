## Phase 6: GF_table(), GF_plot(), GF_plot_alt_text(), GF_save_plot().
## Figures are checked structurally (ggplot_build), numerically against
## GF_table() / the source object, and for alt text; visual quality is
## audited separately (working/figuras-fase6/auditoria-visual.md).

core_cols <- c("source", "cell", "estimand", "estimate", "ci_lower",
               "ci_upper", "conf.level", "ci_method", "n_units", "flag")

expect_table <- function(tab, source) {
  expect_true(is.data.frame(tab))
  expect_identical(names(tab)[seq_along(core_cols)], core_cols)
  expect_true(all(tab$source == source))
  expect_true(nzchar(paste(attr(tab, "notes"), collapse = "")))
  expect_true(all(core_cols %in% names(attr(tab, "column_definitions"))))
  invisible(tab)
}

expect_plot <- function(p) {
  expect_true(inherits(p, "ggplot"))
  built <- ggplot2::ggplot_build(p)
  expect_true(length(built$data) >= 1L)
  alt <- GF_plot_alt_text(p)
  expect_true(is.character(alt) && length(alt) == 1L && nzchar(alt))
  expect_identical(alt, p$labels$alt)
  expect_true(is.list(attr(p, "gf_plot_data")))
  invisible(p)
}

test_that("GF_table/GF_plot work for data, preflight and indices", {
  gf <- make_diag()
  expect_table(GF_table(gf), "data")
  expect_table(GF_table(GF_preflight(gf)), "preflight")
  idx <- GF_indices(gf, B = 99, seed = 1)
  tab <- expect_table(GF_table(idx), "indices")
  ## numbers copied from the object, not recomputed
  grp <- tab[tab$estimand == "grp", ]
  expect_equal(grp$estimate,
               idx$summary$mean[idx$summary$index == "grp"])
  expect_equal(grp$ci_lower,
               idx$summary$ci_lower[idx$summary$index == "grp"])
  expect_plot(GF_plot(gf))
  expect_plot(GF_plot(gf, type = "partial"))
  expect_plot(GF_plot(GF_preflight(gf)))
  expect_plot(GF_plot(idx))
  expect_plot(GF_plot(idx, estimands = c("grp", "t50")))
  expect_plot(GF_plot(idx, type = "curves"))
  expect_plot(plot(idx))
  expect_plot(plot(gf))
})

test_that("cumulative band is between units and matches hand calculation", {
  gf <- make_small()  # B units identical, A units 0.6 / 0 / 0.8 final
  p <- GF_plot(gf)
  band <- attr(p, "gf_plot_data")$band
  final_a <- band[band$cell == "A" & band$time == 4, ]
  expect_equal(final_a$mean, mean(c(0.6, 0, 0.8)))
  half <- stats::qt(0.975, df = 2) * stats::sd(c(0.6, 0, 0.8)) / sqrt(3)
  expect_equal(final_a$ci_lower, max(0, mean(c(0.6, 0, 0.8)) - half))
  expect_equal(final_a$ci_upper, min(1, mean(c(0.6, 0, 0.8)) + half))
  ## zero-germination unit is drawn, not dropped
  units <- attr(p, "gf_plot_data")$units
  expect_true(any(units$unit_id == "A-2" & units$cumulative == 0))
  expect_match(GF_plot_alt_text(p), "between-unit")
})

test_that("forest data behind the figure equals GF_table()", {
  gf <- make_diag()
  idx <- GF_indices(gf, B = 99, seed = 1)
  p <- GF_plot(idx, index = "grp")
  tab <- GF_table(idx, estimands = "grp")
  built <- ggplot2::ggplot_build(p)
  ## point layer carries the estimates (x), errorbar the interval
  xs <- sort(unlist(lapply(built$data, function(d)
    if ("x" %in% names(d)) d$x)))
  expect_true(all(tab$estimate %in% xs))
  expect_equal(attr(p, "gf_plot_data")$table$estimate, tab$estimate)
  expect_equal(attr(p, "gf_plot_data")$table$ci_lower, tab$ci_lower)
})

test_that("curve and diagnostic tables/plots carry their caveats", {
  gf <- make_diag()
  cur <- suppressWarnings(GF_curve(gf, B = 99, seed = 1))
  tab <- expect_table(GF_table(cur), "curve")
  expect_true(all(grepl("descriptive", tab$flag)))
  expect_plot(GF_plot(cur))
  expect_match(GF_plot_alt_text(GF_plot(cur)), "not an identified")
  diag <- GF_tte_diag(gf)
  expect_table(GF_table(diag), "tte_diag")
  expect_plot(GF_plot(diag))
})

test_that("compare forest uses reference 1 for ratios, 0 for differences", {
  gf <- make_diag()
  idx <- GF_indices(gf, B = 99, seed = 1)
  cmp <- GF_compare(idx, estimands = c("grp", "t50"), B = 99, seed = 1)
  tab <- expect_table(GF_table(cmp), "compare")
  expect_true(all(tab$primary_type %in% c("odds_ratio", "ratio")))
  expect_table(GF_table(cmp, what = "estimands"), "compare")
  p <- expect_plot(GF_plot(cmp))
  plotted <- attr(p, "gf_plot_data")$plotted
  expect_true(all(plotted$ref == 1))
  expect_equal(plotted$estimate, tab$estimate)
  p_diff <- expect_plot(GF_plot(cmp, type = "difference"))
  expect_true(all(attr(p_diff, "gf_plot_data")$plotted$ref == 0))
  expect_plot(GF_plot(cmp, type = "estimands"))
  expect_match(GF_plot_alt_text(p), "reference line at 1")
})

test_that("bootstrap table/plot flag non-inferential contexts", {
  gf <- make_diag()
  idx <- GF_indices(gf, B = 99, seed = 1)
  boot <- GF_bootstrap(idx, B = 99, seed = 1, estimands = "grp")
  expect_table(GF_table(boot), "bootstrap")
  expect_plot(GF_plot(boot))
  seeds <- GF_bootstrap(idx, context = "seeds", B = 99, seed = 1,
                        estimands = "grp")
  tab <- GF_table(seeds)
  expect_true(all(grepl("NOT inferential", tab$flag)))
  expect_match(GF_plot_alt_text(GF_plot(seeds)), "NOT inferential")
})

test_that("vigor tables/plots, joint and correlations", {
  gf <- make_diag()
  idx <- GF_indices(gf, B = 99, seed = 1)
  set.seed(3)
  seedlings <- do.call(rbind, lapply(c("A", "B"), function(tr)
    do.call(rbind, lapply(1:8, function(u) {
      n <- 20
      total <- rlnorm(n, log(if (tr == "A") 9 else 12), 0.2)
      frac <- 0.4 + 0.02 * ((seq_len(n) + u) %% 3)
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 shoot = total * frac, root = total * (1 - frac))
    }))))
  vig <- GF_vigor(seedlings, data = gf, indices = idx, B = 99, seed = 1)
  expect_table(GF_table(vig), "vigor")
  expect_table(GF_table(vig, what = "joint"), "vigor")
  expect_table(GF_table(vig, what = "correlations"), "vigor")
  expect_plot(GF_plot(vig))
  expect_plot(GF_plot(vig, estimands = c("growth_index", "vigor_index")))
  expect_plot(GF_plot(vig, type = "joint"))
  expect_plot(GF_plot(vig, type = "correlations"))
  ## vigor-only object: joint/correlations error clearly
  vig_only <- GF_vigor(seedlings, design = ~ treatment, B = 99, seed = 1)
  expect_error(GF_table(vig_only, what = "joint"), "no joint table")
  expect_error(GF_plot(vig_only, type = "joint"), "no joint table")
})

test_that("power table/plot mark the recommendation and failures rule", {
  pow <- GF_power(d = 0.6, e = 4, b = 2.857, delta_d = 0.3,
                  units_per_cell = c(4, 8, 12), seeds_per_unit = 50,
                  duration = 12, sd_logit_d = 0.4, method = "unit_t",
                  NREP = 100, seed = 1)
  tab <- expect_table(GF_table(pow), "power")
  expect_equal(tab$estimate, pow$table$power)
  expect_equal(tab$ci_lower, pow$table$mc_lower)
  p <- expect_plot(GF_plot(pow))
  expect_equal(attr(p, "gf_plot_data")$table$power, pow$table$power)
  expect_plot(GF_plot(pow, x_var = "duration"))
  expect_match(GF_plot_alt_text(p), "target line")
})

test_that("tte table/plot with bootstrap band (drcte)", {
  skip_if_not_installed("drcte")
  gf <- make_diag()
  fit <- GF_tte(gf, B = 49, seed = 1)
  tab <- expect_table(GF_table(fit), "tte")
  d_row <- tab[tab$estimand == "d", ]
  expect_equal(d_row$estimate,
               fit$estimands$estimate[fit$estimands$estimand == "d"])
  p <- expect_plot(GF_plot(fit))
  band <- attr(p, "gf_plot_data")$band
  expect_false(is.null(band))
  expect_true(all(band$ci_lower <= band$ci_upper))
  expect_true(all(band$ci_lower >= -1e-9 & band$ci_upper <= 1 + 1e-9))
  model <- attr(p, "gf_plot_data")$model
  ## model curve plateaus at d, not at 1
  final <- model[model$time == max(model$time), ]
  expect_true(all(final$fitted <= d_row$estimate + 1e-9))
  expect_plot(GF_plot(fit, type = "estimands"))
  expect_plot(plot(fit))
})

test_that("hydrothermal response/parameter figures (drcte/drcSeedGerm)", {
  skip_if_not_installed("drcte")
  skip_if_not_installed("drcSeedGerm")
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
  ht <- GF_hydrothermal(GF_data(eco, design = ~ treatment),
                        model = "hydrotime", B = 29, seed = 1)
  tab <- expect_table(GF_table(ht), "hydrothermal")
  expect_true("Psib" %in% tab$estimand)
  expect_table(GF_table(ht, what = "environment"), "hydrothermal")
  p <- expect_plot(GF_plot(ht))
  env <- attr(p, "gf_plot_data")$environment
  expect_equal(env$observed_final, ht$environment$observed_final)
  expect_equal(env$model_final, ht$environment$model_final)
  expect_plot(GF_plot(ht, type = "parameters"))
})

test_that("alt text retrieval, object route and plain ggplot", {
  gf <- make_diag()
  p <- GF_plot(gf)
  expect_identical(GF_plot_alt_text(p + ggplot2::ggtitle("New title")),
                   GF_plot_alt_text(p))
  expect_identical(GF_plot_alt_text(gf), GF_plot_alt_text(p))
  plain <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3),
                           ggplot2::aes(x, y)) + ggplot2::geom_point()
  expect_null(GF_plot_alt_text(plain))
  lst <- GF_plot_alt_text(list(p, plain))
  expect_true(is.list(lst) && nzchar(lst[[1]]) && is.null(lst[[2]]))
  expect_error(GF_plot_alt_text(42), "must be a ggplot")
})

test_that("GF_save_plot writes figure and .alt.txt sidecar", {
  gf <- make_diag()
  p <- GF_plot(gf)
  f <- file.path(tempdir(), "gf-test-curves.png")
  on.exit(unlink(c(f, sub("\\.png$", ".alt.txt", f))), add = TRUE)
  expect_identical(GF_save_plot(p, f, dpi = 300), f)
  expect_true(file.exists(f) && file.size(f) > 0)
  sidecar <- sub("\\.png$", ".alt.txt", f)
  expect_true(file.exists(sidecar))
  expect_identical(paste(readLines(sidecar), collapse = "\n"),
                   GF_plot_alt_text(p))
  f2 <- file.path(tempdir(), "gf-test-noalt.pdf")
  on.exit(unlink(c(f2, sub("\\.pdf$", ".alt.txt", f2))), add = TRUE)
  GF_save_plot(p, f2, alt.text = FALSE)
  expect_true(file.exists(f2))
  expect_false(file.exists(sub("\\.pdf$", ".alt.txt", f2)))
  plain <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3),
                           ggplot2::aes(x, y)) + ggplot2::geom_point()
  f3 <- file.path(tempdir(), "gf-test-plain.png")
  on.exit(unlink(f3), add = TRUE)
  expect_warning(GF_save_plot(plain, f3, dpi = 300), "no GF_plot")
  expect_error(GF_save_plot(42, f), "must be a ggplot")
})

test_that("invalid inputs error clearly", {
  gf <- make_diag()
  idx <- GF_indices(gf, B = 99, seed = 1)
  expect_error(GF_table(42), "no method")
  expect_error(GF_plot(42), "no method")
  expect_error(GF_table(idx, estimands = "nope"), "Unknown estimand")
  expect_error(GF_plot(idx, index = "nope"), "Unknown estimand")
  expect_error(GF_plot(gf, type = "nope"), "should be one of")
  expect_error(GF_plot(gf, conf.level = 1.5), "conf.level")
  expect_error(GF_table(GF_compare(idx, estimands = "grp", B = 99,
                                   seed = 1),
                        estimands = "nope"), "Unknown estimand")
})

test_that("many cells warn about the palette instead of reusing colours", {
  set.seed(1)
  many <- do.call(rbind, lapply(1:10, function(tr)
    do.call(rbind, lapply(1:3, function(u) {
      g <- rbinom(1, 25, 0.5)
      tt <- ceiling(rlnorm(g, log(5), 0.4))
      data.frame(unit_id = paste(tr, u, sep = "-"),
                 treatment = paste0("cell", tr), time = 1:10,
                 count = tabulate(tt[tt <= 10], nbins = 10),
                 n_seeds = 25)
    }))))
  gf_many <- GF_data(many, design = ~ treatment)
  expect_warning(GF_plot(gf_many), "Okabe-Ito")
})
