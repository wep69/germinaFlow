## Phase 4: GF_compare() and GF_bootstrap() in contexts.

make_agro_idx <- function() {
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
                   count = tabulate(tt[tt <= 10], nbins = 10),
                   n_seeds = 50)
      }))))))
  GF_indices(GF_data(agro, design = ~ block + lot * treatment),
             B = 99, seed = 1)
}

test_that("GF_compare on indices: scales, family, Holm, source recorded", {
  idx <- make_agro_idx()
  cmp <- GF_compare(idx, estimands = c("grp", "mgt"), B = 499, seed = 2)
  expect_s3_class(cmp, "germinaFlow_compare")
  expect_equal(cmp$family$n_pairs, 6L)
  expect_equal(nrow(cmp$contrasts), 12L)
  expect_true(all(cmp$contrasts$family_size == 12L))
  expect_true(all(cmp$contrasts$p_adjusted >= cmp$contrasts$p_value - 1e-12))
  expect_true(all(cmp$contrasts$p_value > 0))
  grp <- cmp$contrasts[cmp$contrasts$estimand == "grp", ]
  expect_true(all(grp$scale == "logit" & grp$primary_type == "odds_ratio"))
  mgt <- cmp$contrasts[cmp$contrasts$estimand == "mgt", ]
  expect_true(all(mgt$scale == "log" & mgt$primary_type == "ratio"))
  expect_true(all(is.finite(cmp$contrasts$primary)))
  expect_match(cmp$source$description, "blocks")
  expect_true(all(cmp$contrasts$context == "blocks"))
  ## theta/vcov/labels/scale exposed per estimand
  li <- cmp$letters_input$grp
  expect_length(li$theta, 4L)
  expect_equal(dim(li$vcov), c(4L, 4L))
  expect_equal(li$scale, "logit")
  expect_false(cmp$letters_status$requested)
})

test_that("GF_compare pairs: reference, explicit list, empty family errors", {
  idx <- make_agro_idx()
  cmp <- GF_compare(idx, estimands = "grp", pairs = "reference",
                    B = 199, seed = 2)
  expect_equal(nrow(cmp$contrasts), 3L)
  cmp2 <- GF_compare(idx, estimands = "grp",
                     pairs = list(c("lotA:untreated", "lotA:primed")),
                     B = 199, seed = 2)
  expect_equal(cmp2$contrasts$contrast, "lotA:primed vs lotA:untreated")
  expect_error(GF_compare(idx, estimands = "grp", pairs = list(),
                          B = 99, seed = 1), "empty")
  expect_error(GF_compare(idx, estimands = "nope", B = 99, seed = 1),
               "not available")
  expect_error(GF_compare(idx, estimands = "grp",
                          pairs = list(c("lotA:primed", "lotA:primed")),
                          B = 99, seed = 1), "itself")
  ## single cell: empty family
  one <- suppressWarnings(GF_indices(make_small(), B = 99, seed = 1))
  ## make_small has 2 cells; build a 1-cell assay
  df <- data.frame(unit_id = rep(c("u1", "u2"), each = 3),
                   treatment = "only", time = rep(1:3, 2),
                   count = c(1, 2, 1, 0, 3, 1), n_seeds = 10)
  idx1 <- suppressWarnings(GF_indices(GF_data(df, design = ~ treatment), B = 99, seed = 1))
  expect_error(GF_compare(idx1, estimands = "grp", B = 99, seed = 1),
               "empty")
})

test_that("Bonferroni widens intervals to simultaneous level", {
  idx <- make_agro_idx()
  holm <- GF_compare(idx, estimands = "grp", B = 499, seed = 2)
  bonf <- GF_compare(idx, estimands = "grp", B = 499, seed = 2,
                     adjust = "bonferroni")
  expect_gt(bonf$family$ci_level, 0.95)
  expect_true(all(bonf$contrasts$primary_ci_lower <=
                    holm$contrasts$primary_ci_lower + 1e-9))
  expect_true(all(grepl("simultaneous", bonf$contrasts$ci_type)))
})

test_that("GF_bootstrap contexts on indices", {
  idx <- make_agro_idx()
  bu <- GF_bootstrap(idx, context = "units", B = 199, seed = 1,
                     estimands = "grp")
  expect_s3_class(bu, "germinaFlow_bootstrap")
  expect_true(bu$inferential)
  expect_equal(bu$B.used + bu$B.failed, 199L)
  expect_true(all(is.finite(bu$summary$ci_lower)))
  bb <- GF_bootstrap(idx, context = "blocks", B = 199, seed = 1,
                     estimands = "grp")
  expect_match(bb$context_definition$resampling_unit, "whole block")
  bp <- suppressWarnings(GF_bootstrap(idx, context = "permutation",
                                      B = 199, seed = 1, estimands = "grp"))
  expect_false(bp$inferential)
  expect_true(all(is.na(bp$summary$ci_lower)))
  bs <- suppressWarnings(GF_bootstrap(idx, context = "seeds", B = 199,
                                      seed = 1, estimands = "grp"))
  expect_false(bs$inferential)
  expect_match(bs$summary$note[1], "diagnostic")
  expect_error(GF_bootstrap(idx, context = "parametric", B = 99),
               "GF_tte")
  expect_error(GF_bootstrap(idx, context = "strata", B = 99), "strata")
  ## methods
  for (m in c("normal", "bca")) {
    bm <- GF_bootstrap(idx, context = "blocks", B = 199, seed = 1,
                       method = m, estimands = "grp")
    expect_true(all(is.finite(bm$summary$ci_lower)), info = m)
    expect_true(all(bm$summary$ci_lower <= bm$summary$estimate + 1e-9),
                info = m)
  }
  expect_error(GF_bootstrap(idx, context = "seeds", method = "bca",
                            B = 99), "bca")
  ## reproducibility + RNG restored
  set.seed(123); before <- .Random.seed
  b1 <- GF_bootstrap(idx, context = "units", B = 99, seed = 5,
                     estimands = "grp")
  expect_identical(.Random.seed, before)
  b2 <- GF_bootstrap(idx, context = "units", B = 99, seed = 5,
                     estimands = "grp")
  expect_identical(b1$replicates, b2$replicates)
})

test_that("GF_compare refuses diagnostic bootstrap, accepts inferential", {
  idx <- make_agro_idx()
  bs <- suppressWarnings(GF_bootstrap(idx, context = "seeds", B = 99,
                                      seed = 1, estimands = "grp"))
  expect_error(GF_compare(idx, estimands = "grp", boot = bs),
               "not inferential")
  bu <- GF_bootstrap(idx, context = "blocks", B = 199, seed = 1,
                     estimands = "grp")
  cmp <- GF_compare(idx, estimands = "grp", boot = bu)
  expect_match(cmp$source$description, "GF_bootstrap\\(\\) object")
})

test_that("cell with no germination: grp contrast finite via guard, mgt NA", {
  set.seed(3)
  df <- do.call(rbind, lapply(list(A = 0, B = 0.8), function(d)
    do.call(rbind, lapply(1:6, function(u) {
      g <- rbinom(1, 25, d)
      tt <- ceiling(rlnorm(g, log(4), 0.3))
      data.frame(unit = u, time = 1:10,
                 count = tabulate(tt[tt <= 10], nbins = 10), n_seeds = 25)
    }))))
  df$treatment <- rep(c("A", "B"), each = 60)
  df$unit_id <- paste(df$treatment, df$unit, sep = "-")
  idx <- GF_indices(GF_data(df[, c("unit_id", "treatment", "time",
                                   "count", "n_seeds")],
                            design = ~ treatment), B = 99, seed = 1)
  cmp <- GF_compare(idx, estimands = c("grp", "mgt"), B = 199, seed = 1)
  grp <- cmp$contrasts[cmp$contrasts$estimand == "grp", ]
  expect_true(is.finite(grp$primary) && grp$primary > 1)
  expect_true(grp$n_clipped > 0)
  mgt <- cmp$contrasts[cmp$contrasts$estimand == "mgt", ]
  expect_true(is.na(mgt$primary) && is.na(mgt$p_adjusted))
})

test_that("GF_compare/GF_bootstrap on GF_tte: guard, letters status, contexts", {
  skip_if_not_installed("drcte")
  gf <- make_diag()  # A d=0.60/e=4, B d=0.90/e=7, 8x50, 12 d
  fit <- suppressWarnings(GF_tte(gf, B = 99, seed = 3))
  cmp <- suppressWarnings(GF_compare(fit, estimands = c("d", "e", "P(12)"),
                                     letters = TRUE))
  ## calibrated criterion: G(t_end) >= 0.90 identifies d here
  expect_true(all(fit$identifiability$model_G_at_end >= 0.90))
  expect_true(all(fit$identifiability$d_identified))
  expect_true("d" %in% cmp$contrasts$estimand)
  expect_true("d_identified_old" %in% names(fit$identifiability))
  ## short assay: d not identified, contrast excluded and recorded
  gf_short <- make_diag(days = 5)
  fit_short <- suppressWarnings(GF_tte(gf_short, B = 49, seed = 1))
  expect_true(any(!fit_short$identifiability$d_identified))
  cmp_short <- suppressWarnings(
    GF_compare(fit_short, estimands = c("d", "P(5)")))
  expect_true("d" %in% cmp_short$excluded$estimand)
  expect_false("d" %in% cmp_short$contrasts$estimand)
  expect_true(length(cmp_short$letters_input$d$excluded_labels) >= 1)
  cmp_allow <- suppressWarnings(
    GF_compare(fit_short, estimands = "d", allow_unidentified_d = TRUE))
  expect_true("d" %in% cmp_allow$contrasts$estimand)
  e_row <- cmp$contrasts[cmp$contrasts$estimand == "e", ]
  expect_gt(e_row$primary, 1.2)          # B slower: ratio ~7/4
  expect_true(e_row$primary_ci_lower > 1)
  expect_match(cmp$source$description, "stored in GF_tte")
  ## letters: runtime check recorded, never faked
  if (!cmp$letters_status$sk_estimands_exported) {
    expect_null(cmp$letters)
    expect_match(cmp$letters_status$detail, "SK_estimands")
  } else {
    expect_false(is.null(cmp$letters))
  }
  expect_true(all(c("theta", "vcov", "labels", "scale") %in%
                    names(cmp$letters_input$e)))
  ## bootstrap contexts on the fit (small B)
  for (ctx in c("units", "seeds", "parametric", "permutation")) {
    b <- suppressWarnings(GF_bootstrap(fit, context = ctx, B = 29,
                                       seed = 1, estimands = c("d", "e")))
    expect_equal(b$B.used + b$B.failed, 29L, info = ctx)
    expect_true(all(is.finite(b$summary$estimate)), info = ctx)
    if (ctx %in% c("seeds", "permutation"))
      expect_false(b$inferential, info = ctx)
    if (ctx == "parametric")
      expect_true(all(abs(b$summary$bias_boot) < 0.1), info = ctx)
  }
  expect_error(GF_bootstrap(fit, context = "blocks", B = 29), "no block")
  b_bca <- GF_bootstrap(fit, context = "units", B = 49, seed = 1,
                        method = "bca", estimands = "e")
  expect_true(all(is.finite(b_bca$summary$ci_lower)))
})

test_that("strata context never mixes declared strata", {
  set.seed(11)
  df <- do.call(rbind, lapply(c("A", "B"), function(tr)
    do.call(rbind, lapply(1:8, function(u) {
      d <- if (tr == "A") 0.6 else 0.85
      g <- rbinom(1, 25, d)
      tt <- ceiling(rlnorm(g, log(4), 0.3))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 chamber = if (u <= 4) "ch1" else "ch2",
                 time = 1:10, count = tabulate(tt[tt <= 10], nbins = 10),
                 n_seeds = 25)
    }))))
  idx <- GF_indices(GF_data(df, design = ~ treatment), B = 99, seed = 1)
  b <- GF_bootstrap(idx, context = "strata", strata = "chamber",
                    B = 199, seed = 1, estimands = "grp")
  expect_true(b$inferential)
  expect_match(b$context_definition$resampling_unit, "never mixed")
  expect_error(GF_bootstrap(idx, context = "strata", strata = "nope",
                            B = 99), "not found")
})

test_that("d near 1: logit guard recorded, contrast finite", {
  skip_if_not_installed("drcte")
  set.seed(5)
  df <- do.call(rbind, lapply(list(A = c(0.99, 3), B = c(0.70, 4)),
    function(p) do.call(rbind, lapply(1:6, function(u) {
      g <- rbinom(1, 50, p[1])
      tt <- ceiling(rlnorm(g, log(p[2]), 0.3))
      data.frame(unit = u, time = 1:12,
                 count = tabulate(tt[tt <= 12], nbins = 12), n_seeds = 50)
    }))))
  df$treatment <- rep(c("A", "B"), each = 72)
  df$unit_id <- paste(df$treatment, df$unit, sep = "-")
  gf <- GF_data(df[, c("unit_id", "treatment", "time", "count", "n_seeds")],
                design = ~ treatment)
  fit <- suppressWarnings(GF_tte(gf, B = 49, seed = 1))
  cmp <- suppressWarnings(GF_compare(fit, estimands = c("d", "P(12)"),
                                     allow_unidentified_d = TRUE))
  expect_true(all(is.finite(cmp$contrasts$primary)))
  expect_true(all(cmp$contrasts$guard_reference > 0))
})
