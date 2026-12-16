## Phase 5: GF_vigor() -- hand-checked indices, undefined reasons,
## joint germination x vigor table, between-unit correlations,
## GF_compare()/GF_bootstrap() on vigor objects.

seed_diag <- function() {
  data.frame(
    unit_id = c(rep("A-1", 4), rep("A-2", 4), rep("B-1", 4),
                rep("B-2", 4)),
    treatment = rep(c("A", "B"), each = 8),
    shoot = c(2, 3, 4, 5, 2, 3, 4, 5, 1, 1, 1, 1, 2, 2, 2, 2),
    root = c(6, 7, 8, 9, 6, 7, 8, 9, 3, 3, 3, 3, 4, 4, 4, 4))
}

test_that("hand-checked Sako/Castan indices per unit", {
  ## A units are identical by construction, so the degenerate-interval
  ## warning (tested explicitly below) is expected here.
  v <- suppressWarnings(GF_vigor(seed_diag(), design = ~ treatment,
                                 B = 99, seed = 3))
  a1 <- v$by_unit[v$by_unit$unit_id == "A-1", ]
  expect_equal(a1$mean_shoot, 3.5)
  expect_equal(a1$mean_root, 7.5)
  expect_equal(a1$mean_total, 11)
  expect_equal(a1$root_shoot_ratio, 7.5 / 3.5)
  ## growth = 100*(0.9*7.5 + 0.1*3.5) = 710
  expect_equal(a1$growth_index, 710)
  ## totals 8,10,12,14: (1 - 8/(4*11))*1000 = 818.1818
  expect_equal(a1$uniformity_1, (1 - 8 / 44) * 1000)
  expect_equal(a1$vigor_index, 0.7 * 710 + 0.3 * (1 - 8 / 44) * 1000)
  b1 <- v$by_unit[v$by_unit$unit_id == "B-1", ]
  expect_equal(b1$uniformity_1, 1000)  # identical seedlings
  expect_equal(b1$growth_index, 280)
  ## cell summary: between-unit mean/SD, intervals present
  sm <- v$summary[v$summary$index == "vigor_index" &
                  v$summary$cell == "B", ]
  expect_equal(sm$n_units, 2L)
  expect_true(is.finite(sm$ci_lower) && is.finite(sm$ci_upper))
  expect_equal(sm$B.used + sm$B.failed, 99L)
})

test_that("dead seedlings enter uniformity penalty; NA counted", {
  df <- data.frame(unit_id = "A-1", treatment = "A",
                   shoot = c(2, 2, 0, NA), root = c(6, 6, 0, 5))
  v <- GF_vigor(df, design = ~ treatment, B = 0)
  u <- v$by_unit
  expect_equal(u$n_measured, 3L)
  expect_equal(u$n_alive, 2L)
  expect_equal(u$n_na, 1L)
  ## totals 8,8,0: desv = 0 (alive at mean of all? mean total 16/3;
  ## |8-16/3|*2 = 16/3); (1 - (16/3)/(2*8))*1000 - 1*50/3
  expect_equal(u$uniformity_1,
               (1 - (16 / 3) / 16) * 1000 - 50 / 3)
})

test_that("unit without seedlings is NA with reason, never zero", {
  germ <- data.frame(
    unit_id = rep(c("A-1", "A-2", "A-3", "B-1", "B-2"), each = 3),
    treatment = rep(c("A", "A", "A", "B", "B"), each = 3),
    time = rep(1:3, 5),
    count = c(1, 2, 1, 1, 2, 1, 0, 0, 0, 2, 1, 1, 2, 1, 1),
    n_seeds = 10)
  gf <- GF_data(germ, design = ~ treatment)
  v <- suppressWarnings(GF_vigor(seed_diag(), data = gf, B = 99,
                                 seed = 3))
  a3 <- v$by_unit[v$by_unit$unit_id == "A-3", ]
  expect_equal(a3$n_measured, 0L)
  expect_true(is.na(a3$vigor_index))
  expect_true(any(v$undefined$unit_id == "A-3" &
                  grepl("no measured seedlings",
                        v$undefined$reason)))
  expect_true(any(grepl("no measured seedlings", v$warnings)))
})

test_that("validation: negative lengths, duplicates, unknown units", {
  df <- seed_diag(); df$shoot[1] <- -1
  expect_error(GF_vigor(df, design = ~ treatment, B = 0),
               "negative lengths")
  df <- seed_diag(); df$seedling <- rep(1:4, 4); df$seedling[2] <- 1
  expect_error(GF_vigor(df, design = ~ treatment, seedling = "seedling",
                        B = 0),
               "Duplicated seedling")
  germ <- data.frame(unit_id = rep(c("A-1", "B-1"), each = 3),
                     treatment = rep(c("A", "B"), each = 3),
                     time = rep(1:3, 2), count = 1, n_seeds = 10)
  gf <- GF_data(germ, design = ~ treatment)
  expect_error(GF_vigor(seed_diag(), data = gf, B = 0),
               "not in the GF_data")
  expect_error(GF_vigor(seed_diag(), B = 0),
               "Supply either")
  df <- seed_diag(); df$total <- df$shoot + df$root + 1
  expect_error(GF_vigor(df, design = ~ treatment, total = "total",
                        B = 0),
               "does not equal shoot \\+ root")
})

test_that("total-only input: growth/vigor undefined with reason", {
  df <- data.frame(unit_id = rep(c("A-1", "A-2"), each = 3),
                   treatment = "A", total = c(8, 10, 12, 9, 9, 9))
  v <- GF_vigor(df, design = ~ treatment, total = "total", B = 0)
  expect_true(all(is.finite(v$by_unit$mean_total)))
  expect_true(all(is.na(v$by_unit$growth_index)))
  expect_true(any(grepl("only total length", v$undefined$reason)))
})

test_that("joint table and between-unit correlations", {
  set.seed(20261215)
  eco <- do.call(rbind, lapply(
    list(control = c(0.35, 3.5), scarified = c(0.85, 6)),
    function(p) do.call(rbind, lapply(1:6, function(u) {
      g <- rbinom(1, 25, p[1])
      tt <- ceiling(rlnorm(g, log(5), 0.4))
      data.frame(unit = u, time = 1:14,
                 count = tabulate(tt[tt <= 14], nbins = 14),
                 n_seeds = 25, g = g, len = p[2])
    }))))
  eco$treatment <- rep(c("control", "scarified"), each = 6 * 14)
  eco$unit_id <- paste(eco$treatment, eco$unit, sep = "-")
  gf <- GF_data(eco[, c("unit_id", "treatment", "time", "count",
                        "n_seeds")], design = ~ treatment)
  units_eco <- unique(eco[, c("unit_id", "g", "len")])
  seed_eco <- do.call(rbind, lapply(seq_len(nrow(units_eco)),
    function(i) {
      n <- units_eco$g[i]
      if (n == 0) return(NULL)
      total <- rlnorm(n, log(units_eco$len[i]), 0.25)
      frac <- 0.38 + 0.02 * ((seq_len(n) + i) %% 3)
      data.frame(unit_id = units_eco$unit_id[i],
                 shoot = total * frac, root = total * (1 - frac))
    }))
  idx <- GF_indices(gf, B = 99, seed = 1)
  v <- GF_vigor(seed_eco, data = gf, indices = idx, B = 99, seed = 1)
  expect_true(all(c("cell", "germinability_pct", "mean_germ_time",
                    "synchrony", "growth_index", "vigor_index")
                  %in% names(v$joint)))
  expect_equal(nrow(v$joint), 2L)
  expect_true(all(c("pooled", "cell_centred") %in%
                  v$correlations$scope))
  expect_true(all(v$correlations$n_units <= 12L))
  ## correlations are between units: n never exceeds unit count
  expect_true(max(v$correlations$n_units) <= nrow(v$by_unit))
})

test_that("GF_compare and GF_bootstrap work on vigor objects", {
  v <- suppressWarnings(GF_vigor(seed_diag(), design = ~ treatment,
                                 B = 99, seed = 3))
  cmp <- GF_compare(v, estimands = c("growth_index", "vigor_index"),
                    B = 199, seed = 1)
  expect_s3_class(cmp, "germinaFlow_compare")
  expect_equal(nrow(cmp$contrasts), 2L)
  ## growth: log scale ratio; vigor: identity difference
  expect_equal(cmp$contrasts$primary_type,
               c("ratio", "difference"))
  expect_true(all(is.finite(cmp$contrasts$p_adjusted)))
  bt <- GF_bootstrap(v, context = "units", B = 99, seed = 1,
                     estimands = "vigor_index")
  expect_s3_class(bt, "germinaFlow_bootstrap")
  expect_equal(bt$source, "vigor")
  expect_error(GF_bootstrap(v, context = "seeds", B = 99),
               "not available for GF_vigor")
  expect_error(GF_bootstrap(v, context = "parametric", B = 99),
               "needs a GF_tte")
})

test_that("degenerate bootstrap intervals are warned, not hidden", {
  ## Every unit within a cell has the same growth index: the unit
  ## bootstrap cannot estimate between-unit uncertainty.
  df <- data.frame(
    unit_id = c(rep("A-1", 3), rep("A-2", 3),
                rep("B-1", 3), rep("B-2", 3)),
    treatment = rep(c("A", "B"), each = 6),
    shoot = c(1, 2, 3, 2, 2, 2, 3, 4, 5, 4, 4, 4),
    root = c(4, 5, 6, 5, 5, 5, 7, 8, 9, 8, 8, 8))
  expect_warning(
    v <- GF_vigor(df, design = ~ treatment, B = 99, seed = 4),
    "Degenerate bootstrap interval")
  expect_true(any(grepl("Degenerate bootstrap interval", v$warnings)))
  expect_warning(
    cmp <- GF_compare(v, estimands = "growth_index",
                      B = 199, seed = 4),
    "Degenerate bootstrap contrast")
  expect_equal(cmp$contrasts$primary_ci_lower,
               cmp$contrasts$primary_ci_upper)
  expect_true(any(grepl("Degenerate bootstrap contrast",
                        cmp$warnings)))
})
