test_that("partial and cumulative inputs give identical canonical tables", {
  a <- make_small("partial"); b <- make_small("cumulative")
  expect_identical(a$intervals, b$intervals)
  expect_identical(a$units, b$units)
})

test_that("final Inf row carries the right-censored seeds", {
  gf <- make_small()
  inf_rows <- gf$intervals[gf$intervals$t_end == Inf, ]
  expect_equal(nrow(inf_rows), 6L)
  expect_equal(inf_rows$count[inf_rows$unit_id == "A-1"], 4)
  expect_equal(inf_rows$count[inf_rows$unit_id == "A-2"], 10)
  expect_equal(inf_rows$count[inf_rows$unit_id == "B-1"], 0)
  ## intervals are contiguous and start at 0
  z <- gf$intervals[gf$intervals$unit_id == "A-1", ]
  expect_equal(z$t_start, c(0, 1, 2, 3, 4))
  expect_equal(z$t_end, c(1, 2, 3, 4, Inf))
})

test_that("design specification is stored with roles and type", {
  gf <- make_small()
  expect_equal(gf$design$treatment, "treatment")
  expect_null(gf$design$block)
  expect_match(gf$design$type, "CRD")
  df <- data.frame(unit_id = rep(paste0("u", 1:4), each = 2),
                   block = rep(1:2, each = 4),
                   lot = rep(c("x", "y"), each = 2, times = 2),
                   tr = rep(c("a", "b"), times = 4),
                   time = rep(1:2, 4), count = 1, n_seeds = 10)
  ## fix unit-level constancy: rebuild properly
  df <- do.call(rbind, lapply(1:2, function(b)
    do.call(rbind, lapply(c("x", "y"), function(lot)
      do.call(rbind, lapply(c("a", "b"), function(tr)
        data.frame(unit_id = paste(b, lot, tr), block = b, lot = lot,
                   tr = tr, time = 1:2, count = c(1, 1), n_seeds = 10)))))))
  gf2 <- GF_data(df, design = ~ block + lot * tr)
  expect_match(gf2$design$type, "factorial RCBD")
  expect_equal(gf2$design$block, "block")
  expect_equal(sort(unique(gf2$units$cell)),
               sort(c("x:a", "x:b", "y:a", "y:b")))
})

test_that("validation errors are clear", {
  base <- data.frame(unit_id = "u1", treatment = "A", time = 1:3,
                     count = c(1, 2, 1), n_seeds = 10)
  expect_error(GF_data(base, design = ~ missing_factor), "not found")
  bad <- base; bad$count <- c(1, 20, 1)
  expect_error(GF_data(bad, design = ~ treatment), "exceeds the declared denominator")
  bad <- base; bad$time <- c(1, 1, 3)
  expect_error(GF_data(bad, design = ~ treatment), "duplicated inspection times")
  bad <- base; bad$count <- c(1, -1, 1)
  expect_error(GF_data(bad, design = ~ treatment), "negative")
  bad <- base; bad$count <- c(1, 1.5, 1)
  expect_error(GF_data(bad, design = ~ treatment), "non-integer")
  bad <- base; bad$n_seeds <- NA
  expect_error(GF_data(bad, design = ~ treatment), "no valid denominator")
  bad <- base; bad$treatment <- c("A", "B", "A")
  expect_error(GF_data(bad, design = ~ treatment), "varies within unit")
  bad <- base; bad$count <- c(3, 2, 4)
  expect_error(GF_data(bad, design = ~ treatment, counts = "cumulative"),
               "cumulative counts decrease")
  bad <- base; bad$psi <- c(-0.1, -0.2, -0.1)
  expect_error(GF_data(bad, design = ~ treatment), "varies within unit")
})

test_that("viable denominator changes germinability and censoring", {
  df <- data.frame(unit_id = rep(c("u1", "u2"), each = 2),
                   treatment = "A", time = rep(1:2, 2),
                   count = c(2, 3, 2, 3), n_seeds = 10, n_viable = 8)
  sown <- GF_data(df, design = ~ treatment, viable = "n_viable")
  viable <- GF_data(df, design = ~ treatment, viable = "n_viable",
                    denominator = "viable")
  expect_equal(sown$units$n_censored, c(5, 5))
  expect_equal(viable$units$n_censored, c(3, 3))
  grp_sown <- GF_indices(sown, method = "none")$by_unit$grp
  grp_viable <- GF_indices(viable, method = "none")$by_unit$grp
  expect_equal(grp_sown, c(50, 50))
  expect_equal(grp_viable, c(62.5, 62.5))
  expect_error(GF_data(df, design = ~ treatment, denominator = "viable"),
               "requires the `viable` column")
})

test_that("removals leave the risk set and are not censored at Inf", {
  df <- data.frame(unit_id = "u1", treatment = "A", time = 1:3,
                   count = c(1, 2, 1), removed = c(0, 2, 0), n_seeds = 10)
  gf <- GF_data(df, design = ~ treatment, removed = "removed")
  expect_equal(gf$units$n_germinated, 4)
  expect_equal(gf$units$n_removed, 2)
  expect_equal(gf$units$n_censored, 4)
  expect_equal(gf$intervals$removed, c(0, 2, 0, 0))
  bad <- df; bad$removed <- c(0, 8, 0)
  expect_error(GF_data(bad, design = ~ treatment, removed = "removed"),
               "exceeds the declared denominator")
})
