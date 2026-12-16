## Phase 7C: GF_report_bundle() -- self-contained HTML, declared
## design, GF_table() + GF_plot() figure with alt text per analysis,
## no raw data by default, overwrite protection, recorded failures.

read_html <- function(f) paste(readLines(f, warn = FALSE), collapse = "\n")

test_that("base64 encoder matches the RFC 4648 test vectors", {
  expect_equal(germinaFlow:::gf_report_b64(charToRaw("Man")), "TWFu")
  expect_equal(germinaFlow:::gf_report_b64(charToRaw("Ma")), "TWE=")
  expect_equal(germinaFlow:::gf_report_b64(charToRaw("M")), "TQ==")
  expect_equal(germinaFlow:::gf_report_b64(raw(0)), "")
})

test_that("HTML escaping covers the markup characters", {
  expect_equal(germinaFlow:::gf_report_escape('<a href="x">&'),
               "&lt;a href=&quot;x&quot;&gt;&amp;")
})

test_that("bundle of data + preflight + indices is self-contained", {
  gf <- make_small()
  idx <- GF_indices(gf, B = 99, seed = 1)
  f <- tempfile(fileext = ".html")
  out <- GF_report_bundle(data = gf, preflight = GF_preflight(gf),
                          indices = idx, file = f)
  expect_true(file.exists(f))
  expect_s3_class(out, "germinaFlow_report_bundle")
  expect_equal(attr(out, "n.analyses"), 3L)
  expect_equal(attr(out, "classes"),
               c("germinaFlow_data", "germinaFlow_preflight",
                 "germinaFlow_indices"))
  expect_equal(attr(out, "failures"), character())
  expect_equal(attr(out, "package.version"),
               as.character(utils::packageVersion("germinaFlow")))
  html <- read_html(f)
  for (sec in c("Metadata", "Declared experimental design",
                "Pre-flight diagnostic (GF_preflight)",
                "Classical indices (GF_indices)",
                "Consolidated table", "Known limitations",
                "Raw data", "Computational failures",
                "Reproducibility")) {
    expect_true(grepl(sec, html, fixed = TRUE), info = sec)
  }
  ## design structure recorded, unit-level counts not dumped
  expect_true(grepl("treatment", html, fixed = TRUE))
  expect_true(grepl("Raw data are not included", html, fixed = TRUE))
  ## figures embedded as data URIs with alt text; no external refs
  expect_true(grepl("data:image/png;base64,", html, fixed = TRUE))
  expect_true(grepl("Alt text:", html, fixed = TRUE))
  expect_false(grepl('src="http', html, fixed = TRUE))
  expect_false(grepl('href="http', html, fixed = TRUE))
  ## table numbers copied from GF_table(): grp of cell B is 100%
  tab <- GF_table(idx, estimands = "grp")
  expect_true(grepl("grp", html, fixed = TRUE))
  expect_equal(tab$estimate[tab$cell == "B"], 100)  # grp is a percentage
  ## reproducibility of the indices analysis is recorded
  expect_true(grepl("Bootstrap B.used", html, fixed = TRUE))
})

test_that("raw data only with explicit opt-in and raw.data", {
  gf <- make_small()
  raw <- data.frame(marker_col = "RAW_MARKER_XYZ", value = 1)
  f1 <- tempfile(fileext = ".html")
  GF_report_bundle(data = gf, file = f1, figures = FALSE)
  expect_false(grepl("RAW_MARKER_XYZ", read_html(f1), fixed = TRUE))
  f2 <- tempfile(fileext = ".html")
  GF_report_bundle(data = gf, file = f2, figures = FALSE,
                   include.raw = TRUE, raw.data = raw)
  html2 <- read_html(f2)
  expect_true(grepl("RAW_MARKER_XYZ", html2, fixed = TRUE))
  expect_true(grepl("1 rows x 2 columns", html2, fixed = TRUE))
  expect_error(GF_report_bundle(data = gf, file = tempfile(fileext = ".html"),
                                include.raw = TRUE),
               "requires `raw.data`")
  expect_error(GF_report_bundle(data = gf, file = tempfile(fileext = ".html"),
                                include.raw = TRUE, raw.data = list(1)),
               "must be a data frame")
})

test_that("overwrite protection and path validation", {
  gf <- make_small()
  f <- tempfile(fileext = ".html")
  GF_report_bundle(data = gf, file = f, figures = FALSE)
  expect_error(GF_report_bundle(data = gf, file = f, figures = FALSE),
               "already exists")
  expect_true(file.exists(
    GF_report_bundle(data = gf, file = f, figures = FALSE,
                     overwrite = TRUE)))
  expect_error(
    GF_report_bundle(data = gf,
                     file = file.path(tempdir(), "no-such-dir-xyz", "r.html")),
    "does not exist")
})

test_that("invalid inputs are errors, not silent skips", {
  expect_error(GF_report_bundle(file = tempfile(fileext = ".html")),
               "at least one germinaFlow object")
  expect_error(GF_report_bundle(list(1), file = tempfile(fileext = ".html")),
               "accepts germinaFlow objects")
  expect_error(GF_report_bundle(data = list(1),
                                file = tempfile(fileext = ".html")),
               "must be a")
  gf <- make_small()
  expect_error(GF_report_bundle(preflight = gf,
                                file = tempfile(fileext = ".html")),
               "must be a")
})

test_that("figures = FALSE writes a tables-only report and records it", {
  gf <- make_small()
  f <- tempfile(fileext = ".html")
  GF_report_bundle(data = gf, indices = GF_indices(gf, B = 49, seed = 1),
                   file = f, figures = FALSE)
  html <- read_html(f)
  expect_false(grepl("data:image/png;base64,", html, fixed = TRUE))
  expect_true(grepl("no (figures = FALSE)", html, fixed = TRUE))
  expect_true(grepl("Consolidated table", html, fixed = TRUE))
})

test_that("unnamed objects are labelled by class; duplicates numbered", {
  gf <- make_small()
  idx <- GF_indices(gf, B = 49, seed = 1)
  f <- tempfile(fileext = ".html")
  GF_report_bundle(idx, idx, file = f, figures = FALSE)
  html <- read_html(f)
  expect_true(grepl("Classical indices (GF_indices)", html, fixed = TRUE))
  expect_true(grepl("Classical indices (GF_indices) #2", html, fixed = TRUE))
  ## design read from the analysis object when data is not supplied
  expect_true(grepl("Declared experimental design", html, fixed = TRUE))
  expect_true(grepl("Design cells", html, fixed = TRUE))
})

test_that("vigor and power objects bundle without the Suggests engines", {
  seedlings <- data.frame(
    unit_id = c(rep("A-1", 4), rep("A-2", 4), rep("B-1", 4),
                rep("B-2", 4)),
    treatment = rep(c("A", "B"), each = 8),
    shoot = c(2, 3, 4, 5, 2, 3, 4, 5, 1, 1, 1, 1, 2, 2, 2, 2),
    root = c(6, 7, 8, 9, 6, 7, 8, 9, 3, 3, 3, 3, 4, 4, 4, 4))
  v <- suppressWarnings(GF_vigor(seedlings, design = ~ treatment,
                                 B = 49, seed = 3))
  pw <- GF_power(d = 0.7, e = 5, b = 3, delta_d = 0.15, estimand = "d",
                 units_per_cell = c(4, 6), seeds_per_unit = 50,
                 duration = 14, sd_logit_d = 0.5, method = "unit_t",
                 NREP = 100, seed = 3)
  f <- tempfile(fileext = ".html")
  out <- GF_report_bundle(vigor = v, power = pw, file = f)
  expect_equal(attr(out, "failures"), character())
  html <- read_html(f)
  expect_true(grepl("Seedling vigor (GF_vigor)", html, fixed = TRUE))
  expect_true(grepl("Power planning (GF_power)", html, fixed = TRUE))
  expect_true(grepl("data:image/png;base64,", html, fixed = TRUE))
})

test_that("tte + compare bundle carries contrasts with adjusted p-values", {
  skip_if_not_installed("drcte")
  set.seed(11)
  df <- do.call(rbind, lapply(list(A = c(0.60, 4), B = c(0.90, 7)),
    function(p) do.call(rbind, lapply(1:8, function(u) {
      g <- rbinom(1, 50, p[1])
      tt <- ceiling(rlnorm(g, log(p[2]), 0.35))
      data.frame(unit = u, time = 1:12,
                 count = tabulate(tt[tt <= 12], nbins = 12), n_seeds = 50)
    }))))
  df$treatment <- rep(c("A", "B"), each = 8 * 12)
  df$unit_id <- paste(df$treatment, df$unit, sep = "-")
  gf <- GF_data(df[, c("unit_id", "treatment", "time", "count", "n_seeds")],
                design = ~ treatment)
  fit <- GF_tte(gf, B = 49, seed = 1)
  cmp <- GF_compare(fit)
  f <- tempfile(fileext = ".html")
  out <- GF_report_bundle(data = gf, tte = fit, compare = cmp, file = f)
  expect_equal(attr(out, "failures"), character())
  html <- read_html(f)
  expect_true(grepl("Time-to-event model (GF_tte)", html, fixed = TRUE))
  expect_true(grepl("Pairwise contrasts (GF_compare)", html, fixed = TRUE))
  expect_true(grepl("p_adjusted", html, fixed = TRUE))
  expect_true(grepl("Grouping letters are not reported", html, fixed = TRUE))
})

test_that("hydrothermal object bundles (Suggests engines)", {
  skip_if_not_installed("drcte")
  skip_if_not_installed("drcSeedGerm")
  ## Small hydrotime assay: psi levels x units, daily counts
  ## (simulation pattern of test-GF_hydrothermal.R).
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
  gf <- GF_data(eco, design = ~ treatment)
  ht <- suppressWarnings(GF_hydrothermal(gf, model = "hydrotime",
                                         B = 19, seed = 1))
  f <- tempfile(fileext = ".html")
  out <- GF_report_bundle(data = gf, hydrothermal = ht, file = f)
  html <- read_html(f)
  expect_true(grepl("Hydrothermal-time model (GF_hydrothermal)",
                    html, fixed = TRUE))
  expect_true(grepl("Consolidated table", html, fixed = TRUE))
})
