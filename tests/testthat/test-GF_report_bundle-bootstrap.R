## Fase A regression: GF_report_bundle() x GF_bootstrap().
##
## In 0.6.0 a bundle carrying a germinaFlow_bootstrap object aborted
## with "$ operator is invalid for atomic vectors" and wrote no HTML:
## gf_report_repro_rows() evaluated o$source$seed while $source is the
## character name of the source analysis ("indices"/"tte"/"vigor"),
## outside any tryCatch. The bundle must accept a bootstrap object
## alone or accompanied, with figures = TRUE or FALSE, including a
## legacy (pre-Fase A) bootstrap object without the additive
## $design/$source_type/$inference_scope fields.

gf_read_html_boot <- function(f) {
  paste(readLines(f, warn = FALSE), collapse = "\n")
}

make_boot_bundle <- function() {
  gf <- make_small()
  idx <- suppressWarnings(GF_indices(gf, B = 49, seed = 1))
  boot <- GF_bootstrap(idx, context = "units", B = 49, seed = 1,
                       estimands = "grp")
  list(gf = gf, idx = idx, boot = boot)
}

test_that("bootstrap object carries additive design/source/scope fields", {
  x <- make_boot_bundle()
  boot <- x$boot
  ## $source is unchanged (character naming the source analysis)
  expect_identical(boot$source, "indices")
  expect_identical(boot$source_type, "indices")
  expect_identical(boot$design, x$idx$design)
  expect_identical(boot$design, x$gf$design)
  expect_true(boot$inferential)
  expect_match(boot$inference_scope, "between experimental units",
               fixed = TRUE)

  boot_seeds <- suppressWarnings(
    GF_bootstrap(x$idx, context = "seeds", B = 49, seed = 1,
                 estimands = "grp"))
  expect_false(boot_seeds$inferential)
  expect_match(boot_seeds$inference_scope, "diagnostic only",
               fixed = TRUE)
  expect_match(boot_seeds$inference_scope, "not inferential",
               fixed = TRUE)

  boot_perm <- suppressWarnings(
    GF_bootstrap(x$idx, context = "permutation", B = 49, seed = 1,
                 estimands = "grp"))
  expect_false(boot_perm$inferential)
  expect_match(boot_perm$inference_scope, "null distribution",
               fixed = TRUE)
  expect_match(boot_perm$inference_scope,
               "not a confidence interval", fixed = TRUE)
})

test_that("safe field access tolerates atomic $source/$boot", {
  field <- germinaFlow:::gf_report_field
  expect_null(field("indices", "seed"))
  expect_null(field(list(source = "indices"), "seed"))
  expect_identical(field(list(source = list(seed = 2L)), "source"),
                   list(seed = 2L))
  ## exact matching: no $ partial matching
  expect_null(field(list(source_type = "indices"), "source"))

  repro <- germinaFlow:::gf_report_repro_rows
  rows <- repro(list(seed = 1L, B = 49L, B.used = 49L, B.failed = 0L,
                     conf.level = 0.95, source = "indices"))
  expect_true(is.data.frame(rows))
  expect_identical(rows$value[rows$item == "Seed"], "1")
  expect_identical(rows$value[rows$item == "Bootstrap B.used"], "49")
  ## GF_compare-style list $source still read
  rows_cmp <- repro(list(source = list(seed = 2L, B = 10L,
                                       B.used = 9L, B.failed = 1L)))
  expect_identical(rows_cmp$value[rows_cmp$item == "Seed"], "2")
  expect_identical(rows_cmp$value[rows_cmp$item == "Bootstrap B.failed"],
                   "1")
})

test_that("bundle with bootstrap alone, figures = TRUE", {
  x <- make_boot_bundle()
  f <- tempfile(fileext = ".html")
  out <- GF_report_bundle(boot = x$boot, file = f, figures = TRUE)
  expect_true(file.exists(f))
  expect_s3_class(out, "germinaFlow_report_bundle")
  expect_equal(attr(out, "n.analyses"), 1L)
  expect_equal(attr(out, "classes"), "germinaFlow_bootstrap")
  expect_equal(attr(out, "failures"), character())
  html <- gf_read_html_boot(f)
  expect_true(grepl("Bootstrap intervals (GF_bootstrap)", html,
                    fixed = TRUE))
  expect_true(grepl("Reproducibility of this analysis", html,
                    fixed = TRUE))
  expect_true(grepl("<td>Seed</td><td>1</td>", html, fixed = TRUE))
  expect_true(grepl(paste0("<td>Bootstrap B.used</td><td>",
                           x$boot$B.used, "</td>"), html, fixed = TRUE))
  ## design read from the bootstrap object's own $design
  expect_true(grepl("<td>Design cells</td><td>2</td>", html,
                    fixed = TRUE))
  expect_true(grepl("Consolidated table", html, fixed = TRUE))
  expect_true(grepl("data:image/png;base64,", html, fixed = TRUE))
  expect_true(grepl("Alt text:", html, fixed = TRUE))
})

test_that("bundle with bootstrap alone, figures = FALSE", {
  x <- make_boot_bundle()
  f <- tempfile(fileext = ".html")
  out <- GF_report_bundle(boot = x$boot, file = f, figures = FALSE)
  expect_true(file.exists(f))
  expect_equal(attr(out, "n.analyses"), 1L)
  expect_equal(attr(out, "failures"), character())
  html <- gf_read_html_boot(f)
  expect_true(grepl("Bootstrap intervals (GF_bootstrap)", html,
                    fixed = TRUE))
  expect_true(grepl("<td>Seed</td><td>1</td>", html, fixed = TRUE))
  expect_true(grepl("Consolidated table", html, fixed = TRUE))
  expect_false(grepl("data:image/png;base64,", html, fixed = TRUE))
  expect_true(grepl("no (figures = FALSE)", html, fixed = TRUE))
})

test_that("bundle with data + indices + bootstrap, figures = TRUE", {
  x <- make_boot_bundle()
  f <- tempfile(fileext = ".html")
  out <- GF_report_bundle(data = x$gf, indices = x$idx, boot = x$boot,
                          file = f, figures = TRUE)
  expect_true(file.exists(f))
  expect_equal(attr(out, "n.analyses"), 3L)
  expect_equal(attr(out, "classes"),
               c("germinaFlow_data", "germinaFlow_indices",
                 "germinaFlow_bootstrap"))
  expect_equal(attr(out, "failures"), character())
  html <- gf_read_html_boot(f)
  expect_true(grepl("Classical indices (GF_indices)", html, fixed = TRUE))
  expect_true(grepl("Bootstrap intervals (GF_bootstrap)", html,
                    fixed = TRUE))
  expect_true(grepl("Declared experimental design", html, fixed = TRUE))
  expect_true(grepl("data:image/png;base64,", html, fixed = TRUE))
})

test_that("bundle with data + indices + bootstrap, figures = FALSE", {
  x <- make_boot_bundle()
  f <- tempfile(fileext = ".html")
  out <- GF_report_bundle(data = x$gf, indices = x$idx, boot = x$boot,
                          file = f, figures = FALSE)
  expect_true(file.exists(f))
  expect_equal(attr(out, "n.analyses"), 3L)
  expect_equal(attr(out, "failures"), character())
  html <- gf_read_html_boot(f)
  expect_true(grepl("Bootstrap intervals (GF_bootstrap)", html,
                    fixed = TRUE))
  expect_true(grepl("<td>Seed</td><td>1</td>", html, fixed = TRUE))
  expect_false(grepl("data:image/png;base64,", html, fixed = TRUE))
})

test_that("legacy bootstrap object without additive fields still bundles", {
  x <- make_boot_bundle()
  legacy <- x$boot
  legacy$design <- NULL
  legacy$source_type <- NULL
  legacy$inference_scope <- NULL
  expect_identical(legacy$source, "indices")
  expect_null(legacy$design)

  for (figs in c(TRUE, FALSE)) {
    f <- tempfile(fileext = ".html")
    out <- GF_report_bundle(boot = legacy, file = f, figures = figs)
    expect_true(file.exists(f))
    expect_equal(attr(out, "failures"), character())
    html <- gf_read_html_boot(f)
    expect_true(grepl("Bootstrap intervals (GF_bootstrap)", html,
                      fixed = TRUE))
    expect_true(grepl("<td>Seed</td><td>1</td>", html, fixed = TRUE))
    ## no design anywhere: fallback note, not an abort
    expect_true(grepl("No declared design could be read", html,
                      fixed = TRUE))
    expect_identical(grepl("data:image/png;base64,", html, fixed = TRUE),
                     figs)
  }

  ## accompanied by the data object, the design comes from there
  f <- tempfile(fileext = ".html")
  out <- GF_report_bundle(data = x$gf, boot = legacy, file = f,
                          figures = FALSE)
  expect_equal(attr(out, "failures"), character())
  html <- gf_read_html_boot(f)
  expect_true(grepl("<td>Design cells</td><td>2</td>", html,
                    fixed = TRUE))
})

test_that("GF_data records the installed package version", {
  gf <- make_small()
  expect_identical(gf$meta$package_version,
                   as.character(utils::packageVersion("germinaFlow")))
  expect_false(identical(gf$meta$package_version, "0.1.0"))
})

test_that("public API is exactly the 19 GF_* exports", {
  expect_setequal(
    getNamespaceExports("germinaFlow"),
    c("GF_data", "GF_preflight", "GF_indices", "GF_curve", "GF_tte",
      "GF_tte_diag", "GF_compare", "GF_bootstrap", "GF_hydrothermal",
      "GF_vigor", "GF_power", "GF_table", "GF_plot",
      "GF_plot_alt_text", "GF_save_plot", "GF_report_bundle",
      "GF_viability", "GF_bayes", "GF_wavelet"))
})
