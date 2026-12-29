test_that("colour choice safeguards (Phase D)", {
  expect_identical(germinaFlow:::gf_palette(2), c("#0072B2", "#E69F00"))
  expect_identical(germinaFlow:::gf_palette(1, color = "blue"), "blue")
  expect_identical(germinaFlow:::gf_palette(1, color = "#D55E00"), "#D55E00")
  expect_error(germinaFlow:::gf_palette(3, color = "red"), "single colour")
  expect_error(germinaFlow:::gf_palette(3, color = c("red", "blue")),
               "never recycled")
  expect_warning(germinaFlow:::gf_palette(9), "Okabe-Ito")
  expect_error(germinaFlow:::gf_palette(9, color = "okabe_ito"), "never recycled")
  expect_length(germinaFlow:::gf_palette(12, color = "viridis"), 12)
  expect_length(germinaFlow:::gf_palette(4, color = "brewer_dark2"), 4)
  expect_error(germinaFlow:::gf_palette(2, color = "notacolour"),
               "Unknown colour")
  ramp <- germinaFlow:::gf_continuous_palette(32, color = "magma")
  lum <- germinaFlow:::gf_luminance(ramp)
  expect_true(all(diff(lum) >= -1e-9) || all(diff(lum) <= 1e-9))
  expect_error(germinaFlow:::gf_continuous_palette(color = "okabe_ito"),
               "monotone")
  div <- germinaFlow:::gf_continuous_palette(5, diverging = TRUE)
  expect_identical(toupper(div[3]), "#FFFFFF")
  expect_error(germinaFlow:::gf_continuous_palette(color = "blue",
                                                   diverging = TRUE),
               "diverging")
})

test_that("GF_plot colour argument, spec and alt text", {
  d <- make_small()
  p <- GF_plot(d, color = "viridis")
  expect_true(inherits(p, "ggplot"))
  expect_identical(attr(p, "gf_plot_info")$color$name, "viridis")
  expect_match(GF_plot_alt_text(p), "viridis palette")
  p2 <- p + ggplot2::ggtitle("x")
  expect_match(GF_plot_alt_text(p2), "viridis")
  expect_error(GF_plot(d, color = "blue"), "single colour")
})

test_that("class validators cover 12 classes", {
  contracts <- germinaFlow:::gf_class_contracts()
  expect_length(contracts, 12)
  d <- make_small()
  expect_true(germinaFlow:::gf_validate(d)$ok)
  bad <- d; bad$intervals <- NULL
  expect_error(germinaFlow:::gf_validate(bad), "missing field")
  expect_false(germinaFlow:::gf_validate(list(a = 1), error = FALSE)$ok)
})

test_that("600 dpi export with alt sidecar", {
  d <- make_small()
  f <- file.path(tempdir(), "faseD.png")
  GF_save_plot(GF_plot(d, color = "magma"), f, dpi = 600)
  expect_true(file.exists(f))
  expect_true(file.exists(sub("\\.png$", ".alt.txt", f)))
  info <- file.info(f); expect_gt(info$size, 10000)
})
