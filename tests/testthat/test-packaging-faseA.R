# Fase A packaging: single bibliography, CITATION, repository-only
# build artifacts. Source-tree checks skip when run from the built
# tarball / installed package, where .Rbuildignore, vignettes/ and
# inst/infographics/ are absent by design.

gf_pkg_root <- function() {
  candidates <- c(file.path("..", ".."), ".")
  for (cand in candidates) {
    if (file.exists(file.path(cand, "DESCRIPTION")) &&
        file.exists(file.path(cand, ".Rbuildignore"))) {
      return(normalizePath(cand))
    }
  }
  NULL
}

gf_read_raw <- function(path) {
  readBin(path, what = "raw", n = file.info(path)$size)
}

gf_bib_keys_dois <- function(path) {
  txt <- paste(readLines(path, warn = FALSE), collapse = "\n")
  keys <- regmatches(
    txt, gregexpr("@[A-Za-z]+\\{[^,]+,", txt))[[1L]]
  keys <- sub("@[A-Za-z]+\\{", "", sub(",$", "", keys))
  dois <- regmatches(
    txt, gregexpr("doi[[:space:]]*=[[:space:]]*\\{[^}]+\\}", txt))[[1L]]
  dois <- sub(".*\\{", "", sub("\\}$", "", dois))
  list(keys = keys, dois = dois)
}

test_that("bibliography is a single synchronised source", {
  root <- gf_pkg_root()
  skip_if(is.null(root), "not in the germinaFlow source tree")
  vig <- file.path(root, "vignettes", "references.bib")
  comp <- file.path(root, "inst", "references",
                    "germinaFlow-References.bib")
  expect_true(file.exists(vig))
  expect_true(file.exists(comp))
  # Byte-identical copies: edit one, copy over the other.
  expect_identical(gf_read_raw(vig), gf_read_raw(comp))

  parsed <- gf_bib_keys_dois(vig)
  expect_gte(length(parsed$keys), 33L)
  expect_identical(anyDuplicated(parsed$keys), 0L)
  expect_identical(anyDuplicated(tolower(parsed$dois)), 0L)
  # Canonical vignette keys and the companion-only entries survive.
  expect_true(all(c(
    "ranalSantana2006", "labouriauValadares1976", "elKassaby2008",
    "lozanoIsla2019", "kebreabMurdoch1999", "alvaradoBradford2002",
    "turnbull1976", "efron1993", "holm1979", "bh1995",
    "scottknott1974", "clopper1934", "okabe2008", "ista2026",
    "ras2025", "drcte", "drcSeedGerm", "germinaR", "seedcalc",
    "germinationmetrics"
  ) %in% parsed$keys))
  # Every key cited by a vignette exists in the bibliography.
  rmds <- list.files(file.path(root, "vignettes"),
                     pattern = "\\.Rmd$", full.names = TRUE)
  cited <- unique(unlist(lapply(rmds, function(f) {
    txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
    sub("^@", "", regmatches(
      txt, gregexpr("@[A-Za-z][A-Za-z0-9_]*", txt))[[1L]])
  })))
  expect_true(all(cited %in% parsed$keys),
              info = paste("missing:",
                           paste(setdiff(cited, parsed$keys),
                                 collapse = ", ")))
})

test_that("inst/CITATION parses and matches DESCRIPTION", {
  root <- gf_pkg_root()
  cit <- if (!is.null(root)) {
    file.path(root, "inst", "CITATION")
  } else {
    system.file("CITATION", package = "germinaFlow")
  }
  skip_if(!nzchar(cit) || !file.exists(cit), "no CITATION file found")

  # Derive the expected version from the package itself (DESCRIPTION in
  # the source tree, installed package otherwise) -- never a literal,
  # which would break at every version bump.
  desc <- if (!is.null(root)) {
    read.dcf(file.path(root, "DESCRIPTION"))
  } else {
    NULL
  }
  expected_version <- if (!is.null(desc)) {
    unname(desc[1L, "Version"])
  } else {
    as.character(utils::packageVersion("germinaFlow"))
  }
  expected_date <- if (!is.null(desc) && "Date" %in% colnames(desc)) {
    unname(desc[1L, "Date"])
  } else {
    utils::packageDescription("germinaFlow", fields = "Date")
  }

  env <- new.env(parent = asNamespace("utils"))
  env$meta <- list(Version = expected_version, Date = expected_date)
  entries <- list()
  env$citHeader <- function(...) invisible(NULL)
  env$citFooter <- function(...) invisible(NULL)
  env$bibentry <- function(...) {
    entries[[length(entries) + 1L]] <<- list(...)
    invisible(NULL)
  }
  expect_error(source(cit, local = env), NA)
  expect_length(entries, 1L)
  entry <- entries[[1L]]
  expect_identical(entry$bibtype, "Manual")
  expect_match(entry$title, "^germinaFlow:")
  expect_identical(entry$note,
                   paste0("R package version ", expected_version))
  expect_identical(entry$url, "https://github.com/wep69/germinaFlow")
  # No DOI is claimed for the package itself.
  expect_null(entry$doi)
  authors <- format(entry$author)
  expect_true(any(grepl("Pereira", authors)))

  if (!is.null(root)) {
    expect_identical(unname(desc[1L, "Version"]), expected_version)
    expect_match(unname(desc[1L, "Imports"]),
                 "ggplot2 \\(>= 3\\.4\\.0\\)")
    expect_match(unname(desc[1L, "Description"]),
                 "source repository only")
  }
})

test_that(".Rbuildignore excludes artifacts, keeps sources", {
  root <- gf_pkg_root()
  skip_if(is.null(root), "not in the germinaFlow source tree")
  patterns <- readLines(file.path(root, ".Rbuildignore"), warn = FALSE)
  patterns <- patterns[nzchar(trimws(patterns))]
  excluded <- function(path) {
    any(vapply(patterns, function(p) grepl(p, path), logical(1L)))
  }
  # Repository-only rendered artifacts.
  for (path in c(
    "inst/infographics/atlas-infograficos.pdf",
    "inst/infographics/image-en/01_overview.png",
    "inst/infographics/image-en/germinaFlow-infographics-en-0.7.0-atlas.pdf",
    "inst/infographics/svg/inf-01-censura-intervalar.svg",
    "inst/cheatsheets/cheatsheet-01-data-preflight.pdf",
    "inst/cheatsheets/build-cheatsheets.sh",
    "inst/cheatsheets/latex-template.tex",
    "inst/cookbook/cookbook.html",
    "inst/references/germinaFlow-References.pdf",
    "inst/validation/windows-11-validation-guide.pdf"
  )) {
    expect_true(excluded(path), info = path)
    # Excluded from the tarball, not deleted from the repository.
    expect_true(file.exists(file.path(root, path)), info = path)
  }
  # Sources still ship in the tarball.
  for (path in c(
    "inst/cheatsheets/cheatsheet-01-data-preflight.md",
    "inst/cookbook/cookbook.md",
    "inst/cookbook/evidence.json",
    "inst/references/germinaFlow-References.bib",
    "inst/references/germinaFlow-References.md",
    "inst/references/germinaFlow-References.ris",
    "inst/validation/run_validation.R",
    "inst/CITATION",
    "vignettes/references.bib",
    "README.md",
    "NEWS.md"
  )) {
    expect_false(excluded(path), info = path)
    expect_true(file.exists(file.path(root, path)), info = path)
  }
})
