## Internal class validators (Phase D) ------------------------------------
## Contracts for the 12 S3 classes, documented here and enforced by
## gf_validate() at plot/table entry points in tests. S7 migration is a
## separate gate; these validators are the reversible spike's baseline.
## germinaFlow_report_bundle intentionally has no plot/table method
## (documented asymmetry, not silently "fixed").

gf_class_contracts <- function() {
  list(
    germinaFlow_data = c("intervals", "units", "design", "denominator"),
    germinaFlow_preflight = c("by_unit", "summary", "design"),
    germinaFlow_indices = c("table", "denominator", "design", "conf.level"),
    germinaFlow_curve = c("curves", "denominator", "design"),
    germinaFlow_tte = c("table", "design", "denominator"),
    germinaFlow_tte_diag = c("turnbull", "design"),
    germinaFlow_compare = c("contrasts", "estimands", "family"),
    germinaFlow_bootstrap = c("estimands", "estimate", "context"),
    germinaFlow_hydrothermal = c("environment", "design", "denominator"),
    germinaFlow_vigor = c("joint", "length_unit", "design"),
    germinaFlow_power = c("table", "decision", "recommendation"),
    germinaFlow_report_bundle = character())
}

gf_validate <- function(x, error = TRUE) {
  contracts <- gf_class_contracts()
  cls <- intersect(class(x), names(contracts))
  problems <- character()
  if (!length(cls)) problems <- c(problems, "unknown germinaFlow class")
  if (!is.list(x) && !inherits(x, "germinaFlow_report_bundle"))
    problems <- c(problems, "object is not a list")
  if (inherits(x, "germinaFlow_report_bundle") &&
      is.null(attr(x, "file")))
    problems <- c(problems, "missing file attribute")
  if (is.list(x)) {
    if (is.null(names(x)) || any(!nzchar(names(x))))
      problems <- c(problems, "unnamed fields")
    if (anyDuplicated(names(x)))
      problems <- c(problems, "duplicated field names")
    if (length(cls)) {
      missing <- setdiff(contracts[[cls[1L]]], names(x))
      if (length(missing))
        problems <- c(problems, paste0("missing field(s): ",
                                       paste(missing, collapse = ", ")))
    }
  }
  ok <- !length(problems)
  if (!ok && error)
    stop("Invalid ", paste(class(x), collapse = "/"), " object: ",
         paste(problems, collapse = "; "), ".", call. = FALSE)
  invisible(list(ok = ok, class = cls, problems = problems))
}
