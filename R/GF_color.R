## Colour choice (Phase D) -------------------------------------------------
## `color` accepts: NULL (Okabe-Ito default), a single colour name/hex
## (single series / continuous ramp only), a character vector of colours
## (at least as many as categories; never recycled), or a palette name:
## classic/modern "okabe_ito", "viridis", "magma", "plasma", "inferno",
## "cividis", "brewer_dark2", "brewer_set2", "brewer_paired",
## "brewer_blues", "brewer_reds", "grey". Safeguards (agriWaveInfer
## pattern): no silent recycling, single colour with >1 category is an
## error, continuous ramps must have monotone luminance (survive grey),
## diverging scales keep a white centre, colour is never the only
## encoding (linetype/shape/labels remain), and the choice is recorded
## in the plot spec attribute and declared in the alt text.

gf_named_palettes <- function() {
  list(
    okabe_ito = gf_okabe_ito(),
    brewer_dark2 = c("#1B9E77","#D95F02","#7570B3","#E7298A","#66A61E","#E6AB02","#A6761D","#666666"),
    brewer_set2 = c("#66C2A5","#FC8D62","#8DA0CB","#E78AC3","#A6D854","#FFD92F","#E5C494","#B3B3B3"),
    brewer_paired = c("#A6CEE3","#1F78B4","#B2DF8A","#33A02C","#FB9A99","#E31A1C","#FDBF6F","#FF7F00","#CAB2D6","#6A3D9A","#FFFF99","#B15928"),
    brewer_blues = c("#08306B","#08519C","#2171B5","#4292C6","#6BAED6","#9ECAE1","#C6DBEF","#DEEBF7"),
    brewer_reds = c("#67000D","#A50F15","#CB181D","#EF3B2C","#FB6A4A","#FC9272","#FCBBA1","#FEE0D2"),
    grey = c("#000000","#252525","#525252","#737373","#969696","#BDBDBD","#D9D9D9","#F0F0F0"))
}

gf_is_colour <- function(z) {
  is.character(z) && length(z) == 1L && nzchar(z) &&
    !inherits(try(grDevices::col2rgb(z), silent = TRUE), "try-error")
}

gf_color_spec <- function(color = NULL) {
  if (is.null(color))
    return(list(kind = "palette", name = "okabe_ito",
                label = "Okabe-Ito palette (default)"))
  if (!is.character(color) || !length(color) || anyNA(color))
    stop("`color` must be NULL, a colour name/hex, a vector of colours, ",
         "or a palette name.", call. = FALSE)
  pals <- c(names(gf_named_palettes()),
            "viridis","magma","plasma","inferno","cividis")
  if (length(color) == 1L && color %in% pals)
    return(list(kind = "palette", name = color,
                label = sprintf("%s palette", color)))
  bad <- color[!vapply(color, gf_is_colour, logical(1))]
  if (length(bad))
    stop("Unknown colour(s) in `color`: ", paste(bad, collapse = ", "),
         ". Use a colour name, hex code, or palette: ",
         paste(pals, collapse = ", "), ".", call. = FALSE)
  if (length(color) == 1L)
    return(list(kind = "single", name = color,
                label = sprintf("single colour %s", color)))
  list(kind = "vector", name = paste(color, collapse = ", "),
       label = sprintf("user colours (%s)", paste(color, collapse = ", ")))
}

gf_palette <- function(n, color = NULL) {
  n <- as.integer(n); spec <- gf_color_spec(color)
  if (spec$kind == "single") {
    if (n > 1L)
      stop("`color = \"", spec$name, "\"` is a single colour but the ",
           "figure has ", n, " categories; a single colour is only ",
           "for a single series or a continuous scale. Supply a ",
           "palette name or at least ", n, " colours.", call. = FALSE)
    return(spec$name)
  }
  if (spec$kind == "vector") {
    cols <- strsplit(spec$name, ", ", fixed = TRUE)[[1L]]
    if (length(cols) < n)
      stop("`color` supplies ", length(cols), " colour(s) for ", n,
           " categories; colours are never recycled. Supply at ",
           "least ", n, ".", call. = FALSE)
    return(cols[seq_len(n)])
  }
  if (spec$name %in% c("viridis","magma","plasma","inferno","cividis")) {
    stops <- switch(spec$name,
      viridis = c("#440154","#482878","#3F4788","#31688E","#26828E","#1F9E89","#35B779","#6ECE58","#B5DE2B","#FDE725"),
      magma = c("#000004","#1C1044","#4F127B","#812581","#B5367A","#DD513A","#F3771A","#FCA50A","#F6D746","#FCFFA4"),
      plasma = c("#0D0887","#41049D","#6A00A8","#8F0DA4","#B12A90","#CC4778","#E16462","#F2844B","#FCA636","#F0F921"),
      inferno = c("#000004","#1B0C41","#4A0C6B","#781C6D","#A52C60","#CF4446","#ED6925","#FB9B06","#F7D13D","#FCFFA4"),
      cividis = c("#00224E","#123570","#3B496C","#575C6D","#707173","#8A8678","#A69D75","#C4B56C","#E4CF5B","#FEE838"))
    ramp <- grDevices::colorRampPalette(stops)
    if (n == 1L) return(ramp(64L)[32L])
    return(ramp(256L)[round(seq(0.12, 0.88, length.out = n) * 255) + 1L])
  }
  pal <- gf_named_palettes()[[spec$name]]
  if (n <= length(pal)) return(pal[seq_len(n)])
  if (is.null(color)) {
    warning("More than ", length(pal), " series: the Okabe-Ito palette ",
            "has only ", length(pal), " colours, so evenly spaced hues ",
            "are used instead; series may be harder to tell apart. ",
            "Consider faceting, splitting, or color = \"viridis\".",
            call. = FALSE)
    return(grDevices::hcl(h = seq(15, 375, length.out = n + 1L)[seq_len(n)],
                          c = 100, l = 65))
  }
  stop("Palette \"", spec$name, "\" has ", length(pal), " colours for ",
       n, " categories; colours are never recycled. Use a continuous ",
       "palette (viridis/magma/plasma/inferno/cividis), supply colours, ",
       "or facet/split the figure.", call. = FALSE)
}

gf_luminance <- function(cols) {
  m <- grDevices::col2rgb(cols) / 255
  as.numeric(0.2126 * m[1L, ] + 0.7152 * m[2L, ] + 0.0722 * m[3L, ])
}

#' Continuous ramp with monotone luminance; diverging keeps white centre.
#' @keywords internal
#' @noRd
gf_continuous_palette <- function(n = 64L, color = NULL,
                                  diverging = FALSE) {
  spec <- gf_color_spec(color)
  if (diverging) {
    if (spec$kind == "single")
      stop("A single colour cannot build a diverging scale; supply two ",
           "endpoint colours or a palette. The centre stays white ",
           "(zero).", call. = FALSE)
    ends <- if (spec$kind == "vector")
      strsplit(spec$name, ", ", fixed = TRUE)[[1L]][c(1L, 2L)]
    else c("#004E7A", "#D55E00")
    if (anyNA(ends))
      stop("A diverging scale needs two endpoint colours.", call. = FALSE)
    ramp <- grDevices::colorRampPalette(c(ends[1L], "#FFFFFF", ends[2L]))
    return(ramp(n))
  }
  if (spec$kind == "single") {
    ramp <- grDevices::colorRampPalette(c("#F7F7F7", spec$name))
    cols <- ramp(n)
  } else if (spec$name %in% c("viridis","magma","plasma","inferno","cividis")) {
    cols <- gf_palette(n, color = spec$name)
  } else {
    cols <- grDevices::colorRampPalette(
      gf_named_palettes()[[spec$name]])(n)
  }
  lum <- gf_luminance(cols)
  if (!(all(diff(lum) >= -1e-9) || all(diff(lum) <= 1e-9)))
    stop("Continuous palette \"", spec$name, "\" does not have monotone ",
         "luminance and would not survive greyscale printing; choose ",
         "viridis/magma/plasma/inferno/cividis or a single colour.",
         call. = FALSE)
  cols
}
