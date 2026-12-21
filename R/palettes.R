# =============================================================================
# palettes.R
# One colour policy for every figure in the package:
#   * categorical data  -> the Okabe-Ito colourblind-safe qualitative palette
#   * continuous data    -> viridis (ggplot2's built-in scale_*_viridis_c/d)
# Every plot function draws its categorical colours from okabe_ito()/
# kind_colors() and its continuous fills from scale_*_viridis_c, so colour is
# consistent and colourblind-safe across the app, the report, and exports.
# =============================================================================

# Okabe & Ito (2008) qualitative palette. High-contrast colours first; yellow
# (low contrast on white) and black are placed last.
OKABE_ITO <- c("#E69F00", "#56B4E9", "#009E73", "#0072B2",
               "#D55E00", "#CC79A7", "#F0E442", "#000000")

#' First `n` Okabe-Ito colours (categorical palette)
#'
#' Returns up to eight distinct colourblind-safe colours. For `n > 8` the
#' palette is interpolated (distinctness degrades; prefer folding rare
#' categories into "Other" past eight).
#'
#' @param n Number of colours.
#' @return A character vector of hex colours of length `max(1, n)`.
#' @export
okabe_ito <- function(n) {
  n <- max(1L, as.integer(n))
  if (n <= length(OKABE_ITO)) return(OKABE_ITO[seq_len(n)])
  grDevices::colorRampPalette(OKABE_ITO)(n)
}

# Categorical palettes a user can pick for every figure. Okabe-Ito is the
# default; the rest come from grDevices::hcl.colors(), which is base R and
# interpolates for more categories than a palette holds. All are reasonable
# choices for grouped series; Okabe-Ito and Viridis are colourblind-safe.
.CATEGORICAL_PALETTES <- c("okabe_ito", "viridis", "Set2", "Dark2", "Tableau 10")

#' Names of the categorical figure palettes a user can choose from
#' @return A character vector of palette names (the first is the default).
#' @export
oligomet_palettes <- function() .CATEGORICAL_PALETTES

# The active palette for this session, from the option the app sets from the
# figure-palette selector; unknown/unset falls back to Okabe-Ito.
.active_palette <- function() {
  p <- as.character(getOption("oligomet.palette", "okabe_ito"))
  if (length(p) == 1L && p %in% .CATEGORICAL_PALETTES) p else "okabe_ito"
}

#' First `n` colours of the active categorical palette
#'
#' Every plot draws its grouped/categorical colours from here, so a user's
#' palette choice (see [oligomet_palettes()]) applies across the app, the
#' report and exports. Defaults to Okabe-Ito, so unset behaviour is unchanged.
#'
#' @param n Number of colours.
#' @return A character vector of hex colours of length `max(1, n)`.
#' @export
cat_palette <- function(n) {
  n <- max(1L, as.integer(n))
  p <- .active_palette()
  if (identical(p, "okabe_ito")) return(okabe_ito(n))
  grDevices::hcl.colors(max(n, 2L), palette = p)[seq_len(n)]
}

# Canonical metabolite-class -> Okabe-Ito colour, so a given kind reads the
# same colour in every figure (library, degradation, report). The phosphate-
# terminus endo variants share their family's hue.
KIND_COLORS <- c(parent = "#000000", exo_3p = "#0072B2", exo_5p = "#E69F00",
                 endo_5frag = "#009E73", endo_5frag_p = "#009E73",
                 endo_3frag = "#CC79A7", endo_3frag_p = "#CC79A7",
                 conj_catab = "#D55E00", internal_standard = "#56B4E9")

#' Okabe-Ito colours for a set of metabolite kinds
#'
#' Maps each kind to its canonical colour (see `KIND_COLORS`); any kind not
#' in the canonical set is assigned a remaining Okabe-Ito colour.
#'
#' @param kinds Character vector of metabolite kinds.
#' @return A named character vector, one colour per unique kind.
#' @export
kind_colors <- function(kinds) {
  kinds <- unique(as.character(kinds))
  if (identical(.active_palette(), "okabe_ito")) {
    out <- unname(KIND_COLORS[kinds])
    miss <- which(is.na(out))
    if (length(miss) > 0) {
      used <- setdiff(OKABE_ITO, out[!is.na(out)])
      fill <- if (length(used) >= length(miss)) used[seq_along(miss)] else okabe_ito(length(miss))
      out[miss] <- fill[seq_along(miss)]
    }
    return(stats::setNames(out, kinds))
  }
  # Non-default palette: assign its colours to the kinds in order, keeping the
  # parent black so it stays the visual anchor across figures.
  out <- cat_palette(length(kinds))
  out[kinds == "parent"] <- "#000000"
  stats::setNames(out, kinds)
}

# =============================================================================
# Typography: one font family and one type scale for every figure, so titles,
# subtitles, axes, legends and facet strips read at the same size and in the
# same face across the app, the report and the exports. The whole scale is
# derived from a single base size, so a figure never sets its own title or
# axis size by hand.
# =============================================================================
OLIGO_FONT <- "Liberation Sans"
OLIGO_BASE_SIZE <- 11

#' Shared ggplot theme (uniform font family and type scale)
#'
#' Every figure uses this so type is consistent. Title, subtitle, legend and
#' strip sizes are derived from `base_size`, keeping one proportion everywhere;
#' change it in one place to rescale a figure without breaking the proportions.
#'
#' @param base_size Root font size in points.
#' @param variant Panel style: "minimal" (default) or "bw".
#' @return A ggplot2 theme object.
#' @export
theme_oligomet <- function(base_size = OLIGO_BASE_SIZE, variant = c("minimal", "bw")) {
  variant <- match.arg(variant)
  base <- switch(variant,
    minimal = ggplot2::theme_minimal(base_size = base_size, base_family = OLIGO_FONT),
    bw      = ggplot2::theme_bw(base_size = base_size, base_family = OLIGO_FONT))
  base + ggplot2::theme(
    plot.title    = ggplot2::element_text(face = "bold", size = base_size + 1),
    plot.subtitle = ggplot2::element_text(size = base_size - 2, colour = "grey40"),
    legend.title  = ggplot2::element_text(size = base_size - 1),
    legend.text   = ggplot2::element_text(size = base_size - 1),
    strip.text    = ggplot2::element_text(size = base_size - 1))
}
