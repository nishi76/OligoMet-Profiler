# test_palettes.R -- the user-choosable figure colour palette. Okabe-Ito is the
# default (so every existing figure is unchanged); setting the option swaps the
# categorical colours every plot draws from, and parent stays black for the
# metabolite-kind mapping.

.pkg_root <- local({
  this <- tryCatch({
    args <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", args[grep("^--file=", args)])
    if (length(f) > 0) normalizePath(f) else NULL
  }, error = function(e) NULL)
  if (!is.null(this)) dirname(dirname(this)) else ".."
})
source(file.path(.pkg_root, "R", "palettes.R"))
check <- function(label, ok) {
  cat(sprintf("%-72s %s\n", label, if (isTRUE(ok)) "PASS" else "FAIL"))
  if (!isTRUE(ok)) stop("FAILED: ", label)
}
is_hex <- function(x) all(grepl("^#[0-9A-Fa-f]{6}", x))
cat("==== Figure-palette suite ====\n\n")

check("Okabe-Ito is the default palette name", oligomet_palettes()[1] == "okabe_ito")
check("viridis is an available palette", "viridis" %in% oligomet_palettes())

# Default (unset option) is Okabe-Ito, so cat_palette matches okabe_ito exactly.
options(oligomet.palette = NULL)
check("default cat_palette equals Okabe-Ito", identical(cat_palette(5), okabe_ito(5)))
check("default kind parent is black", kind_colors("parent")[["parent"]] == "#000000")
check("default kind exo_3p is the canonical Okabe-Ito blue",
      kind_colors("exo_3p")[["exo_3p"]] == "#0072B2")

# A different palette changes the categorical colours a plot would draw.
options(oligomet.palette = "viridis")
vp <- cat_palette(5)
check("viridis returns 5 valid hex colours", length(vp) == 5 && is_hex(vp))
check("viridis differs from Okabe-Ito", !identical(vp, okabe_ito(5)))
check("kind parent stays black under a non-default palette",
      kind_colors(c("parent", "exo_3p", "exo_5p"))[["parent"]] == "#000000")
check("non-parent kinds take the active palette's colours",
      kind_colors(c("parent", "exo_3p"))[["exo_3p"]] != "#0072B2")

# An unknown palette name falls back to Okabe-Ito rather than erroring.
options(oligomet.palette = "not_a_palette")
check("unknown palette falls back to Okabe-Ito", identical(cat_palette(4), okabe_ito(4)))

options(oligomet.palette = NULL)
cat("\nAll figure-palette checks passed.\n")
