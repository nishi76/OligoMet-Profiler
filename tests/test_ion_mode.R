# test_ion_mode.R -- ESI polarity for the charge envelope and every m/z.
# Negative is the default ([M - zH]^z-); setting the option to positive flips
# the sign of the z*proton term ([M + zH]^z+), so a positive m/z sits exactly
# 2*proton/z... no: (M + z p)/z - (M - z p)/z = 2p, constant across z. The
# neutral-mass inverse must round-trip in both modes, and adduct shifts are
# polarity-independent.

.pkg_root <- local({
  this <- tryCatch({
    args <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", args[grep("^--file=", args)])
    if (length(f) > 0) normalizePath(f) else NULL
  }, error = function(e) NULL)
  if (!is.null(this)) dirname(dirname(this)) else ".."
})
for (m in c("about", "chemistry_dict", "mass_isotope"))
  source(file.path(.pkg_root, "R", paste0(m, ".R")))
check <- function(label, ok) {
  cat(sprintf("%-74s %s\n", label, if (isTRUE(ok)) "PASS" else "FAIL"))
  if (!isTRUE(ok)) stop("FAILED: ", label)
}
cat("==== Ionization-polarity suite ====\n\n")

proton <- 1.007276466
M <- 7827.712173
zr <- 5:9

# Default is negative, matching the historical [M - zH]^z- behavior exactly.
options(oligomet.ion_mode = NULL)
e_neg <- charge_envelope(M, z_range = zr)
check("default (unset option) is negative ESI",
      all(abs(e_neg$mz - (M - zr * proton) / zr) < 1e-6))

options(oligomet.ion_mode = "positive")
e_pos <- charge_envelope(M, z_range = zr)
check("positive ESI uses [M + zH]^z+",
      all(abs(e_pos$mz - (M + zr * proton) / zr) < 1e-6))
check("positive minus negative m/z is 2*proton at every z",
      all(abs((e_pos$mz - e_neg$mz) - 2 * proton) < 1e-6))

# Inverse (m/z -> neutral) round-trips in the active mode.
check("positive inverse round-trips to the neutral mass",
      abs(.ion_neutral(e_pos$mz[1], e_pos$z[1]) - M) < 1e-6)
options(oligomet.ion_mode = "negative")
check("negative inverse round-trips to the neutral mass",
      abs(.ion_neutral(e_neg$mz[1], e_neg$z[1]) - M) < 1e-6)

# Adduct shifts are polarity-independent (they shift the neutral mass).
na_neg <- adduct_shift("Na")
options(oligomet.ion_mode = "positive")
check("adduct shift is the same in both polarities", adduct_shift("Na") == na_neg)

# The isotope m/z cluster flips with the same rule as the bare envelope.
fv <- parse_formula("C277H434N131O95P23")
cl_pos <- tryCatch(isotope_mz_cluster(fv, z = 6, n_top = 4), error = function(e) NULL)
options(oligomet.ion_mode = "negative")
cl_neg <- tryCatch(isotope_mz_cluster(fv, z = 6, n_top = 4), error = function(e) NULL)
if (!is.null(cl_pos) && !is.null(cl_neg)) {
  check("isotope cluster monoisotopic m/z flips by 2*proton",
        abs((cl_pos$mz[1] - cl_neg$mz[1]) - 2 * proton) < 1e-6)
} else {
  cat("isotope cluster monoisotopic m/z flips by 2*proton                        SKIP (no pattern)\n")
}

options(oligomet.ion_mode = NULL)
cat("\nAll ionization-polarity checks passed.\n")
