# test_chemistry_additions.R -- newly added backbone and base modifications
# are defined with masses in the correct relationship to their parent chemistry.

.pkg_root <- local({
  this <- tryCatch({
    args <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", args[grep("^--file=", args)])
    if (length(f) > 0) normalizePath(f) else NULL
  }, error = function(e) NULL)
  if (!is.null(this)) dirname(dirname(this)) else ".."
})
for (m in c("about", "chemistry_dict")) source(file.path(.pkg_root, "R", paste0(m, ".R")))
check <- function(label, ok) {
  cat(sprintf("%-72s %s\n", label, if (isTRUE(ok)) "PASS" else "FAIL"))
  if (!isTRUE(ok)) stop("FAILED: ", label)
}
cat("==== Chemistry additions suite ====\n\n")

lk <- function(code) formula_mass(LINKAGE_FORMULAS[[code]]$formula, mono = TRUE)
bs <- function(code) formula_mass(BASE_FORMULAS[[code]]$formula, mono = TRUE)
S_O <- 31.97207069 - 15.9949146221   # 15.9772 (one O -> S)
CH2 <- 12.0 + 2 * 1.0078250319       # 14.0157
O   <- 15.9949146221

check("phosphorodithioate (s2) is +15.9772 Da vs phosphorothioate (s)",
      abs((lk("s2") - lk("s")) - S_O) < 1e-3)
check("phosphorodithioate (s2) is +31.9543 Da vs phosphodiester (o)",
      abs((lk("s2") - lk("o")) - 2 * S_O) < 1e-3)
check("N6-methyladenine (m6A) is adenine + CH2", abs((bs("m6A") - bs("A")) - CH2) < 1e-3)
check("2-thiouridine (s2U) is uracil with one O -> S", abs((bs("s2U") - bs("U")) - S_O) < 1e-3)
check("8-oxoguanine (oxoG) is guanine + O", abs((bs("oxoG") - bs("G")) - O) < 1e-3)
check("N1-methylpseudouridine (m1psi) is isobaric with thymine",
      abs(bs("m1psi") - bs("T")) < 1e-6)

# All new entries resolve through the assembled dictionary too.
d <- build_dictionary()
check("new codes are present in the built dictionary",
      all(c("s2", "m6A", "s2U", "oxoG", "m1psi", "OEt", "OPr", "AE") %in% names(d)))

cat("\nAll chemistry-addition checks passed.\n")
