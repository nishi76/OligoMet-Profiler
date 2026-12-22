# test_nma_hydrolysis.R -- 2'-O-NMA amide hydrolysis mass variant.
# The 2'-O-NMA side chain's N-methyl amide hydrolyses to the carboxylic acid
# (-NHCH3 +OH, net -C -3H -N +O = -13.0316 Da), releasing methylamine. It fires
# only when a 2'-O-NMA sugar is present and is distinct from the PS->PO
# desulfurization series (-15.977 Da). Anchored to a representative 2'-O-NMA gapmer whose parent assembles
# to the expected formula and mass exactly.

.pkg_root <- local({
  this <- tryCatch({
    args <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", args[grep("^--file=", args)])
    if (length(f) > 0) normalizePath(f) else NULL
  }, error = function(e) NULL)
  if (!is.null(this)) dirname(dirname(this)) else ".."
})
for (m in c("about", "progress_utils", "chemistry_dict", "oligo_io",
            "metabolites", "mass_isotope", "fragments")) {
  source(file.path(.pkg_root, "R", paste0(m, ".R")))
}
check <- function(label, ok) {
  cat(sprintf("%-74s %s\n", label, if (isTRUE(ok)) "PASS" else "FAIL"))
  if (!isTRUE(ok)) stop("FAILED: ", label)
}
cat("==== NMA amide-hydrolysis suite ====\n\n")

# A 2'-O-NMA gapmer: MOE 5' cap, one mesyl phosphoramidate (msp) linkage, a
# 2'-O-NMA body on a phosphorothioate backbone (5-methylcytosine = base code S).
nma_seq <- paste0("Ge-mspANMA-sGNMA-sSNMA-sANMA-sANMA-sGNMA-sANMA-sTNMA-sTNMA-",
                 "sANMA-sTNMA-sSNMA-sSNMA-sTNMA")
sp <- parse_input(nma_seq)
met <- list(bases = sp$bases, sugars = sp$sugars, linkages = sp$linkages,
            conj5 = "none", conj3 = "none")
info <- metabolite_mass_info(met, STANDARD_DICT)

check("the building blocks reproduce the expected parent formula",
      identical(info$formula_str, "C196H270N72O105P14S14"))
check("parent monoisotopic mass is 6193.0418",
      abs(info$mono_mass - 6193.0418) < 0.01)

v <- metabolite_mod_variants(met, info, STANDARD_DICT, mods = "nma_hydrolysis")
nma <- Filter(function(x) identical(x$mod, "nma_hydrolysis"), v)
check("nma_hydrolysis variant is produced when an NMA sugar is present",
      length(nma) == 1)
check("nma_hydrolysis mass shift is -13.0316 Da (amide -> acid)",
      abs((nma[[1]]$mono_mass - info$mono_mass) - (-13.0316)) < 1e-3)
check("nma_hydrolysis is MS1-unlocalised (mod_site NA)", is.na(nma[[1]]$mod_site))
check("the NMA hydrolyte lands at 6180.0102 (amide hydrolysed)",
      abs(nma[[1]]$mono_mass - 6180.0102) < 0.01)

# It must be distinct from the desulfurization (-15.977), which is a backbone
# PS->PO event, not an NMA side-chain event.
check("nma_hydrolysis (-13.03) differs from PS->PO desulfurization (-15.98)",
      abs(-13.0316 - (-.PS_TO_PO_SHIFT)) > 2)

# A non-NMA oligo must not produce an NMA hydrolyte.
dna <- parse_input("Ad-sCd-sGd-sTd-sAd-sCd")
met_d <- list(bases = dna$bases, sugars = dna$sugars, linkages = dna$linkages,
              conj5 = "none", conj3 = "none")
info_d <- metabolite_mass_info(met_d, STANDARD_DICT)
v_d <- metabolite_mod_variants(met_d, info_d, STANDARD_DICT,
                               mods = c("nma_hydrolysis", "depurination"))
check("nma_hydrolysis does NOT fire on a non-NMA oligo",
      !any(vapply(v_d, function(x) x$mod, "") == "nma_hydrolysis"))

cat("\nAll NMA amide-hydrolysis checks passed.\n")
