# test_pmo_metabolism.R -- PMO metabolism mode: a morpholino oligo is not a
# nuclease substrate, so its metabolite set must drop the exo/endonuclease
# semantics and PS->PO/cyclic-phosphate routes, and add the phosphorodiamidate
# -> phosphoramidate charge-conversion mass variant.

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
cat("==== PMO metabolism suite ====\n\n")

# A 10-mer PMO (uniform morpholino sugar, phosphorodiamidate linkage).
pmo <- parse_input("AMo-pdCMo-pdGMo-pdTMo-pdAMo-pdCMo-pdGMo-pdTMo-pdAMo-pdCMo")
dna <- parse_input("Ad-sCd-sGd-sTd-sAd-sCd")  # a PS DNA oligo, for contrast

check("is_pmo() detects a uniform morpholino backbone", is_pmo(pmo))
check("is_pmo() is FALSE for a DNA/PS oligo", !is_pmo(dna))

# A PMO is nuclease-resistant: the exonuclease ladder must be forced off even
# when the caller asks for truncations. Its only chain-shortened species are
# the acid/lysosomal hydrolysis (endonuclease) internal fragments.
mp <- generate_metabolites(pmo, list(oligo_name = "PMO", max_3p = 3, max_5p = 3,
                                     endo = TRUE, endo_sites = "all", min_frag_len = 3))
md <- generate_metabolites(dna, list(oligo_name = "DNA", max_3p = 3, max_5p = 3, endo = FALSE))

mech  <- vapply(mp, function(m) m$mechanism %||% "", "")
kinds <- vapply(mp, function(m) m$kind, "")
check("PMO forces the exonuclease ladder off even when truncations are requested",
      !any(kinds %in% c("exo_3p", "exo_5p")))
check("PMO still generates acid/lysosomal (endonuclease) internal fragments",
      any(grepl("^endo", kinds)))
check("PMO parent carries mechanism = 'parent'", mech[kinds == "parent"] == "parent")
check("PMO chain fragments carry mechanism = 'acid_hydrolysis'",
      all(mech[grepl("^endo", kinds)] == "acid_hydrolysis"))
check("PMO fragment descriptions are reworded off 'exo/endonuclease'",
      !any(grepl("exonuclease|endonuclease", vapply(mp, function(m) m$modification %||% "", ""))))

# The escape hatch restores the exo series for method development.
mp_exo <- generate_metabolites(pmo, list(oligo_name = "PMO", max_3p = 3, max_5p = 3,
                                         endo = FALSE, pmo_allow_exo = TRUE))
check("PMO escape hatch (pmo_allow_exo) restores the exonuclease ladder",
      any(vapply(mp_exo, function(m) m$kind, "") %in% c("exo_3p", "exo_5p")))

# A DNA oligo is unaffected: it keeps its nuclease exo ladder and mechanism.
check("a DNA oligo keeps its exonuclease ladder",
      any(vapply(md, function(m) m$kind, "") %in% c("exo_3p", "exo_5p")))
check("a DNA oligo keeps mechanism = 'nuclease'",
      all(vapply(md, function(m) m$mechanism %||% "", "")[
        vapply(md, function(m) m$kind, "") %in% c("exo_3p","exo_5p")] == "nuclease"))

# Weights: a PMO has NO 3'>5' nuclease preference -- same-depth 3' and 5'
# acid-hydrolysis fragments get equal weight.
w_of <- function(mets, kind, k) {
  for (m in mets) if (identical(m$kind, kind) && !is.na(m$site) && m$site == k) return(m$rel_weight)
  NA_real_
}
check("PMO: 5' and 3' acid-hydrolysis fragments at the same site get EQUAL weight",
      isTRUE(all.equal(w_of(mp, "endo_5frag", 5), w_of(mp, "endo_3frag", 5))))
check("PMO: parent weight is 1 and dominates the fragments",
      {
        pw <- vapply(mp, function(m) if (identical(m$kind,"parent")) m$rel_weight else NA_real_, 0)
        fw <- vapply(mp, function(m) if (grepl("^endo", m$kind)) m$rel_weight else NA_real_, 0)
        max(pw, na.rm = TRUE) == 1 && max(fw, na.rm = TRUE) < 0.2
      })
check("DNA: 3' exo is weighted above 5' exo of the same depth (nuclease prior intact)",
      w_of(md, "exo_3p", 2) > w_of(md, "exo_5p", 2))

# No sulfur in a PMO -> no PS->PO oxidation series possible.
check("PMO metabolites carry zero phosphorothioate bonds (PS->PO auto-off)",
      all(vapply(mp, function(m) m$n_ps %||% 0, 0) == 0))

# The phosphorus-bearing endo fragment caps as a phosphoramidate, NOT a
# phosphate: the dimethylamino group is retained, so the capped fragment is
# +107.0137 Da (C2H7NO2P - H) above its free-OH partner, which is +27.0474 Da
# heavier than a wrong +79.9663 phosphate cap.
endo_mass <- function(mets, kind, site) {
  for (m in mets) if (identical(m$kind, kind) && !is.na(m$site) && m$site == site)
    return(metabolite_mass_info(m, STANDARD_DICT)$mono_mass)
  NA_real_
}
d_cap <- endo_mass(mp, "endo_3frag_p", 5) - endo_mass(mp, "endo_3frag", 5)
check("PMO endo fragment cap is a phosphoramidate (+107.0137 Da, not +79.9663 phosphate)",
      abs(d_cap - 107.0137) < 1e-3)
check("no PMO fragment carries a plain phosphate/thiophosphate cap",
      !any(grepl("phosphate", vapply(mp, function(m) m$modification %||% "", ""))))
check("PMO phosphoramidate cap is labelled as such",
      any(grepl("phosphoramidate", vapply(mp, function(m) m$modification %||% "", ""))))

# Phosphorodiamidate -> phosphoramidate charge-conversion mass variant.
parent <- mp[[which(kinds == "parent")]]
info <- metabolite_mass_info(parent, STANDARD_DICT)
v_pd <- metabolite_mod_variants(parent, info, STANDARD_DICT, mods = "pd_hydrolysis")
pdv <- Filter(function(v) v$mod == "pd_hydrolysis", v_pd)
check("pd_hydrolysis variant is produced for a PMO", length(pdv) == 1)
check("pd_hydrolysis mass shift is -27.0473 Da (NMe2 -> OH)",
      abs((pdv[[1]]$mono_mass - info$mono_mass) - (-27.0473)) < 1e-3)
check("pd_hydrolysis is MS1-unlocalized (mod_site NA)", is.na(pdv[[1]]$mod_site))

# A DNA oligo has no 'pd' linkage, so pd_hydrolysis must NOT fire for it.
pm <- md[[which(vapply(md, function(m) m$kind, "") == "parent")]]
info_d <- metabolite_mass_info(pm, STANDARD_DICT)
v_d <- metabolite_mod_variants(pm, info_d, STANDARD_DICT, mods = c("pd_hydrolysis", "depurination"))
check("pd_hydrolysis does NOT fire on a non-PMO oligo",
      !any(vapply(v_d, function(v) v$mod, "") == "pd_hydrolysis"))
check("depurination still fires on the DNA oligo (purine present)",
      any(vapply(v_d, function(v) v$mod, "") == "depurination"))

# Terminal-group loss: a capped PMO (5' triazine tail + 3' acetyl) must yield
# the de-capped species -- loss of the 5' group (-455.2522), the 3' group
# (-42.0106), and both (-497.2628) -- each a full-length conj_catab metabolite.
pmo_cap <- parse_input("AMo-pdCMo-pdGMo-pdTMo-pdAMo-pdCMo-pdGMo-pdTMo-pdAMo-pdCMo")
pmo_cap$conj5 <- "5'-triazine-C6amine"; pmo_cap$conj3 <- "3'-acetyl"
mc <- generate_metabolites(pmo_cap, list(oligo_name = "PMO", endo = FALSE))
par_cap <- mc[[which(vapply(mc, function(m) m$kind, "") == "parent")]]
p_mono <- metabolite_mass_info(par_cap, STANDARD_DICT)$mono_mass
loss_mono <- function(mets, conj5, conj3) {
  for (m in mets) if (identical(m$kind, "conj_catab") &&
      identical(m$conj5, conj5) && identical(m$conj3, conj3))
    return(metabolite_mass_info(m, STANDARD_DICT)$mono_mass)
  NA_real_
}
check("capped PMO generates three terminal-loss species (conj_catab)",
      sum(vapply(mc, function(m) identical(m$kind, "conj_catab"), logical(1))) == 3)
check("loss of the 5' triazine tail is -455.2522 Da",
      abs((p_mono - loss_mono(mc, "none", "3'-acetyl")) - 455.2522) < 1e-2)
check("loss of the 3' acetyl is -42.0106 Da",
      abs((p_mono - loss_mono(mc, "5'-triazine-C6amine", "none")) - 42.0106) < 1e-2)
check("loss of both terminal groups is -497.2628 Da",
      abs((p_mono - loss_mono(mc, "none", "none")) - 497.2628) < 1e-2)
check("an uncapped PMO generates no terminal-loss species",
      !any(vapply(mp, function(m) identical(m$kind, "conj_catab"), logical(1))))

cat("\nAll PMO-metabolism checks passed.\n")
