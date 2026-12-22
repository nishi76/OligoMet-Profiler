# =============================================================================
# chemistry_dict.R
# Oligonucleotide metabolite identification -- chemistry dictionary & formula engine
#
# Grounded in:
#   - SynONIM (Lippens et al., JASMS 2024): synthetic oligo modifications/impurities
#   - Eluforsen metabolite profiling (Kim et al., Mol Ther Nucleic Acids 2019)
#   - OligoDistiller (Liu et al., Anal Chem 2025): McLuckey fragments, isotope fit
#   - FMVS automatic metabolite ID (Ye et al., J Chromatogr B 2025)
#
# Notation conventions supported (see oligo_io.R):
#   * Triplet:        [linkage][base][sugar] per token, dash-separated
#                     e.g. "Te-sSe-sAe-sSe-...-sGe"  (5' token has no linkage prefix)
#                     Also accepts BioPharma Finder-style triplet notation,
#                     e.g. "Ad-pTd-pCd-pAd" ('p' = phosphodiester, 's' =
#                     phosphorothioate -- see LINKAGE_FORMULAS below).
#   * OligoDistiller: OH-<base><sugar>[*]-...-<base><sugar>-OH  (* = PS bond)
#                     e.g. "OH-Am*-Af*-Cm-...-Cm-OH"  (m=2'OMe, f=2'F, d=deoxy)
#   * Structured:     parallel vectors bases/sugars/linkages + conjugate spec
# =============================================================================

## ---- Atomic masses ----------------------------------------------------------
# Monoisotopic (IUPAC) and average atomic weights.
# Elements vector fixes the canonical order used by all formula vectors.
.ELEMENTS <- c("C","H","N","O","P","S","F","Na","K","I","Cl","Br")

.atomic_mass_mono <- c(
  C = 12.000000000, H = 1.007825032, N = 14.003074005, O = 15.994914619,
  P = 30.973761998, S = 31.972071174, F = 18.998403163, Na = 22.989769281,
  K = 38.963706687, I = 126.904473, Cl = 34.968852682, Br = 78.9183376)

.atomic_mass_avg <- c(
  C = 12.011, H = 1.008, N = 14.007, O = 15.999, P = 30.974, S = 32.06,
  F = 18.998, Na = 22.990, K = 39.098, I = 126.904, Cl = 35.45, Br = 79.904)

# Proton / electron masses for charge-state math
.PROTON_MONO <- 1.007276466
.ELECTRON_MONO <- 0.00054858

## ---- Shorthand operator ----------------------------------------------------
# Defined early so every downstream function can rely on it.
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

# Which sample_meta rows are real study samples (not calibration standards,
# quality control, or reagent/matrix blanks) -- the controlled `sample_type`
# vocabulary is {"unknown", "standard", "quality_control", "reagent_blank",
# "matrix_blank"} (see the Shiny batch metadata table), and a blank/NA
# sample_type (a caller that never set it) counts as "unknown" too. Shared
# here so every place that needs to exclude assay-performance samples from a
# biological result -- quantify_relative()'s baseline (R/statistics.R),
# degradation_summary() (R/degradation.R), and the Shiny app's own trend/
# group plots -- applies the exact same rule instead of drifting apart.
.is_study_sample <- function(sample_type) {
  is.na(sample_type) | !nzchar(sample_type) | sample_type == "unknown"
}

# Recognize a reagent/matrix blank from the sample NAME alone, e.g.
# "RB_01.mzML" or "Sample-MB-2" -- RB/MB matched only as a delimited
# token (bounded by "_", ".", "-", whitespace, or string start/end), not
# a bare substring, so "CARBON" or "MBio_01" do not false-positive.
# Case-insensitive. Returns "reagent_blank"/"matrix_blank"/NA per element.
.detect_blank_type_from_name <- function(sample_name) {
  tok <- "(^|[_.\\-\\s])(RB|MB)([_.\\-\\s]|$)"
  hit <- regmatches(sample_name, regexpr(tok, sample_name, ignore.case = TRUE, perl = TRUE))
  found <- grepl(tok, sample_name, ignore.case = TRUE, perl = TRUE)
  ifelse(found, ifelse(grepl("MB", hit, ignore.case = TRUE), "matrix_blank", "reagent_blank"),
         NA_character_)
}

# TRUE if a sample is a reagent/matrix blank, whether tagged via
# sample_type or only recognizable from its name -- the single
# authoritative predicate for both auto-fill and blank-value computation.
.is_blank_sample <- function(sample_type, sample_name) {
  (!is.na(sample_type) & sample_type %in% c("reagent_blank", "matrix_blank")) |
    !is.na(.detect_blank_type_from_name(sample_name))
}

## ---- Formula helpers --------------------------------------------------------
# A formula is a named numeric vector over .ELEMENTS (missing elements = 0).
.empty_formula <- function() setNames(rep(0, length(.ELEMENTS)), .ELEMENTS)

# Coerce a compact named vector (e.g. c(C=5,H=5,N=5)) to full element order.
.as_formula <- function(x) {
  f <- .empty_formula()
  if (is.null(x) || length(x) == 0) return(f)
  x <- x[names(x) %in% .ELEMENTS]
  f[names(x)] <- as.numeric(x)
  f
}

#' Parse a molecular formula string into a full element vector
#'
#' Reads a string like `"C5H5N5O"` (element symbol + optional count,
#' repeated) into a named numeric vector over the full element set this
#' package tracks (`C H N O P S F Na K I Cl Br`, missing elements = 0).
#' Silently skips anything it doesn't recognize -- by design, so stray
#' characters in older data don't hard-fail it; use
#' [is_valid_formula_string()] first when you need to reject a malformed
#' string outright (e.g. before accepting a custom chemistry override).
#'
#' @param s A formula string, e.g. `"C7H12O4"`.
#' @return A named numeric vector over every tracked element (0 for
#'   elements not present in `s`).
#' @seealso [is_valid_formula_string()], [format_formula()],
#'   [formula_mass()]
#' @export
parse_formula <- function(s) {
  f <- .empty_formula()
  if (is.null(s) || !nzchar(s)) return(f)
  m <- gregexpr("([A-Z][a-z]?)([0-9]*)", s)[[1]]
  if (m[1] < 0) return(f)
  for (i in seq_along(m)) {
    start <- m[i]; end <- start + attr(m, "match.length")[i] - 1
    tok <- substr(s, start, end)
    el <- sub("[0-9]+$", "", tok)
    cnt <- suppressWarnings(as.numeric(sub("^[A-Za-z]+", "", tok)))
    if (is.na(cnt)) cnt <- 1
    if (el %in% .ELEMENTS) f[el] <- f[el] + cnt
  }
  f
}

# Strict formula-string validator, for use before accepting a custom
# chemistry override (see the Custom Chemistry table in app.R). Unlike
# parse_formula() -- which silently skips anything it doesn't recognize, by
# design, so stray characters in older data don't hard-fail it -- this
# rejects any string that is not consumed *entirely* by valid
# element(count) tokens drawn from .ELEMENTS. A typo or wrong case
# ("c7h12o4", "Q5", "C7 H12", "not a formula") is caught here, before it
# reaches build_dictionary() and silently propagates a wrong mass into
# every downstream metabolite mass.
#' Strictly validate a formula string
#'
#' Unlike [parse_formula()] (which silently skips anything it doesn't
#' recognize), this rejects any string not consumed ENTIRELY by valid
#' element(count) tokens drawn from the tracked element set -- a typo or
#' wrong case (`"c7h12o4"`, `"Q5"`, `"C7 H12"`, `"not a formula"`) is
#' caught here. Intended for use before accepting a custom chemistry
#' override (see the Custom Chemistry table in the Shiny app), so a bad
#' formula string doesn't silently reach [build_dictionary()] and
#' propagate a wrong mass into every downstream metabolite.
#'
#' @param s A formula string to validate.
#' @return `TRUE` if `s` is entirely valid element(count) tokens from the
#'   tracked element set, `FALSE` otherwise.
#' @seealso [parse_formula()], [build_dictionary()]
#' @export
is_valid_formula_string <- function(s) {
  s <- trimws(as.character(s)[1])
  if (is.na(s) || !nzchar(s)) return(FALSE)
  if (grepl("[^A-Za-z0-9]", s)) return(FALSE)
  m <- gregexpr("[A-Z][a-z]?[0-9]*", s)[[1]]
  if (m[1] < 0) return(FALSE)
  if (sum(attr(m, "match.length")) != nchar(s)) return(FALSE)
  toks <- regmatches(s, gregexpr("[A-Z][a-z]?[0-9]*", s))[[1]]
  els <- sub("[0-9]*$", "", toks)
  length(els) > 0 && all(els %in% .ELEMENTS)
}

#' Render a formula vector as a string
#'
#' @param f A formula vector (compact or full -- coerced via internal
#'   `.as_formula()`).
#' @return A string with only the non-zero elements, in canonical
#'   element order, e.g. `"C230H318N69O121P19S19"`.
#' @seealso [parse_formula()]
#' @export
format_formula <- function(f) {
  f <- .as_formula(f)
  parts <- vapply(seq_along(f), function(i) {
    if (f[i] == 0) return("")
    nm <- names(f)[i]
    if (f[i] == 1) nm else paste0(nm, as.integer(f[i]))
  }, "")
  paste0(parts[parts != ""], collapse = "")
}

#' Add two molecular formulas
#'
#' @param a,b Formula vectors (compact or full).
#' @return `a + b` as a full element vector.
#' @export
add_formulas <- function(a, b) .as_formula(a) + .as_formula(b)

#' Scale a molecular formula by an integer
#'
#' @param a A formula vector (compact or full).
#' @param k Scale factor, e.g. the number of repeats of a residue.
#' @return `a * k` as a full element vector.
#' @export
scale_formula <- function(a, k) .as_formula(a) * k

#' Compute a formula's monoisotopic or average mass
#'
#' @param f A formula vector (compact or full).
#' @param mono `TRUE` (default) for monoisotopic mass, `FALSE` for
#'   average (molecular weight).
#' @return A single numeric mass, in Da.
#' @seealso [parse_formula()], [format_formula()]
#' @export
formula_mass <- function(f, mono = TRUE) {
  f <- .as_formula(f)
  m <- if (mono) .atomic_mass_mono else .atomic_mass_avg
  sum(f * m[names(f)])
}

# Water formula (for condensation accounting).
.H2O <- c(H = 2, O = 1)

## ---- Chemistry dictionary --------------------------------------------------
# Each entry: list(formula = <compact>, name = <human readable>, verify = <flag>)
# verify = TRUE marks formulas that are best-estimate and should be confirmed
# against a known mass before relying on them.

# Nucleobases (free base). 'S' is the single-letter code for
# 5-methylcytosine (m5C), which appears at every cytosine position in most
# 2'-MOE antisense drugs; 'T' doubles as 5-methyluracil, since the two are
# the same nucleobase.
BASE_FORMULAS <- list(
  A   = list(formula = c(C=5,H=5,N=5),            name = "adenine"),
  G   = list(formula = c(C=5,H=5,N=5,O=1),        name = "guanine"),
  C   = list(formula = c(C=4,H=5,N=3,O=1),        name = "cytosine"),
  T   = list(formula = c(C=5,H=6,N=2,O=2),        name = "thymine"),
  U   = list(formula = c(C=4,H=4,N=2,O=2),        name = "uracil"),
  S   = list(formula = c(C=5,H=7,N=3,O=1),        name = "5-methylcytosine (m5C)"),
  m5C = list(formula = c(C=5,H=7,N=3,O=1),        name = "5-methylcytosine"),
  hm5C= list(formula = c(C=5,H=7,N=3,O=2),        name = "5-hydroxymethylcytosine"),
  m5U = list(formula = c(C=5,H=6,N=2,O=2),        name = "5-methyluracil (thymine base)"),
  psi = list(formula = c(C=4,H=4,N=2,O=2),        name = "pseudouracil (pseudoU base)"),
  D   = list(formula = c(C=5,H=6,N=6),            name = "2,6-diaminopurine"),
  I   = list(formula = c(C=5,H=4,N=4,O=1),        name = "hypoxanthine (inosine base)"),
  # Further common modified/epitranscriptomic bases. Masses are exact relative
  # to the parent base: +CH2 for a methyl (m6A, m1psi), one O->S for a thio
  # (s2U), +O for an oxidative lesion (8-oxoG).
  m6A = list(formula = c(C=6,H=7,N=5),            name = "N6-methyladenine (m6A)"),
  m1psi = list(formula = c(C=5,H=6,N=2,O=2),      name = "N1-methylpseudouridine (m1psi; isobaric with thymine)"),
  s2U = list(formula = c(C=4,H=4,N=2,O=1,S=1),    name = "2-thiouridine (s2U)"),
  oxoG = list(formula = c(C=5,H=5,N=5,O=2),       name = "8-oxoguanine (oxidative lesion)")
)

# Sugars (free sugar moiety). 'e' and 'MOE' are the same 2'-MOE sugar --
# 'e' is the single-letter form used in triplet notation, 'MOE' the
# spelled-out form; both resolve to C8H16O6.
# All sugar residues follow one rule: take the parent sugar as its free
# form (ribose C5H10O5, 2'-deoxyribose C5H10O4) and substitute. A 2'-O-R
# ether is ribose with the 2'-OH hydrogen replaced by R, i.e.
# C5H9O5 + R -- which is where MOE (R = C3H7O), NMA (R = C3H6NO),
# allyl (R = C3H5) and aminopropyl (R = C3H8N) all come from. A bridged
# sugar adds the bridge and loses 2 H for the two new bonds (LNA = ribose
# + CH2 - H2; ENA = ribose + C2H4 - H2).
#
# Each residue below is anchored on a nucleoside whose formula is known
# independently -- see test_modifications.R, which rebuilds the nucleoside
# as base + sugar - H2O and checks it.
SUGAR_FORMULAS <- list(
  d   = list(formula = c(C=5,H=10,O=4),           name = "2'-deoxyribose (DNA)"),
  r   = list(formula = c(C=5,H=10,O=5),           name = "ribose (RNA)"),
  m   = list(formula = c(C=6,H=12,O=5),           name = "2'-O-methylribose"),
  f   = list(formula = c(C=5,H=9,F=1,O=4),        name = "2'-fluororibose"),
  e   = list(formula = c(C=8,H=16,O=6),           name = "2'-O-methoxyethylribose (MOE)"),
  MOE = list(formula = c(C=8,H=16,O=6),           name = "2'-O-methoxyethylribose (MOE)"),
  # cEt = LNA + CH2, and is a constitutional isomer of ENA (C7H12O5) --
  # C7H12O4 (an earlier value here) is an oxygen short of both that and
  # the independently known T-cEt nucleoside mass (284.1008 Da).
  cEt = list(formula = c(C=7,H=12,O=5),           name = "constrained ethyl (cEt)"),
  LNA = list(formula = c(C=6,H=10,O=5),           name = "locked nucleic acid sugar", verify = TRUE),
  NH2 = list(formula = c(C=5,H=11,N=1,O=4),       name = "2'-amino-2'-deoxyribose"),

  # --- Second-generation and next-generation sugar modifications ---
  # 2'-O-NMA: 2'-O-[2-(methylamino)-2-oxoethyl], the amide-containing
  # MOE successor (Prakash et al., J Med Chem 2008). Substituent
  # -CH2-C(=O)-NH-CH3 = C3H6NO, so it is exactly N-H heavier than MOE
  # (+12.9953 Da per residue). MOE-like affinity, better metabolic
  # stability.
  NMA = list(formula = c(C=8,H=15,N=1,O=6),       name = "2'-O-NMA (2'-O-[2-(methylamino)-2-oxoethyl])"),

  # UNA: the C2'-C3' bond of ribose is absent, giving an acyclic
  # (2',3'-seco) residue -- ribose + H2, so +2.0157 Da vs RNA. A duplex
  # destabilizer, used positionally to blunt siRNA off-target effects.
  UNA = list(formula = c(C=5,H=12,O=5),           name = "unlocked nucleic acid (UNA, 2',3'-seco-ribose)"),

  # GNA: the sugar is replaced outright by a three-carbon glycerol unit.
  # Much lighter than ribose (-46.0055 Da).
  GNA = list(formula = c(C=3,H=8,O=3),            name = "glycol nucleic acid (GNA, glycerol backbone)"),

  # ENA: 2'-O,4'-C-ethylene bridge -- LNA's methylene bridge with one
  # more CH2 (+14.0157 Da vs LNA).
  ENA = list(formula = c(C=7,H=12,O=5),           name = "2'-O,4'-C-ethylene bridged (ENA)", verify = TRUE),

  # 2'-O-allyl and 2'-O-aminopropyl: earlier 2'-O-alkyl chemistries,
  # still common in probes and in aptamers.
  allyl = list(formula = c(C=8,H=14,O=5),         name = "2'-O-allylribose"),
  AP    = list(formula = c(C=8,H=17,N=1,O=5),     name = "2'-O-aminopropylribose", verify = TRUE),
  # 2'-O-alkyl homologues of 2'-O-methyl (C6H12O5): each added CH2 is +14.0157
  # Da. 2'-O-ethyl and 2'-O-propyl are the common larger 2'-O-alkyl members.
  OEt   = list(formula = c(C=7,H=14,O=5),         name = "2'-O-ethylribose"),
  OPr   = list(formula = c(C=8,H=16,O=5),         name = "2'-O-propylribose"),
  # 2'-O-(2-aminoethyl): the aminoethyl analogue of MOE, used in 2'-O-AE
  # gapmers and as a conjugation handle. -O-CH2CH2NH2 on ribose.
  AE    = list(formula = c(C=7,H=15,N=1,O=5),     name = "2'-O-(2-aminoethyl)ribose", verify = TRUE),

  # FANA: 2'-deoxy-2'-fluoro-ARABINOnucleic acid. Same atoms as 2'-F
  # ribo ('f'), opposite 2' stereochemistry -- so it is exactly isobaric
  # and MS cannot tell the two apart. Separate code so a sequence can be
  # recorded correctly even though the mass is identical.
  FANA = list(formula = c(C=5,H=9,F=1,O=4),       name = "2'-deoxy-2'-fluoroarabinose (FANA; isobaric with 'f')"),

  # N3'->P5' phosphoramidate backbones: the 3'-OH is a 3'-NH2, so the
  # change lives in the sugar and the linkage stays an ordinary 'o'/'s'.
  # Deoxyribose with 3'-OH -> 3'-NH2: -O +NH, i.e. -0.9840 Da.
  NP = list(formula = c(C=5,H=11,N=1,O=3),        name = "3'-amino-2',3'-dideoxyribose (N3'->P5' phosphoramidate)"),

  # Morpholino (PMO): the ribose/deoxyribose sugar is replaced outright by a
  # 6-membered morpholine ring (one ring O, one ring N), the base on the ring
  # carbon, a 5'-CH2OH, and the ring nitrogen as the 3'-equivalent linkage
  # point. There is no 2' position, so no 2'-modification can exist -- the
  # sugar is uniform across a true PMO. As a "free sugar" in the base + sugar
  # - H2O convention (anomeric OH at the base carbon) that is C5H11NO3, i.e.
  # 2'-deoxyribose with the 3'-OH region replaced by the ring NH (-O +NH).
  # Pair with the 'pd' phosphorodiamidate linkage. Validated against
  # a published 30-mer PMO (see LINKAGE_FORMULAS$pd). Terminal groups and any conjugation
  # handle are candidate-specific; add them via the conjugate/terminal
  # mechanism to match an exact measured mass.
  Mo = list(formula = c(C=5,H=11,N=1,O=3),        name = "morpholino (PMO subunit)", verify = TRUE)
)

# Internucleotide linkages (bridge residue added per internal bond).
# Oligo = sum(bases) + sum(sugars) + sum(linkages) - (2n-1)*H2O + conjugates.
# PO bridge = HPO3 ; PS bridge = HPSO2 (one non-bridging O -> S, +15.977 Da vs PO).
# 'p' added for BioPharma Finder triplet notation compatibility -- BPF's
# building-block editor uses "p" as the explicit phosphodiester linkage
# prefix (e.g. "Ad-pTd-pCd-pAd"), where this pipeline's own notation
# instead used "o". Same formula, both accepted going forward.
# Source: Thermo BioPharma Finder 5.2 Oligonucleotide Analysis User Guide,
# "Manually create a new oligonucleotide sequence" and "Modification
# notation" topics.
# Every linkage below is the PO bridge with its single non-bridging -OH
# swapped for something else: bridge = HPO3 - OH + X. That is where PS
# (X = SH), methylphosphonate (X = CH3), phosphonoacetate (X = CH2COOH)
# and mesyl phosphoramidate (X = NHSO2CH3) all come from.
LINKAGE_FORMULAS <- list(
  o  = list(formula = c(H=1,P=1,O=3),             name = "phosphodiester (PO)"),
  p  = list(formula = c(H=1,P=1,O=3),             name = "phosphodiester (PO) -- BioPharma Finder notation"),
  s  = list(formula = c(H=1,P=1,S=1,O=2),         name = "phosphorothioate (PS) -- also BioPharma Finder notation"),
  u  = list(formula = c(H=1,P=1,S=1,O=2),         name = "phosphorothioate (PS, stereochemistry variant)"),
  # Phosphorodithioate (PS2): both non-bridging oxygens replaced by sulfur, so
  # +2 S -2 O vs phosphodiester (+31.9543 Da vs PO, +15.9772 vs PS). Fully
  # achiral and strongly nuclease-resistant.
  s2 = list(formula = c(H=1,P=1,S=2,O=1),         name = "phosphorodithioate (PS2)"),
  mp = list(formula = c(C=1,H=3,P=1,O=2),         name = "methylphosphonate", verify = TRUE),

  # --- Next-generation backbone chemistries ---
  # Mesyl phosphoramidate ("mu", msPA): -O-P(=O)(NH-SO2-CH3)-O-, the
  # Stetsenko chemistry now used in RNase H ASOs for high nuclease
  # resistance without PS's protein binding. X = NHSO2CH3, so
  # +76.9936 Da vs PO and +61.0164 Da vs PS.
  msp = list(formula = c(C=1,H=4,N=1,O=4,P=1,S=1),
             name = "mesyl phosphoramidate (msPA)", verify = TRUE),

  # Phosphonoacetate (PACE): -O-P(=O)(CH2COOH)-O-. X = CH2COOH,
  # +42.0106 Da vs PO. thioPACE is PACE with the P=O replaced by P=S,
  # a further +15.9772 Da.
  pace  = list(formula = c(C=2,H=3,O=4,P=1),
               name = "phosphonoacetate (PACE)", verify = TRUE),
  tpace = list(formula = c(C=2,H=3,O=3,P=1,S=1),
               name = "thiophosphonoacetate (thioPACE)", verify = TRUE),

  # Phosphoryl guanidine (PGO): X is a guanidine residue in place of the
  # -OH, giving an electrically neutral backbone. Two variants are in
  # common use and they are NOT the same mass -- 'pgo' is the
  # 1,3-dimethylimidazolidin-2-imine (cyclic) group, 'tmg' the
  # tetramethylguanidine (acyclic) group, which is H2 heavier. Check
  # which one your synthesis used.
  pgo = list(formula = c(C=5,H=10,N=3,O=2,P=1),
             name = "phosphoryl guanidine (1,3-dimethylimidazolidin-2-imine variant)",
             verify = TRUE),
  tmg = list(formula = c(C=5,H=12,N=3,O=2,P=1),
             name = "phosphoryl guanidine (tetramethylguanidine, Tmg variant)",
             verify = TRUE),

  # Alkyl phosphonates. Same swap, X = the alkyl group: neutral linkages
  # used at siRNA positions 6-7 from the 5' end to blunt off-target
  # activity, and in ASOs to steer RNase H1 cleavage. 'mp' (methyl,
  # X = CH3) is above; these are the larger members of the same series.
  prp = list(formula = c(C=3,H=7,O=2,P=1),
             name = "propyl phosphonate", verify = TRUE),
  ibu = list(formula = c(C=4,H=9,O=2,P=1),
             name = "isobutyl phosphonate (iBu)", verify = TRUE),
  chx = list(formula = c(C=6,H=11,O=2,P=1),
             name = "cyclohexyl phosphonate (cHex)", verify = TRUE),
  mop = list(formula = c(C=4,H=9,O=3,P=1),
             name = "methoxypropyl phosphonate (MOP)", verify = TRUE),

  # Phosphorodiamidate (PMO backbone): -N(morpholino)-P(=O)(N(CH3)2)-O-CH2-.
  # The uncharged linkage of phosphorodiamidate morpholino oligomers. Unlike
  # every linkage above (a phosphate with one -OH swapped), this one connects
  # the morpholino ring nitrogen of one subunit to the 5' oxygen of the next,
  # carrying a dimethylamino group on phosphorus. As a bridge residue in the
  # same assembly convention (linkage - H2O per bond) that is C2H6NO2P. Used
  # only with the morpholino sugar 'Mo'. Validated: a morpholino 'Mo' sugar
  # (C5H11NO3) plus this linkage reconstructs a published 30-mer PMO's
  # molecular formula (C364H569N177O122P30) exactly, leaving an integer
  # terminal remainder.
  pd = list(formula = c(C=2,H=6,N=1,O=2,P=1),
            name = "phosphorodiamidate (PMO linkage)", verify = TRUE)
)

# Terminal conjugates / linkers / caps. These are added as residues; the
# attachment chemistry (replace 5'/3'-H vs -OH) is handled in assemble step via
# the conjugate's 'attach' field: "replace_H" (-H) or "replace_OH" (-H2O) or "add" (+0).
CONJUGATE_FORMULAS <- list(
  none          = list(formula = c(),                       name = "no conjugate",          attach = "add"),
  # A terminal monophosphate replaces the terminus's -OH hydrogen with the
  # -PO(OH)2 group (formula PO3H2, not PO3H): R-OH -> R-O-PO(OH)2 keeps
  # both of the phosphate's own hydroxyls, so the substituent carries 2 H,
  # not 1. Anchored against thymidine 5'-monophosphate (dTMP, 322.0566 Da
  # = thymidine 242.0903 + this cap, replace_H) -- an H short here was
  # silently under-massing every 5'-/3'-phosphorylated oligo by 1.0078 Da.
  `5'-phosphate`= list(formula = c(H=2,P=1,O=3),            name = "5'-phosphate cap",      attach = "replace_H"),
  `3'-phosphate`= list(formula = c(H=2,P=1,O=3),            name = "3'-phosphate cap",      attach = "replace_H"),
  `3'-cyclophos`= list(formula = c(H=1,P=1,O=3),            name = "3'-cyclic phosphate",   attach = "replace_OH"),
  # Phosphorodiamidate (PMO)-derived terminal phosphoramidate. Hydrolysis of
  # a phosphorodiamidate bond leaves the phosphorus on one product as
  # -P(=O)(OH)(N(CH3)2): the dimethylamino group is retained and one P-N bond
  # has gained an -OH from water. That is NOT a phosphate monoester, so a PMO
  # chain-cleavage fragment that keeps the phosphorus caps as this group, not
  # as 5'-/3'-phosphate. Net addition (replace_H) is +107.0137 Da, which is
  # +27.0474 Da above the -phosphate cap (the inverse of the pd->phosphate
  # charge-conversion shift in mass_isotope.R). Used only in PMO mode.
  `5'-phosphoramidate`= list(formula = c(C=2,H=7,N=1,O=2,P=1), name = "5'-phosphorodiamidate-derived phosphoramidate cap (PMO)", attach = "replace_H", verify = TRUE),
  `3'-phosphoramidate`= list(formula = c(C=2,H=7,N=1,O=2,P=1), name = "3'-phosphorodiamidate-derived phosphoramidate cap (PMO)", attach = "replace_H", verify = TRUE),

  # Triazine-tail PMO terminal groups (a common morpholino terminal-group
  # class). The 5' tail is a 1,3,5-triazine hub carrying (a) a piperazine that
  # joins the triazine to the first subunit's 5'-phosphorodiamidate (so this
  # group brings ONE extra P, the 5'-terminal P), (b) a 6-aminohexyloxy arm
  # whose primary amine is the conjugation handle (where an
  # antibody-oligonucleotide conjugation linker attaches in a conjugate), and
  # (c) an N-methyl glycinamide (sarcosinamide) arm. As a replace_H group on
  # the 5'-OH its net addition is +455.504 Da average. The 3' cap is an
  # N-acetyl on the terminal morpholino ring nitrogen (+42.0106 Da). Together
  # they add +497.54 Da, which reconstructs a representative PMO (22-mer
  # CAATGCCATCCTGGAGTTCCTG(Ac) with this 5' tail -> C275H434N130O93P22,
  # 7726.75 mono / 7730.74 avg) to 0.01 Da, and accounts for the ~497 Da
  # terminal-group gap seen on sequence-only masses.
  `5'-triazine-C6amine` = list(formula = c(C=18,H=35,N=9,O=3,P=1),
                               name = "5' triazine tail (piperazine-phosphorodiamidate, 6-aminohexyl handle, N-methylglycinamide)",
                               attach = "replace_H", verify = TRUE),
  `3'-acetyl` = list(formula = c(C=2,H=3,O=1),
                     name = "3' N-acetyl (terminal morpholino nitrogen)",
                     attach = "replace_H", verify = TRUE),
  GalNAc        = list(formula = c(C=8,H=15,N=1,O=6),        name = "N-acetylgalactosamine (mono)", attach = "replace_H"),
  GalNAc3       = list(formula = c(C=31,H=51,N=3,O=23),      name = "trivalent GalNAc cluster",     attach = "replace_H", verify = TRUE),
  cholesterol   = list(formula = c(C=27,H=46,O=1),           name = "cholesterol",                  attach = "replace_H"),
  C6            = list(formula = c(C=6,H=12,N=1),            name = "aminohexyl (C6) linker",       attach = "replace_H"),
  TEG           = list(formula = c(C=8,H=17,O=4),            name = "tetraethylene glycol (TEG)",   attach = "replace_H"),
  C12           = list(formula = c(C=12,H=24,N=1),           name = "aminododecyl (C12) linker",    attach = "replace_H"),
  FAM           = list(formula = c(C=21,H=12,O=5),           name = "fluorescein (FAM)",            attach = "replace_H", verify = TRUE),
  Cy3           = list(formula = c(C=30,H=37,N=3,O=1),       name = "Cy3 dye",                      attach = "replace_H", verify = TRUE),

  # -- BioPharma Finder terminal modification codes -------------------------
  # From the "Modification notation" topic of the Thermo BioPharma Finder
  # 5.2 Oligonucleotide Analysis User Guide (3'-/5'-terminal modification
  # tables). BPF's own single-letter codes are p, s, g (3'), and p, s, b,
  # a, u, r, c (5'); those letters already mean other things in this
  # dictionary's flat namespace (sugars 'a'/'r', linkage 'u'), so these are
  # stored under distinct, descriptive keys instead -- select them from the
  # conj5/conj3 dropdown (app.R) or opts$conj5/conj3 (CLI) rather than
  # inline in the triplet string. 'p' and 's' terminal caps reuse the
  # existing 5'-/3'-phosphate entries above (same net addition once
  # condensation is accounted for); the rest are new.
  # Formulas below are the BPF-reported whole-group masses; treat as
  # best-estimate (verify = TRUE) until checked against a BPF-computed
  # mass for an actual sequence carrying each modification.
  # Same +1H correction as the 5'-/3'-phosphate caps above (-PO(OH)(SH) or
  # -PO(SH)(OH) carries 2 H, not 1).
  `5'-thiophosphate` = list(formula = c(H=2,P=1,S=1,O=2),    name = "5'-phosphorothioate cap (BioPharma Finder 's')", attach = "replace_H"),
  `3'-thiophosphate` = list(formula = c(H=2,P=1,S=1,O=2),    name = "3'-phosphorothioate cap (BioPharma Finder 's')", attach = "replace_H"),
  biotin        = list(formula = c(C=10,H=16,N=2,O=3,S=1),   name = "5'-biotin (BioPharma Finder 'b')", attach = "replace_H"),
  cAG_cap       = list(formula = c(C=32,H=44,N=15,O=27,P=5), name = "5'-cAG cap analog (BioPharma Finder 'a')", attach = "replace_H", verify = TRUE),
  cAU_cap       = list(formula = c(C=31,H=43,N=12,O=28,P=5), name = "5'-cAU cap analog (BioPharma Finder 'u')", attach = "replace_H", verify = TRUE),
  ARCA_cap      = list(formula = c(C=22,H=32,N=10,O=21,P=4), name = "5'-ARCA cap analog (BioPharma Finder 'r')", attach = "replace_H", verify = TRUE),
  mCAP          = list(formula = c(C=21,H=30,N=10,O=21,P=4), name = "5'-mCAP cap analog (BioPharma Finder 'c')", attach = "replace_H", verify = TRUE),
  GalNAc3_triantennary = list(formula = c(C=78,H=140,N=11,O=34,P=1), name = "3'-triantennary GalNAc (BioPharma Finder 'g'; distinct from GalNAc3 above)", attach = "replace_H", verify = TRUE),

  # -- GalNAc catabolic intermediates --------------------------------------
  # In vivo, a GalNAc-conjugated strand loses its terminal sugars stepwise
  # (each hydrolysis removes one GalNAc residue, C8H13NO5, -203.0794 Da),
  # leaving a de-glycosylated linker scaffold before the linker itself is
  # cleaved to release the naked oligo. These codes carry the partial
  # clusters so the catabolite ladder (generate_conjugate_catabolites) is a
  # real series of mass-correct species, not a flat set of shifts. The _m1/
  # _m2/_m3 suffix is the number of GalNAc sugars already lost; _m3 is the
  # bare scaffold (all three sugars gone, linker still attached).
  GalNAc3_m1  = list(formula = c(C=23,H=38,N=2,O=18),       name = "trivalent GalNAc cluster, -1 GalNAc",       attach = "replace_H", verify = TRUE),
  GalNAc3_m2  = list(formula = c(C=15,H=25,N=1,O=13),       name = "trivalent GalNAc cluster, -2 GalNAc",       attach = "replace_H", verify = TRUE),
  GalNAc3_m3  = list(formula = c(C=7,H=12,O=8),             name = "trivalent GalNAc scaffold (-3 GalNAc)",     attach = "replace_H", verify = TRUE),
  GalNAc3t_m1 = list(formula = c(C=70,H=127,N=10,O=29,P=1), name = "triantennary GalNAc, -1 GalNAc",             attach = "replace_H", verify = TRUE),
  GalNAc3t_m2 = list(formula = c(C=62,H=114,N=9,O=24,P=1),  name = "triantennary GalNAc, -2 GalNAc",             attach = "replace_H", verify = TRUE),
  GalNAc3t_m3 = list(formula = c(C=54,H=101,N=8,O=19,P=1),  name = "triantennary GalNAc scaffold (-3 GalNAc)",   attach = "replace_H", verify = TRUE),

  # -- Fatty acid conjugates ------------------------------------------------
  # Lipid conjugation lets a gapmer ride serum albumin, which lengthens
  # circulation time and shifts biodistribution. Chain lengths from C14 to
  # C22 are in use, attached at the 5' end, the 3' end, or internally.
  #
  # Formulas are the FREE fatty acid with attach = "replace_OH", which
  # subtracts H2O -- the ester condensation onto a terminal hydroxyl. The
  # net addition is therefore the acyl group: palmitoyl +238.2297,
  # myristoyl +210.1984, stearoyl +266.2610, docosanoyl +322.3236 Da.
  #
  # If your construct puts a cleavable linker between the lipid and the
  # oligo -- a d(TCA) phosphodiester linker is common -- that linker is
  # not included here. Add its three nucleotides to the sequence itself,
  # or fold its mass into a custom conjugate entry.
  myristoyl  = list(formula = c(C=14,H=28,O=2), name = "myristic acid (C14:0) conjugate",   attach = "replace_OH"),
  palmitoyl  = list(formula = c(C=16,H=32,O=2), name = "palmitic acid (C16:0) conjugate",   attach = "replace_OH"),
  stearoyl   = list(formula = c(C=18,H=36,O=2), name = "stearic acid (C18:0) conjugate",    attach = "replace_OH"),
  docosanoyl = list(formula = c(C=22,H=44,O=2), name = "docosanoic acid (C22:0) conjugate", attach = "replace_OH")
)

## ---- Dictionary assembly / override ----------------------------------------
#' Build a chemistry dictionary
#'
#' Combines the built-in base/sugar/linkage/conjugate tables
#' (`BASE_FORMULAS`, `SUGAR_FORMULAS`, `LINKAGE_FORMULAS`,
#' `CONJUGATE_FORMULAS`) into one lookup list, optionally extended or
#' overridden with project-specific chemistry. [STANDARD_DICT] is this
#' function's result with no overrides -- the default every module in
#' this package falls back to.
#'
#' @param overrides A named list of custom entries. Each value can be:
#'   a formula string (`"C7H12O4"`), a compact named vector
#'   (`c(C=7,H=12,O=4)`), or a list with `formula` (string or vector)
#'   plus optional `name`, `kind` (`"base"`/`"sugar"`/`"linkage"`/
#'   `"conjugate"`; defaults to `"custom"` for a brand-new code, or the
#'   existing entry's kind when overriding one), `attach`
#'   (`"add"`/`"replace_H"`/`"replace_OH"`, conjugates only), and
#'   `verify` (flag it as a best-estimate formula).
#' @return A named list, one entry per code: each value is
#'   `list(formula, name, verify, kind, attach)`.
#' @seealso [STANDARD_DICT], [is_valid_formula_string()],
#'   [assemble_oligo_formula()]
#' @export
build_dictionary <- function(overrides = list()) {
  d <- list()
  add <- function(tbl, kind) for (nm in names(tbl)) {
    e <- tbl[[nm]]
    d[[nm]] <<- list(
      formula = .as_formula(e$formula),
      name = e$name, verify = isTRUE(e$verify), kind = kind,
      attach = e$attach)
  }
  add(BASE_FORMULAS, "base")
  add(SUGAR_FORMULAS, "sugar")
  add(LINKAGE_FORMULAS, "linkage")
  add(CONJUGATE_FORMULAS, "conjugate")
  # apply user overrides (compact formula or full vector)
  for (nm in names(overrides)) {
    ov <- overrides[[nm]]
    if (is.character(ov)) ov <- parse_formula(ov)
    if (is.list(ov)) {
      # ov$formula documented (run_custom_oligo.R) as either a compact
      # named vector (c(C=5,H=5)) or a formula string ("C7H12O4") -- both
      # need to reach .as_formula() as a named vector, or a string silently
      # produces an all-zero formula (every element mass = 0) with no error.
      ov_formula <- if (is.character(ov$formula)) parse_formula(ov$formula) else ov$formula
      d[[nm]] <- list(formula = .as_formula(ov_formula), name = ov$name %||% nm,
                      verify = isTRUE(ov$verify), kind = ov$kind %||% d[[nm]]$kind,
                      attach = ov$attach %||% d[[nm]]$attach)
    } else {
      kind <- if (!is.null(d[[nm]]$kind)) d[[nm]]$kind else "custom"
      d[[nm]] <- list(formula = .as_formula(ov), name = nm, verify = FALSE,
                      kind = kind, attach = d[[nm]]$attach)
    }
  }
  d
}

# The default chemistry dictionary (standard bases/sugars/linkages/conjugates,
# no overrides). This is the dictionary every module in the pipeline falls
# back to when the caller doesn't supply one -- it covers DNA, RNA, 2'OMe,
# 2'F, MOE, cEt, LNA sugars, PO/PS linkages, and common conjugates, and is
# not specific to any one oligonucleotide. Build a project-specific
# dictionary instead with build_dictionary(overrides = list(...)) -- see
# run_custom_oligo.R.
STANDARD_DICT <- build_dictionary()

# Backward-compatible alias for scripts written against the older name.
REFERENCE_DICT <- STANDARD_DICT

## ---- Oligo formula assembly -------------------------------------------------
#' Assemble an oligonucleotide's neutral molecular formula
#'
#' Sums every base/sugar/linkage residue's formula, subtracts the water
#' lost to condensation (`n` glycosidic bonds + `n-1` phosphodiester
#' bonds = `2n-1` waters), and attaches any terminal conjugates.
#'
#' @param bases,sugars Per-position codes, length `n`, 5' to 3' (see
#'   [parse_input()] for the canonical `oligo_spec` shape these come
#'   from).
#' @param linkages Per-position codes, length `n`: `linkages[i]` is the
#'   bond between position i and i+1; `NA` at the 3' end (position `n`,
#'   which has no outgoing bond).
#' @param conj5,conj3 Terminal conjugate codes (default `"none"`).
#' @param dict A chemistry dictionary (see [build_dictionary()]).
#' @return A full element vector (the neutral molecular formula).
#' @seealso [metabolite_mass_info()], [attach_conjugate()]
#' @export
assemble_oligo_formula <- function(bases, sugars, linkages, conj5 = "none",
                                    conj3 = "none", dict = STANDARD_DICT) {
  n <- length(bases)
  stopifnot(length(sugars) == n, length(linkages) == n)
  f <- .empty_formula()
  for (i in seq_len(n)) {
    f <- add_formulas(f, dict[[bases[i]]]$formula)
    f <- add_formulas(f, dict[[sugars[i]]]$formula)
  }
  # internal linkages (i = 1..n-1)
  for (i in seq_len(n - 1)) {
    lk <- linkages[i]
    if (!is.na(lk) && nzchar(lk)) f <- add_formulas(f, dict[[lk]]$formula)
  }
  # condensation: n glycosidic bonds + (n-1) phosphodiester bonds = (2n-1) H2O
  f <- add_formulas(f, scale_formula(.H2O, -(2 * n - 1)))
  # terminal conjugates
  f <- attach_conjugate(f, conj5, dict)
  f <- attach_conjugate(f, conj3, dict)
  f
}

#' Attach a terminal conjugate to a molecular formula
#'
#' Adds the conjugate's own formula, then applies its attachment
#' chemistry: `"replace_H"` (the conjugate replaces a terminal hydrogen),
#' `"replace_OH"` (an ester condensation, losing water), or `"add"` (no
#' correction -- the default for `code = "none"`).
#'
#' @param f A formula vector to attach the conjugate to.
#' @param code A conjugate code from the dictionary (see
#'   `CONJUGATE_FORMULAS`), or `"none"`/`NA`/empty to leave `f` unchanged.
#' @param dict A chemistry dictionary (see [build_dictionary()]).
#' @return `f` with the conjugate attached.
#' @seealso [assemble_oligo_formula()]
#' @export
attach_conjugate <- function(f, code, dict) {
  if (is.null(code) || is.na(code) || code == "none" || !nzchar(code)) return(f)
  e <- dict[[code]]
  if (is.null(e)) stop("Unknown conjugate code: ", code)
  f <- add_formulas(f, e$formula)
  att <- e$attach %||% "add"
  if (att == "replace_H")     f <- add_formulas(f, c(H = -1))
  else if (att == "replace_OH") f <- add_formulas(f, c(H = -2, O = -1))
  f
}

## ---- parse_triplet (general-purpose; works with any dictionary) -----------
#' Parse a triplet-notation sequence string
#'
#' Parses `"[linkage][base][sugar]"`-per-token, dash-separated notation
#' (the 5' token has no linkage prefix) into canonical per-position
#' vectors. Linkage codes are matched against the dictionary's own
#' linkage codes, longest-first, so multi-character codes (`mp`, `msp`,
#' `pace`, `tpace`, `pgo`, ...) parse correctly and aren't mistaken for a
#' shorter code's prefix. Usually called indirectly via [parse_input()],
#' which auto-detects this notation as the default for anything not
#' recognized as another format.
#'
#' @param triplet The triplet-notation string, e.g.
#'   `"Te-sSe-sAe-sSe-...-sGe"` (or BioPharma Finder's own triplet
#'   notation, e.g. `"Ad-pTd-pCd-pAd"`).
#' @param dict A chemistry dictionary (see [build_dictionary()]).
#' @return A list with `bases`, `sugars`, `linkages` (parallel vectors,
#'   one per position; `linkages[i]` is the bond FROM position i to
#'   i+1, `NA` at the 3' end) -- ready for [parse_input()] to finish
#'   into a canonical `oligo_spec`.
#' @seealso [parse_input()], [format_triplet()], [assemble_oligo_formula()]
#' @export
parse_triplet <- function(triplet, dict = STANDARD_DICT) {
  toks <- trimws(strsplit(triplet, "-")[[1]])
  toks <- toks[nzchar(toks)]
  n <- length(toks)
  bases <- sugars <- character(n)
  linkages <- rep(NA_character_, n)

  # Linkage codes are not all one character (mp, msp, pace, tpace, pgo),
  # so the prefix is matched against the dictionary's linkage codes
  # longest-first rather than by taking substr(tk, 1, 1). Longest-first
  # matters: "pgoAd" starts with both "p" and "pgo", and only "pgo"
  # leaves a parseable base+sugar behind. A match must leave at least two
  # characters (one base, one sugar) or it is not a prefix at all.
  link_codes <- names(dict)[vapply(dict, function(e)
    identical(e$kind, "linkage"), logical(1))]
  link_codes <- link_codes[order(-nchar(link_codes))]

  for (i in seq_len(n)) {
    tk <- toks[i]
    prefix <- NA_character_
    # The 5' token has no incoming bond, so it never carries a prefix.
    if (i >= 2) {
      for (lc in link_codes) {
        if (startsWith(tk, lc) && nchar(tk) - nchar(lc) >= 2) {
          prefix <- lc
          break
        }
      }
    }
    if (!is.na(prefix)) {
      # prefix = incoming bond (i-1 -> i) = outgoing bond of position i-1
      linkages[i - 1] <- prefix
      tk <- substr(tk, nchar(prefix) + 1, nchar(tk))
    }
    # The sugar is everything after the base letter, not just one
    # character, so multi-character dictionary codes (MOE, cEt, LNA, NMA)
    # work in triplet notation too -- e.g. "sTMOE", "AcEt". Single-letter
    # codes (d, r, m, f, e) are unaffected.
    bases[i] <- substr(tk, 1, 1)
    sugars[i] <- substr(tk, 2, nchar(tk))
  }
  linkages[n] <- NA_character_
  list(bases = bases, sugars = sugars, linkages = linkages)
}


## ---- Published reference examples ------------------------------------------
# Four approved oligonucleotide therapeutics, one per major modality, used as
# worked examples and as the known-mass anchor for the formula engine's
# self-test. They are illustrations of the chemistry classes this pipeline
# handles -- not default targets and not assumed inputs; run the pipeline on
# whatever sequence you actually care about.
#
# Modality classification follows Takakusa et al. (2023), Nucleic Acid
# Therapeutics 33:83-94, Table 1. Sequences and per-position modification
# patterns are from the primary literature and regulatory filings cited on
# each entry (see the Bibliography in README.md).
#
# Duplex drugs (patisiran, givosiran) are given as their SENSE strand: this
# pipeline profiles one strand at a time, so run each strand separately.

# --- Antisense SSO: nusinersen (SPINRAZA) ---
# 18-mer, uniformly 2'-MOE, fully phosphorothioate, 5-methyl on every
# pyrimidine (MeC = 5-methylcytosine -> base code S; MeU = 5-methyluracil,
# i.e. the thymine base -> base code T).
# Sequence 5'-UCACUUUCAUAAUGCUGG-3'.
NUSINERSEN_TRIPLET <- paste0(
  "Te-sSe-sAe-sSe-sTe-sTe-sTe-sSe-sAe-",
  "sTe-sAe-sAe-sTe-sGe-sSe-sTe-sGe-sGe")
# Published free-acid molecular formula (FDA/EMA product labelling; average
# MW 7127.2 Da). One of the formula engine's two regression anchors.
NUSINERSEN_FORMULA <- "C234H340N61O128P17S17"

# --- Antisense gapmer: inotersen (TEGSEDI) ---
# 20-mer 5-10-5 gapmer: 2'-MOE wings (positions 1-5, 16-20), DNA gap
# (6-15), fully phosphorothioate, all cytosines 5-methyl.
# Sequence 5'-TCTTGGTTACATGAAATCCC-3' (TTR 3'UTR, bases 618-637).
INOTERSEN_TRIPLET <- paste0(
  "Te-sSe-sTe-sTe-sGe-",
  "sGd-sTd-sTd-sAd-sSd-sAd-sTd-sGd-sAd-sAd-",
  "sAe-sTe-sSe-sSe-sSe")
# Published free-acid molecular formula (TEGSEDI product labelling; average
# MW 7183.08 Da). The engine's second regression anchor.
INOTERSEN_FORMULA <- "C230H318N69O121P19S19"

# --- siRNA (LNP): patisiran (ONPATTRO), sense strand ---
# 21-mer, mixed ribose / 2'-O-methyl, all-phosphodiester backbone, dTdT
# 3' overhang. Sequence 5'-GUAACCAAGAGUAUUCCAU-dTdT-3'.
# (Antisense strand: 5'-AUGGAAUACUCUUGGUUAC-dTdT-3'.)
PATISIRAN_SENSE_TRIPLET <- paste0(
  "Gr-oUm-oAr-oAr-oCm-oCm-oAr-oAr-oGr-oAr-",
  "oGr-oUm-oAr-oUm-oUm-oCm-oCm-oAr-oUm-oTd-oTd")

# --- siRNA (GalNAc): givosiran (GIVLAARI), sense strand ---
# 21-mer, alternating 2'-O-methyl / 2'-fluoro, phosphorothioate at the two
# 5'-terminal linkages only (remainder phosphodiester), trivalent GalNAc
# (L96) conjugated at the 3' terminus. Structured input is used here because
# triplet notation carries no conjugate field.
# Sequence 5'-CAGAAAGAGUGUCUCAUCUUA-(GalNAc3_triantennary)-3'.
# The L96 conjugate carries one phosphate and 11 N (GalNAc3_triantennary); the
# generic GalNAc3 entry has neither and under-masses the strand by ~972.6 Da.
GIVOSIRAN_SENSE_SPEC <- list(
  bases    = c("C","A","G","A","A","A","G","A","G","U","G",
               "U","C","U","C","A","U","C","U","U","A"),
  sugars   = c("m","m","m","m","m","m","f","m","f","m","f",
               "m","f","m","f","m","m","m","m","m","m"),
  linkages = c("s","s", rep("o", 18), NA),
  conj5    = "none",
  conj3    = "GalNAc3_triantennary"
)

# Triplet form of the givosiran sense strand, for the notation-based entry
# points (the 3' GalNAc is carried separately in the registry below, since
# triplet notation has no conjugate field).
GIVOSIRAN_SENSE_TRIPLET <- paste0(
  "Cm-sAm-sGm-oAm-oAm-oAm-oGf-oAm-oGf-oUm-",
  "oGf-oUm-oCf-oUm-oCf-oAm-oUm-oCm-oUm-oUm-oAm")

# Registry of the four examples, for the app's "Load example" dropdown and
# for programmatic access. Each entry carries the modality label used by
# Takakusa et al. (2023) Table 1, a triplet string, and the terminal
# conjugates that triplet notation cannot express on its own.
REFERENCE_OLIGOS <- list(
  nusinersen = list(
    name      = "nusinersen",
    brand     = "SPINRAZA",
    modality  = "Antisense (SSO)",
    chemistry = "PS, uniform 2'-MOE, 5-methyl pyrimidines",
    length    = 18,
    triplet   = NUSINERSEN_TRIPLET,
    conj5     = "none",
    conj3     = "none",
    formula   = NUSINERSEN_FORMULA),
  inotersen = list(
    name      = "inotersen",
    brand     = "TEGSEDI",
    modality  = "Antisense (gapmer)",
    chemistry = "PS, 5-10-5 2'-MOE/DNA gapmer, 5-methylcytosine",
    length    = 20,
    triplet   = INOTERSEN_TRIPLET,
    conj5     = "none",
    conj3     = "none",
    formula   = INOTERSEN_FORMULA),
  patisiran = list(
    name      = "patisiran (sense strand)",
    brand     = "ONPATTRO",
    modality  = "siRNA (LNP)",
    chemistry = "2'-OMe / ribose, phosphodiester backbone, dTdT overhang",
    length    = 21,
    triplet   = PATISIRAN_SENSE_TRIPLET,
    conj5     = "none",
    conj3     = "none",
    formula   = NA_character_),
  givosiran = list(
    name      = "givosiran (sense strand)",
    brand     = "GIVLAARI",
    modality  = "siRNA (GalNAc)",
    chemistry = "2'-OMe / 2'-F, partial PS, 3' trivalent GalNAc",
    length    = 21,
    triplet   = GIVOSIRAN_SENSE_TRIPLET,
    conj5     = "none",
    conj3     = "GalNAc3_triantennary",
    formula   = NA_character_)
)

## ---- Formula engine self-test ----------------------------------------------
# Re-derives the molecular formulas of two approved drugs -- nusinersen (an
# all-MOE SSO) and inotersen (a MOE/DNA gapmer) -- from their sequences and
# chemistry, and compares each against the published free-acid formula on
# its product labelling. Between them they exercise MOE and DNA sugars,
# 5-methylcytosine and 5-methyluracil bases, and a fully phosphorothioate
# backbone.
#
# This is a regression check on the formula engine (run it after editing the
# dictionary) -- it says nothing about whatever sequence you are actually
# analyzing.
.REFERENCE_ANCHORS <- list(
  list(name = "nusinersen", desc = "18-mer PS/2'-MOE SSO",
       triplet = NUSINERSEN_TRIPLET, formula = NUSINERSEN_FORMULA,
       published_avg = 7127.2),
  list(name = "inotersen",  desc = "20-mer PS 5-10-5 MOE/DNA gapmer",
       triplet = INOTERSEN_TRIPLET,  formula = INOTERSEN_FORMULA,
       published_avg = 7183.08)
)

#' Self-test the formula engine against two approved drugs' published formulas
#'
#' Re-derives nusinersen's and inotersen's molecular formulas from their
#' sequences and chemistry, and compares each against the published
#' free-acid formula on its product labelling. A regression check on the
#' formula engine itself -- run it after editing the dictionary -- not a
#' statement about whatever sequence you're actually analyzing.
#'
#' @param dict A chemistry dictionary (see [build_dictionary()]).
#' @param verbose Whether to `cat()` a human-readable report as it runs.
#' @return Invisibly, a list: the primary anchor's own fields
#'   (`name`, `formula`, `formula_vec`, `mass`, `avg_mass`, `ppm`,
#'   `parsed`) at the top level for callers expecting a single result,
#'   plus `ok` (`TRUE` only if BOTH anchors reproduce their published
#'   formula within 1 ppm) and `all` (both anchors' full results, named
#'   by drug).
#' @seealso [build_dictionary()], [parse_triplet()],
#'   [assemble_oligo_formula()]
#' @export
validate_reference <- function(dict = STANDARD_DICT, verbose = TRUE) {
  results <- lapply(.REFERENCE_ANCHORS, function(a) {
    p <- parse_triplet(a$triplet, dict)
    f <- assemble_oligo_formula(p$bases, p$sugars, p$linkages, dict = dict)
    want_vec  <- parse_formula(a$formula)
    want_mass <- formula_mass(want_vec, mono = TRUE)
    got_mass  <- formula_mass(f, mono = TRUE)
    ppm <- if (want_mass > 0) abs(got_mass - want_mass) / want_mass * 1e6 else NA_real_
    # Compare by atom counts (order-independent), not by string.
    ok_f <- all(f == want_vec)
    ok_m <- !is.na(ppm) && ppm < 1
    if (verbose) {
      cat(sprintf("%s (%s)\n", a$name, a$desc),
          "  bases        : ", paste(p$bases, collapse = ""), "\n",
          "  sugars       : ", paste(p$sugars, collapse = "/"), "\n",
          "  formula got  : ", format_formula(f), "\n",
          "  formula want : ", a$formula, "  ", ifelse(ok_f, "OK", "MISMATCH"), "\n",
          "  mono mass    : ", sprintf("%.6f Da", got_mass), "\n",
          "  average mass : ", sprintf("%.2f", formula_mass(f, mono = FALSE)),
          sprintf(" (published %.2f)", a$published_avg), "\n",
          "  delta        : ", sprintf("%.6f Da (%.4f ppm)", got_mass - want_mass, ppm),
          "  ", ifelse(ok_m, "OK (<1 ppm)", "FAIL"), "\n\n", sep = "")
    }
    list(name = a$name, formula = format_formula(f), formula_vec = f,
         mass = got_mass, avg_mass = formula_mass(f, mono = FALSE),
         ppm = ppm, ok = ok_f && ok_m, parsed = p)
  })
  names(results) <- vapply(.REFERENCE_ANCHORS, function(a) a$name, "")
  all_ok <- all(vapply(results, function(r) isTRUE(r$ok), logical(1)))
  if (verbose) {
    cat("Formula-engine self-test: ",
        if (all_ok) "PASS" else "FAIL",
        " (", sum(vapply(results, function(r) isTRUE(r$ok), logical(1))),
        "/", length(results), " published formulas reproduced)\n", sep = "")
  }
  # Top-level fields describe the primary anchor, so callers that expect a
  # single result (workbook validation panel, report) keep working -- but
  # `ok` must report ALL anchors, so drop the primary anchor's own `ok`
  # before appending rather than ending up with two `ok` entries, where
  # `$ok` would silently return the first drug's flag instead of the
  # overall verdict.
  primary <- results[[1]]
  primary$ok <- NULL
  invisible(c(primary, list(ok = all_ok, all = results)))
}
