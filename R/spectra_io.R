# =============================================================================
# spectra_io.R
# Robust mzML/mzXML reading via Bioconductor's Spectra + MsBackendMzR
# (rformassspectrometry.org), with the hand-rolled xml2 parser in
# ms_matching.R (parse_mzml()) kept as an automatic fallback.
#
# Why: parse_mzml() loads the whole file into an in-memory xml2 DOM (no
# streaming) and materializes MS1 peaks via a rbind()-in-a-loop that scales
# poorly on large/profile-mode files -- it also has no numpress support and
# no indexed-mzML fast seeking. Spectra::MsBackendMzR() wraps mzR's compiled
# backend, which handles all of that (as of recent Spectra releases the
# MsBackendMzR class ships inside the Spectra package itself, not a separate
# "MsBackendMzR" package -- mzR remains the actual compiled-code dependency).
# Spectra/mzR are optional (Suggests, not Imports) -- mzR pulls in
# Bioconductor and a compiled, platform-sensitive dependency, so a user who
# can't get it installed must still be able to run the app; read_ms_file()
# silently falls back to parse_mzml() whenever Spectra isn't available or
# fails to read a file.
#
# Batch (multi-file) mode keeps reading via the Python/pyteomics pipeline
# (inst/python/oligomet_deconv/io_mzml.py) unchanged -- Spectra is not
# threaded through that subprocess boundary. See run_batch_deconvolution()
# in R/batch_ms_processing.R for where that boundary is.
# =============================================================================

## ---- Availability check ----------------------------------------------------
# Spectra::MsBackendMzR() needs the compiled mzR package at runtime even
# though it's part of the Spectra package's own R code -- check both.
.have_spectra <- function() {
  requireNamespace("Spectra", quietly = TRUE) &&
    requireNamespace("mzR", quietly = TRUE)
}

## ---- Native Thermo .raw via rawrr -------------------------------------------
# rawrr (Bioconductor) reads Thermo .raw directly through Thermo's official
# RawFileReader .NET assemblies, so a user with it installed can skip the
# msconvert -> mzML conversion step entirely. It is optional (Suggests): it
# needs the .NET/mono runtime plus a one-time, licence-gated assembly download
# (rawrr::installRawFileReaderDLLs()), so read_ms_file() only reaches for it
# when the package is present and falls back to the msconvert bridge otherwise.
.have_rawrr <- function() requireNamespace("rawrr", quietly = TRUE)

# Peaks for one rawrrSpectrum: prefer the centroided stream when the file
# carries it (FTMS label data), else the profile trace.
.rawrr_peaks <- function(s) {
  cm <- s[["centroid.mZ"]]; ci <- s[["centroid.intensity"]]
  if (!is.null(cm) && length(cm) > 0 && length(cm) == length(ci))
    return(list(mz = as.numeric(cm), intensity = as.numeric(ci)))
  list(mz = as.numeric(s[["mZ"]]), intensity = as.numeric(s[["intensity"]]))
}

# Read a Thermo .raw into read_ms_file()'s standard shape. rawrr reports
# retention time (StartTime) in minutes; the Spectra/mzR path reports seconds,
# so multiply by 60 to keep both readers on the same unit downstream.
.read_ms_file_rawrr <- function(file) {
  idx <- rawrr::readIndex(file)
  order_col <- if ("MSOrder" %in% names(idx)) idx$MSOrder else rep(NA_character_, nrow(idx))
  ms1_scans <- idx$scan[order_col == "Ms"]
  ms2_scans <- idx$scan[order_col == "Ms2"]
  read_scans <- function(scans) {
    if (length(scans) == 0) return(list())
    s <- rawrr::readSpectrum(file, scan = scans)
    if (inherits(s, "rawrrSpectrum")) list(s) else s
  }
  s1 <- read_scans(ms1_scans)
  s2 <- read_scans(ms2_scans)

  bind <- function(rows, cols) {
    rows <- rows[!vapply(rows, is.null, logical(1))]
    if (length(rows) == 0) {
      empty <- stats::setNames(lapply(cols, function(.) numeric(0)), cols)
      return(as.data.frame(empty, stringsAsFactors = FALSE))
    }
    do.call(rbind, rows)
  }

  ms1_df <- bind(lapply(s1, function(s) {
    pk <- .rawrr_peaks(s); if (length(pk$mz) == 0) return(NULL)
    data.frame(rt = as.numeric(s$StartTime) * 60, mz = pk$mz, intensity = pk$intensity,
               stringsAsFactors = FALSE)
  }), c("rt", "mz", "intensity"))

  ms2_df <- bind(lapply(s2, function(s) {
    pk <- .rawrr_peaks(s); if (length(pk$mz) == 0) return(NULL)
    pz <- suppressWarnings(as.integer(s$charge)); if (length(pz) == 0) pz <- NA_integer_
    pmz <- suppressWarnings(as.numeric(s$precursorMass)); if (length(pmz) == 0) pmz <- NA_real_
    data.frame(rt = as.numeric(s$StartTime) * 60, precursor_mz = pmz, precursor_z = pz,
               mz = pk$mz, intensity = pk$intensity, stringsAsFactors = FALSE)
  }), c("rt", "precursor_mz", "precursor_z", "mz", "intensity"))

  # Thermo scan filter marks profile ("+ p") vs centroid ("+ c"); mirror
  # parse_mzml()/the Spectra path and decide from the first MS1 scan.
  profile_mode <- NA
  if (length(s1) > 0) {
    st <- s1[[1]]$scanType; if (is.null(st)) st <- ""
    profile_mode <- if (grepl("\\+\\s*p\\b", st)) TRUE else if (grepl("\\+\\s*c\\b", st)) FALSE else NA
  }

  list(ms1 = ms1_df, ms2 = ms2_df,
       info = list(file = file, n_spectra = nrow(idx),
                   n_ms1 = length(ms1_scans), n_ms2 = length(ms2_scans),
                   instrument = "Thermo (rawrr)", profile_mode = profile_mode))
}

## ---- Primary entry point ----------------------------------------------------
# Drop-in replacement for parse_mzml()'s caller-facing contract: same return
# shape -- list(ms1 = data.frame(rt, mz, intensity), ms2 = data.frame(rt,
# precursor_mz, precursor_z, mz, intensity), info = list(file, n_spectra,
# n_ms1, n_ms2, instrument, profile_mode)) -- so call sites need a one-line
# swap (parse_mzml(path) -> read_ms_file(path)), not a rewrite.
#
# A Thermo .raw is read natively via rawrr when the package is installed; if
# that fails (no .NET/assemblies) it falls back to the msconvert -> mzML
# bridge, then on to the Spectra/mzR reader and finally the built-in parser.
read_ms_file <- function(file, prefer_spectra = TRUE) {
  if (identical(tolower(tools::file_ext(file)), "raw")) {
    if (.have_rawrr()) {
      res <- tryCatch(.read_ms_file_rawrr(file), error = function(e) e)
      if (!inherits(res, "error")) return(res)
      message("rawrr read of '", basename(file), "' failed (", conditionMessage(res),
              "); falling back to msconvert -> mzML.")
    }
    conv <- convert_vendor_raw(file, output_dir = tempdir(), centroid = TRUE)
    if (is.na(conv)) {
      stop("Reading '", basename(file), "' needs either the rawrr package with the ",
           "Thermo RawFileReader assemblies installed (rawrr::installRawFileReaderDLLs()), ",
           "or ProteoWizard msconvert on PATH.")
    }
    file <- conv
  }
  if (prefer_spectra && .have_spectra()) {
    result <- tryCatch(.read_ms_file_spectra(file), error = function(e) e)
    if (!inherits(result, "error")) return(result)
    message("Spectra/mzR read failed (", conditionMessage(result),
            "); falling back to the built-in mzML/mzXML parser.")
  }
  parse_mzml(file)
}

## ---- Spectra/MsBackendMzR reader --------------------------------------------
.read_ms_file_spectra <- function(file) {
  sp <- Spectra::Spectra(file, source = Spectra::MsBackendMzR())

  levels <- Spectra::msLevel(sp)

  # MS1
  sp1 <- sp[levels == 1L]
  ms1_df <- if (length(sp1) == 0) {
    data.frame(rt = numeric(0), mz = numeric(0), intensity = numeric(0))
  } else {
    .stack_peaks(Spectra::peaksData(sp1), Spectra::rtime(sp1))
  }

  # MS2
  sp2 <- sp[levels == 2L]
  ms2_df <- if (length(sp2) == 0) {
    data.frame(rt = numeric(0), precursor_mz = numeric(0),
               precursor_z = integer(0), mz = numeric(0), intensity = numeric(0))
  } else {
    .stack_ms2_peaks(Spectra::peaksData(sp2), Spectra::rtime(sp2),
                      Spectra::precursorMz(sp2), Spectra::precursorCharge(sp2))
  }

  # Profile-vs-centroid: mirror parse_mzml()'s convention of deciding this
  # from the first MS1 spectrum only. Spectra::centroided() is a per-spectrum
  # logical (NA if the file didn't declare it) -- profile_mode is the
  # inverse, consistent with parse_mzml()'s info$profile_mode semantics
  # (TRUE = fires the "appears to be PROFILE mode" warning in inst/app/app.R).
  profile_mode <- if (length(sp1) == 0) NA else {
    c1 <- Spectra::centroided(sp1)[1]
    if (is.na(c1)) NA else !isTRUE(c1)
  }

  list(
    ms1 = ms1_df, ms2 = ms2_df,
    info = list(file = file, n_spectra = length(sp),
                n_ms1 = length(sp1), n_ms2 = length(sp2),
                instrument = "unknown",  # not exposed uniformly across mzR backends
                profile_mode = profile_mode)
  )
}

# peaksData() returns a list of 2-column (mz, intensity) numeric matrices,
# one per spectrum -- stack them into one long data.frame with the matching
# per-spectrum retention time attached to every peak row.
.stack_peaks <- function(peaks_list, rt) {
  rows <- lapply(seq_along(peaks_list), function(i) {
    m <- peaks_list[[i]]
    if (nrow(m) == 0) return(NULL)
    data.frame(rt = rt[i], mz = m[, 1], intensity = m[, 2], stringsAsFactors = FALSE)
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (length(rows) == 0) return(data.frame(rt = numeric(0), mz = numeric(0), intensity = numeric(0)))
  do.call(rbind, rows)
}

.stack_ms2_peaks <- function(peaks_list, rt, precursor_mz, precursor_z) {
  rows <- lapply(seq_along(peaks_list), function(i) {
    m <- peaks_list[[i]]
    if (nrow(m) == 0) return(NULL)
    data.frame(rt = rt[i], precursor_mz = precursor_mz[i], precursor_z = precursor_z[i],
               mz = m[, 1], intensity = m[, 2], stringsAsFactors = FALSE)
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (length(rows) == 0) {
    return(data.frame(rt = numeric(0), precursor_mz = numeric(0),
                       precursor_z = integer(0), mz = numeric(0), intensity = numeric(0)))
  }
  do.call(rbind, rows)
}

## ---- Vendor-raw pre-conversion gate ------------------------------------------
# Given an uploaded/local file path, return a path read_ms_file() (or the
# Python batch pipeline) can consume directly: passes .mzML/.mzXML through
# unchanged, converts vendor formats via the ProteoWizard msconvert bridge
# (find_msconvert()/convert_vendor_raw(), R/ms_matching.R) since neither
# reader here nor pyteomics on the Python side understands vendor formats
# natively. Standardizing on msconvert -> .mzML for both readers avoids
# needing two different vendor-handling code paths.
#
# .d (Agilent/Bruker) is a directory, not a single file, so it cannot arrive
# via a Shiny fileInput at all -- only reachable through the local-folder
# batch_dir path, where it's still routed through this same function.
resolve_ms_input_file <- function(path, output_dir = tempdir(), allow_rawrr = FALSE) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("mzml", "mzxml")) return(path)
  # A Thermo .raw is handed straight to read_ms_file() (which reads it with
  # rawrr) when the native reader is available, skipping the msconvert step.
  # The Python batch pipeline cannot read .raw, so its caller leaves
  # allow_rawrr = FALSE and the file is still converted to mzML below.
  if (ext == "raw" && isTRUE(allow_rawrr) && .have_rawrr()) return(path)
  if (ext %in% c("raw", "wiff", "baf", "yep", "d")) {
    converted <- convert_vendor_raw(path, output_dir = output_dir, centroid = TRUE)
    if (is.na(converted)) {
      stop("Vendor file '", basename(path), "' requires ProteoWizard msconvert, ",
           "which was not found on PATH. Install ProteoWizard (proteowizard.org) ",
           "or convert externally: msconvert <file> --mzML --centroid")
    }
    return(converted)
  }
  path  # not a recognized MS format extension -- let the caller handle it
        # (e.g. import_peak_list() for .csv/.txt)
}
