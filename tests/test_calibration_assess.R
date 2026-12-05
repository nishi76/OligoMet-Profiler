# test_calibration_assess.R -- the calibration acceptance workflow:
# back-calculate each calibrator level, drop failing levels worst-first (with a
# refit after each drop), and pass only when enough levels remain within the
# accuracy and CV tolerances. Uses a synthetic, exactly-linear response so the
# good levels back-calculate to ~0% deviation and the injected failures are
# unambiguous.

.pkg_root <- local({
  this <- tryCatch({
    args <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", args[grep("^--file=", args)])
    if (length(f) > 0) normalizePath(f) else NULL
  }, error = function(e) NULL)
  if (!is.null(this)) dirname(dirname(this)) else ".."
})
for (m in c("about", "chemistry_dict", "degradation", "statistics"))
  source(file.path(.pkg_root, "R", paste0(m, ".R")))
check <- function(label, ok) {
  cat(sprintf("%-74s %s\n", label, if (isTRUE(ok)) "PASS" else "FAIL"))
  if (!isTRUE(ok)) stop("FAILED: ", label)
}
cat("==== Calibration acceptance suite ====\n\n")

# Build a standard series: signal = slope*conc (intercept 0), `reps` per level.
# `bad` multiplies a level's signal (accuracy failure); `cv_level` splits a
# level's replicates by +/- `cv_spread` (precision failure) with correct mean.
mk <- function(levels, reps = 2, slope = 100, bad = NULL, bad_mult = 2,
               cv_level = NULL, cv_spread = 0.5) {
  rows <- list(); meta <- list(); i <- 0
  for (cc in levels) for (r in seq_len(reps)) {
    i <- i + 1
    sig <- slope * cc
    if (!is.null(bad) && cc %in% bad) sig <- sig * bad_mult
    if (!is.null(cv_level) && cc %in% cv_level) sig <- slope * cc * (1 + cv_spread * if (r == 1) 1 else -1)
    s <- sprintf("STD_%g_%d", cc, r)
    rows[[i]] <- data.frame(met_id = "M01", sample = s, intensity = sig, stringsAsFactors = FALSE)
    meta[[i]] <- data.frame(sample = s, sample_type = "standard", concentration = cc,
                            stringsAsFactors = FALSE)
  }
  list(matches = do.call(rbind, rows), meta = do.call(rbind, meta))
}

levels7 <- c(1, 2, 5, 10, 20, 50, 100)

# 1. A clean linear series passes with no drops.
d <- mk(levels7)
a <- assess_calibration_curve(d$matches, "M01", d$meta, weighting = "1/x2", model_type = "linear")
check("clean series passes", isTRUE(a$passed))
check("clean series drops nothing", length(a$dropped_samples) == 0)
check("clean series keeps all 7 levels", a$n_levels == 7)
check("all clean injections pass", all(a$injections$pass))
check("LLOQ/ULOQ pass on a clean series", isTRUE(a$ends_ok))
check("every clean injection back-calculates to ~0% deviation",
      all(abs(a$injections$bias_pct) < 1e-3))

# 2. Both replicates of one level (2x high at conc 10) fail accuracy and are
#    auto-dropped INJECTION by injection; the curve then passes (12/14 remain).
d2 <- mk(levels7, bad = 10, bad_mult = 2)
a2 <- assess_calibration_curve(d2$matches, "M01", d2$meta, model_type = "linear")
check("both failing injections at level 10 are dropped", length(a2$dropped_samples) == 2)
check("curve passes after the drops", isTRUE(a2$passed))
check("level 10 drops out of the retained levels", !(10 %in% a2$levels$concentration))
check("the level-10 injections are marked dropped",
      all(a2$injections$status[a2$injections$concentration == 10] == "dropped"))

# 3. Too many failures: dropping to pass would fall below the 60% injection
#    floor, so the curve fails (6 of 14 injections bad; only 5 can drop).
d3 <- mk(levels7, bad = c(5, 10, 20), bad_mult = 2)
a3 <- assess_calibration_curve(d3$matches, "M01", d3$meta, model_type = "linear")
check("too many failures -> curve does not pass", isFALSE(a3$passed))
check("auto-drop stops at the injection floor (<= 5 dropped)",
      length(a3$dropped_samples) <= 5)
check("failure reason cites the injection fraction", grepl("injections", a3$reason))

# 4. A per-level CV failure (replicates within accuracy but spread) fails the
#    curve via the CV gate, with nothing dropped; Inf disables the gate.
d4 <- mk(levels7, cv_level = 50, cv_spread = 0.25)  # +/-25% bias (passes acc), ~35% CV
a4 <- assess_calibration_curve(d4$matches, "M01", d4$meta, model_type = "linear", cv_tol = 20)
check("CV gate fails the curve", isFALSE(a4$passed) && isFALSE(a4$cv_ok))
check("CV failure drops nothing (injections pass accuracy)", length(a4$dropped_samples) == 0)
check("max level CV is reported and exceeds the tolerance", a4$max_level_cv > 20)
check("disabling the CV gate (cv_tol = Inf) passes",
      isTRUE(assess_calibration_curve(d4$matches, "M01", d4$meta, model_type = "linear",
                                      cv_tol = Inf)$passed))

# 5. The acceptance gate is fractional, not all-pass: with auto_drop off, two
#    failing injections of 14 still pass (12/14 >= 60%), but a stricter 95%
#    floor fails.
a5 <- assess_calibration_curve(d2$matches, "M01", d2$meta, model_type = "linear",
                               auto_drop = FALSE)
check("auto_drop = FALSE drops nothing", length(a5$dropped_samples) == 0)
check("12/14 injections pass the default 60% floor", isTRUE(a5$passed))
check("a 95% floor fails the same series",
      isFALSE(assess_calibration_curve(d2$matches, "M01", d2$meta, model_type = "linear",
                                       auto_drop = FALSE, min_frac = 0.95)$passed))

# 6. The LLOQ carries its own tolerance: the per-injection tol column is
#    lloq_tol at the lowest level and accuracy_tol everywhere else.
a6 <- assess_calibration_curve(d$matches, "M01", d$meta, model_type = "linear",
                               accuracy_tol = 15, lloq_tol = 30, auto_drop = FALSE)
check("LLOQ injections carry the LLOQ tolerance",
      all(a6$injections$tol[a6$injections$concentration == a6$lloq] == 30))
check("non-LLOQ injections carry the standard tolerance",
      all(a6$injections$tol[a6$injections$concentration != a6$lloq] == 15))

cat("\nAll calibration-acceptance checks passed.\n")
