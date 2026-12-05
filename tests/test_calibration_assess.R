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
check("clean series drops nothing", length(a$dropped_levels) == 0)
check("clean series keeps all 7 levels", a$n_levels_kept == 7 && a$n_levels_total == 7)
check("60% floor on 7 levels is 5", a$min_levels_required == 5)
check("every clean level back-calculates to ~0% deviation",
      all(abs(a$levels$accuracy_percent[a$levels$status == "kept"]) < 1e-3))

# 2. One grossly inaccurate level (2x high at conc 10) is auto-dropped, curve
#    then passes (6 of 7 kept >= 5).
d2 <- mk(levels7, bad = 10, bad_mult = 2)
a2 <- assess_calibration_curve(d2$matches, "M01", d2$meta, model_type = "linear")
check("accuracy failure is auto-dropped", 10 %in% a2$dropped_levels)
check("curve passes after the drop", isTRUE(a2$passed))
check("6 of 7 levels retained", a2$n_levels_kept == 6)
check("dropped level is marked 'dropped'",
      identical(a2$levels$status[a2$levels$concentration == 10], "dropped"))

# 3. Too many failures: dropping enough to pass would fall below the 60% floor,
#    so the curve fails outright (3 bad of 7 -> would need 4 kept < 5).
d3 <- mk(levels7, bad = c(5, 10, 20), bad_mult = 2)
a3 <- assess_calibration_curve(d3$matches, "M01", d3$meta, model_type = "linear")
check("too many failures -> curve does not pass", isFALSE(a3$passed))
check("failure reason cites the level minimum", grepl("minimum", a3$reason))
check("no more than two levels are dropped before hitting the floor",
      length(a3$dropped_levels) <= 2)

# 4. A precision (CV) failure at a level is caught and dropped.
d4 <- mk(levels7, cv_level = 50, cv_spread = 0.6)  # +/-60% split -> ~60% CV
a4 <- assess_calibration_curve(d4$matches, "M01", d4$meta, model_type = "linear",
                               cv_tol = 20)
check("CV failure is auto-dropped", 50 %in% a4$dropped_levels)
check("curve passes after the CV drop", isTRUE(a4$passed))
check("disabling the CV gate (cv_tol = Inf) keeps the high-CV level",
      {
        a4b <- assess_calibration_curve(d4$matches, "M01", d4$meta, model_type = "linear",
                                        cv_tol = Inf)
        !(50 %in% a4b$dropped_levels) && isTRUE(a4b$passed)
      })

# 5. auto_drop = FALSE reports the failure without dropping.
a5 <- assess_calibration_curve(d2$matches, "M01", d2$meta, model_type = "linear",
                               auto_drop = FALSE)
check("auto_drop = FALSE drops nothing and does not pass",
      length(a5$dropped_levels) == 0 && isFALSE(a5$passed))

cat("\nAll calibration-acceptance checks passed.\n")
