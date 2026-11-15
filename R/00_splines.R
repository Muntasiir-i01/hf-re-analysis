# 00_splines.R — restricted cubic spline coding shared by 06 and 09 (source after 00_functions.R).
# 3 knots at the 10th/50th/90th percentiles (Harrell default), knot positions fixed from the full data (outcome-blind).
suppressPackageStartupMessages(library(Hmisc))

SPL <- c(age = "age_s", ejection_fraction = "ef_s", serum_creatinine = "sc_s", serum_sodium = "na_s",
         lcpk = "lcpk_s", plt100k = "plt_s")

spline_knots <- function(dat) setNames(lapply(names(SPL), function(v) quantile(dat[[v]], c(.1, .5, .9))), names(SPL))

add_rcs <- function(dat, var, knots, prefix) {
  b <- rcspline.eval(dat[[var]], knots = knots, inclx = TRUE)
  dat[[paste0(prefix, "1")]] <- b[, 1]; dat[[paste0(prefix, "2")]] <- b[, 2]; dat
}

prep_rcs <- function(dat, knots) {
  for (v in names(SPL)) dat <- add_rcs(dat, v, knots[[v]], SPL[[v]])
  dat$lsc <- log(dat$serum_creatinine); dat
}

spl_cols <- function(vars) unlist(lapply(vars, function(v) if (v %in% names(SPL)) paste0(SPL[[v]], 1:2) else v))

dev_sel_rcs <- function(selector, label) function(dat) {   # selection on linear terms, then flexible refit
  cols <- spl_cols(selector(dat)$vars); f <- fitcox(cols, dat); make_model(cols, coef(f), dat, label)
}

V3R <- spl_cols(c("age", "ejection_fraction", "serum_creatinine"))

# Final model (SAP §12 A5): BE11 selection (the pre-specified primary algorithm) -> spline refit -> uniform shrinkage.
# Simplified alternative: reconstructed submitted procedure (ORIG) -> spline refit.
FINAL_PROC  <- "BE11_rcs"
SIMPLE_PROC <- "ORIG_rcs"
SELECTOR    <- list(BE11_rcs = dev_BE11, ORIG_rcs = dev_ORIG)
LINEAR_OF   <- c(BE11_rcs = "BE11", ORIG_rcs = "ORIG")      # matching linear procedure in 04

# Explicit restricted cubic spline term (Hmisc::rcspline.eval, norm = 2) and spline columns for new patients
rcs_term <- function(x, k) {
  p3 <- function(z) pmax(z, 0)^3
  (p3(x - k[1]) - p3(x - k[2]) * (k[3] - k[1]) / (k[3] - k[2]) + p3(x - k[3]) * (k[2] - k[1]) / (k[3] - k[2])) / (k[3] - k[1])^2
}
prep_new <- function(dat, knots) {          # only the spline variables present in dat
  for (v in intersect(names(SPL), names(dat))) {
    dat[[paste0(SPL[[v]], "1")]] <- dat[[v]]; dat[[paste0(SPL[[v]], "2")]] <- rcs_term(dat[[v]], knots[[v]])
  }
  dat
}

# Shrunken model for a selection-then-spline procedure: full-data fit, coefficients multiplied by the full-process
# optimism-corrected calibration slope of that procedure, baseline cumulative hazard re-estimated.
M_ALL <- c("C", "slope", "OE", "Brier", "IPA", "ICI", "NB10", "NB20", "NB30")
grab_proc <- function(res, p, what) t(sapply(res, function(r) if (is.null(r[[p]])) rep(NA_real_, length(M_ALL)) else r[[p]][[what]][M_ALL]))
shrunk_model <- function(proc, rb, dat) {
  m <- rb$apparent[[proc]]$model
  s <- 1 - mean(grab_proc(rb$res, proc, "boot")[, "slope"] - grab_proc(rb$res, proc, "orig")[, "slope"], na.rm = TRUE)
  list(label = paste0(proc, "_shrunk"), vars = m$vars, beta_unshrunk = m$beta, beta = s * m$beta,
       logH0 = baseline_S0(s * lp_of(m, dat), dat), shrink = s, knots = rb$knots)
}
