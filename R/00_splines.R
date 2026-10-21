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
