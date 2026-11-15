# 10_final_model_checks.R — robustness checks for the final model (FINAL_PROC: BE11 selection -> spline refit ->
# shrinkage; the S1/S3/S5/S6/S7 checks of 07 were run on the linear models), plus the optimism of choosing between the
# linear and spline forms.
# Reads output/final_flexible_model.rds (08), output/bootstrap_B1000.rds (04), output/bootstrap_rcs_B1000.rds (06).
source("R/00_functions.R"); source("R/00_splines.R")
d    <- load_data()
FLEX <- readRDS("output/final_flexible_model.rds")
bt   <- readRDS("output/bootstrap_B1000.rds"); rb <- readRDS("output/bootstrap_rcs_B1000.rds")
KN   <- rb$knots; d <- prep_rcs(d, KN)
M    <- c("C", "slope", "OE", "Brier", "IPA", "ICI", "NB10", "NB20", "NB30")
sink("output/10_final_model_checks.txt", split = TRUE)
VF <- FLEX$vars; r_all <- risk_at(FLEX, d)
cat("Final model terms:", VF, "\n")
cat(sprintf("Final model (shrinkage %.3f): apparent C %.3f, mean predicted 100-d risk %.4f, KM %.4f\n",
            FLEX$shrink, perf(FLEX, d)[["C"]], mean(r_all), km_risk(d, T_PRI)))

# ---- A. sensitivity: suspected placeholder creatinine values, and LVEF < 50% only ----
# (i) the final model evaluated in the subset; (ii) the spline model refitted in the subset (same knots, same shrinkage),
# compared with the final model by its predictions for the patients in the subset (no extrapolation)
subset_check <- function(keep, label) {
  ds <- d[keep, ]
  p  <- perf(FLEX, ds)
  f  <- fitcox(VF, ds)
  refit <- list(vars = VF, beta = FLEX$shrink * coef(f), logH0 = baseline_S0(FLEX$shrink * lp_of(list(vars = VF, beta = coef(f)), ds), ds))
  dr <- risk_at(refit, ds) - risk_at(FLEX, ds)
  data.frame(analysis = label, n = nrow(ds), deaths = sum(ds$DEATH_EVENT), C_final_model = p[["C"]], OE_final_model = p[["OE"]],
             ICI_final_model = p[["ICI"]], C_refit = perf(refit, ds)[["C"]], refit_vs_final_cor = cor(risk_at(refit, ds), risk_at(FLEX, ds)),
             refit_vs_final_median_abs_diff = median(abs(dr)), refit_vs_final_max_abs_diff = max(abs(dr)))
}
sens <- rbind(subset_check(rep(TRUE, nrow(d)), "All patients"),
              subset_check(!d$sc_ph, "Excluding creatinine 1.18 / 1.83 (n = 19)"),
              subset_check(d$ejection_fraction < 50, "LVEF < 50% only"))
cat("\n== A. Sensitivity of the final model (100 days; refit = same spline terms and shrinkage, refitted in the subset) ==\n")
print(transform(sens, C_final_model = round(C_final_model, 3), OE_final_model = round(OE_final_model, 3),
                ICI_final_model = round(ICI_final_model, 4), C_refit = round(C_refit, 3), refit_vs_final_cor = round(refit_vs_final_cor, 4),
                refit_vs_final_median_abs_diff = round(refit_vs_final_median_abs_diff, 4),
                refit_vs_final_max_abs_diff = round(refit_vs_final_max_abs_diff, 4)), row.names = FALSE)
write.csv(sens, "output/TS7_final_model_sensitivity.csv", row.names = FALSE)

# ---- A2. LVEF above the last knot (60%): sensitivity with LVEF truncated at 60% ----
# With 3 knots the spline is linear beyond 60%, and the fitted slope there is positive. Few patients inform it.
d_c <- d; d_c$ejection_fraction <- pmin(d$ejection_fraction, 60); d_c <- prep_new(d_c, KN)
f_c <- fitcox(VF, d_c)
m_c <- list(vars = VF, beta = FLEX$shrink * coef(f_c), logH0 = baseline_S0(FLEX$shrink * lp_of(list(vars = VF, beta = coef(f_c)), d_c), d_c))
dr_c <- risk_at(m_c, d_c) - r_all; hi_ef <- d$ejection_fraction > 60
cat(sprintf("\n== A2. LVEF > 60%%: %d patients (%d deaths; %d deaths by 100 days). LVEF >= 50%%: %d patients ==\n", sum(hi_ef), sum(d$DEATH_EVENT[hi_ef]),
            sum(d$DEATH_EVENT[hi_ef] == 1 & d$time[hi_ef] <= T_PRI), sum(d$ejection_fraction >= 50)))
cat(sprintf("Model refitted with LVEF truncated at 60%% (same knots, same shrinkage): apparent C %.3f (final model %.3f); AIC %.1f (final model %.1f)\n",
            perf(m_c, d_c)[["C"]], perf(FLEX, d)[["C"]], AIC(f_c), AIC(fitcox(VF, d))))
cat(sprintf("Change in predicted 100-d risk, LVEF <= 60%% (n = %d): median %.4f, max %.4f ; LVEF > 60%% (n = %d): %s\n", sum(!hi_ef),
            median(abs(dr_c[!hi_ef])), max(abs(dr_c[!hi_ef])), sum(hi_ef), paste(sprintf("%+.3f", dr_c[hi_ef]), collapse = " ")))
ref <- data.frame(age = 65, serum_creatinine = 1.2, high_blood_pressure = 0, ejection_fraction = c(30, 40, 50, 60, 70, 80))
ref_c <- transform(ref, ejection_fraction = pmin(ejection_fraction, 60))
shape <- data.frame(LVEF = ref$ejection_fraction, risk100_final_model = round(100 * risk_at(FLEX, prep_new(ref, KN)), 1),
                    risk100_LVEF_truncated_60 = round(100 * risk_at(m_c, prep_new(ref_c, KN)), 1))
cat("Predicted 100-d risk (%) by LVEF, age 65, creatinine 1.2, no high blood pressure:\n"); print(shape, row.names = FALSE)
write.csv(shape, "output/TS10_lvef_shape.csv", row.names = FALSE)

# ---- B. proportional hazards for the spline model (each variable tested jointly over its 2 spline terms) ----
stopifnot(identical(VF, c("age_s1", "age_s2", "ef_s1", "ef_s2", "high_blood_pressure", "sc_s1", "sc_s2")))
ph_fit <- function(dat) coxph(Surv(time, DEATH_EVENT) ~ cbind(age_s1, age_s2) + cbind(ef_s1, ef_s2) + high_blood_pressure + cbind(sc_s1, sc_s2),
                              data = dat, ties = "efron")
fph <- ph_fit(d); stopifnot(max(abs(unname(coef(fph)) - unname(coef(fitcox(VF, d))))) < 1e-10)
relabel <- function(z) { rownames(z$table) <- c("age", "ejection_fraction", "high_blood_pressure", "serum_creatinine", "GLOBAL"); z }
cat("\n== B. Proportional hazards, final model (2 df per spline variable) ==\n")
cat("cox.zph, transform = 'km':\n"); print(relabel(cox.zph(fph, transform = "km")))
cat("cox.zph, transform = 'identity' (days):\n"); print(relabel(cox.zph(fph, transform = "identity")))
d100 <- transform(d, time = pmin(time, T_PRI), DEATH_EVENT = DEATH_EVENT * (time <= T_PRI))
cat(sprintf("Administratively censored at 100 days (deaths = %d), transform = 'km':\n", sum(d100$DEATH_EVENT)))
print(relabel(cox.zph(ph_fit(d100), transform = "km")))

# ---- C. influence: dfbetas of the spline model, and the effect of the most influential patients on predictions ----
fsp <- fitcox(VF, d); dfb <- residuals(fsp, type = "dfbetas"); colnames(dfb) <- VF
thr <- 2 / sqrt(nrow(d)); mx <- apply(abs(dfb), 1, max)
cat(sprintf("\n== C. Influence, final model: obs with any |dfbetas| > 2/sqrt(n) (%.3f): %d ; max |dfbetas| = %.3f ==\n", thr, sum(mx > thr), max(mx)))
top <- order(-mx)[1:5]
print(cbind(row = top, round(dfb[top, ], 3), d[top, c("time", "DEATH_EVENT", "age", "ejection_fraction", "serum_creatinine", "high_blood_pressure")]), row.names = FALSE)
f5 <- fitcox(VF, d[-top, ])
m5 <- list(vars = VF, beta = FLEX$shrink * coef(f5), logH0 = baseline_S0(FLEX$shrink * lp_of(list(vars = VF, beta = coef(f5)), d[-top, ]), d[-top, ]))
d5 <- risk_at(m5, d) - r_all
cat(sprintf("Without the 5 most influential patients: predicted 100-d risk changes by median %.4f, 90th pct %.4f, max %.4f (absolute)\n",
            median(abs(d5)), quantile(abs(d5), 0.9), max(abs(d5))))
dev <- residuals(fsp, type = "deviance")
cat(sprintf("Deviance residuals: |r| > 2: %d ; |r| > 3: %d ; max r = %.3f\n", sum(abs(dev) > 2), sum(abs(dev) > 3), max(dev)))

# ---- D. 200-day exploratory performance of the final model ----
r200 <- risk_at(FLEX, d, T_EXP); O200 <- km_risk(d, T_EXP)
bs <- brier_ipcw(r200, d, T_EXP); bs0 <- brier_ipcw(rep(O200, nrow(d)), d, T_EXP)
cat(sprintf("\n== D. 200 days (exploratory), final model, apparent: n at risk %d; KM risk %.3f; mean predicted %.3f; O/E %.3f; IPA %.3f; ICI %.3f ==\n",
            sum(d$time >= T_EXP), O200, mean(r200), O200 / mean(r200), 1 - bs / bs0, smooth_cal(r200, d, T_EXP)$ICI))

# ---- E. optimism of choosing between the linear and spline forms (meta-procedure) ----
# In each replicate: selection (BE11 for the final model), then the spline refit is kept if it improves on the linear refit
# by a likelihood-ratio test at p < 0.05 (the S4 rule that prompted the change; in the full data the spline form is kept).
# The performance of the chosen form is taken from the saved replicates of 04 (linear) and 06 (spline), which used the same
# bootstrap samples.
set.seed(SEED); IDX <- replicate(bt$B, sample(nrow(d), replace = TRUE)); stopifnot(identical(IDX, bt$IDX))
choose_spline <- function(dat) {
  v <- SELECTOR[[FINAL_PROC]](dat)$vars; fl <- fitcox(v, dat); fs <- fitcox(spl_cols(v), dat)
  df <- length(coef(fs)) - length(coef(fl))
  df > 0 && pchisq(2 * (fs$loglik[2] - fl$loglik[2]), df, lower.tail = FALSE) < 0.05
}
stopifnot(choose_spline(d))
pick <- unlist(boot_lapply(seq_len(bt$B), function(b) choose_spline(d[IDX[, b], ])))
cat(sprintf("\n== E. Linear-vs-spline choice repeated in each replicate: spline form chosen in %.1f%% of %d replicates ==\n", 100 * mean(pick), length(pick)))
g <- function(res, p, what) t(sapply(res, function(r) if (is.null(r[[p]])) rep(NA_real_, length(M)) else r[[p]][[what]][M]))
LIN <- LINEAR_OF[[FINAL_PROC]]
bb <- g(rb$res, FINAL_PROC, "boot"); bb[!pick, ] <- g(bt$res, LIN, "boot")[!pick, ]
oo <- g(rb$res, FINAL_PROC, "orig"); oo[!pick, ] <- g(bt$res, LIN, "orig")[!pick, ]
app <- rb$apparent[[FINAL_PROC]]$perf[M]
opt_meta <- colMeans(bb - oo, na.rm = TRUE)
opt_rcs  <- colMeans(g(rb$res, FINAL_PROC, "boot") - g(rb$res, FINAL_PROC, "orig"), na.rm = TRUE)
meta <- data.frame(metric = M, apparent = app, optimism_spline_only = opt_rcs, corrected_spline_only = app - opt_rcs,
                   optimism_with_choice = opt_meta, corrected_with_choice = app - opt_meta, row.names = NULL)
print(transform(meta, apparent = round(apparent, 3), optimism_spline_only = round(optimism_spline_only, 3),
                corrected_spline_only = round(corrected_spline_only, 3), optimism_with_choice = round(optimism_with_choice, 3),
                corrected_with_choice = round(corrected_with_choice, 3)), row.names = FALSE)
write.csv(meta, "output/TS8_optimism_with_form_choice.csv", row.names = FALSE)
cat("Note: selection uses BE11, the algorithm pre-specified in the SAP; no choice between selection rules is involved.\n")
sink()
