# 07_sensitivity.R — SAP §6: S1 placeholder exclusion, S2 multiple imputation, S3 LVEF<50 only,
# S4 RCS functional form, S5 influence, S6 proportional hazards, S7 200-day exploratory
source("R/00_functions.R"); source("R/00_splines.R")
suppressPackageStartupMessages({ library(mice); library(ggplot2) })
d <- load_data()
FIN <- readRDS("output/final_models.rds")
V3 <- c("age", "ejection_fraction", "serum_creatinine"); V4 <- c(V3, "high_blood_pressure")
sink("output/07_sensitivity.txt", split = TRUE)
hr <- function(f) { s <- summary(f); round(cbind(HR = s$conf.int[, 1], lo = s$conf.int[, 3], hi = s$conf.int[, 4], p = s$coefficients[, 5]), 3) }
cidx <- function(f) round(concordance(f)$concordance, 3)

sens_fit <- function(dat, label) {
  out <- lapply(list(M3 = V3, M4 = V4), function(v) { f <- fitcox(v, dat); list(hr = hr(f), C = cidx(f)) })
  cat(sprintf("\n-- %s: n=%d, deaths=%d --\n", label, nrow(dat), sum(dat$DEATH_EVENT)))
  for (nm in names(out)) { cat(nm, " C =", out[[nm]]$C, "\n"); print(out[[nm]]$hr) }
  cat("BE11 selects:", paste(dev_BE11(dat)$vars, collapse = " + "), " | ORIG selects:", paste(dev_ORIG(dat)$vars, collapse = " + "), "\n")
  invisible(out)
}
cat("== S0 reference: full data ==\n"); ref <- sens_fit(d, "Primary (all 299)")
cat("\n== S1: exclude 19 serum-creatinine placeholder rows (1.18 / 1.83) ==\n"); s1 <- sens_fit(d[!d$sc_ph, ], "S1")
cat("\n== S3: LVEF < 50% only ==\n"); s3 <- sens_fit(d[d$ejection_fraction < 50, ], "S3")

cat("\n== S2: placeholders set to missing, multiple imputation (m = 20, PMM; event + Nelson-Aalen) ==\n")
dm <- d[, c("time", "DEATH_EVENT", CANDS, "creatinine_phosphokinase", "platelets")]
dm$serum_creatinine[d$sc_ph] <- NA; dm$lcpk[d$cpk_ph] <- NA; dm$plt100k[d$plt_ph] <- NA
dm$creatinine_phosphokinase <- NULL; dm$platelets <- NULL
dm$NA_haz <- nelsonaalen(dm, time, DEATH_EVENT)
meth <- make.method(dm); meth[c("time", "DEATH_EVENT", "NA_haz")] <- ""
pred <- make.predictorMatrix(dm); pred[, "time"] <- 0
imp <- mice(dm, m = 20, method = meth, predictorMatrix = pred, seed = SEED, printFlag = FALSE)
for (v in list(M3 = V3, M4 = V4)) {
  fit <- with(imp, coxph(as.formula(paste("Surv(time, DEATH_EVENT) ~", paste(v, collapse = "+")))))
  ps <- summary(pool(fit), conf.int = TRUE, exponentiate = TRUE)
  print(data.frame(term = ps$term, HR = round(ps$estimate, 3), lo = round(ps[["2.5 %"]], 3), hi = round(ps[["97.5 %"]], 3), p = round(ps$p.value, 4)))
}

cat("\n== S4: functional form — restricted cubic splines (3 knots) ==\n")
dd <- datadist(d[, c("age", "ejection_fraction", "serum_creatinine", "high_blood_pressure")]); options(datadist = "dd")
for (spec in list(M3 = "rcs(age,3) + rcs(ejection_fraction,3) + rcs(serum_creatinine,3)",
                  M4 = "rcs(age,3) + rcs(ejection_fraction,3) + rcs(serum_creatinine,3) + high_blood_pressure")) {
  f_rcs <- cph(as.formula(paste("Surv(time, DEATH_EVENT) ~", spec)), data = d, x = TRUE, y = TRUE)
  print(anova(f_rcs))
  lin <- cph(as.formula(paste("Surv(time, DEATH_EVENT) ~", gsub("rcs\\(([a-z_]+),3\\)", "\\1", spec))), data = d, x = TRUE, y = TRUE)
  cat(sprintf("AIC linear %.1f vs RCS %.1f\n", AIC(lin), AIC(f_rcs)))
}
f_log <- fitcox(c("age", "ejection_fraction", "lsc"), transform(d, lsc = log(serum_creatinine)))
cat(sprintf("M3 with log(SC): AIC %.1f vs linear SC %.1f; C %.3f\n", AIC(f_log), AIC(fitcox(V3, d)), cidx(f_log)))
# partial effects in the final model's specification (splines for age, LVEF, SC; adjusted for high blood pressure)
f_rcs3 <- cph(Surv(time, DEATH_EVENT) ~ rcs(age, 3) + rcs(ejection_fraction, 3) + rcs(serum_creatinine, 3) + high_blood_pressure, data = d, x = TRUE, y = TRUE)
pe <- rbind(cbind(var = "Age (years)", as.data.frame(Predict(f_rcs3, age, ref.zero = TRUE))[, c("age", "yhat", "lower", "upper")] |> setNames(c("x", "yhat", "lower", "upper"))),
            cbind(var = "LVEF (%)", as.data.frame(Predict(f_rcs3, ejection_fraction, ref.zero = TRUE))[, c("ejection_fraction", "yhat", "lower", "upper")] |> setNames(c("x", "yhat", "lower", "upper"))),
            cbind(var = "Serum creatinine (mg/dL)", as.data.frame(Predict(f_rcs3, serum_creatinine, ref.zero = TRUE))[, c("serum_creatinine", "yhat", "lower", "upper")] |> setNames(c("x", "yhat", "lower", "upper"))))
p <- ggplot(pe, aes(x, yhat)) + geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#2a78d6", alpha = 0.15) +
  geom_line(colour = "#2a78d6", linewidth = 1) + geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
  facet_wrap(~var, scales = "free_x") + labs(x = NULL, y = "Log relative hazard (95% CI)",
  title = "Restricted cubic splines (3 knots): final model, adjusted for high blood pressure") + theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank())
ggsave("output/FigS_rcs_partial_effects.png", p, width = 9, height = 3.6, dpi = 300)

cat("\n== S5: influence diagnostics ==\n")
for (v in list(M3 = V3, M4 = V4)) {
  f <- fitcox(v, d); dfb <- residuals(f, type = "dfbetas"); colnames(dfb) <- v
  thr <- 2 / sqrt(nrow(d)); mx <- apply(abs(dfb), 1, max)
  cat(sprintf("%s: obs with any |dfbetas| > 2/sqrt(n) (%.3f): %d ; max |dfbetas| = %.3f\n", paste(v, collapse = "+"), thr, sum(mx > thr), max(mx)))
  top <- order(-mx)[1:5]; print(cbind(row = top, round(dfb[top, , drop = FALSE], 3), d[top, c("time", "DEATH_EVENT", v)]))
  f2 <- fitcox(v, d[-top, ]); cat("HRs without 5 most influential obs:\n"); print(hr(f2))
  dev <- residuals(f, type = "deviance")
  cat(sprintf("deviance residuals: |r|>=2: %d ; |r|>=3: %d ; max r = %.3f\n", sum(abs(dev) >= 2), sum(abs(dev) >= 3), max(dev)))
}

# Fig S2 (revised): deviance residuals against follow-up time, submitted linear model and final model
dfl <- prep_rcs(d, spline_knots(d))
dev_df <- rbind(
  data.frame(model = "A. Linear 3-variable (submitted)", time = d$time, event = d$DEATH_EVENT,
             r = residuals(fitcox(V3, d), type = "deviance")),
  data.frame(model = "B. Final model (splines + high blood pressure, unshrunk fit)", time = d$time, event = d$DEATH_EVENT,
             r = residuals(fitcox(spl_cols(SELECTOR[[FINAL_PROC]](d)$vars), dfl), type = "deviance")))
cat("\nFig S2 counts (strictly outside the reference lines):\n")
for (m in unique(dev_df$model)) { r <- dev_df$r[dev_df$model == m]
  cat(sprintf("%s: |r| > 2: %d (%.1f%%) ; |r| > 3: %d ; max r = %.3f ; min r = %.3f\n",
              m, sum(abs(r) > 2), 100 * mean(abs(r) > 2), sum(abs(r) > 3), max(r), min(r))) }
p <- ggplot(dev_df, aes(time, r, colour = factor(event, levels = 0:1, labels = c("Censored", "Died")))) +
  geom_hline(yintercept = 0, colour = "grey55") +
  geom_hline(yintercept = c(-2, 2), linetype = 2, colour = "grey55") +
  geom_hline(yintercept = c(-3, 3), linetype = 3, colour = "grey30") +
  geom_point(size = 1.3, alpha = 0.8) + facet_wrap(~model) +
  scale_colour_manual(values = c(Censored = "#2a78d6", Died = "#e34948")) +
  labs(x = "Follow-up time (days)", y = "Deviance residual", colour = NULL,
       title = "Deviance residuals (dashed: ±2; dotted: ±3)") +
  theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
ggsave("output/FigS2_deviance_residuals.png", p, width = 9, height = 4.4, dpi = 300)

cat("\n== S6: proportional hazards ==\n")
for (v in list(M3 = V3, M4 = V4)) {
  f <- fitcox(v, d)
  cat("cox.zph, transform = 'km' (default):\n"); print(cox.zph(f, transform = "km"))
  cat("cox.zph, transform = 'identity' (days):\n"); print(cox.zph(f, transform = "identity"))
}
ftt <- coxph(Surv(time, DEATH_EVENT) ~ age + serum_creatinine + ejection_fraction + tt(ejection_fraction), data = d,
             tt = function(x, t, ...) x * log(t))
cat("LVEF x log(time):\n"); print(round(summary(ftt)$coefficients, 4))
d100 <- transform(d, time = pmin(time, 100), DEATH_EVENT = DEATH_EVENT * (time <= 100))
cat(sprintf("\n0-100-day administratively censored data: deaths = %d\n", sum(d100$DEATH_EVENT)))
for (v in list(M3 = V3, M4 = V4)) { f <- fitcox(v, d100); cat("C =", cidx(f), "\n"); print(hr(f)); print(cox.zph(f)) }
png("output/FigS_schoenfeld_days.png", width = 2400, height = 800, res = 200); par(mfrow = c(1, 3))
z <- cox.zph(fitcox(V3, d), transform = "identity")
for (i in 1:3) { plot(z[i], resid = TRUE, se = TRUE, xlab = "Follow-up time (days)", main = c("Age", "LVEF", "Serum creatinine")[i]); abline(h = coef(fitcox(V3, d))[i], lty = 3, col = "grey50") }
dev.off()

cat("\n== S7: 200-day exploratory performance (apparent, final shrunken models) ==\n")
for (nm in names(FIN)) {
  f <- FIN[[nm]]; r <- risk_at(f, d, 200); O <- km_risk(d, 200)
  bs <- brier_ipcw(r, d, 200); bs0 <- brier_ipcw(rep(O, nrow(d)), d, 200)
  sc <- smooth_cal(r, d, 200)
  cat(sprintf("%s: n at risk 200 d = %d; KM risk = %.3f; mean predicted = %.3f; O/E = %.3f; IPA = %.3f; ICI = %.3f\n",
              nm, sum(d$time >= 200), O, mean(r), O / mean(r), 1 - bs / bs0, sc$ICI))
}
cat("\n== S8: collinearity (variance inflation factors, linear terms) ==\n")
cat("VIFs describe linear collinearity among model terms only; they say nothing about biological independence or interactions.\n")
for (nm in c("M3", "M4", "FULL11")) {
  v <- list(M3 = V3, M4 = V4, FULL11 = CANDS)[[nm]]
  vf <- rms::vif(cph(reformulate(v, SURV), data = d))
  cat(sprintf("%s: %s (max %.2f)\n", nm, paste(sprintf("%s %.2f", names(vf), vf), collapse = "; "), max(vf)))
}
sink()
