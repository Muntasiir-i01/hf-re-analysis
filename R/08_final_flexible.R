# 08_final_flexible.R — final model (SAP §12 A5): BE11 selection -> RCS refit -> uniform shrinkage.
# Also the simplified 3-variable alternative (reconstructed submitted procedure -> RCS refit -> shrinkage).
# Explicit formula, worked examples, risk groups, calibration, DCA, KM figure.
source("R/00_functions.R"); source("R/00_splines.R")
suppressPackageStartupMessages(library(ggplot2))
d0 <- load_data()
rb <- readRDS("output/bootstrap_rcs_B1000.rds"); bt <- readRDS("output/bootstrap_B1000.rds")
FIN <- readRDS("output/final_models.rds")
KN <- rb$knots
d  <- prep_rcs(d0, KN)
sink("output/08_final_flexible.txt", split = TRUE)

# explicit restricted cubic spline term (00_splines.R) against Hmisc::rcspline.eval
for (v in c("age", "ejection_fraction", "serum_creatinine")) {
  ref <- rcspline.eval(d0[[v]], knots = KN[[v]], inclx = TRUE)[, 2]
  stopifnot(max(abs(ref - rcs_term(d0[[v]], KN[[v]]))) < 1e-10)
}
cat("Explicit spline term matches Hmisc::rcspline.eval: PASS\n")

FLEX  <- shrunk_model(FINAL_PROC, rb, d)      # final model
FLEX3 <- shrunk_model(SIMPLE_PROC, rb, d)     # simplified alternative
VF <- FLEX$vars
cat("\nFinal model:", FINAL_PROC, "| terms:", VF, "\n")
cat("Simplified alternative:", SIMPLE_PROC, "| terms:", FLEX3$vars, "\n")
stopifnot(setequal(VF, c(V3R, "high_blood_pressure")), setequal(FLEX3$vars, V3R))   # the formula below assumes these terms

show_model <- function(m, title) {
  f <- fitcox(m$vars, d); stopifnot(max(abs(coef(f) - m$beta_unshrunk)) < 1e-10)
  cat(sprintf("\n== %s: uniform shrinkage factor (full-process corrected slope) %.3f ==\n", title, m$shrink))
  print(data.frame(term = m$vars, beta = round(m$beta_unshrunk, 5), beta_shrunk = round(m$beta, 5), se = round(sqrt(diag(vcov(f))), 5)), row.names = FALSE)
  lpbar <- mean(lp_of(m, d))
  cat(sprintf("log H0(100) at LP = 0: %.6f  -> S0(100) = %.6f ; mean LP = %.5f ; S(100) at mean LP = %.4f\n",
              m$logH0[["t100"]], S0_of(m), lpbar, exp(-exp(m$logH0[["t100"]] + lpbar))))
  cat(sprintf("mean predicted 100-d risk %.4f vs KM %.4f\n", mean(risk_at(m, d)), km_risk(d, 100)))
}
show_model(FLEX, "FINAL MODEL (age, LVEF, serum creatinine as 3-knot splines; high blood pressure)")
hb <- fitcox(VF, d); sh <- summary(hb)$conf.int["high_blood_pressure", ]
cat(sprintf("High blood pressure in the final model (unshrunk): HR %.2f (95%% CI %.2f-%.2f), p = %.3f ; shrunken HR %.2f\n",
            sh[1], sh[3], sh[4], summary(hb)$coefficients["high_blood_pressure", 5], exp(FLEX$beta[["high_blood_pressure"]])))
show_model(FLEX3, "SIMPLIFIED ALTERNATIVE (age, LVEF, serum creatinine as 3-knot splines)")
cat("\nKnots: age", KN$age, "| LVEF", KN$ejection_fraction, "| SC", KN$serum_creatinine, "\n")
saveRDS(FLEX, "output/final_flexible_model.rds"); saveRDS(FLEX3, "output/simplified_flexible_model.rds")
spec <- rbind(data.frame(model = "final", term = FLEX$vars, beta_unshrunk = FLEX$beta_unshrunk, beta_shrunk = FLEX$beta),
              data.frame(model = "simplified", term = FLEX3$vars, beta_unshrunk = FLEX3$beta_unshrunk, beta_shrunk = FLEX3$beta))
spec$shrinkage <- ifelse(spec$model == "final", FLEX$shrink, FLEX3$shrink)
spec$logH0_100 <- ifelse(spec$model == "final", FLEX$logH0[["t100"]], FLEX3$logH0[["t100"]])
spec$logH0_200 <- ifelse(spec$model == "final", FLEX$logH0[["t200"]], FLEX3$logH0[["t200"]])
write.csv(spec, "output/T5_model_specification.csv", row.names = FALSE)
write.csv(data.frame(variable = c("age", "ejection_fraction", "serum_creatinine"),
                     t(sapply(c("age", "ejection_fraction", "serum_creatinine"), function(v) KN[[v]]))),
          "output/T5_knots.csv", row.names = FALSE)

# Reference patient: age 60, LVEF 40, SC 1.0, no high blood pressure
refp <- prep_new(data.frame(age = 60, ejection_fraction = 40, serum_creatinine = 1.0, high_blood_pressure = 0), KN)
lp_ref <- lp_of(FLEX, refp); S_ref <- exp(-exp(FLEX$logH0[["t100"]] + lp_ref))
cat(sprintf("\nReference patient (60 y, LVEF 40%%, SC 1.0, no HBP), final model: LP = %.5f, S(100) = %.4f, risk = %.1f%%\n", lp_ref, S_ref, 100 * (1 - S_ref)))

ex <- data.frame(patient = c("A", "B", "C", "D"), age = c(55, 60, 70, 65), serum_creatinine = c(1.0, 1.5, 2.5, 2.0),
                 ejection_fraction = c(50, 35, 25, 30), high_blood_pressure = c(0, 1, 1, 0))
exd <- prep_new(ex, KN)
ex$LP_final <- round(lp_of(FLEX, exd), 4); ex$risk100_final <- round(100 * risk_at(FLEX, exd), 1)
ex$risk100_simplified <- round(100 * risk_at(FLEX3, exd), 1)
ex$risk100_linear_BE11 <- round(100 * risk_at(FIN$BE11, ex), 1)
for (m in list(FLEX, FLEX3)) {              # independent check: survfit(newdata=) on the offset model
  tmp <- data.frame(time = d$time, DEATH_EVENT = d$DEATH_EVENT, lp = lp_of(m, d))
  of <- coxph(Surv(time, DEATH_EVENT) ~ lp, data = tmp, init = 1, control = coxph.control(iter.max = 0))
  chk <- 1 - as.numeric(summary(survfit(of, newdata = data.frame(lp = lp_of(m, exd))), times = 100)$surv)
  stopifnot(max(abs(chk - risk_at(m, exd))) < 1e-8)
}
cat("\nWorked examples (100-day risk %, verified vs survfit):\n"); print(ex, row.names = FALSE)
write.csv(ex, "output/T5b_worked_examples_flexible.csv", row.names = FALSE)

# risk groups (final model)
lp <- lp_of(FLEX, d); cut3 <- quantile(lp, c(1/3, 2/3)); g <- cut(lp, c(-Inf, cut3, Inf), labels = c("Low", "Intermediate", "High"))
r <- risk_at(FLEX, d); r3 <- risk_at(FLEX3, d)
km <- summary(survfit(Surv(time, DEATH_EVENT) ~ g, data = d), times = 100, extend = TRUE)
hrg <- summary(coxph(Surv(time, DEATH_EVENT) ~ g, data = d))$conf.int
rg <- data.frame(group = levels(g), n = as.vector(table(g)), deaths_total = as.vector(tapply(d$DEATH_EVENT, g, sum)),
  n_at_risk_100 = km$n.risk, KM_risk100 = round(100 * (1 - km$surv), 1), KM_lo = round(100 * (1 - km$upper), 1),
  KM_hi = round(100 * (1 - km$lower), 1), mean_pred_risk100 = round(100 * tapply(r, g, mean), 1),
  pred_range = sapply(levels(g), function(l) sprintf("%.1f-%.1f", 100 * min(r[g == l]), 100 * max(r[g == l]))),
  HR = c(1, round(hrg[, 1], 2)), HR_lo = c(NA, round(hrg[, 3], 2)), HR_hi = c(NA, round(hrg[, 4], 2)))
cat("\nRisk groups (final model, tertiles of predicted risk; illustrative, data-derived):\n"); print(rg, row.names = FALSE)
write.csv(rg, "output/T8b_risk_groups_flexible.csv", row.names = FALSE)

# DCA (apparent, exploratory). Reported range: the pre-specified 10-30% (SAP §5, §11 A4).
pts <- seq(0.01, 0.99, by = 0.01)
dca <- data.frame(threshold = pts, treat_all = sapply(pts, function(p) nb_treat_all(d, 100, p)), treat_none = 0,
  final = sapply(pts, function(p) net_benefit(r, d, 100, p)),
  simplified = sapply(pts, function(p) net_benefit(r3, d, 100, p)),
  ahmad = sapply(pts, function(p) net_benefit(risk_at(bt$apparent$AHMAD$model, d0), d0, 100, p)),
  n_above_threshold_final = sapply(pts, function(p) sum(r >= p)))
write.csv(dca, "output/T7b_dca_flexible.csv", row.names = FALSE)
in_range <- dca$threshold >= 0.10 - 1e-9 & dca$threshold <= 0.30 + 1e-9
for (nm in c("final", "simplified", "ahmad"))
  cat(sprintf("DCA %-10s within 10-30%%: NB > treat-all at %d of %d thresholds; NB > 0 at %d of %d\n", nm,
              sum(dca[[nm]][in_range] > dca$treat_all[in_range] + 1e-12), sum(in_range), sum(dca[[nm]][in_range] > 1e-12), sum(in_range)))
cat("NB at 10/20/30% (apparent):\n"); print(round(dca[round(dca$threshold, 2) %in% c(0.1, 0.2, 0.3), ], 4), row.names = FALSE)
cat("Patients with predicted risk above 40/50/60% (final model):", sum(r >= .4), sum(r >= .5), sum(r >= .6), "\n")
nbm <- c("NB10", "NB20", "NB30")
for (p in c(FINAL_PROC, SIMPLE_PROC)) {
  bb <- grab_proc(rb$res, p, "boot"); oo <- grab_proc(rb$res, p, "orig")
  cat(sprintf("Optimism-corrected NB 10/20/30%% (%s procedure, bootstrap): %s\n", p,
              paste(round(rb$apparent[[p]]$perf[nbm] - colMeans(bb[, nbm] - oo[, nbm], na.rm = TRUE), 4), collapse = " ")))
}

# Figures
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
sc1 <- smooth_cal(r, d, 100); sc2 <- smooth_cal(r3, d, 100)
dec <- cut(r, quantile(r, seq(0, 1, .1)), include.lowest = TRUE)      # grouped KM points (deciles) for reference
pts_df <- do.call(rbind, lapply(levels(dec), function(l) { i <- dec == l
  data.frame(pred = mean(r[i]), obs = km_risk(d[i, ], 100)) }))
cal <- rbind(data.frame(model = "Final model (shrunken)", pred = sc1$pred, obs = sc1$obs),
             data.frame(model = "Simplified 3-variable (shrunken)", pred = sc2$pred, obs = sc2$obs))
p1 <- ggplot(cal[order(cal$pred), ], aes(pred, obs, colour = model)) + geom_abline(linetype = 2, colour = "grey60") +
  geom_line(linewidth = 1) + geom_point(data = pts_df, aes(pred, obs), inherit.aes = FALSE, colour = "#2a78d6", size = 2) +
  geom_rug(data = data.frame(pred = r), aes(x = pred), inherit.aes = FALSE, sides = "b", alpha = 0.25) +
  scale_colour_manual(values = c("#2a78d6", "#eb6834")) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Predicted 100-day mortality risk", y = "Observed 100-day risk", colour = NULL,
       title = "Calibration at 100 days (apparent)", subtitle = sprintf("Smoothed curves; dots = KM risk by decile (final model).\nICI final %.3f, simplified %.3f", sc1$ICI, sc2$ICI)) + th
ggsave("output/Fig_calibration_final.png", p1, width = 6.2, height = 6.6, dpi = 300)
dl <- reshape(dca[, c("threshold", "treat_all", "treat_none", "final", "simplified", "ahmad")], direction = "long",
              varying = c("treat_all", "treat_none", "final", "simplified", "ahmad"), v.names = "nb",
              timevar = "s", times = c("Treat all", "Treat none", "Final model", "Simplified 3-variable", "Ahmad reconstructed"))
p2 <- ggplot(dl, aes(threshold, nb, colour = s, linetype = s)) + annotate("rect", xmin = .1, xmax = .3, ymin = -Inf, ymax = Inf, alpha = .07) +
  geom_line(linewidth = 0.9) + coord_cartesian(xlim = c(0, 0.6), ylim = c(-0.03, 0.27)) +
  scale_colour_manual(values = c("Treat all" = "grey50", "Treat none" = "grey20", "Final model" = "#2a78d6", "Simplified 3-variable" = "#eb6834", "Ahmad reconstructed" = "#1baf7a")) +
  scale_linetype_manual(values = c("Treat all" = 2, "Treat none" = 3, "Final model" = 1, "Simplified 3-variable" = 1, "Ahmad reconstructed" = 4)) +
  labs(x = "Threshold probability of 100-day death", y = "Net benefit", colour = NULL, linetype = NULL,
       title = "Decision curve at 100 days (apparent, exploratory)", subtitle = "Shaded: pre-specified range 10-30% for intensified follow-up") + th
ggsave("output/Fig_dca_final.png", p2, width = 7, height = 5, dpi = 300)
suppressPackageStartupMessages(library(survminer))
d$risk_tertile <- factor(g, levels = c("Low", "Intermediate", "High"))
km_g <- survfit(Surv(time, DEATH_EVENT) ~ risk_tertile, data = d)
pk <- ggsurvplot(km_g, data = d, risk.table = TRUE, break.time.by = 50, xlim = c(0, 285), censor = FALSE,
                 palette = c("#1baf7a", "#eda100", "#e34948"), legend.labs = c("Low", "Intermediate", "High"),
                 legend.title = "Predicted-risk tertile", xlab = "Days", ylab = "Survival probability",
                 risk.table.height = 0.25, ggtheme = theme_minimal(base_size = 11), tables.theme = theme_cleantable(),
                 title = "Survival by predicted-risk tertile (final model)")
pk$plot <- pk$plot + geom_vline(xintercept = 100, linetype = 3, colour = "grey50")
png("output/Fig_km_riskgroups.png", width = 2100, height = 1700, res = 300); print(pk); dev.off()
sink()
