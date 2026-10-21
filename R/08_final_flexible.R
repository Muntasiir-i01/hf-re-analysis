# 08_final_flexible.R — final flexible 3-variable model (ORIG selection -> RCS refit -> uniform shrinkage),
# explicit formula, worked examples, risk groups, calibration, DCA, KM figure
source("R/00_functions.R")
suppressPackageStartupMessages({ library(Hmisc); library(ggplot2) })
d0 <- load_data()
rb <- readRDS("output/bootstrap_rcs_B1000.rds"); bt <- readRDS("output/bootstrap_B1000.rds")
FIN <- readRDS("output/final_models.rds")
KN <- rb$knots
sink("output/08_final_flexible.txt", split = TRUE)

# explicit restricted cubic spline term (Hmisc rcspline.eval, norm = 2), verified below
rcs_term <- function(x, k) {
  p3 <- function(z) pmax(z, 0)^3
  (p3(x - k[1]) - p3(x - k[2]) * (k[3] - k[1]) / (k[3] - k[2]) + p3(x - k[3]) * (k[2] - k[1]) / (k[3] - k[2])) / (k[3] - k[1])^2
}
for (v in c("age", "ejection_fraction", "serum_creatinine")) {
  ref <- rcspline.eval(d0[[v]], knots = KN[[v]], inclx = TRUE)[, 2]
  stopifnot(max(abs(ref - rcs_term(d0[[v]], KN[[v]]))) < 1e-10)
}
cat("Explicit spline term matches Hmisc::rcspline.eval: PASS\n")
prep3 <- function(dat) {
  dat$age_s1 <- dat$age; dat$age_s2 <- rcs_term(dat$age, KN$age)
  dat$ef_s1 <- dat$ejection_fraction; dat$ef_s2 <- rcs_term(dat$ejection_fraction, KN$ejection_fraction)
  dat$sc_s1 <- dat$serum_creatinine; dat$sc_s2 <- rcs_term(dat$serum_creatinine, KN$serum_creatinine); dat
}
d <- prep3(d0)
V3R <- c("age_s1", "age_s2", "ef_s1", "ef_s2", "sc_s1", "sc_s2")
stopifnot(setequal(rb$apparent$ORIG_rcs$model$vars, V3R))
f <- fitcox(V3R, d)
M <- c("C", "slope", "OE", "Brier", "IPA", "ICI", "NB10", "NB20", "NB30")
grab <- function(what) t(sapply(rb$res, function(r) if (is.null(r$ORIG_rcs)) rep(NA_real_, length(M)) else r$ORIG_rcs[[what]][M]))
bb <- grab("boot"); oo <- grab("orig")
s <- 1 - mean(bb[, "slope"] - oo[, "slope"], na.rm = TRUE)
cat(sprintf("Uniform shrinkage factor (full-process corrected slope, ORIG_rcs): %.3f\n", s))
lp_s <- s * as.numeric(as.matrix(d[, V3R]) %*% coef(f))
FLEX <- list(label = "FLEX3_shrunk", vars = V3R, beta = s * coef(f), logH0 = baseline_S0(lp_s, d), shrink = s, knots = KN[c("age", "ejection_fraction", "serum_creatinine")])
cat("\nCoefficients (unshrunk -> shrunk):\n")
print(data.frame(term = V3R, beta = round(coef(f), 5), beta_shrunk = round(FLEX$beta, 5), se = round(sqrt(diag(vcov(f))), 5)), row.names = FALSE)
lpbar <- mean(lp_s)
cat(sprintf("\nlog H0(100) at LP = 0: %.6f  -> S0(100) = %.6f ; mean LP = %.5f ; S(100) at mean LP = %.4f\n",
            FLEX$logH0[["t100"]], S0_of(FLEX), lpbar, exp(-exp(FLEX$logH0[["t100"]] + lpbar))))
cat(sprintf("mean predicted 100-d risk %.4f vs KM %.4f\n", mean(risk_at(FLEX, d)), km_risk(d, 100)))
cat("Knots: age", KN$age, "| LVEF", KN$ejection_fraction, "| SC", KN$serum_creatinine, "\n")
saveRDS(FLEX, "output/final_flexible_model.rds")

# Reference-patient (centred) form: LP relative to age 60, LVEF 40, SC 1.0
refp <- prep3(data.frame(age = 60, ejection_fraction = 40, serum_creatinine = 1.0))
lp_ref <- lp_of(FLEX, refp); S_ref <- exp(-exp(FLEX$logH0[["t100"]] + lp_ref))
cat(sprintf("Reference patient (60 y, LVEF 40%%, SC 1.0): LP = %.5f, S(100) = %.4f, risk = %.1f%%\n", lp_ref, S_ref, 100 * (1 - S_ref)))

ex <- data.frame(patient = c("A", "B", "C", "D"), age = c(55, 60, 70, 65), serum_creatinine = c(1.0, 1.5, 2.5, 2.0),
                 ejection_fraction = c(50, 35, 25, 30), high_blood_pressure = c(0, 1, 1, 0))
exd <- prep3(ex); ex$LP_flex <- round(lp_of(FLEX, exd), 4); ex$risk100_flex <- round(100 * risk_at(FLEX, exd), 1)
ex$risk100_linear3 <- round(100 * risk_at(FIN$ORIG, ex), 1)
tmp <- data.frame(time = d$time, DEATH_EVENT = d$DEATH_EVENT, lp = lp_s)
of <- coxph(Surv(time, DEATH_EVENT) ~ lp, data = tmp, init = 1, control = coxph.control(iter.max = 0))
chk <- 1 - as.numeric(summary(survfit(of, newdata = data.frame(lp = lp_of(FLEX, exd))), times = 100)$surv)
stopifnot(max(abs(chk - risk_at(FLEX, exd))) < 1e-8)
cat("\nWorked examples (verified vs survfit):\n"); print(ex, row.names = FALSE)
write.csv(ex, "output/T5b_worked_examples_flexible.csv", row.names = FALSE)

# risk groups
lp <- lp_of(FLEX, d); cut3 <- quantile(lp, c(1/3, 2/3)); g <- cut(lp, c(-Inf, cut3, Inf), labels = c("Low", "Intermediate", "High"))
r <- risk_at(FLEX, d); km <- summary(survfit(Surv(time, DEATH_EVENT) ~ g, data = d), times = 100, extend = TRUE)
hrg <- summary(coxph(Surv(time, DEATH_EVENT) ~ g, data = d))$conf.int
rg <- data.frame(group = levels(g), n = as.vector(table(g)), deaths_total = as.vector(tapply(d$DEATH_EVENT, g, sum)),
  n_at_risk_100 = km$n.risk, KM_risk100 = round(100 * (1 - km$surv), 1), KM_lo = round(100 * (1 - km$upper), 1),
  KM_hi = round(100 * (1 - km$lower), 1), mean_pred_risk100 = round(100 * tapply(r, g, mean), 1),
  pred_range = sapply(levels(g), function(l) sprintf("%.1f-%.1f", 100 * min(r[g == l]), 100 * max(r[g == l]))),
  HR = c(1, round(hrg[, 1], 2)), HR_lo = c(NA, round(hrg[, 3], 2)), HR_hi = c(NA, round(hrg[, 4], 2)))
cat("\nRisk groups (flexible model, tertiles of predicted risk):\n"); print(rg, row.names = FALSE)
write.csv(rg, "output/T8b_risk_groups_flexible.csv", row.names = FALSE)

# DCA
pts <- seq(0.01, 0.99, by = 0.01)
dca <- data.frame(threshold = pts, treat_all = sapply(pts, function(p) nb_treat_all(d, 100, p)), treat_none = 0,
  flexible3 = sapply(pts, function(p) net_benefit(r, d, 100, p)),
  linear3 = sapply(pts, function(p) net_benefit(risk_at(FIN$ORIG, d0), d0, 100, p)),
  ahmad = sapply(pts, function(p) net_benefit(risk_at(bt$apparent$AHMAD$model, d0), d0, 100, p)))
write.csv(dca, "output/T7b_dca_flexible.csv", row.names = FALSE)
for (nm in c("flexible3", "linear3", "ahmad")) {
  pos <- dca$threshold[dca[[nm]] > pmax(dca$treat_all, 0) + 1e-12]; runs <- split(pos, cumsum(c(1, diff(pos) > 0.011)))
  cat(sprintf("DCA %-9s NB > max(all, none) at: %s\n", nm, paste(sapply(runs, function(x) sprintf("%.2f-%.2f", min(x), max(x))), collapse = "; ")))
}
cat("NB at 10/20/30% (flexible, linear3, treat-all):\n"); print(round(dca[round(dca$threshold, 2) %in% c(0.1, 0.2, 0.3), ], 4))
nbm <- c("NB10", "NB20", "NB30"); cat("Optimism-corrected NB 10/20/30% (flexible procedure, bootstrap):", round(rb$apparent$ORIG_rcs$perf[nbm] - colMeans(bb[, nbm] - oo[, nbm], na.rm = TRUE), 4), "\n")

# Figures
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
sc1 <- smooth_cal(r, d, 100); sc2 <- smooth_cal(risk_at(FIN$ORIG, d0), d0, 100)
# grouped KM points (deciles) for reference
dec <- cut(r, quantile(r, seq(0, 1, .1)), include.lowest = TRUE)
pts_df <- do.call(rbind, lapply(levels(dec), function(l) { i <- dec == l
  data.frame(pred = mean(r[i]), obs = km_risk(d[i, ], 100)) }))
cal <- rbind(data.frame(model = "Flexible 3-variable (shrunken)", pred = sc1$pred, obs = sc1$obs),
             data.frame(model = "Linear 3-variable (shrunken)", pred = sc2$pred, obs = sc2$obs))
p1 <- ggplot(cal[order(cal$pred), ], aes(pred, obs, colour = model)) + geom_abline(linetype = 2, colour = "grey60") +
  geom_line(linewidth = 1) + geom_point(data = pts_df, aes(pred, obs), inherit.aes = FALSE, colour = "#2a78d6", size = 2) +
  geom_rug(data = data.frame(pred = r), aes(x = pred), inherit.aes = FALSE, sides = "b", alpha = 0.25) +
  scale_colour_manual(values = c("#2a78d6", "#eb6834")) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Predicted 100-day mortality risk", y = "Observed 100-day risk", colour = NULL,
       title = "Calibration at 100 days (apparent)", subtitle = sprintf("Smoothed curves; dots = KM risk by decile (flexible).\nICI flexible %.3f, linear %.3f", sc1$ICI, sc2$ICI)) + th
ggsave("output/Fig_calibration_final.png", p1, width = 6.2, height = 6.6, dpi = 300)
dl <- reshape(dca, direction = "long", varying = c("treat_all", "treat_none", "flexible3", "linear3", "ahmad"), v.names = "nb",
              timevar = "s", times = c("Treat all", "Treat none", "Flexible 3-variable", "Linear 3-variable", "Ahmad reconstructed"))
p2 <- ggplot(dl, aes(threshold, nb, colour = s, linetype = s)) + annotate("rect", xmin = .1, xmax = .3, ymin = -Inf, ymax = Inf, alpha = .07) +
  geom_line(linewidth = 0.9) + coord_cartesian(xlim = c(0, 0.6), ylim = c(-0.03, 0.27)) +
  scale_colour_manual(values = c("Treat all" = "grey50", "Treat none" = "grey20", "Flexible 3-variable" = "#2a78d6", "Linear 3-variable" = "#eb6834", "Ahmad reconstructed" = "#1baf7a")) +
  scale_linetype_manual(values = c("Treat all" = 2, "Treat none" = 3, "Flexible 3-variable" = 1, "Linear 3-variable" = 1, "Ahmad reconstructed" = 4)) +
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
                 title = "Survival by predicted-risk tertile (flexible 3-variable model)")
pk$plot <- pk$plot + geom_vline(xintercept = 100, linetype = 3, colour = "grey50")
png("output/Fig_km_riskgroups.png", width = 2100, height = 1700, res = 300); print(pk); dev.off()
sink()
