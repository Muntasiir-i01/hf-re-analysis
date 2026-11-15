# 09_calibration_h2h.R — reviewer 2 follow-ups for the final model (FINAL_PROC = BE11 selection -> spline refit):
# (1) optimism-corrected smooth calibration curve at 100 days (bootstrap, full procedure),
# (2) paired head-to-head of the final procedure against AHMAD, FULL11, its linear form and the simplified
#     3-variable alternative (SIMPLE_PROC),
# (3) calibration by quintile of predicted risk with baseline n and n at risk shown separately.
# Reads output/bootstrap_B1000.rds (04), output/bootstrap_rcs_B1000.rds (06), output/final_flexible_model.rds (08).
source("R/00_functions.R"); source("R/00_splines.R")
suppressPackageStartupMessages(library(ggplot2))
d  <- load_data()
bt <- readRDS("output/bootstrap_B1000.rds"); rb <- readRDS("output/bootstrap_rcs_B1000.rds")
FLEX <- readRDS("output/final_flexible_model.rds")
KN <- rb$knots; d <- prep_rcs(d, KN)
B  <- bt$B
M  <- c("C", "slope", "OE", "Brier", "IPA", "ICI", "NB10", "NB20", "NB30")
sink("output/09_calibration_h2h.txt", split = TRUE)

# 04 and 06 must have used the same bootstrap samples for replicate-wise pairing
set.seed(SEED); IDX <- replicate(B, sample(nrow(d), replace = TRUE))
stopifnot(identical(IDX, bt$IDX), length(rb$res) == B)
cat("Bootstrap indices of 04 and 06 identical: PASS\n")

# ---- (2) paired head-to-head, same method as 05_results.R ----
grab <- function(res, p, what) t(sapply(res, function(r) if (is.null(r[[p]])) rep(NA_real_, length(M)) else r[[p]][[what]][M]))
paired <- function(a, res_a, app_a, b, res_b, app_b) {
  appd <- app_a$perf[M] - app_b$perf[M]
  od <- (grab(res_a, a, "boot") - grab(res_a, a, "orig")) - (grab(res_b, b, "boot") - grab(res_b, b, "orig"))
  optd <- colMeans(od, na.rm = TRUE)
  bd <- grab(res_a, a, "boot") - grab(res_b, b, "boot")
  lo <- apply(bd, 2, quantile, 0.025, na.rm = TRUE) - optd; hi <- apply(bd, 2, quantile, 0.975, na.rm = TRUE) - optd
  rc <- appd["slope"] - od[, "slope"]                      # slope: replicate-wise corrected differences (as in 05)
  lo["slope"] <- quantile(rc, 0.025, na.rm = TRUE); hi["slope"] <- quantile(rc, 0.975, na.rm = TRUE)
  data.frame(comparison = paste(a, "minus", b), metric = M, diff = appd - optd, lo = lo, hi = hi, row.names = NULL)
}
fa <- rb$apparent[[FINAL_PROC]]
h2h <- rbind(paired("AHMAD", bt$res, bt$apparent$AHMAD, FINAL_PROC, rb$res, fa),
             paired("FULL11", bt$res, bt$apparent$FULL11, FINAL_PROC, rb$res, fa),
             paired(LINEAR_OF[[FINAL_PROC]], bt$res, bt$apparent[[LINEAR_OF[[FINAL_PROC]]]], FINAL_PROC, rb$res, fa),
             paired(SIMPLE_PROC, rb$res, rb$apparent[[SIMPLE_PROC]], FINAL_PROC, rb$res, fa),
             paired("AHMAD", bt$res, bt$apparent$AHMAD, SIMPLE_PROC, rb$res, rb$apparent[[SIMPLE_PROC]]),
             paired("FULL11", bt$res, bt$apparent$FULL11, SIMPLE_PROC, rb$res, rb$apparent[[SIMPLE_PROC]]))
write.csv(h2h, "output/T6b_head_to_head_flexible.csv", row.names = FALSE)
cat("\n== Paired optimism-corrected differences vs the final procedure (", FINAL_PROC, ") and the simplified alternative (", SIMPLE_PROC, "), 100 days ==\n")
print(transform(h2h, diff = round(diff, 3), lo = round(lo, 3), hi = round(hi, 3)), row.names = FALSE)

# ---- (1) optimism-corrected smooth calibration curve ----
# Calibration model as in smooth_cal() (Cox on 3-knot RCS of cloglog(risk)), with knots fixed from the fitting data
# so the curve can be evaluated at any predicted risk. Optimism(x) = cal_boot(x) - cal_orig(x), where the model developed
# in replicate b is calibrated in the bootstrap sample and in the original data; corrected = apparent - mean optimism.
cll <- function(p) log(-log(1 - pmin(pmax(p, 1e-6), 1 - 1e-6)))
cal_curve <- function(risk, dat, x, t = T_PRI) {
  z <- cll(risk); basis <- rcspline.eval(z, nk = 3, inclx = TRUE); k <- attr(basis, "knots")
  tmp <- data.frame(time = dat$time, DEATH_EVENT = dat$DEATH_EVENT, z1 = basis[, 1], z2 = basis[, 2])
  cf <- coxph(Surv(time, DEATH_EVENT) ~ z1 + z2, data = tmp, ties = "efron")
  nb <- rcspline.eval(cll(x), knots = k, inclx = TRUE)
  1 - as.numeric(summary(survfit(cf, newdata = data.frame(z1 = nb[, 1], z2 = nb[, 2]), se.fit = FALSE), times = t, extend = TRUE)$surv)
}
APP  <- rb$apparent[[FINAL_PROC]]$model                  # final procedure, unshrunk
r_app <- risk_at(APP, d)
stopifnot(max(abs(cal_curve(r_app, d, r_app) - smooth_cal(r_app, d)$obs)) < 1e-8)
cat("\ncal_curve() reproduces smooth_cal() at the apparent predictions: PASS\n")
grid <- seq(quantile(r_app, 0.01), quantile(r_app, 0.99), length.out = 60)
x_eval <- c(grid, r_app)
dev_flex <- dev_sel_rcs(SELECTOR[[FINAL_PROC]], FINAL_PROC)
opt_rep <- function(b) {
  db <- d[IDX[, b], ]
  m <- tryCatch(dev_flex(db), error = function(e) NULL); if (is.null(m)) return(rep(NA_real_, length(x_eval)))
  tryCatch(cal_curve(risk_at(m, db), db, x_eval) - cal_curve(risk_at(m, d), d, x_eval), error = function(e) rep(NA_real_, length(x_eval)))
}
opt <- do.call(rbind, boot_lapply(seq_len(B), opt_rep))
cat("Replicates with a valid calibration optimism:", sum(complete.cases(opt)), "of", B, "\n")
mopt <- colMeans(opt, na.rm = TRUE)
app_x <- cal_curve(r_app, d, x_eval); cor_x <- app_x - mopt
ig <- seq_along(grid); ip <- length(grid) + seq_along(r_app)
curve <- data.frame(pred = grid, apparent = app_x[ig], optimism = mopt[ig], corrected = cor_x[ig],
                    corrected_lo = cor_x[ig] - (apply(opt[, ig], 2, quantile, 0.975, na.rm = TRUE) - mopt[ig]),
                    corrected_hi = cor_x[ig] - (apply(opt[, ig], 2, quantile, 0.025, na.rm = TRUE) - mopt[ig]))
write.csv(curve, "output/TS5_calibration_curve_corrected.csv", row.names = FALSE)
ici_app <- mean(abs(app_x[ip] - r_app)); ici_cor <- mean(abs(cor_x[ip] - r_app))
cat(sprintf("ICI at the observed predictions: apparent %.4f, optimism-corrected %.4f\n", ici_app, ici_cor))
cat(sprintf("(TS4 bootstrap-corrected ICI for %s, a different estimator: %.4f)\n", FINAL_PROC,
            fa$perf[["ICI"]] - mean(grab(rb$res, FINAL_PROC, "boot")[, "ICI"] - grab(rb$res, FINAL_PROC, "orig")[, "ICI"], na.rm = TRUE)))
cat("\nCurve at selected predicted risks (final procedure before shrinkage). corrected_lo/hi = corrected curve -/+ the\n2.5-97.5th percentile spread of the replicate optimism: variability of the correction, NOT a confidence interval for the curve.\n")
sel <- sapply(c(0.1, 0.2, 0.3, 0.5, 0.7), function(p) which.min(abs(grid - p)))
print(round(curve[sel, ], 3), row.names = FALSE)

# final (shrunken) model, apparent curve, for reference
r_fin <- risk_at(FLEX, d)
fin <- data.frame(pred = sort(r_fin), obs = cal_curve(r_fin, d, sort(r_fin)))
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
cl <- rbind(data.frame(curve = "Apparent (unshrunk)", pred = curve$pred, obs = curve$apparent),
            data.frame(curve = "Optimism-corrected (unshrunk)", pred = curve$pred, obs = curve$corrected),
            data.frame(curve = "Final shrunken model (apparent)", pred = fin$pred, obs = fin$obs))
p <- ggplot(cl, aes(pred, obs, colour = curve, linetype = curve)) + geom_abline(linetype = 2, colour = "grey60") +
  geom_ribbon(data = curve, aes(x = pred, ymin = corrected_lo, ymax = corrected_hi), inherit.aes = FALSE, fill = "#eb6834", alpha = 0.12) +
  geom_line(linewidth = 0.9) + geom_rug(data = data.frame(pred = r_app), aes(x = pred), inherit.aes = FALSE, sides = "b", alpha = 0.25) +
  scale_colour_manual(values = c("Apparent (unshrunk)" = "#2a78d6", "Optimism-corrected (unshrunk)" = "#eb6834",
                                 "Final shrunken model (apparent)" = "#52514e")) +
  scale_linetype_manual(values = c("Apparent (unshrunk)" = 1, "Optimism-corrected (unshrunk)" = 1, "Final shrunken model (apparent)" = 3)) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Predicted 100-day mortality risk", y = "Observed 100-day risk (smoothed)", colour = NULL, linetype = NULL,
       title = "Calibration at 100 days: final model",
       subtitle = sprintf("Bootstrap optimism correction (B = %d, full procedure).\nBand: spread of replicate optimism (not a confidence interval).\nICI apparent %.3f, corrected %.3f", B, ici_app, ici_cor)) +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2)) + th
ggsave("output/Fig_calibration_corrected.png", p, width = 6.4, height = 7, dpi = 300)

# ---- (3) calibration by quintile of predicted risk (final shrunken model) ----
qcal <- function(t) {
  r <- risk_at(FLEX, d, t); g <- cut(r, quantile(r, seq(0, 1, 0.2)), include.lowest = TRUE, labels = paste0("Q", 1:5))
  km <- summary(survfit(Surv(time, DEATH_EVENT) ~ g, data = d), times = t, extend = TRUE)
  data.frame(horizon_days = t, quintile = levels(g), n_baseline = as.vector(table(g)),
             deaths_total = as.vector(tapply(d$DEATH_EVENT, g, sum)), n_at_risk = km$n.risk,
             observed_KM_risk = round(100 * (1 - km$surv), 1), obs_lo = round(100 * (1 - km$upper), 1),
             obs_hi = round(100 * (1 - km$lower), 1), mean_predicted_risk = round(100 * tapply(r, g, mean), 1))
}
qt <- rbind(qcal(T_PRI), qcal(T_EXP))
write.csv(qt, "output/TS6_quintile_calibration.csv", row.names = FALSE)
cat("\n== Calibration by quintile of predicted risk, final shrunken model (200 days exploratory) ==\n")
print(qt, row.names = FALSE)
sink()
