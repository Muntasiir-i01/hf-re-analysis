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
# The final model is the shrunken one. Its optimism is estimated by repeating selection, spline refit, shrinkage and
# baseline re-estimation in each replicate. The shrinkage factor is held at its full-data value (FLEX$shrink): estimating
# it anew in each replicate would need a nested bootstrap. Stated as an approximation in SAP §12 A8.
SHR <- FLEX$shrink
r_fin <- risk_at(FLEX, d)
grid_s <- seq(quantile(r_fin, 0.01), quantile(r_fin, 0.99), length.out = 60); x_eval_s <- c(grid_s, r_fin)
shrink_in <- function(m, dat) list(vars = m$vars, beta = SHR * m$beta, logH0 = baseline_S0(SHR * lp_of(m, dat), dat))
stopifnot(max(abs(risk_at(shrink_in(APP, d), d) - r_fin)) < 1e-10)
# Harrell's C restricted to the primary horizon (follow-up administratively censored at 100 days)
c100 <- function(m, dat) {
  tt <- pmin(dat$time, T_PRI); ee <- dat$DEATH_EVENT * (dat$time <= T_PRI); lp <- lp_of(m, dat)
  concordance(Surv(tt, ee) ~ lp, reverse = TRUE)$concordance
}
dev_flex <- dev_sel_rcs(SELECTOR[[FINAL_PROC]], FINAL_PROC)
na_out <- list(cal = rep(NA_real_, length(x_eval)), cal_s = rep(NA_real_, length(x_eval_s)),
               perf_s = rep(NA_real_, length(M)), perf_b = rep(NA_real_, length(M)), c100 = NA_real_, c100_b = NA_real_)
opt_rep <- function(b) {
  db <- d[IDX[, b], ]
  m <- tryCatch(dev_flex(db), error = function(e) NULL); if (is.null(m)) return(na_out)
  ms <- shrink_in(m, db)
  pb <- tryCatch(perf(ms, db)[M], error = function(e) na_out$perf_b); cb <- c100(m, db)
  list(cal   = tryCatch(cal_curve(risk_at(m, db), db, x_eval) - cal_curve(risk_at(m, d), d, x_eval), error = function(e) na_out$cal),
       cal_s = tryCatch(cal_curve(risk_at(ms, db), db, x_eval_s) - cal_curve(risk_at(ms, d), d, x_eval_s), error = function(e) na_out$cal_s),
       perf_s = tryCatch(pb - perf(ms, d)[M], error = function(e) na_out$perf_s), perf_b = pb,
       c100 = cb - c100(m, d), c100_b = cb)
}
reps <- boot_lapply(seq_len(B), opt_rep)
opt   <- do.call(rbind, lapply(reps, `[[`, "cal")); opt_s <- do.call(rbind, lapply(reps, `[[`, "cal_s"))
cat("Replicates with a valid calibration optimism:", sum(complete.cases(opt)), "of", B, "(before shrinkage);",
    sum(complete.cases(opt_s)), "of", B, "(shrunken)\n")
band <- function(o, cor, i, mo) data.frame(lo = cor[i] - (apply(o[, i], 2, quantile, 0.975, na.rm = TRUE) - mo[i]),
                                           hi = cor[i] - (apply(o[, i], 2, quantile, 0.025, na.rm = TRUE) - mo[i]))
mopt <- colMeans(opt, na.rm = TRUE)
app_x <- cal_curve(r_app, d, x_eval); cor_x <- app_x - mopt
ig <- seq_along(grid); ip <- length(grid) + seq_along(r_app)
bd <- band(opt, cor_x, ig, mopt)
curve <- data.frame(pred = grid, apparent = app_x[ig], optimism = mopt[ig], corrected = cor_x[ig], corrected_lo = bd$lo, corrected_hi = bd$hi)
write.csv(curve, "output/TS5_calibration_curve_corrected.csv", row.names = FALSE)
ici_app <- mean(abs(app_x[ip] - r_app)); ici_cor <- mean(abs(cor_x[ip] - r_app))
cat(sprintf("Before shrinkage: ICI at the observed predictions: apparent %.4f, optimism-corrected %.4f\n", ici_app, ici_cor))
cat(sprintf("(TS4 bootstrap-corrected ICI for %s, a different estimator: %.4f)\n", FINAL_PROC,
            fa$perf[["ICI"]] - mean(grab(rb$res, FINAL_PROC, "boot")[, "ICI"] - grab(rb$res, FINAL_PROC, "orig")[, "ICI"], na.rm = TRUE)))
note <- "corrected_lo/hi = corrected curve -/+ the 2.5-97.5th percentile spread of the replicate optimism:\nvariability of the correction, NOT a confidence interval for the curve.\n"
cat("\nCurve at selected predicted risks (final procedure before shrinkage).", note)
sel <- sapply(c(0.1, 0.2, 0.3, 0.5, 0.7), function(p) which.min(abs(grid - p)))
print(round(curve[sel, ], 3), row.names = FALSE)

# final (shrunken) model: apparent and optimism-corrected curve
mopt_s <- colMeans(opt_s, na.rm = TRUE)
app_s <- cal_curve(r_fin, d, x_eval_s); cor_s <- app_s - mopt_s
is_ <- seq_along(grid_s); ips <- length(grid_s) + seq_along(r_fin)
bs_ <- band(opt_s, cor_s, is_, mopt_s)
curve_s <- data.frame(pred = grid_s, apparent = app_s[is_], optimism = mopt_s[is_], corrected = cor_s[is_], corrected_lo = bs_$lo, corrected_hi = bs_$hi)
write.csv(curve_s, "output/TS5b_calibration_curve_final_model.csv", row.names = FALSE)
ici_app_s <- mean(abs(app_s[ips] - r_fin)); ici_cor_s <- mean(abs(cor_s[ips] - r_fin))
cat(sprintf("\n== FINAL (shrunken) model, shrinkage %.3f held fixed in the replicates ==\n", SHR))
cat(sprintf("ICI at the observed predictions: apparent %.4f, optimism-corrected %.4f\n", ici_app_s, ici_cor_s))
cat("Curve at selected predicted risks (final shrunken model).", note)
sel_s <- sapply(c(0.1, 0.2, 0.3, 0.5, 0.7), function(p) which.min(abs(grid_s - p)))
print(round(curve_s[sel_s, ], 3), row.names = FALSE)

# optimism-corrected performance of the final shrunken model, and C restricted to 100 days
ps <- do.call(rbind, lapply(reps, `[[`, "perf_s")); colnames(ps) <- M
app_ps <- perf(FLEX, d)[M]; ops <- colMeans(ps, na.rm = TRUE)
# intervals: same construction as Table 4 (R/05) and R/06 -- location-shifted percentile interval,
# i.e. percentiles of the replicate bootstrap-sample performance minus the mean optimism; for the calibration
# slope, percentiles of the replicate-wise corrected slope
pbm <- do.call(rbind, lapply(reps, `[[`, "perf_b")); colnames(pbm) <- M
lo_s <- apply(pbm, 2, quantile, 0.025, na.rm = TRUE) - ops; hi_s <- apply(pbm, 2, quantile, 0.975, na.rm = TRUE) - ops
rc_s <- app_ps["slope"] - ps[, "slope"]
lo_s["slope"] <- quantile(rc_s, 0.025, na.rm = TRUE); hi_s["slope"] <- quantile(rc_s, 0.975, na.rm = TRUE)
shr_perf <- data.frame(metric = M, apparent = app_ps, optimism = ops, corrected = app_ps - ops, lo = lo_s, hi = hi_s, row.names = NULL)
oc <- sapply(reps, `[[`, "c100"); a100 <- c100(APP, d)
shr_perf <- rbind(shr_perf, data.frame(metric = "C_0_100d", apparent = a100, optimism = mean(oc, na.rm = TRUE), corrected = a100 - mean(oc, na.rm = TRUE),
                                       lo = quantile(sapply(reps, `[[`, "c100_b"), 0.025, na.rm = TRUE) - mean(oc, na.rm = TRUE),
                                       hi = quantile(sapply(reps, `[[`, "c100_b"), 0.975, na.rm = TRUE) - mean(oc, na.rm = TRUE), row.names = NULL))
write.csv(shr_perf, "output/TS9_final_shrunken_model_performance.csv", row.names = FALSE)
cat("\n== Final shrunken model: optimism-corrected performance at 100 days (lo/hi = location-shifted bootstrap percentile interval,\nas in Table 4; slope: percentiles of the replicate-wise corrected slope). C_0_100d = Harrell's C with follow-up administratively censored at 100 days; C = whole follow-up ==\n")
print(transform(shr_perf, apparent = round(apparent, 3), optimism = round(optimism, 3), corrected = round(corrected, 3), lo = round(lo, 3), hi = round(hi, 3)), row.names = FALSE)

th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
L <- c("Final model, apparent", "Final model, optimism-corrected", "Before shrinkage, optimism-corrected")
cl <- rbind(data.frame(curve = L[1], pred = curve_s$pred, obs = curve_s$apparent),
            data.frame(curve = L[2], pred = curve_s$pred, obs = curve_s$corrected),
            data.frame(curve = L[3], pred = curve$pred, obs = curve$corrected))
cl$curve <- factor(cl$curve, levels = L)
p <- ggplot(cl, aes(pred, obs, colour = curve, linetype = curve)) + geom_abline(linetype = 2, colour = "grey60") +
  geom_ribbon(data = curve_s, aes(x = pred, ymin = corrected_lo, ymax = corrected_hi), inherit.aes = FALSE, fill = "#eb6834", alpha = 0.12) +
  geom_line(linewidth = 0.9) + geom_rug(data = data.frame(pred = r_fin), aes(x = pred), inherit.aes = FALSE, sides = "b", alpha = 0.25) +
  scale_colour_manual(values = setNames(c("#2a78d6", "#eb6834", "#52514e"), L)) +
  scale_linetype_manual(values = setNames(c(1, 1, 3), L)) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Predicted 100-day mortality risk", y = "Observed 100-day risk (smoothed)", colour = NULL, linetype = NULL,
       title = "Calibration at 100 days: final model",
       subtitle = sprintf("Bootstrap optimism correction (B = %d, full procedure).\nBand: spread of replicate optimism (not a confidence interval).\nICI of the final model: apparent %.3f, corrected %.3f", B, ici_app_s, ici_cor_s)) +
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
