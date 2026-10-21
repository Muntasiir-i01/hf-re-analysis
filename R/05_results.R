# 05_results.R — performance tables, selection stability, head-to-head, shrinkage, bedside formula,
# risk groups, DCA, figures. Reads output/bootstrap_B1000.rds
source("R/00_functions.R")
suppressPackageStartupMessages(library(ggplot2))
d  <- load_data()
bt <- readRDS(Sys.getenv("BOOT_FILE", "output/bootstrap_B1000.rds"))
B  <- bt$B; res <- bt$res
sink("output/05_results.txt", split = TRUE)
cat("Bootstrap replicates:", B, "\n")
METRICS <- c("C", "slope", "OE", "Brier", "IPA", "ICI", "NB10", "NB20", "NB30")
procs <- names(bt$apparent)

grab <- function(proc, what) t(sapply(res, function(r) if (is.null(r[[proc]])) rep(NA, length(METRICS)) else r[[proc]][[what]][METRICS]))

# ---- Table 4: apparent, optimism, corrected (+ location-shifted 95% CI; Noma et al.) ----
perf_tab <- do.call(rbind, lapply(procs, function(p) {
  app <- bt$apparent[[p]]$perf[METRICS]
  bb  <- grab(p, "boot"); oo <- grab(p, "orig")
  opt <- colMeans(bb - oo, na.rm = TRUE)
  cor <- app - opt
  lo  <- apply(bb, 2, quantile, 0.025, na.rm = TRUE) - opt          # location-shifted (Noma et al.)
  hi  <- apply(bb, 2, quantile, 0.975, na.rm = TRUE) - opt
  # calibration slope: apparent slope is 1 by construction for unpenalised fits, so the location-shifted
  # interval is degenerate; use percentiles of replicate-wise corrected slopes, app - (boot_b - orig_b)
  rc <- app["slope"] - (bb[, "slope"] - oo[, "slope"])
  lo["slope"] <- quantile(rc, 0.025, na.rm = TRUE); hi["slope"] <- quantile(rc, 0.975, na.rm = TRUE)
  data.frame(procedure = p, metric = METRICS, apparent = app, optimism = opt, corrected = cor,
             lo = lo, hi = hi, n_valid = colSums(!is.na(bb - oo)), row.names = NULL)
}))
write.csv(perf_tab, "output/T4_performance_all.csv", row.names = FALSE)
show <- reshape(perf_tab[perf_tab$metric %in% c("C", "slope", "OE", "Brier", "IPA", "ICI"),
                         c("procedure", "metric", "corrected")], idvar = "procedure", timevar = "metric", direction = "wide")
names(show) <- sub("corrected.", "", names(show))
cat("\n== Optimism-corrected performance at 100 days ==\n"); print(show, digits = 3, row.names = FALSE)
cat("\n== Apparent / optimism / corrected (95% CI) — C and slope ==\n")
print(transform(perf_tab[perf_tab$metric %in% c("C", "slope", "OE", "IPA"), ],
                apparent = round(apparent, 3), optimism = round(optimism, 3), corrected = round(corrected, 3),
                lo = round(lo, 3), hi = round(hi, 3)), row.names = FALSE)

# ---- selection stability ----
cat("\n== Variable selection frequency (%) across bootstrap replicates ==\n")
selfreq <- sapply(c("BE11", "ORIG", "LASSO"), function(p) {
  v <- lapply(res, function(r) r[[p]]$vars); sapply(CANDS, function(x) 100 * mean(sapply(v, function(s) x %in% s)))
})
print(round(selfreq, 1)); write.csv(round(selfreq, 1), "output/TS3_selection_frequency.csv")
for (p in c("BE11", "ORIG")) {
  tb <- sort(table(sapply(res, function(r) paste(sort(r[[p]]$vars), collapse = " + "))), decreasing = TRUE)
  cat("\nTop selected models,", p, "(% of replicates):\n"); print(round(100 * head(tb, 6) / B, 1))
}

# ---- head-to-head paired differences vs reference procedures ----
paired <- function(a, b) {
  appd <- bt$apparent[[a]]$perf[METRICS] - bt$apparent[[b]]$perf[METRICS]
  oa <- grab(a, "boot") - grab(a, "orig"); ob <- grab(b, "boot") - grab(b, "orig")
  optd <- colMeans(oa - ob, na.rm = TRUE)
  bd <- grab(a, "boot") - grab(b, "boot")
  lo <- apply(bd, 2, quantile, 0.025, na.rm = TRUE) - optd; hi <- apply(bd, 2, quantile, 0.975, na.rm = TRUE) - optd
  # slope: apparent slopes are 1 for unpenalised fits, so the location-shifted interval is degenerate (as in Table 4);
  # use percentiles of replicate-wise corrected differences
  rc <- appd["slope"] - (oa[, "slope"] - ob[, "slope"])
  lo["slope"] <- quantile(rc, 0.025, na.rm = TRUE); hi["slope"] <- quantile(rc, 0.975, na.rm = TRUE)
  data.frame(comparison = paste(a, "minus", b), metric = METRICS, diff = appd - optd, lo = lo, hi = hi, row.names = NULL)
}
h2h <- do.call(rbind, c(lapply(c("ORIG", "FULL11", "AHMAD", "RIDGE", "LASSO"), function(x) paired(x, "BE11")),
                        lapply(c("FULL11", "AHMAD"), function(x) paired(x, "ORIG"))))
write.csv(h2h, "output/T6_head_to_head.csv", row.names = FALSE)
cat("\n== Paired optimism-corrected differences (C, IPA, NB20) ==\n")
print(transform(h2h[h2h$metric %in% c("C", "IPA", "NB20"), ], diff = round(diff, 3), lo = round(lo, 3), hi = round(hi, 3)), row.names = FALSE)

# ---- final models: uniform shrinkage + baseline re-estimation ----
final <- function(proc) {
  m <- bt$apparent[[proc]]$model
  s <- perf_tab$corrected[perf_tab$procedure == proc & perf_tab$metric == "slope"]
  lp_s <- s * lp_of(m, d)
  ms <- list(label = paste0(proc, "_shrunk"), vars = m$vars, beta = s * m$beta, logH0 = baseline_S0(lp_s, d), shrink = s)
  ms
}
FIN <- list(BE11 = final("BE11"), ORIG = final("ORIG"))
for (nm in names(FIN)) {
  f <- FIN[[nm]]
  cat(sprintf("\n== Final model from %s: shrinkage factor %.3f ==\n", nm, f$shrink))
  m0 <- bt$apparent[[nm]]$model
  print(data.frame(term = f$vars, beta_unshrunk = round(m0$beta, 4), HR_unshrunk = round(exp(m0$beta), 3),
                   beta_shrunk = round(f$beta, 4), HR_shrunk = round(exp(f$beta), 3)), row.names = FALSE)
  lpbar <- mean(lp_of(f, d))
  cat(sprintf("S0(100) at all covariates = 0: %.6f ; mean LP = %.4f ; S(100) at mean LP = %.4f\n",
              S0_of(f), lpbar, S0_of(f)^exp(lpbar)))
  cat(sprintf("mean predicted 100-d risk %.4f vs KM 100-d risk %.4f\n", mean(risk_at(f, d)), km_risk(d, 100)))
}
saveRDS(FIN, "output/final_models.rds")

# ---- worked examples (verified against direct computation from survfit on offset model) ----
ex <- data.frame(patient = c("A", "B", "C", "D"), age = c(55, 60, 70, 65), serum_creatinine = c(1.0, 1.5, 2.5, 2.0),
                 ejection_fraction = c(50, 35, 25, 30), high_blood_pressure = c(0, 1, 1, 0))
for (nm in names(FIN)) {
  f <- FIN[[nm]]; ex[[paste0("LP_", nm)]] <- round(lp_of(f, ex), 4)
  ex[[paste0("risk100_", nm)]] <- round(100 * risk_at(f, ex), 1)
  # independent check: survfit(newdata=) on the offset model
  tmp <- data.frame(time = d$time, DEATH_EVENT = d$DEATH_EVENT, lp = lp_of(f, d))
  of <- coxph(Surv(time, DEATH_EVENT) ~ lp, data = tmp, init = 1, control = coxph.control(iter.max = 0))
  chk <- 1 - as.numeric(summary(survfit(of, newdata = data.frame(lp = lp_of(f, ex))), times = 100)$surv)
  stopifnot(max(abs(chk - risk_at(f, ex))) < 1e-8)
}
cat("\n== Worked examples (100-day mortality risk %, shrunken models; verified vs survfit) ==\n"); print(ex, row.names = FALSE)
write.csv(ex, "output/T5_worked_examples.csv", row.names = FALSE)

# ---- risk groups (tertiles of shrunken LP), observed KM vs mean predicted ----
riskgroups <- function(f, label) {
  lp <- lp_of(f, d); cut3 <- quantile(lp, c(1/3, 2/3))
  g <- cut(lp, c(-Inf, cut3, Inf), labels = c("Low", "Intermediate", "High"))
  r <- risk_at(f, d)
  km <- summary(survfit(Surv(time, DEATH_EVENT) ~ g, data = d), times = 100, extend = TRUE)
  hr <- summary(coxph(Surv(time, DEATH_EVENT) ~ g, data = d))$conf.int
  out <- data.frame(model = label, group = levels(g), n = as.vector(table(g)),
    deaths_total = as.vector(tapply(d$DEATH_EVENT, g, sum)), n_at_risk_100 = km$n.risk,
    KM_risk100 = round(100 * (1 - km$surv), 1), KM_lo = round(100 * (1 - km$upper), 1), KM_hi = round(100 * (1 - km$lower), 1),
    mean_pred_risk100 = round(100 * tapply(r, g, mean), 1),
    HR = c(1, round(hr[, 1], 2)), HR_lo = c(NA, round(hr[, 3], 2)), HR_hi = c(NA, round(hr[, 4], 2)),
    LP_cut = c(sprintf("<= %.3f", cut3[1]), sprintf("%.3f to %.3f", cut3[1], cut3[2]), sprintf("> %.3f", cut3[2])))
  out
}
rg <- rbind(riskgroups(FIN$BE11, "BE11 final"), riskgroups(FIN$ORIG, "ORIG final (3-var)"))
cat("\n== Risk groups (illustrative; data-derived tertiles) ==\n"); print(rg, row.names = FALSE)
write.csv(rg, "output/T8_risk_groups.csv", row.names = FALSE)

# ---- DCA at 100 days (apparent; exploratory) ----
pts <- seq(0.01, 0.99, by = 0.01)
dca <- data.frame(threshold = pts, treat_all = sapply(pts, function(p) nb_treat_all(d, 100, p)), treat_none = 0)
for (nm in names(FIN)) dca[[nm]] <- sapply(pts, function(p) net_benefit(risk_at(FIN[[nm]], d), d, 100, p))
dca$AHMAD <- sapply(pts, function(p) net_benefit(risk_at(bt$apparent$AHMAD$model, d), d, 100, p))
write.csv(dca, "output/T7_dca_curve.csv", row.names = FALSE)
for (nm in c(names(FIN), "AHMAD")) {
  pos <- dca$threshold[dca[[nm]] > pmax(dca$treat_all, 0) + 1e-12]
  runs <- split(pos, cumsum(c(1, diff(pos) > 0.011)))
  cat(sprintf("\nDCA %s: thresholds with NB > max(treat-all, none): %s\n", nm,
              paste(sapply(runs, function(x) sprintf("%.2f-%.2f", min(x), max(x))), collapse = "; ")))
}

# ---- Figures ----
COL <- c(model = "#2a78d6", alt = "#eb6834", ref = "#1baf7a", ink = "#52514e")
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")

# Fig: smooth calibration (apparent) for final models + rms bootstrap-corrected curve for BE11 selection
cal_df <- do.call(rbind, lapply(names(FIN), function(nm) {
  sc <- smooth_cal(risk_at(FIN[[nm]], d), d, 100); data.frame(model = nm, pred = sc$pred, obs = sc$obs)
}))
p1 <- ggplot(cal_df, aes(pred, obs, colour = model)) + geom_abline(linetype = 2, colour = "grey60") +
  geom_line(linewidth = 1) + geom_rug(data = cal_df[cal_df$model == "BE11", ], aes(x = pred), sides = "b", inherit.aes = FALSE, alpha = 0.3) +
  scale_colour_manual(values = unname(COL[c("model", "alt")]), labels = c("BE11 final (shrunken)", "ORIG / 3-variable (shrunken)")) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) + labs(x = "Predicted 100-day mortality risk", y = "Observed 100-day risk (smoothed)", colour = NULL,
  title = "Calibration at 100 days (smoothed, Austin et al. 2020)") + th
ggsave("output/Fig_calibration_smooth.png", p1, width = 6, height = 6.3, dpi = 300)

dl <- reshape(dca, direction = "long", varying = c("treat_all", "treat_none", names(FIN), "AHMAD"),
              v.names = "nb", timevar = "strategy", times = c("Treat all", "Treat none", "BE11 final", "3-variable final", "Ahmad reconstructed"))
p2 <- ggplot(dl, aes(threshold, nb, colour = strategy, linetype = strategy)) + geom_line(linewidth = 0.9) +
  annotate("rect", xmin = 0.10, xmax = 0.30, ymin = -Inf, ymax = Inf, alpha = 0.06) +
  coord_cartesian(ylim = c(-0.02, 0.27)) +
  scale_colour_manual(values = c("Treat all" = "grey50", "Treat none" = "grey20", "BE11 final" = "#2a78d6",
                                 "3-variable final" = "#eb6834", "Ahmad reconstructed" = "#1baf7a")) +
  scale_linetype_manual(values = c("Treat all" = 2, "Treat none" = 3, "BE11 final" = 1, "3-variable final" = 1, "Ahmad reconstructed" = 4)) +
  labs(x = "Threshold probability (100-day mortality)", y = "Net benefit", colour = NULL, linetype = NULL,
       title = "Decision curve at 100 days (apparent; shaded = pre-specified 10-30%)") + th
ggsave("output/Fig_dca_100d.png", p2, width = 7, height = 5, dpi = 300)
sink()
