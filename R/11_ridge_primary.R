# 11_ridge_primary.R — primary model of revision 2 (SAP §12 A10): ridge-penalised Cox model with all 11 candidates,
# no variable selection. Secondary (parsimonious) model: age, LVEF, serum creatinine with 3-knot splines, obtained by the
# reconstructed submitted procedure (ORIG: univariable screening + backward elimination, repeated in every replicate),
# shrunk by the heuristic factor of van Houwelingen & le Cessie, recomputed in every replicate.
# Sensitivity: ridge with 3-knot splines for age, LVEF and serum creatinine.
#
# Bootstrap: same indices as 04/06 (seed 20261010, B = 1000). The ridge penalty is re-tuned by 10-fold CV in every
# replicate. CV folds are assigned by patient, so copies of the same patient in a bootstrap sample stay in one fold;
# otherwise a patient can be in the training and the test fold at once, CV under-estimates overfitting and chooses
# too small a penalty (seen in a check: lambda at the lower end of the grid in most spline-ridge replicates).
# Hence RIDGE here differs from the RIDGE comparator of 04 (default random folds), which is kept unchanged.
# Runs in chunks: FROM/TO select replicates; COMBINE=1 runs a chunk then combines; COMBINE=only combines.
source("R/00_functions.R"); source("R/00_splines.R")
suppressPackageStartupMessages(library(ggplot2))
d  <- load_data(); KN <- spline_knots(d); d <- prep_rcs(d, KN)
B  <- 1000
set.seed(SEED); IDX <- replicate(B, sample(nrow(d), replace = TRUE))
M  <- M_ALL

SPL3     <- c("age", "ejection_fraction", "serum_creatinine")
COLS_LIN <- CANDS
COLS_RCS <- c(spl_cols(SPL3), setdiff(CANDS, SPL3))
# heuristic shrinkage, p = all candidate degrees of freedom examined: 11 linear terms + one non-linear spline term
# for each of the 6 continuous candidates that the procedure could select and refit with splines
P_CAND <- length(CANDS) + length(SPL)
SEED_RCS <- 100000                         # seed offset for the CV folds of the spline ridge model

fit_ridge <- function(cols, dat, label, ids) {
  X <- as.matrix(dat[, cols]); y <- Surv(dat$time, dat$DEATH_EVENT)
  u <- unique(ids); foldid <- sample(rep(1:10, length.out = length(u)))[match(ids, u)]   # folds by patient
  cv <- cv.glmnet(X, y, family = "cox", alpha = 0, foldid = foldid, cox.ties = "breslow")
  b <- as.numeric(coef(cv, s = "lambda.min")); names(b) <- cols
  m <- make_model(cols, b, dat, label)
  m$lambda <- cv$lambda.min; m$lambda_edge <- cv$lambda.min %in% range(cv$lambda); m
}
dev_simple <- function(dat, ids) {
  sel <- dev_ORIG(dat)$vars; cols <- spl_cols(sel)
  f <- fitcox(cols, dat); chi <- 2 * diff(f$loglik)
  g <- max(0, min(1, (chi - P_CAND) / chi)); b <- g * coef(f)
  list(label = "SIMPLE_hs", vars = cols, beta = b, beta_unshrunk = coef(f), sel = sel, chi2 = chi, gamma = g,
       logH0 = baseline_S0(as.numeric(as.matrix(dat[, cols, drop = FALSE]) %*% b), dat))
}
DEV <- list(RIDGE     = function(dat, ids) fit_ridge(COLS_LIN, dat, "RIDGE", ids),
            RIDGE_rcs = function(dat, ids) fit_ridge(COLS_RCS, dat, "RIDGE_rcs", ids),
            SIMPLE_hs = dev_simple)
SEEDOFF <- c(RIDGE = 0, RIDGE_rcs = SEED_RCS, SIMPLE_hs = 0)

c100 <- function(m, dat) {
  tt <- pmin(dat$time, T_PRI); ee <- dat$DEATH_EVENT * (dat$time <= T_PRI)
  concordance(Surv(tt, ee) ~ lp_of(m, dat), reverse = TRUE)$concordance
}
cll <- function(p) log(-log(1 - pmin(pmax(p, 1e-6), 1 - 1e-6)))
cal_curve <- function(risk, dat, x, t = T_PRI) {          # as in 09_calibration_h2h.R
  z <- cll(risk); basis <- rcspline.eval(z, nk = 3, inclx = TRUE); k <- attr(basis, "knots")
  tmp <- data.frame(time = dat$time, DEATH_EVENT = dat$DEATH_EVENT, z1 = basis[, 1], z2 = basis[, 2])
  cf <- coxph(Surv(time, DEATH_EVENT) ~ z1 + z2, data = tmp, ties = "efron")
  nb <- rcspline.eval(cll(x), knots = k, inclx = TRUE)
  1 - as.numeric(summary(survfit(cf, newdata = data.frame(z1 = nb[, 1], z2 = nb[, 2]), se.fit = FALSE), times = t, extend = TRUE)$surv)
}

# ---- apparent models (CV folds seeded as in 04 for RIDGE) ----
APP <- lapply(names(DEV), function(p) { set.seed(SEED + SEEDOFF[[p]], kind = "Mersenne-Twister"); DEV[[p]](d, seq_len(nrow(d))) })
names(APP) <- names(DEV)
GRID <- lapply(APP, function(m) { r <- risk_at(m, d); g <- seq(quantile(r, 0.01), quantile(r, 0.99), length.out = 60); list(grid = g, x = c(g, r)) })

one_rep <- function(b) {
  db <- d[IDX[, b], ]
  setNames(lapply(names(DEV), function(p) {
    set.seed(SEED + SEEDOFF[[p]] + b, kind = "Mersenne-Twister")
    cw <- catch_warnings({
    m <- tryCatch(DEV[[p]](db, IDX[, b]), error = function(e) NULL); if (is.null(m)) return(list(failed = TRUE))
    x <- GRID[[p]]$x
    list(boot = perf(m, db), orig = perf(m, d), c100_boot = c100(m, db), c100_orig = c100(m, d),
         pred = risk_at(m, d), vars = m$vars, lambda = m$lambda, lambda_edge = m$lambda_edge, gamma = m$gamma, sel = m$sel,
         cal = tryCatch(cal_curve(risk_at(m, db), db, x) - cal_curve(risk_at(m, d), d, x), error = function(e) rep(NA_real_, length(x))))
    })
    out <- cw$value; out$warnings <- cw$warnings; out
  }), names(DEV))
}

FROM <- as.integer(Sys.getenv("FROM", "1")); TO <- as.integer(Sys.getenv("TO", as.character(B)))
dir.create("output/boot_chunks", showWarnings = FALSE)
if (Sys.getenv("COMBINE") != "only") {
  t0 <- Sys.time(); out <- boot_lapply(FROM:TO, one_rep)
  saveRDS(out, sprintf("output/boot_chunks/R%d_%04d_%04d.rds", B, FROM, TO))
  cat("chunk", FROM, "-", TO, "time:", format(Sys.time() - t0), "\n")
}
if (!(Sys.getenv("COMBINE") %in% c("1", "only"))) quit(save = "no")

files <- sort(list.files("output/boot_chunks", sprintf("^R%d_", B), full.names = TRUE))
res <- do.call(c, lapply(files, readRDS)); stopifnot(length(res) == B)
saveRDS(list(B = B, IDX = IDX, res = res, apparent = APP, knots = KN), sprintf("output/bootstrap_ridge_B%d.rds", B))
bt <- readRDS("output/bootstrap_B1000.rds")
sink("output/11_ridge_primary.txt", split = TRUE)
cat("Bootstrap indices identical to 04 and 06 (needed for the paired comparisons):", identical(IDX, bt$IDX), "\n")
stopifnot(identical(IDX, bt$IDX))
cat("CV folds for the ridge penalty assigned by patient (bootstrap copies of a patient kept in one fold)\n")
for (b in seq_len(B)) for (p in names(DEV)) if (isTRUE(res[[b]][[p]]$failed)) res[[b]][p] <- list(NULL)
wsum <- do.call(rbind, lapply(names(DEV), function(p) {
  w <- lapply(res, function(r) r[[p]]$warnings)
  data.frame(procedure = p, failed_fits = sum(sapply(res, function(r) is.null(r[[p]]))), reps_with_warning = sum(lengths(w) > 0), n_warnings = sum(lengths(w)))
}))
wmsg <- do.call(rbind, lapply(names(DEV), function(p) {
  tb <- table(gsub("\\s+", " ", unlist(lapply(res, function(r) r[[p]]$warnings)))); if (length(tb) == 0) return(NULL)
  data.frame(procedure = p, message = names(tb), n = as.vector(tb))
}))
cat("\n== Failed fits and warnings across bootstrap replicates ==\n"); print(wsum, row.names = FALSE); if (!is.null(wmsg)) print(wmsg, row.names = FALSE)
write.csv(wsum, sprintf("output/bootstrap_ridge_warnings_B%d.csv", B), row.names = FALSE)
if (!is.null(wmsg)) write.csv(wmsg, sprintf("output/bootstrap_ridge_warning_messages_B%d.csv", B), row.names = FALSE)

# ---- optimism-corrected performance, same interval construction as Table 4 ----
grab <- function(res, p, what) t(sapply(res, function(r) if (is.null(r[[p]])) rep(NA_real_, length(M)) else r[[p]][[what]][M]))
corrected <- function(p) {
  app <- perf(APP[[p]], d)[M]; bb <- grab(res, p, "boot"); oo <- grab(res, p, "orig"); opt <- colMeans(bb - oo, na.rm = TRUE)
  lo <- apply(bb, 2, quantile, 0.025, na.rm = TRUE) - opt; hi <- apply(bb, 2, quantile, 0.975, na.rm = TRUE) - opt
  # slope: percentiles of replicate-wise corrected values (as in Table 4). ICI: no interval reported. It is bounded at 0
  # and skewed; neither construction gives a usable interval (location shift excluded the estimate, replicate-wise went below 0)
  rc <- app["slope"] - (bb[, "slope"] - oo[, "slope"]); lo["slope"] <- quantile(rc, 0.025, na.rm = TRUE); hi["slope"] <- quantile(rc, 0.975, na.rm = TRUE)
  lo["ICI"] <- NA; hi["ICI"] <- NA
  cb <- sapply(res, function(r) r[[p]]$c100_boot); co <- sapply(res, function(r) r[[p]]$c100_orig)
  a100 <- c100(APP[[p]], d); o100 <- mean(cb - co, na.rm = TRUE)
  rbind(data.frame(procedure = p, metric = M, apparent = app, optimism = opt, corrected = app - opt, lo = lo, hi = hi, row.names = NULL),
        data.frame(procedure = p, metric = "C_0_100d", apparent = a100, optimism = o100, corrected = a100 - o100,
                   lo = quantile(cb, 0.025, na.rm = TRUE) - o100, hi = quantile(cb, 0.975, na.rm = TRUE) - o100, row.names = NULL))
}
perf_tab <- do.call(rbind, lapply(names(DEV), corrected))
write.csv(perf_tab, "output/T10_primary_secondary_performance.csv", row.names = FALSE)
cat("\n== Optimism-corrected performance at 100 days (B = 1000; lo/hi: location-shifted percentile interval; slope: replicate-wise corrected; ICI: no interval) ==\n")
cat("RIDGE = primary; SIMPLE_hs = secondary parsimonious model; RIDGE_rcs = sensitivity\n")
print(transform(perf_tab, apparent = round(apparent, 3), optimism = round(optimism, 3), corrected = round(corrected, 3), lo = round(lo, 3), hi = round(hi, 3)), row.names = FALSE)

# ---- like-for-like comparison of all strategies (one table, same bootstrap samples) ----
lin_tab <- do.call(rbind, lapply(c("FULL11", "BE11", "LASSO", "RIDGE", "AHMAD", "ORIG", "M3_fixed"), function(p) {
  app <- bt$apparent[[p]]$perf[M]; bb <- grab(bt$res, p, "boot"); oo <- grab(bt$res, p, "orig")
  data.frame(procedure = if (p == "RIDGE") "RIDGE (04, random folds)" else p, t(app - colMeans(bb - oo, na.rm = TRUE)), check.names = FALSE)
}))
ts9 <- read.csv("output/TS9_final_shrunken_model_performance.csv")
prev <- data.frame(procedure = "BE11_rcs_shrunk (previous final)", t(setNames(ts9$corrected[match(M, ts9$metric)], M)), check.names = FALSE)
new_tab <- do.call(rbind, lapply(names(DEV), function(p) { x <- perf_tab[perf_tab$procedure == p & perf_tab$metric %in% M, ]
  data.frame(procedure = p, t(setNames(x$corrected, x$metric)), check.names = FALSE) }))
cmp <- rbind(new_tab, prev, lin_tab)
ts8 <- read.csv("output/TS8_optimism_with_form_choice.csv")
cmp$note <- ""; cmp$note[cmp$procedure == "BE11_rcs_shrunk (previous final)"] <-
  sprintf("C including the linear-vs-spline choice: %.3f (TS8); shrinkage factor fixed in replicates", ts8$corrected_with_choice[ts8$metric == "C"])
cmp$note[cmp$procedure == "M3_fixed"] <- "variable set taken from the data; selection not repeated in replicates (optimistic)"
write.csv(cmp, "output/T10b_all_strategies_corrected.csv", row.names = FALSE)
cat("\n== All strategies, optimism-corrected at 100 days (same bootstrap samples) ==\n")
print(transform(cmp[, c("procedure", M)], C = round(C, 3), slope = round(slope, 3), OE = round(OE, 3), Brier = round(Brier, 3),
                IPA = round(IPA, 3), ICI = round(ICI, 3), NB10 = round(NB10, 3), NB20 = round(NB20, 3), NB30 = round(NB30, 3)), row.names = FALSE)
cat(paste(cmp$procedure[cmp$note != ""], cmp$note[cmp$note != ""], sep = ": "), sep = "\n")

# ---- paired differences against the primary model (cost of parsimony etc.) ----
paired <- function(a, res_a, app_a, b, res_b, app_b, metrics = M) {
  appd <- app_a[metrics] - app_b[metrics]
  ga <- function(rs, p, w) t(sapply(rs, function(r) if (is.null(r[[p]])) rep(NA_real_, length(metrics)) else r[[p]][[w]][metrics]))
  od <- (ga(res_a, a, "boot") - ga(res_a, a, "orig")) - (ga(res_b, b, "boot") - ga(res_b, b, "orig"))
  od <- matrix(od, ncol = length(metrics), dimnames = list(NULL, metrics)); optd <- colMeans(od, na.rm = TRUE)
  bd <- matrix(ga(res_a, a, "boot") - ga(res_b, b, "boot"), ncol = length(metrics), dimnames = list(NULL, metrics))
  lo <- apply(bd, 2, quantile, 0.025, na.rm = TRUE) - optd; hi <- apply(bd, 2, quantile, 0.975, na.rm = TRUE) - optd
  if ("slope" %in% metrics) { rc <- appd["slope"] - od[, "slope"]; lo["slope"] <- quantile(rc, 0.025, na.rm = TRUE); hi["slope"] <- quantile(rc, 0.975, na.rm = TRUE) }
  data.frame(comparison = paste(a, "minus", b), metric = metrics, diff = appd - optd, lo = lo, hi = hi, row.names = NULL)
}
appR <- perf(APP$RIDGE, d)[M]
cat("RIDGE (04) below = ridge with default random CV folds, as in Table 4\n")
rb <- readRDS("output/bootstrap_rcs_B1000.rds")
pair_tab <- rbind(
  paired("SIMPLE_hs", res, perf(APP$SIMPLE_hs, d)[M], "RIDGE", res, appR),
  paired("RIDGE_rcs", res, perf(APP$RIDGE_rcs, d)[M], "RIDGE", res, appR),
  do.call(rbind, lapply(c("FULL11", "BE11", "LASSO", "AHMAD", "ORIG", "RIDGE"), function(p) paired(p, bt$res, bt$apparent[[p]]$perf[M], "RIDGE", res, appR))),
  paired("BE11_rcs", rb$res, rb$apparent$BE11_rcs$perf[M], "RIDGE", res, appR, metrics = "C"))
pair_tab$comparison[pair_tab$comparison == "RIDGE minus RIDGE"] <- "RIDGE (04, random folds) minus RIDGE"
write.csv(pair_tab, "output/T14_paired_vs_primary.csv", row.names = FALSE)
cat("\n== Paired optimism-corrected differences against the primary model (RIDGE); same bootstrap samples ==\n")
cat("BE11_rcs: C only (C does not depend on shrinkage; the other measures would need the shrunken replicates)\n")
print(transform(pair_tab[pair_tab$metric %in% c("C", "slope", "Brier", "IPA", "NB20"), ], diff = round(diff, 3), lo = round(lo, 3), hi = round(hi, 3)), row.names = FALSE)

# ---- tuning-parameter and calibration-slope variability (Martin et al. 2021) ----
lam <- sapply(res, function(r) r$RIDGE$lambda); lam_r <- sapply(res, function(r) r$RIDGE_rcs$lambda)
edge <- sapply(res, function(r) r$RIDGE$lambda_edge); edge_r <- sapply(res, function(r) r$RIDGE_rcs$lambda_edge)
gam <- sapply(res, function(r) r$SIMPLE_hs$gamma)
sl_test <- sapply(names(DEV), function(p) sapply(res, function(r) r[[p]]$orig["slope"]))
qs <- c(0.025, 0.25, 0.5, 0.75, 0.975)
var_tab <- rbind(
  data.frame(quantity = "RIDGE lambda", apparent = APP$RIDGE$lambda, t(quantile(lam, qs)), at_grid_edge_pct = 100 * mean(edge), check.names = FALSE),
  data.frame(quantity = "RIDGE_rcs lambda", apparent = APP$RIDGE_rcs$lambda, t(quantile(lam_r, qs)), at_grid_edge_pct = 100 * mean(edge_r), check.names = FALSE),
  data.frame(quantity = "SIMPLE_hs heuristic shrinkage factor", apparent = APP$SIMPLE_hs$gamma, t(quantile(gam, qs)), at_grid_edge_pct = NA, check.names = FALSE),
  do.call(rbind, lapply(names(DEV), function(p) data.frame(quantity = paste(p, "calibration slope of replicate model in original data"),
          apparent = NA, t(quantile(sl_test[, p], qs, na.rm = TRUE)), at_grid_edge_pct = NA, check.names = FALSE))))
var_tab$pct_slope_below_0.8 <- c(NA, NA, NA, sapply(names(DEV), function(p) 100 * mean(sl_test[, p] < 0.8, na.rm = TRUE)))
var_tab$pct_slope_above_1.2 <- c(NA, NA, NA, sapply(names(DEV), function(p) 100 * mean(sl_test[, p] > 1.2, na.rm = TRUE)))
write.csv(var_tab, "output/TS11_tuning_and_slope_variability.csv", row.names = FALSE)
cat("\n== Variability of the penalty, shrinkage factor and calibration slope across replicates ==\n")
print(transform(var_tab, apparent = signif(apparent, 3)), digits = 3, row.names = FALSE)
cat("SIMPLE_hs selected variable set in replicates (% of replicates, top 5):\n")
print(round(100 * head(sort(table(sapply(res, function(r) paste(sort(r$SIMPLE_hs$sel), collapse = " + "))), decreasing = TRUE), 5) / B, 1))

# ---- prediction instability (Riley & Collins 2023): replicate-model predictions in the original patients ----
inst <- do.call(rbind, lapply(names(DEV), function(p) {
  P <- sapply(res, function(r) r[[p]]$pred); a <- risk_at(APP[[p]], d); mape_i <- rowMeans(abs(P - a), na.rm = TRUE)
  lo <- apply(P, 1, quantile, 0.025, na.rm = TRUE); hi <- apply(P, 1, quantile, 0.975, na.rm = TRUE)
  data.frame(procedure = p, id = seq_len(nrow(d)), apparent_risk = a, mape = mape_i, pred_lo = lo, pred_hi = hi)
}))
write.csv(inst, "output/TS12_prediction_instability.csv", row.names = FALSE)
cat("\n== Prediction instability at 100 days: mean absolute prediction error (MAPE) between replicate and apparent models ==\n")
print(aggregate(cbind(mape, width = pred_hi - pred_lo) ~ procedure, inst, function(x) round(c(mean = mean(x), max = max(x)), 3)), row.names = FALSE)
set.seed(SEED)
sub <- do.call(rbind, lapply(names(DEV), function(p) {
  P <- sapply(res, function(r) r[[p]]$pred); a <- risk_at(APP[[p]], d); k <- sample(B, 200)
  data.frame(procedure = p, apparent = rep(a, length(k)), replicate = as.vector(P[, k]))
}))
g <- ggplot(sub, aes(apparent, replicate)) + geom_point(alpha = 0.03, size = 0.4) + geom_abline(linetype = 2) +
  facet_wrap(~procedure) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Predicted 100-day risk, model developed in full data", y = "Predicted risk, 200 bootstrap models",
       title = "Prediction instability plot") + theme_bw()
ggsave("output/FigS_prediction_instability.png", g, width = 9, height = 3.8, dpi = 300)
vd <- rbind(data.frame(quantity = "RIDGE: log10(lambda)", value = log10(lam)), data.frame(quantity = "RIDGE: calibration slope in original data", value = sl_test[, "RIDGE"]))
g <- ggplot(vd, aes(value)) + geom_histogram(bins = 40, fill = "grey60", colour = "white") + facet_wrap(~quantity, scales = "free_x") +
  labs(x = NULL, y = "Bootstrap replicates", title = "Variability of the ridge penalty and of the calibration slope (B = 1000)") + theme_bw()
ggsave("output/FigS_ridge_lambda_slope.png", g, width = 8, height = 3.5, dpi = 300)

# ---- optimism-corrected smooth calibration curves ----
curves <- do.call(rbind, lapply(names(DEV), function(p) {
  opt <- do.call(rbind, lapply(res, function(r) r[[p]]$cal)); r <- risk_at(APP[[p]], d); x <- GRID[[p]]$x
  app <- cal_curve(r, d, x); mo <- colMeans(opt, na.rm = TRUE); cor <- app - mo; ig <- seq_along(GRID[[p]]$grid); ip <- -ig
  cat(sprintf("%-10s ICI at observed predictions: apparent %.3f, optimism-corrected %.3f (valid replicates %d)\n", p,
              mean(abs(app[ip] - r)), mean(abs(cor[ip] - r)), sum(complete.cases(opt))))
  data.frame(procedure = p, pred = x[ig], apparent = app[ig], corrected = cor[ig],
             corrected_lo = cor[ig] - (apply(opt[, ig], 2, quantile, 0.975, na.rm = TRUE) - mo[ig]),
             corrected_hi = cor[ig] - (apply(opt[, ig], 2, quantile, 0.025, na.rm = TRUE) - mo[ig]))
}))
write.csv(curves, "output/TS13_calibration_curves_primary.csv", row.names = FALSE)
cat("corrected_lo/hi = spread of the replicate optimism (variability of the correction), not a confidence interval\n")
cd <- rbind(data.frame(curves[, c("procedure", "pred")], obs = curves$apparent, type = "Apparent"),
            data.frame(curves[, c("procedure", "pred")], obs = curves$corrected, type = "Optimism-corrected"))
rug <- data.frame(procedure = rep(names(DEV), each = nrow(d)), pred = unlist(lapply(APP, function(m) risk_at(m, d))))
g <- ggplot(cd, aes(pred, obs, linetype = type)) + geom_abline(colour = "grey50") + geom_line() +
  geom_ribbon(data = curves, aes(x = pred, ymin = corrected_lo, ymax = corrected_hi), inherit.aes = FALSE, alpha = 0.15) +
  geom_rug(data = rug, aes(x = pred), inherit.aes = FALSE, alpha = 0.3, sides = "b") + facet_wrap(~procedure) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) + labs(x = "Predicted 100-day risk", y = "Observed 100-day risk (smooth calibration)", linetype = NULL,
  title = "Smooth calibration at 100 days", subtitle = "Band: spread of the bootstrap optimism (variability of the correction)") +
  theme_bw() + theme(legend.position = "bottom")
ggsave("output/Fig_calibration_primary.png", g, width = 9, height = 4.3, dpi = 300)

# ---- primary model specification ----
f11 <- bt$apparent$FULL11$model
X <- as.matrix(d[, CANDS])
coef_tab <- data.frame(term = CANDS, label = unname(LABELS[CANDS]), beta_ridge = APP$RIDGE$beta[CANDS], HR_ridge = exp(APP$RIDGE$beta[CANDS]),
                       beta_per_SD = APP$RIDGE$beta[CANDS] * apply(X, 2, sd), beta_unpenalised_FULL11 = f11$beta[CANDS],
                       ratio_ridge_to_unpenalised = APP$RIDGE$beta[CANDS] / f11$beta[CANDS], row.names = NULL)
write.csv(coef_tab, "output/T11_primary_ridge_coefficients.csv", row.names = FALSE)
cat("\n== Primary model: ridge Cox, all 11 candidates. lambda.min =", signif(APP$RIDGE$lambda, 4),
    "| log cumulative baseline hazard at 100 d (all predictors = 0):", signif(APP$RIDGE$logH0[["t100"]], 8), "==\n")
cat("Coefficients are penalised log hazard ratios (no standard errors or p-values: not defined for ridge estimates)\n")
print(transform(coef_tab[, -2], beta_ridge = round(beta_ridge, 4), HR_ridge = round(HR_ridge, 3), beta_per_SD = round(beta_per_SD, 3),
                beta_unpenalised_FULL11 = round(beta_unpenalised_FULL11, 4), ratio_ridge_to_unpenalised = round(ratio_ridge_to_unpenalised, 2)), row.names = FALSE)
cat("Predicted 100-day risk = 1 - exp(-exp(logH0_100 + sum(beta * x))), x on the scales of the data (lcpk = log CPK; platelets per 10^5/uL)\n")
sm <- APP$SIMPLE_hs
spec2 <- data.frame(term = sm$vars, beta_unshrunk = sm$beta_unshrunk, beta_shrunk = sm$beta, shrinkage = sm$gamma, row.names = NULL)
write.csv(spec2, "output/T11b_secondary_model_specification.csv", row.names = FALSE)
cat(sprintf("\n== Secondary model (SIMPLE_hs): %s | model chi2 %.2f, candidate df %d, heuristic shrinkage %.3f | logH0(100) %.6f ==\n",
            paste(sm$sel, collapse = " + "), sm$chi2, P_CAND, sm$gamma, sm$logH0[["t100"]]))
print(transform(spec2, beta_unshrunk = round(beta_unshrunk, 5), beta_shrunk = round(beta_shrunk, 5)), row.names = FALSE)
cat("Spline knots (10th/50th/90th percentiles):\n"); print(sapply(KN[SPL3], round, 2))

# ---- worked examples (other predictors at stated reference values) ----
ex <- data.frame(patient = c("A", "B", "C", "D"), age = c(55, 60, 70, 65), serum_creatinine = c(1.0, 1.5, 2.5, 2.0),
                 ejection_fraction = c(50, 35, 25, 30), high_blood_pressure = c(0, 1, 1, 0), sex = 1, anaemia = 0, diabetes = 0,
                 smoking = 0, serum_sodium = 137, creatinine_phosphokinase = 250, platelets = 262000)
ex$lcpk <- log(ex$creatinine_phosphokinase); ex$plt100k <- ex$platelets / 1e5
exs <- prep_new(ex, KN)
ex_out <- data.frame(ex[, c("patient", "age", "serum_creatinine", "ejection_fraction", "high_blood_pressure")],
                     LP_primary = lp_of(APP$RIDGE, exs), risk100_primary = 100 * risk_at(APP$RIDGE, exs),
                     risk100_secondary = 100 * risk_at(APP$SIMPLE_hs, exs), risk100_ridge_rcs = 100 * risk_at(APP$RIDGE_rcs, exs))
# check against survfit(newdata): Cox model with the LP as single covariate, coefficient fixed at 1; survfit handles the
# centring internally, so agreement confirms that the uncentred baseline hazard is used correctly
of <- coxph(Surv(time, DEATH_EVENT) ~ lp, data = data.frame(d[, c("time", "DEATH_EVENT")], lp = lp_of(APP$RIDGE, d)), ties = "efron",
            init = 1, control = coxph.control(iter.max = 0))
sf <- 100 * (1 - summary(survfit(of, newdata = data.frame(lp = ex_out$LP_primary)), times = T_PRI)$surv)
cat("\nWorked examples: survfit(newdata) check, max |difference| in % risk:", signif(max(abs(sf - ex_out$risk100_primary)), 3), "\n")
write.csv(ex_out, "output/T12_worked_examples_primary.csv", row.names = FALSE)
cat("== Worked examples, predicted 100-day risk (%) | other predictors: male, no anaemia/diabetes/smoking, sodium 137, CPK 250, platelets 262 000 ==\n")
print(transform(ex_out, LP_primary = round(LP_primary, 3), risk100_primary = round(risk100_primary, 1), risk100_secondary = round(risk100_secondary, 1),
                risk100_ridge_rcs = round(risk100_ridge_rcs, 1)), row.names = FALSE)

# ---- risk thirds of the primary model (illustration only) ----
r1 <- risk_at(APP$RIDGE, d); grp <- cut(r1, quantile(r1, c(0, 1/3, 2/3, 1)), include.lowest = TRUE, labels = c("Low", "Intermediate", "High"))
km <- summary(survfit(Surv(time, DEATH_EVENT) ~ grp, data = d), times = T_PRI, extend = TRUE)
hr <- summary(coxph(Surv(time, DEATH_EVENT) ~ grp, data = d))$conf.int
rg <- data.frame(group = levels(grp), n = as.vector(table(grp)), deaths_total = as.vector(tapply(d$DEATH_EVENT, grp, sum)),
                 n_at_risk_100 = km$n.risk, KM_risk100 = round(100 * (1 - km$surv), 1), KM_lo = round(100 * (1 - km$upper), 1),
                 KM_hi = round(100 * (1 - km$lower), 1), mean_pred_risk100 = round(100 * tapply(r1, grp, mean), 1),
                 pred_range = tapply(r1, grp, function(x) sprintf("%.1f-%.1f", 100 * min(x), 100 * max(x))),
                 HR = c(1, round(hr[, 1], 2)), HR_lo = c(NA, round(hr[, 3], 2)), HR_hi = c(NA, round(hr[, 4], 2)), row.names = NULL)
write.csv(rg, "output/T13_risk_groups_primary.csv", row.names = FALSE)
cat("\n== Thirds of predicted risk, primary model (data-derived cut-points; illustration only) ==\n"); print(rg, row.names = FALSE)

# ---- decision curve, primary and secondary model (apparent; corrected NB at 10/20/30% in T10) ----
pts <- seq(0.01, 0.99, 0.01)
r2 <- risk_at(APP$SIMPLE_hs, d)
dca <- data.frame(threshold = pts, treat_all = sapply(pts, function(p) nb_treat_all(d, T_PRI, p)), treat_none = 0,
                  primary = sapply(pts, function(p) net_benefit(r1, d, T_PRI, p)), secondary = sapply(pts, function(p) net_benefit(r2, d, T_PRI, p)),
                  n_above_primary = sapply(pts, function(p) sum(r1 >= p)), n_above_secondary = sapply(pts, function(p) sum(r2 >= p)))
write.csv(dca, "output/T15_dca_primary.csv", row.names = FALSE)
for (p in c("primary", "secondary")) {
  ok <- dca$threshold[dca[[p]] > pmax(dca$treat_all, 0) + 1e-12]
  cat(sprintf("DCA %-9s (apparent): net benefit above treat-all and treat-none at thresholds %s (%d of %d grid points from %.2f to %.2f)\n",
              p, if (length(ok)) sprintf("%.2f-%.2f", min(ok), max(ok)) else "none", length(ok), sum(pts >= min(ok) & pts <= max(ok)), min(ok), max(ok)))
}
cat("Patients with predicted risk above 40% / 60% / 80% (primary):", sapply(c(.4, .6, .8), function(p) sum(r1 >= p)), "\n")
dl <- rbind(data.frame(threshold = pts, nb = dca$treat_all, strategy = "Treat all"), data.frame(threshold = pts, nb = 0, strategy = "Treat none"),
            data.frame(threshold = pts, nb = dca$primary, strategy = "Primary (ridge)"), data.frame(threshold = pts, nb = dca$secondary, strategy = "Secondary (3-variable)"))
g <- ggplot(dl, aes(threshold, nb, colour = strategy)) + annotate("rect", xmin = 0.10, xmax = 0.30, ymin = -Inf, ymax = Inf, alpha = 0.08) +
  geom_line() + coord_cartesian(ylim = c(-0.05, 0.3), xlim = c(0, 0.6)) +
  labs(x = "Threshold probability (100-day risk)", y = "Net benefit (apparent)", colour = NULL, title = "Decision curve at 100 days",
       subtitle = "Shaded: pre-specified range 10-30%; optimism-corrected values at 10/20/30% in Table 10") + theme_bw() + theme(legend.position = "bottom")
ggsave("output/Fig_dca_primary.png", g, width = 7, height = 5, dpi = 300)

# ---- proportional hazards of the primary linear predictor ----
lpd <- data.frame(d[, c("time", "DEATH_EVENT")], lp = lp_of(APP$RIDGE, d))
z1 <- cox.zph(coxph(Surv(time, DEATH_EVENT) ~ lp, data = lpd), transform = "km")
l100 <- transform(lpd, DEATH_EVENT = DEATH_EVENT * (time <= T_PRI), time = pmin(time, T_PRI))
z2 <- cox.zph(coxph(Surv(time, DEATH_EVENT) ~ lp, data = l100), transform = "km")
z3 <- cox.zph(fitcox(CANDS, d), transform = "km")
cat("\n== Proportional hazards (scaled Schoenfeld, KM time) ==\n")
cat(sprintf("Primary LP, whole follow-up: p = %.3f | restricted to 0-100 days: p = %.3f\n", z1$table["lp", "p"], z2$table["lp", "p"]))
cat("Per predictor, unpenalised 11-variable model (descriptive):\n"); print(round(z3$table, 3))
sink()
