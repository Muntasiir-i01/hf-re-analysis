# 12_sensitivity_primary.R — sensitivity analyses for the primary (ridge) and secondary (3-variable) models (SAP §12 A11):
# S1p  exclude the 19 serum-creatinine placeholder rows (1.18 / 1.83; in the file every 1.83 is a death and every 1.18 a
#      survivor, consistent with filling by outcome-group mean), full-process bootstrap (B = 500)
# S2p  placeholder values (creatinine, platelets 263358.03, CPK 582) set to missing, multiple imputation (m = 20, as in
#      07_sensitivity.R), models refitted in each imputed data set (apparent performance)
# S5p  influence for the ridge model: leave-one-out refits with the penalty fixed at its full-data value
# S7p  200-day exploratory calibration-in-the-large (apparent)
# Model definitions identical to R/11_ridge_primary.R.
source("R/00_functions.R"); source("R/00_splines.R")
suppressPackageStartupMessages(library(mice))
d0 <- load_data(); KN <- spline_knots(d0); d <- prep_rcs(d0, KN)
M <- M_ALL; SPL3 <- c("age", "ejection_fraction", "serum_creatinine")
COLS_LIN <- CANDS; P_CAND <- length(CANDS) + length(SPL)

fit_ridge <- function(cols, dat, label, ids, lambda = NULL) {
  X <- as.matrix(dat[, cols]); y <- Surv(dat$time, dat$DEATH_EVENT)
  if (is.null(lambda)) {
    u <- unique(ids); foldid <- sample(rep(1:10, length.out = length(u)))[match(ids, u)]
    lambda <- cv.glmnet(X, y, family = "cox", alpha = 0, foldid = foldid, cox.ties = "breslow")$lambda.min
  }
  g <- glmnet(X, y, family = "cox", alpha = 0, lambda = lambda, cox.ties = "breslow")
  b <- as.numeric(coef(g)); names(b) <- cols
  m <- make_model(cols, b, dat, label); m$lambda <- lambda; m
}
dev_simple <- function(dat) {
  sel <- dev_ORIG(dat)$vars; cols <- spl_cols(sel)
  f <- fitcox(cols, dat); chi <- 2 * diff(f$loglik); g <- max(0, min(1, (chi - P_CAND) / chi)); b <- g * coef(f)
  list(label = "SIMPLE_hs", vars = cols, beta = b, sel = sel, gamma = g,
       logH0 = baseline_S0(as.numeric(as.matrix(dat[, cols, drop = FALSE]) %*% b), dat))
}
DEV <- list(RIDGE = function(dat, ids) fit_ridge(COLS_LIN, dat, "RIDGE", ids), SIMPLE_hs = function(dat, ids) dev_simple(dat))

sink("output/12_sensitivity_primary.txt", split = TRUE)
# note: fit_ridge with lambda chosen inside uses cv.glmnet then a single glmnet fit at lambda.min; coefficients agree with
# coef(cv, s = "lambda.min") of R/11 up to the convergence tolerance of glmnet
set.seed(SEED, kind = "Mersenne-Twister"); chk <- fit_ridge(COLS_LIN, d, "RIDGE", seq_len(nrow(d)))
r11 <- read.csv("output/T11_primary_ridge_coefficients.csv")
cat("Check against R/11 primary model: lambda", signif(chk$lambda, 4), "| max |difference| in coefficients:",
    signif(max(abs(chk$beta[r11$term] - r11$beta_ridge)), 3), "(R/11 values from the reference run; small differences expected if glmnet versions differ)\n")

# ---- S1p: exclude placeholder creatinine rows, full-process bootstrap ----
d1 <- d[!d$sc_ph, ]; B1 <- 500
cat(sprintf("\n== S1p: exclude 19 creatinine placeholder rows: n = %d, deaths = %d; bootstrap B = %d ==\n", nrow(d1), sum(d1$DEATH_EVENT), B1))
set.seed(SEED); IDX1 <- replicate(B1, sample(nrow(d1), replace = TRUE))
APP1 <- lapply(names(DEV), function(p) { set.seed(SEED, kind = "Mersenne-Twister"); DEV[[p]](d1, seq_len(nrow(d1))) }); names(APP1) <- names(DEV)
res1 <- boot_lapply(seq_len(B1), function(b) {
  db <- d1[IDX1[, b], ]
  setNames(lapply(names(DEV), function(p) {
    set.seed(SEED + b, kind = "Mersenne-Twister")
    m <- tryCatch(DEV[[p]](db, IDX1[, b]), error = function(e) NULL); if (is.null(m)) return(NULL)
    list(boot = perf(m, db)[M], orig = perf(m, d1)[M])
  }), names(DEV))
})
s1 <- do.call(rbind, lapply(names(DEV), function(p) {
  app <- perf(APP1[[p]], d1)[M]
  bb <- t(sapply(res1, function(r) if (is.null(r[[p]])) rep(NA, length(M)) else r[[p]]$boot))
  oo <- t(sapply(res1, function(r) if (is.null(r[[p]])) rep(NA, length(M)) else r[[p]]$orig))
  opt <- colMeans(bb - oo, na.rm = TRUE)
  data.frame(analysis = "S1p exclude 19", procedure = p, metric = M, apparent = app, corrected = app - opt, valid = sum(complete.cases(bb)), row.names = NULL)
}))
ref <- read.csv("output/T10_primary_secondary_performance.csv")
s1$reference_all_299 <- ref$corrected[match(paste(s1$procedure, s1$metric), paste(ref$procedure, ref$metric))]
print(transform(s1[s1$metric %in% c("C", "slope", "OE", "IPA", "NB20"), ], apparent = round(apparent, 3), corrected = round(corrected, 3),
                reference_all_299 = round(reference_all_299, 3)), row.names = FALSE)
cat("SIMPLE_hs selects in the reduced data:", paste(APP1$SIMPLE_hs$sel, collapse = " + "), "| heuristic shrinkage", round(APP1$SIMPLE_hs$gamma, 3), "\n")
cat("Ridge coefficients, reduced data vs all 299 (reference run):\n")
print(data.frame(term = CANDS, all_299 = round(r11$beta_ridge[match(CANDS, r11$term)], 4), excl_19 = round(APP1$RIDGE$beta[CANDS], 4)), row.names = FALSE)

# ---- S2p: multiple imputation of placeholder values ----
cat("\n== S2p: placeholders set to missing, multiple imputation (m = 20, PMM; event indicator + Nelson-Aalen in the imputation model) ==\n")
dm <- d0[, c("time", "DEATH_EVENT", CANDS, "creatinine_phosphokinase", "platelets")]
dm$serum_creatinine[d0$sc_ph] <- NA; dm$lcpk[d0$cpk_ph] <- NA; dm$plt100k[d0$plt_ph] <- NA
dm$creatinine_phosphokinase <- NULL; dm$platelets <- NULL
dm$NA_haz <- nelsonaalen(dm, time, DEATH_EVENT)
meth <- make.method(dm); meth[c("time", "DEATH_EVENT", "NA_haz")] <- ""
pred <- make.predictorMatrix(dm); pred[, "time"] <- 0
imp <- mice(dm, m = 20, method = meth, predictorMatrix = pred, seed = SEED, printFlag = FALSE)
s2 <- do.call(rbind, lapply(seq_len(imp$m), function(k) {
  dk <- complete(imp, k); dk$NA_haz <- NULL
  dk <- prep_rcs(dk, KN)
  set.seed(SEED, kind = "Mersenne-Twister"); mr <- DEV$RIDGE(dk, seq_len(nrow(dk))); ms <- DEV$SIMPLE_hs(dk, NULL)
  data.frame(imputation = k, ridge_C = perf(mr, dk)["C"], ridge_IPA = perf(mr, dk)["IPA"], ridge_beta_creatinine = mr$beta["serum_creatinine"],
             simple_C = perf(ms, dk)["C"], simple_IPA = perf(ms, dk)["IPA"], simple_vars = paste(ms$sel, collapse = " + "), row.names = NULL)
}))
appR <- read.csv("output/T10_primary_secondary_performance.csv")
cat("Apparent performance across the 20 imputed data sets (mean, min, max) vs apparent in the data as distributed:\n")
for (v in c("ridge_C", "ridge_IPA", "ridge_beta_creatinine", "simple_C", "simple_IPA"))
  cat(sprintf("  %-22s mean %.3f (%.3f to %.3f)\n", v, mean(s2[[v]]), min(s2[[v]]), max(s2[[v]])))
cat(sprintf("  as distributed: ridge C %.3f, IPA %.3f, creatinine beta %.4f; secondary C %.3f, IPA %.3f\n",
            appR$apparent[appR$procedure == "RIDGE" & appR$metric == "C"], appR$apparent[appR$procedure == "RIDGE" & appR$metric == "IPA"],
            r11$beta_ridge[r11$term == "serum_creatinine"], appR$apparent[appR$procedure == "SIMPLE_hs" & appR$metric == "C"],
            appR$apparent[appR$procedure == "SIMPLE_hs" & appR$metric == "IPA"]))
cat("Secondary-model variable set selected in the imputed data sets:\n"); print(table(s2$simple_vars))
write.csv(rbind(s1[, c("analysis", "procedure", "metric", "apparent", "corrected", "reference_all_299")]), "output/TS14_placeholder_sensitivity_primary.csv", row.names = FALSE)
write.csv(s2, "output/TS14b_multiple_imputation_primary.csv", row.names = FALSE)

# ---- S5p: influence, ridge model (penalty fixed) ----
cat("\n== S5p: influence on the primary ridge model: leave-one-out refits, penalty fixed at", signif(chk$lambda, 4), "==\n")
r_full <- risk_at(chk, d)
loo <- boot_lapply(seq_len(nrow(d)), function(i) {
  m <- fit_ridge(COLS_LIN, d[-i, ], "loo", NULL, lambda = chk$lambda); r <- risk_at(m, d)
  c(max_abs = max(abs(r - r_full)), mean_abs = mean(abs(r - r_full)))
})
loo <- do.call(rbind, loo)
top <- order(loo[, "max_abs"], decreasing = TRUE)[1:5]
cat(sprintf("Largest change in any patient's predicted 100-day risk when one patient is removed: %.3f (median over removals %.4f)\n",
            max(loo[, "max_abs"]), median(loo[, "max_abs"])))
cat("Five most influential patients (row, died, time, change):\n")
print(data.frame(row = top, died = d$DEATH_EVENT[top], time = d$time[top], max_change = round(loo[top, "max_abs"], 3),
                 creatinine = d$serum_creatinine[top], ef = d$ejection_fraction[top], cpk = d$creatinine_phosphokinase[top]), row.names = FALSE)
m5 <- fit_ridge(COLS_LIN, d[-top, ], "drop5", NULL, lambda = chk$lambda); r5 <- risk_at(m5, d)
cat(sprintf("Removing all five together: largest change in predicted risk %.3f, mean %.4f; C in the remaining patients %.3f (all: %.3f)\n",
            max(abs(r5 - r_full)), mean(abs(r5 - r_full)), perf(m5, d[-top, ])["C"], perf(chk, d)["C"]))
write.csv(data.frame(row = seq_len(nrow(d)), loo), "output/TS15_ridge_influence.csv", row.names = FALSE)

# ---- S7p: 200 days, exploratory (apparent; full-data models) ----
cat("\n== S7p: 200 days (exploratory, apparent) ==\n")
km200 <- summary(survfit(Surv(time, DEATH_EVENT) ~ 1, data = d), times = 200)
set.seed(SEED, kind = "Mersenne-Twister"); msec <- dev_simple(d)
s7 <- do.call(rbind, lapply(list(RIDGE = chk, SIMPLE_hs = msec), function(m) {
  r <- risk_at(m, d, t = 200); data.frame(n_at_risk_200 = km200$n.risk, KM_risk_200 = 1 - km200$surv, mean_pred_200 = mean(r), OE_200 = (1 - km200$surv) / mean(r))
}))
s7$procedure <- rownames(s7); print(transform(s7, KM_risk_200 = round(KM_risk_200, 3), mean_pred_200 = round(mean_pred_200, 3), OE_200 = round(OE_200, 3)), row.names = FALSE)
write.csv(s7, "output/TS16_200day_primary.csv", row.names = FALSE)
sink()
