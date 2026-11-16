# 00_functions.R — shared definitions for the revision analysis (see SAP.md)
suppressPackageStartupMessages({
  library(survival); library(rms); library(riskRegression); library(glmnet)
})

SEED  <- 20261010
T_PRI <- 100          # primary horizon (days)
T_EXP <- 200          # exploratory horizon
SURV  <- "Surv(time, DEATH_EVENT)"
NB_THRESH <- c(0.10, 0.20, 0.30)
N_CORES <- as.integer(Sys.getenv("BOOT_CORES", "2"))   # parallel workers for the bootstraps

CANDS <- c("age", "anaemia", "lcpk", "diabetes", "ejection_fraction",
           "high_blood_pressure", "plt100k", "serum_creatinine",
           "serum_sodium", "sex", "smoking")
CONT  <- c("age", "lcpk", "ejection_fraction", "plt100k", "serum_creatinine", "serum_sodium")

LABELS <- c(age = "Age (per year)", anaemia = "Anaemia", lcpk = "log CPK (per log unit)",
            diabetes = "Diabetes", ejection_fraction = "LVEF (per 1%)",
            high_blood_pressure = "High blood pressure", plt100k = "Platelets (per 10^5)",
            serum_creatinine = "Serum creatinine (per 1 mg/dL)",
            serum_sodium = "Serum sodium (per 1 mEq/L)", sex = "Sex (1 vs 0)", smoking = "Smoking",
            ef_30_45 = "LVEF 31-45% vs <=30%", ef_gt45 = "LVEF >45% vs <=30%",
            sc_gt15 = "Serum creatinine >1.5 mg/dL", plt_low = "Platelets <=Q1 vs Q1-Q3",
            plt_high = "Platelets >=Q3 vs Q1-Q3")

load_data <- function(path = "data/heart_failure_clinical_records_dataset.csv") {
  d <- read.csv(path)
  d$lcpk    <- log(d$creatinine_phosphokinase)
  d$plt100k <- d$platelets / 1e5
  # Ahmad (2017) coding — cut-points are outcome-blind
  d$ef_30_45 <- as.integer(d$ejection_fraction > 30 & d$ejection_fraction <= 45)
  d$ef_gt45  <- as.integer(d$ejection_fraction > 45)
  d$sc_gt15  <- as.integer(d$serum_creatinine > 1.5)
  q <- quantile(d$platelets, c(0.25, 0.75))
  d$plt_low  <- as.integer(d$platelets <= q[1])
  d$plt_high <- as.integer(d$platelets >= q[2])
  # data-quality flags (suspected placeholder values)
  d$sc_ph  <- d$serum_creatinine %in% c(1.18, 1.83)
  d$plt_ph <- abs(d$platelets - 263358.03) < 0.01
  d$cpk_ph <- d$creatinine_phosphokinase == 582
  d
}

AHMAD_VARS <- c("age", "sex", "ef_30_45", "ef_gt45", "smoking", "diabetes",
                "high_blood_pressure", "sc_gt15", "serum_sodium", "lcpk", "anaemia",
                "plt_low", "plt_high")

fitcox <- function(vars, dat) coxph(reformulate(vars, SURV), data = dat, ties = "efron")

wald_p <- function(fit) summary(fit)$coefficients[, "Pr(>|z|)"]

# ---- model object: list(vars, beta, S0 = named survival at horizons for LP = 0) ----
baseline_S0 <- function(lp, dat, times = c(T_PRI, T_EXP)) {
  # Log cumulative baseline hazard at LP = 0: Cox model with LP as covariate, coefficient fixed at 1
  # (no iteration), then basehaz(centered = FALSE). Kept on the log scale: raw LPs can be large in
  # magnitude (e.g. sodium x beta ~ -6 to -15), so S0 itself may underflow to 0.
  # Verified identical to survfit(coxph, newdata) predictions.
  tmp <- data.frame(time = dat$time, DEATH_EVENT = dat$DEATH_EVENT, lp = lp)
  f <- coxph(Surv(time, DEATH_EVENT) ~ lp, data = tmp, ties = "efron", init = 1,
             control = coxph.control(iter.max = 0))
  H <- basehaz(f, centered = FALSE)
  setNames(sapply(times, function(t) log(max(c(0, H$hazard[H$time <= t])))), paste0("t", times))
}

make_model <- function(vars, beta, dat, label = NA) {
  lp <- as.numeric(as.matrix(dat[, vars, drop = FALSE]) %*% beta)
  list(label = label, vars = vars, beta = beta, logH0 = baseline_S0(lp, dat))
}

lp_of   <- function(m, dat) as.numeric(as.matrix(dat[, m$vars, drop = FALSE]) %*% m$beta)
risk_at <- function(m, dat, t = T_PRI) 1 - exp(-exp(m$logH0[[paste0("t", t)]] + lp_of(m, dat)))
S0_of   <- function(m, t = T_PRI) exp(-exp(m$logH0[[paste0("t", t)]]))

# ---- development procedures (each returns a model object) ----
backward <- function(vars, dat, alpha = 0.05, max_vars = Inf) {
  repeat {
    fit <- fitcox(vars, dat); p <- wald_p(fit)
    if ((max(p) < alpha && length(vars) <= max_vars) || length(vars) == 1) break
    vars <- setdiff(vars, names(which.max(p)))
  }
  fit
}

dev_fixed <- function(vars, label) function(dat) {
  f <- fitcox(vars, dat); make_model(vars, coef(f), dat, label)
}

dev_BE11 <- function(dat) {               # primary: backward elimination from all 11
  f <- backward(CANDS, dat); make_model(names(coef(f)), coef(f), dat, "BE11")
}

# ORIG: RECONSTRUCTION of the development procedure of the submitted manuscript. The original screening code was
# exploratory and cannot be rerun end to end; the rules below are re-implemented from the description in the submitted manuscript and reproduce
# its univariable estimates and its final model in the full data (R/02, CHECK 2 and CHECK 7):
#   1. univariable Cox model for each of the 11 candidates; keep those with p < 0.05
#   2. add anaemia (retained on the clinical rationale given in the submission)
#   3. drop high blood pressure (excluded on the rationale given in the submission)
#   4. backward elimination on multivariable Wald p < 0.05
orig_start <- function(dat) {
  p_uni <- sapply(CANDS, function(v) unname(wald_p(fitcox(v, dat))))
  setdiff(union(CANDS[p_uni < 0.05], "anaemia"), "high_blood_pressure")
}
dev_ORIG <- function(dat) {
  f <- backward(orig_start(dat), dat)
  make_model(names(coef(f)), coef(f), dat, "ORIG")
}

dev_glmnet <- function(alpha, label) function(dat) {
  X <- as.matrix(dat[, CANDS]); y <- Surv(dat$time, dat$DEATH_EVENT)
  # ties fixed explicitly: Breslow is the glmnet 5.1 default, which a later version will change to Efron
  cv <- cv.glmnet(X, y, family = "cox", alpha = alpha, nfolds = 10, cox.ties = "breslow")
  b  <- as.numeric(coef(cv, s = "lambda.min")); names(b) <- CANDS
  keep <- names(b)[b != 0]
  if (length(keep) == 0) keep <- CANDS[1]
  make_model(keep, b[keep], dat, label)
}

PROCS <- list(
  ORIG     = dev_ORIG,
  M3_fixed = dev_fixed(c("age", "ejection_fraction", "serum_creatinine"), "M3_fixed"),
  BE11     = dev_BE11,
  M4_fixed = dev_fixed(c("age", "ejection_fraction", "serum_creatinine", "high_blood_pressure"), "M4_fixed"),
  FULL11   = dev_fixed(CANDS, "FULL11"),
  AHMAD    = dev_fixed(AHMAD_VARS, "AHMAD"),
  RIDGE    = dev_glmnet(0, "RIDGE"),
  LASSO    = dev_glmnet(1, "LASSO")
)

# ---- parallel map over bootstrap replicates ----
# future.apply with background R sessions (multisession) works on Windows, macOS and Linux. Workers receive every
# object in the global environment (data, indices, procedures, functions). Each replicate sets its own seed, so
# results do not depend on the number of workers; future.seed = TRUE only gives workers valid RNG streams.
boot_lapply <- function(X, FUN, workers = N_CORES) {
  if (workers <= 1) return(lapply(X, FUN))
  oplan <- future::plan(future::multisession, workers = workers); on.exit(future::plan(oplan))
  future.apply::future_lapply(X, FUN, future.seed = TRUE,
                              future.globals = mget(ls(globalenv()), envir = globalenv()),
                              future.packages = c("survival", "rms", "riskRegression", "glmnet", "Hmisc"))
}

# ---- bootstrap bookkeeping: warnings are collected per replicate and procedure, not printed ----
catch_warnings <- function(expr) {
  w <- character()
  v <- withCallingHandlers(expr, warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  list(value = v, warnings = w)
}

# res / warn: one element per replicate, each a list named by procedure
warning_summary <- function(res, warn, procs) {
  summ <- do.call(rbind, lapply(procs, function(p) {
    w <- lapply(warn, function(x) x[[p]])
    data.frame(procedure = p, failed_fits = sum(sapply(res, function(r) is.null(r[[p]]))),
               reps_with_warning = sum(lengths(w) > 0), n_warnings = sum(lengths(w)))
  }))
  msgs <- do.call(rbind, lapply(procs, function(p) {
    tb <- table(gsub("\\s+", " ", unlist(lapply(warn, function(x) x[[p]]))))
    if (length(tb) == 0) return(NULL)
    data.frame(procedure = p, message = names(tb), n = as.vector(tb))
  }))
  list(summary = summ, messages = msgs)
}

# ---- performance measures ----
km_risk <- function(dat, t) {
  s <- summary(survfit(Surv(time, DEATH_EVENT) ~ 1, data = dat), times = t, extend = TRUE)$surv
  1 - as.numeric(s)
}

# IPCW Brier score at t (Graf et al.); censoring KM, G(T-) for events
brier_ipcw <- function(risk, dat, t) {
  cfit <- survfit(Surv(time, 1 - DEATH_EVENT) ~ 1, data = dat)
  G <- stepfun(cfit$time, c(1, cfit$surv))
  Gt_minus <- G(dat$time - 1e-8)
  Gt <- G(t)
  ev <- dat$time <= t & dat$DEATH_EVENT == 1
  al <- dat$time > t
  w  <- numeric(nrow(dat)); w[ev] <- 1 / Gt_minus[ev]; w[al] <- 1 / Gt
  mean(w * ((ev * 1) - risk)^2 * (ev | al))
}

# Net benefit at threshold pt, time t (KM within high-risk group; Vickers et al. 2008)
net_benefit <- function(risk, dat, t, pt) {
  n <- nrow(dat); hi <- risk >= pt; x <- mean(hi)
  if (x == 0) return(0)
  r_hi <- km_risk(dat[hi, ], t)
  x * r_hi - x * (1 - r_hi) * pt / (1 - pt)
}
nb_treat_all <- function(dat, t, pt) { r <- km_risk(dat, t); r - (1 - r) * pt / (1 - pt) }

# Smooth calibration at t (Austin, Harrell & van Klaveren 2020): Cox on rcs(cloglog(risk), 3 knots)
smooth_cal <- function(risk, dat, t = T_PRI) {
  risk <- pmin(pmax(risk, 1e-6), 1 - 1e-6)
  if (length(unique(signif(risk, 8))) < 5) stop("too few distinct predictions for smooth calibration")
  tmp <- data.frame(time = dat$time, DEATH_EVENT = dat$DEATH_EVENT, cll = log(-log(1 - risk)))
  cf  <- coxph(Surv(time, DEATH_EVENT) ~ rms::rcs(cll, 3), data = tmp, ties = "efron")
  obs <- 1 - as.numeric(summary(survfit(cf, newdata = tmp, se.fit = FALSE), times = t, extend = TRUE)$surv)
  list(pred = risk, obs = obs, ICI = mean(abs(obs - risk)),
       E50 = median(abs(obs - risk)), E90 = unname(quantile(abs(obs - risk), 0.9)))
}

perf <- function(m, dat, t = T_PRI) {
  lp <- lp_of(m, dat)
  C  <- concordance(Surv(dat$time, dat$DEATH_EVENT) ~ lp, reverse = TRUE)$concordance
  sl <- unname(coef(coxph(Surv(dat$time, dat$DEATH_EVENT) ~ lp)))
  r  <- risk_at(m, dat, t)
  O  <- km_risk(dat, t)
  bs <- brier_ipcw(r, dat, t); bs0 <- brier_ipcw(rep(O, nrow(dat)), dat, t)
  ici <- tryCatch(smooth_cal(r, dat, t)$ICI, error = function(e) NA_real_)
  nb <- sapply(NB_THRESH, function(p) net_benefit(r, dat, t, p))
  c(C = C, slope = sl, OE = O / mean(r), Brier = bs, IPA = 1 - bs / bs0, ICI = ici,
    setNames(nb, paste0("NB", NB_THRESH * 100)))
}
