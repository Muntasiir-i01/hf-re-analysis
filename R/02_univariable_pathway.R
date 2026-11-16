# 02_univariable_pathway.R — Table 2 (univariable), Table 3 (development pathway),
# Ahmad reconstruction check, centring check, Brier/AUC cross-check vs riskRegression
source("R/00_functions.R")
d <- load_data()
sink("output/02_univariable_pathway.txt", split = TRUE)
fmtp <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
hr_tab <- function(fit) {
  s <- summary(fit)
  data.frame(term = rownames(s$conf.int), HR = s$conf.int[, 1], lo = s$conf.int[, 3], hi = s$conf.int[, 4],
             p = s$coefficients[, "Pr(>|z|)"], row.names = NULL)
}

cat("== Table 2: univariable Cox (Efron ties) ==\n")
uni <- do.call(rbind, lapply(CANDS, function(v) hr_tab(fitcox(v, d))))
uni_raw <- do.call(rbind, lapply(c("creatinine_phosphokinase", "platelets"), function(v) hr_tab(fitcox(v, d))))
print(transform(uni, HR = round(HR, 3), lo = round(lo, 3), hi = round(hi, 3), p = fmtp(p)), row.names = FALSE)
cat("raw-unit CPK/platelets (as in submitted Table 2):\n"); print(signif(uni_raw[, 2:5], 4))
write.csv(transform(uni, label = LABELS[term]), "output/T2_univariable.csv", row.names = FALSE)

cat("\n== CHECK 2: reproduce submitted univariable HRs ==\n")
target <- c(age = 1.043, ejection_fraction = 0.955, serum_creatinine = 1.336, serum_sodium = 0.935,
            high_blood_pressure = 1.546, anaemia = 1.401)
got <- setNames(round(uni$HR, 3), uni$term)[names(target)]
print(rbind(target, got)); stopifnot(all(abs(got - target) < 0.0015)); cat("PASS\n")

cat("\n== Table 3: development pathway ==\n")
paths <- list(
  "5-var initial (submitted)" = c("age", "ejection_fraction", "serum_creatinine", "serum_sodium", "anaemia"),
  "5-var + HBP (HBP adjusted effect)" = c("age", "ejection_fraction", "serum_creatinine", "serum_sodium", "anaemia", "high_blood_pressure"),
  "M3: age + LVEF + SC (submitted final)" = c("age", "ejection_fraction", "serum_creatinine"),
  "M4: age + LVEF + SC + HBP" = c("age", "ejection_fraction", "serum_creatinine", "high_blood_pressure"),
  "FULL11" = CANDS)
pw <- do.call(rbind, lapply(names(paths), function(nm) {
  f <- fitcox(paths[[nm]], d); h <- hr_tab(f)
  data.frame(model = nm, h, AIC = AIC(f), logLik = as.numeric(logLik(f)),
             C = concordance(f)$concordance)
}))
print(transform(pw, HR = round(HR, 3), lo = round(lo, 3), hi = round(hi, 3), p = fmtp(p), AIC = round(AIC, 1), C = round(C, 3)), row.names = FALSE)
write.csv(pw, "output/T3_pathway_models.csv", row.names = FALSE)
m3 <- fitcox(paths[[3]], d); m4 <- fitcox(paths[[4]], d); m5 <- fitcox(paths[[1]], d)
cat("\nLRT M3 vs 5-var:"); print(anova(m3, m5))
cat("LRT M3 vs M4 (adding HBP):"); print(anova(m3, m4))

cat("\n== Backward elimination traces ==\n")
trace_be <- function(vars, max_vars = Inf) {
  repeat { f <- fitcox(vars, d); p <- wald_p(f)
    cat("  ", paste(sprintf("%s=%s", names(p), fmtp(p)), collapse = "  "), "\n")
    if ((max(p) < 0.05 && length(vars) <= max_vars) || length(vars) == 1) break
    vars <- setdiff(vars, names(which.max(p))) }
  names(coef(f)) }
cat("BE11 (all 11 candidates):\n"); sel_be11 <- trace_be(CANDS); cat("  -> selected:", sel_be11, "\n")
cat("ORIG = reconstruction of the submitted procedure (original exploratory code not rerunnable end to end):\n")
cat("  univariable screen of all 11 candidates (p < 0.05), + anaemia, - high blood pressure, then backward elimination\n")
p_uni <- sapply(CANDS, function(v) unname(wald_p(fitcox(v, d)))); print(round(p_uni, 4))
cat("  passed the screen:", CANDS[p_uni < 0.05], "\n")
start_orig <- orig_start(d); cat("  starting set:", start_orig, "\n")
sel_orig <- trace_be(start_orig); cat("  -> selected:", sel_orig, "\n")
ok7 <- setequal(start_orig, paths[[1]]) && setequal(sel_orig, paths[[3]])
cat("CHECK 7: ORIG reproduces the submitted 5-variable starting model and 3-variable final model:", ok7,
    "| dev_ORIG():", paste(dev_ORIG(d)$vars, collapse = "+"), "| dev_BE11():", paste(dev_BE11(d)$vars, collapse = "+"), "\n")
stopifnot(ok7)

cat("\n== AHMAD reconstruction (two SC codings) ==\n")
ahmad_target <- c(age = 0.0462, high_blood_pressure = 0.5043, sc = 0.8051, serum_sodium = -0.0658,
                  lcpk = 0.1444, anaemia = 0.5709, ef_30_45 = -1.1068, ef_gt45 = -0.8894)
mA_bin  <- fitcox(AHMAD_VARS, d)
mA_cont <- fitcox(sub("sc_gt15", "serum_creatinine", AHMAD_VARS), d)
cmp <- data.frame(term = names(ahmad_target), ahmad_published = ahmad_target,
  sc_binary = round(coef(mA_bin)[c("age", "high_blood_pressure", "sc_gt15", "serum_sodium", "lcpk", "anaemia", "ef_30_45", "ef_gt45")], 4),
  sc_continuous = round(coef(mA_cont)[c("age", "high_blood_pressure", "serum_creatinine", "serum_sodium", "lcpk", "anaemia", "ef_30_45", "ef_gt45")], 4))
print(cmp, row.names = FALSE)
cat("NOTE: Ahmad betas from Ahmad 2017 Table 2 (checked against the full text, PMC5519051); consistent with Ahmad text (age +4%/yr, Na -6%/mEq, anaemia +76%, SC >2x). Not exactly reproducible from UCI release -> label model 'reconstructed'.\n")
write.csv(cmp, "output/TS2_ahmad_reconstruction.csv", row.names = FALSE)
print(summary(mA_bin)$coefficients[, c(1, 2, 5)])

cat("\n== CHECK 4: centring explanation ==\n")
Sbar100 <- summary(survfit(m3), times = 100)$surv              # curve at covariate means
H0 <- basehaz(m3, centered = FALSE); S0_100 <- exp(-max(H0$hazard[H0$time <= 100]))
lpbar <- sum(m3$means * coef(m3))
cat(sprintf("S(100) at means = %.4f ; S0(100) at zero = %.4f ; S0^exp(mean LP=%.3f) = %.4f\n",
            Sbar100, S0_100, lpbar, S0_100^exp(lpbar)))
mm <- make_model(names(coef(m3)), coef(m3), d)
cat(sprintf("offset-refit S0(100) = %.4f (must equal basehaz centered=FALSE)\n", S0_of(mm)))
cat("\n== CHECK 5: formula vs survfit(newdata) ==\n")
ex <- d[c(1, 50, 100, 200, 299), names(coef(m3))]
cmp5 <- data.frame(formula = 1 - risk_at(mm, ex),
                   survfit = as.numeric(summary(survfit(m3, newdata = ex), times = 100)$surv))
print(round(cmp5, 6)); stopifnot(max(abs(cmp5$formula - cmp5$survfit)) < 1e-6); cat("PASS\n")
cat("\n== CHECK 6: mean predicted vs KM at 100 d ==\n")
cat(sprintf("mean predicted S(100) = %.4f ; KM S(100) = %.4f\n", mean(1 - risk_at(mm, d)), 1 - km_risk(d, 100)))

cat("\n== Cross-check Brier/IPA/AUC vs riskRegression::Score ==\n")
m3x <- coxph(Surv(time, DEATH_EVENT) ~ age + ejection_fraction + serum_creatinine, data = d, x = TRUE)
sc <- Score(list(M3 = m3x), formula = Surv(time, DEATH_EVENT) ~ 1, data = d, times = 100,
            metrics = c("auc", "brier"), summary = "ipa", conf.int = FALSE)
print(sc$Brier$score); print(sc$AUC$score)
cat("own perf():\n"); print(round(perf(mm, d), 4))
sink()
