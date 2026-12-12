# 01_audit_descriptives.R — data audit (Supp S1), Table 1, KM summaries
source("R/00_functions.R")
dir.create("output", showWarnings = FALSE)
d <- load_data()
sink("output/01_audit_descriptives.txt", split = TRUE)

cat("== CHECK 1: data audit ==\n")
stopifnot(nrow(d) == 299, sum(d$DEATH_EVENT) == 96, !anyNA(d[, 1:13]), !anyDuplicated(d[, 1:13]))
cat("rows 299, deaths 96, no NA, no duplicates: PASS\n")
print(with(d, table(serum_creatinine_placeholder = ifelse(serum_creatinine == 1.18, "1.18",
             ifelse(serum_creatinine == 1.83, "1.83", "other")), DEATH_EVENT)))
cat("platelets == 263358.03:", sum(d$plt_ph), " deaths:", sum(d$DEATH_EVENT[d$plt_ph]), "\n")
cat("CPK == 582:", sum(d$cpk_ph), " deaths:", sum(d$DEATH_EVENT[d$cpk_ph]), "\n")
cat("any placeholder:", sum(d$sc_ph | d$plt_ph | d$cpk_ph), "\n")
cat("column means: platelets", sprintf("%.2f", mean(d$platelets)), " CPK", sprintf("%.2f", mean(d$creatinine_phosphokinase)), "\n")
cat("SC mean by outcome:", paste(round(tapply(d$serum_creatinine, d$DEATH_EVENT, mean), 3), collapse = " / "), "(survived / died)\n")
cat("LVEF range", paste(range(d$ejection_fraction), collapse = "-"), "; LVEF >= 50%:", sum(d$ejection_fraction >= 50),
    sprintf("(%.1f%%)", 100 * mean(d$ejection_fraction >= 50)), " deaths:", sum(d$DEATH_EVENT[d$ejection_fraction >= 50]), "\n")
cat("non-integer ages:", paste(unique(d$age[d$age %% 1 != 0]), collapse = ","), "\n")
audit <- data.frame(
  issue = c("Serum creatinine = 1.18 mg/dL", "Serum creatinine = 1.83 mg/dL", "Platelets = 263358.03 (column mean)",
            "CPK = 582 (approx. column mean 581.84)", "LVEF >= 50%"),
  n = c(sum(d$serum_creatinine == 1.18), sum(d$serum_creatinine == 1.83), sum(d$plt_ph), sum(d$cpk_ph),
        sum(d$ejection_fraction >= 50)),
  deaths = c(sum(d$DEATH_EVENT[d$serum_creatinine == 1.18]), sum(d$DEATH_EVENT[d$serum_creatinine == 1.83]),
             sum(d$DEATH_EVENT[d$plt_ph]), sum(d$DEATH_EVENT[d$cpk_ph]), sum(d$DEATH_EVENT[d$ejection_fraction >= 50])))
write.csv(audit, "output/TS1_data_audit.csv", row.names = FALSE)

cat("\n== Table 1 (all 11 candidates) ==\n")
fmt_med <- function(x) sprintf("%s [%s-%s]", format(median(x), digits = 4), format(quantile(x, .25), digits = 4), format(quantile(x, .75), digits = 4))
fmt_msd <- function(x) sprintf("%.1f (%.1f)", mean(x), sd(x))
fmt_n   <- function(x) sprintf("%d (%.1f%%)", sum(x), 100 * mean(x))
g0 <- d[d$DEATH_EVENT == 0, ]; g1 <- d[d$DEATH_EVENT == 1, ]
rows <- list(
  c("Age, years, mean (SD)", fmt_msd(d$age), fmt_msd(g0$age), fmt_msd(g1$age), t.test(g0$age, g1$age)$p.value),
  c("Sex, male, n (%)", fmt_n(d$sex), fmt_n(g0$sex), fmt_n(g1$sex), chisq.test(table(d$sex, d$DEATH_EVENT))$p.value),
  c("LVEF, %, mean (SD)", fmt_msd(d$ejection_fraction), fmt_msd(g0$ejection_fraction), fmt_msd(g1$ejection_fraction), t.test(g0$ejection_fraction, g1$ejection_fraction)$p.value),
  c("Serum creatinine, mg/dL, median [IQR]", fmt_med(d$serum_creatinine), fmt_med(g0$serum_creatinine), fmt_med(g1$serum_creatinine), wilcox.test(g0$serum_creatinine, g1$serum_creatinine)$p.value),
  c("Serum sodium, mEq/L, mean (SD)", fmt_msd(d$serum_sodium), fmt_msd(g0$serum_sodium), fmt_msd(g1$serum_sodium), t.test(g0$serum_sodium, g1$serum_sodium)$p.value),
  c("CPK, median [IQR] (unit not reported by the original authors)", fmt_med(d$creatinine_phosphokinase), fmt_med(g0$creatinine_phosphokinase), fmt_med(g1$creatinine_phosphokinase), wilcox.test(g0$creatinine_phosphokinase, g1$creatinine_phosphokinase)$p.value),
  c("Platelets, 10^3/uL, median [IQR]", fmt_med(d$platelets / 1000), fmt_med(g0$platelets / 1000), fmt_med(g1$platelets / 1000), wilcox.test(g0$platelets, g1$platelets)$p.value),
  c("Anaemia, n (%)", fmt_n(d$anaemia), fmt_n(g0$anaemia), fmt_n(g1$anaemia), chisq.test(table(d$anaemia, d$DEATH_EVENT))$p.value),
  c("Diabetes, n (%)", fmt_n(d$diabetes), fmt_n(g0$diabetes), fmt_n(g1$diabetes), chisq.test(table(d$diabetes, d$DEATH_EVENT))$p.value),
  c("High blood pressure, n (%)", fmt_n(d$high_blood_pressure), fmt_n(g0$high_blood_pressure), fmt_n(g1$high_blood_pressure), chisq.test(table(d$high_blood_pressure, d$DEATH_EVENT))$p.value),
  c("Smoking, n (%)", fmt_n(d$smoking), fmt_n(g0$smoking), fmt_n(g1$smoking), chisq.test(table(d$smoking, d$DEATH_EVENT))$p.value))
t1 <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
names(t1) <- c("Variable", "All (n=299)", "Survived/censored (n=203)", "Died (n=96)", "p")
t1$p <- ifelse(as.numeric(t1$p) < 0.001, "<0.001", sprintf("%.3f", as.numeric(t1$p)))
print(t1, row.names = FALSE)
write.csv(t1, "output/T1_baseline.csv", row.names = FALSE)
cat("Note: platelets units labelled 'kiloplatelets/mL' in UCI; values shown /1000. p: Welch t-test (mean (SD) rows), Wilcoxon rank-sum (median [IQR] rows), chi-square (binary). No follow-up-time test (Reviewer 2).\n")

cat("\n== Kaplan-Meier ==\n")
km <- survfit(Surv(time, DEATH_EVENT) ~ 1, data = d)
s <- summary(km, times = c(30, 100, 200, 250))
print(data.frame(day = s$time, n_risk = s$n.risk, S = round(s$surv, 3), lo = round(s$lower, 3), hi = round(s$upper, 3)))
rkm <- survfit(Surv(time, 1 - DEATH_EVENT) ~ 1, data = d)
cat("Median follow-up (reverse KM):", summary(rkm)$table["median"], "days\n")
cat("Mean follow-up:", round(mean(d$time), 1), " total person-days:", sum(d$time), "\n")
sink()
