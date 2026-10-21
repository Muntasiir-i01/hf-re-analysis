# 03_samplesize.R — Riley et al. (Stat Med 2019, Part II) minimum sample size, survival outcome.
# Uses the official CRAN package `pmsampsize` if installed (run on your own computer).
# Also computes criteria (i) and (ii) by hand so the result can be checked without the package.
# (In the preparation environment CRAN was blocked, so py/03_samplesize.py — the official Python port — was used instead.)
source("R/00_functions.R")
d <- load_data()
sink("output/03_samplesize_R.txt", split = TRUE)

full11  <- fitcox(CANDS, d)
LR      <- 2 * diff(full11$loglik)              # likelihood-ratio chi-square of the 11-candidate model
n       <- nrow(d); E <- sum(d$DEATH_EVENT); PT <- sum(d$time)
rate    <- E / PT                               # events per person-day
meanfup <- mean(d$time)                         # mean follow-up, days
# inputs for the Python cross-check (py/03_samplesize.py)
writeLines(sprintf('{"LR": %.4f, "n": %d, "events": %d, "persontime": %.0f, "meanfup": %.4f}', LR, n, E, PT, meanfup),
           "output/ss_inputs.json")
lnLnull <- E * log(E / n) - E                   # exponential null model (as in pmsampsize)
max_r2  <- 1 - exp(2 * lnLnull / n)             # maximum Cox-Snell R2
r2_nag15 <- 0.15 * max_r2                       # conservative default (Nagelkerke R2 = 0.15; Riley BMJ 2020)
r2_data  <- 1 - exp(-LR / n)                    # optimistic: from the full model in these data
cat(sprintf("rate = %.6f /day; mean follow-up = %.2f d; max R2cs = %.4f; R2cs(Nag 0.15) = %.4f; R2cs(data) = %.4f\n",
            rate, meanfup, max_r2, r2_nag15, r2_data))

crit_i  <- function(p, r2, S = 0.9) ceiling(p / ((S - 1) * log(1 - r2 / S)))       # shrinkage >= 0.9
crit_ii <- function(p, r2, mx = max_r2) { S <- r2 / (r2 + 0.05 * mx)              # optimism in Nagelkerke R2 <= 0.05
  ceiling(p / ((S - 1) * log(1 - r2 / S))) }
# 11 = linear candidates; 13 = Ahmad coding; 17 = 11 + one non-linear spline term for each of the 6 continuous candidates
tab <- expand.grid(parameters = c(11, 13, 17), R2 = c("Nagelkerke 0.15", "from data"), stringsAsFactors = FALSE)
tab$R2cs <- ifelse(tab$R2 == "Nagelkerke 0.15", round(r2_nag15, 4), round(r2_data, 4))   # rounded as passed to pmsampsize
tab$n_criterion_i  <- mapply(crit_i,  tab$parameters, tab$R2cs)
tab$n_criterion_ii <- mapply(crit_ii, tab$parameters, tab$R2cs)
tab$n_final <- pmax(tab$n_criterion_i, tab$n_criterion_ii)
# Criterion (iii), as implemented in pmsampsize for survival: not a separate n. At the chosen n it reports the
# 95% CI of the overall cumulative risk at the timepoint (exponential model) and checks it is within +/- 0.05.
risk_ci <- function(nn, t = 100) { pt <- round(meanfup * nn, 1); se <- sqrt(rate / pt)
  c(risk = 1 - exp(-rate * t), lo = 1 - exp(-(rate - 1.96 * se) * t), hi = 1 - exp(-(rate + 1.96 * se) * t)) }
ci <- t(sapply(tab$n_final, risk_ci))
tab$crit_iii_CI <- sprintf("%.3f (%.3f-%.3f)", ci[, "risk"], ci[, "lo"], ci[, "hi"])
print(tab, row.names = FALSE)
c299 <- risk_ci(n)
cat(sprintf("Criterion (iii) at the available n = %d: 100-day risk %.3f, 95%% CI %.3f-%.3f (margin +%.3f / -%.3f; target <= 0.05)\n",
            n, c299["risk"], c299["lo"], c299["hi"], c299["hi"] - c299["risk"], c299["risk"] - c299["lo"]))
cat(sprintf("Events per candidate parameter: 11 -> %.1f ; 13 -> %.1f ; 17 -> %.1f (available n = %d, events = %d)\n", E / 11, E / 13, E / 17, n, E))

if (requireNamespace("pmsampsize", quietly = TRUE)) {
  cat("\n== Official pmsampsize (includes criterion iii: precise overall risk at 100 days) ==\n")
  for (r2 in c(round(r2_nag15, 4), round(r2_data, 4))) for (p in c(11, 13, 17))
    print(pmsampsize::pmsampsize(type = "s", csrsquared = r2, parameters = p, rate = rate, timepoint = 100, meanfup = meanfup))
} else cat("\npmsampsize not installed: install.packages('pmsampsize') to run the official calculation.\n")
sink()
