# 06_rcs_bootstrap.R — S4 extended: does flexible functional form improve optimism-corrected performance?
# Fixed-specification models (no selection); restricted cubic splines, 3 knots at the 10th/50th/90th
# percentiles (Harrell default), knot positions fixed from the full data (outcome-blind).
source("R/00_functions.R"); source("R/00_splines.R")
d <- load_data()
KN <- spline_knots(d)
d <- prep_rcs(d, KN)
P2 <- list(
  M3_fixed = dev_fixed(c("age", "ejection_fraction", "serum_creatinine"), "M3_fixed"),
  M3_logSC = dev_fixed(c("age", "ejection_fraction", "lsc"), "M3_logSC"),
  M3_rcs   = dev_fixed(V3R, "M3_rcs"),
  M4_rcs   = dev_fixed(c(V3R, "high_blood_pressure"), "M4_rcs"),
  ORIG_rcs = dev_sel_rcs(dev_ORIG, "ORIG_rcs"),
  BE11_rcs = dev_sel_rcs(dev_BE11, "BE11_rcs"),
  FULL11_rcs = dev_fixed(spl_cols(CANDS), "FULL11_rcs"),
  BE11     = dev_BE11)                                   # linear BE11 (same as in 04), for the paired spline-vs-linear contrast
B <- 1000; set.seed(SEED); IDX <- replicate(B, sample(nrow(d), replace = TRUE))   # same indices as 04
out <- boot_lapply(seq_len(B), function(b) { db <- d[IDX[, b], ]
  lapply(P2, function(f) catch_warnings({ m <- tryCatch(f(db), error = function(e) NULL)
    if (is.null(m)) NULL else list(boot = perf(m, db), orig = perf(m, d), vars = m$vars) })) })
res <- lapply(out, lapply, `[[`, "value"); warn <- lapply(out, lapply, `[[`, "warnings")
app <- lapply(P2, function(f) { m <- f(d); list(model = m, perf = perf(m, d)) })
saveRDS(list(res = res, apparent = app, knots = KN, warnings = warn), "output/bootstrap_rcs_B1000.rds")
M <- c("C", "slope", "OE", "Brier", "IPA", "ICI", "NB10", "NB20", "NB30")
grab <- function(p, what) t(sapply(res, function(r) if (is.null(r[[p]])) rep(NA_real_, length(M)) else r[[p]][[what]][M]))
sink("output/06_rcs_bootstrap.txt", split = TRUE)
cat("Knots (10/50/90th pct):\n"); print(KN)
tab <- do.call(rbind, lapply(names(P2), function(p) {
  bb <- grab(p, "boot"); oo <- grab(p, "orig")
  opt <- colMeans(bb - oo, na.rm = TRUE); a <- app[[p]]$perf[M]
  lo <- apply(bb, 2, quantile, .025, na.rm = TRUE) - opt; hi <- apply(bb, 2, quantile, .975, na.rm = TRUE) - opt
  # slope: apparent slope is 1 by construction, so the location-shifted interval is degenerate (as in 05_results.R);
  # use percentiles of replicate-wise corrected slopes, app - (boot_b - orig_b)
  rc <- a["slope"] - (bb[, "slope"] - oo[, "slope"])
  lo["slope"] <- quantile(rc, .025, na.rm = TRUE); hi["slope"] <- quantile(rc, .975, na.rm = TRUE)
  data.frame(model = p, metric = M, apparent = round(a, 3), optimism = round(opt, 3), corrected = round(a - opt, 3),
             lo = round(lo, 3), hi = round(hi, 3))
}))
print(tab[tab$metric %in% c("C", "slope", "OE", "IPA", "ICI", "NB20"), ], row.names = FALSE)
write.csv(tab, "output/TS4_functional_form_performance.csv", row.names = FALSE)
pd <- function(a, b) { ad <- app[[a]]$perf[M] - app[[b]]$perf[M]
  oa <- grab(a, "boot") - grab(a, "orig"); ob <- grab(b, "boot") - grab(b, "orig")
  od <- colMeans(oa - ob, na.rm = TRUE); bd <- grab(a, "boot") - grab(b, "boot")
  lo <- apply(bd, 2, quantile, .025, na.rm = TRUE) - od; hi <- apply(bd, 2, quantile, .975, na.rm = TRUE) - od
  rc <- ad["slope"] - (oa[, "slope"] - ob[, "slope"])     # slope: replicate-wise corrected differences (as in 05)
  lo["slope"] <- quantile(rc, .025, na.rm = TRUE); hi["slope"] <- quantile(rc, .975, na.rm = TRUE)
  data.frame(comparison = paste(a, "-", b), metric = M, diff = round(ad - od, 3), lo = round(lo, 3), hi = round(hi, 3)) }
# final model = BE11_rcs (SAP §12 A5); ORIG_rcs = simplified 3-variable alternative
pdt <- rbind(pd("M3_rcs", "M3_fixed"), pd("M3_logSC", "M3_fixed"), pd("M4_rcs", "M3_rcs"),
             pd("BE11_rcs", "BE11"), pd("ORIG_rcs", "BE11_rcs"), pd("FULL11_rcs", "BE11_rcs"))
write.csv(pdt, "output/TS4b_functional_form_paired.csv", row.names = FALSE)
cat("\nPaired corrected differences:\n"); print(pdt[pdt$metric %in% c("C", "slope", "IPA", "NB20"), ], row.names = FALSE)
if (exists("warn")) {
  ws <- warning_summary(res, warn, names(P2))
  cat("\nFailed fits and warnings across bootstrap replicates:\n"); print(ws$summary, row.names = FALSE)
  if (!is.null(ws$messages)) print(ws$messages, row.names = FALSE)
  write.csv(ws$summary, "output/bootstrap_rcs_warnings_B1000.csv", row.names = FALSE)
  if (!is.null(ws$messages)) write.csv(ws$messages, "output/bootstrap_rcs_warning_messages_B1000.csv", row.names = FALSE)
}
sink()
