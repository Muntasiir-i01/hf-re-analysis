# 13_figures.R — publication figures for the revised manuscript (no titles inside the images; captions go in the manuscript).
# Each figure is written in four formats to output/figures/: PDF (vector, fonts embedded), TIFF (600 dpi, LZW),
# PNG (600 dpi) and JPEG (600 dpi, quality 100). Width 170 mm (two-column) or 120 mm (single panel), as for BMC journals.
# Inputs: outputs of R/11 (TS12, TS13, T15, bootstrap_ridge_B1000.rds) and the data; no bootstrap is rerun here.
source("R/00_functions.R"); source("R/00_splines.R")
suppressPackageStartupMessages(library(ggplot2))
dir.create("output/figures", showWarnings = FALSE)

OKABE <- c(primary = "#0072B2", secondary = "#D55E00", sens = "#009E73", all = "#7F7F7F", none = "#000000")
LAB <- c(RIDGE = "A  Primary model", SIMPLE_hs = "B  Secondary model", RIDGE_rcs = "C  Ridge model with splines")  # full names in the captions
base_theme <- theme_bw(base_size = 8, base_family = "sans") +
  theme(panel.grid.minor = element_blank(), strip.background = element_blank(),
        strip.text = element_text(hjust = 0, face = "bold", size = 8), legend.position = "bottom",
        legend.key.width = unit(10, "mm"), plot.margin = margin(3, 4, 3, 3, "mm"),
        panel.spacing.x = unit(5, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))

save_all <- function(p, name, width_mm, height_mm, base = FALSE) {
  f <- file.path("output/figures", name); w <- width_mm / 25.4; h <- height_mm / 25.4
  draw <- function() if (base) p() else print(p)
  cairo_pdf(paste0(f, ".pdf"), width = w, height = h, family = "sans"); draw(); invisible(dev.off())
  tiff(paste0(f, ".tiff"), width = w, height = h, units = "in", res = 600, compression = "lzw", type = "cairo"); draw(); invisible(dev.off())
  png(paste0(f, ".png"), width = w, height = h, units = "in", res = 600, type = "cairo"); draw(); invisible(dev.off())
  jpeg(paste0(f, ".jpg"), width = w, height = h, units = "in", res = 600, quality = 100, type = "cairo"); draw(); invisible(dev.off())
  cat("written", name, "(pdf, tiff, png, jpg)\n")
}

# ---- Figure 1: smooth calibration curves at 100 days ----
cur <- read.csv("output/TS13_calibration_curves_primary.csv")
ins <- read.csv("output/TS12_prediction_instability.csv")
cur$panel <- factor(LAB[cur$procedure], levels = LAB); ins$panel <- factor(LAB[ins$procedure], levels = LAB)
cl <- rbind(data.frame(cur[, c("panel", "pred")], obs = cur$apparent, type = "Apparent"),
            data.frame(cur[, c("panel", "pred")], obs = cur$corrected, type = "Optimism-corrected"))
p1 <- ggplot(cl, aes(pred, obs)) +
  geom_abline(intercept = 0, slope = 1, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(data = cur, aes(x = pred, ymin = pmax(corrected_lo, 0), ymax = pmin(corrected_hi, 1)), inherit.aes = FALSE, fill = OKABE["primary"], alpha = 0.15) +
  geom_line(aes(linetype = type), colour = OKABE["primary"], linewidth = 0.5) +
  geom_rug(data = ins, aes(x = apparent_risk), inherit.aes = FALSE, sides = "b", alpha = 0.35, linewidth = 0.2, length = unit(1.5, "mm")) +
  scale_linetype_manual(values = c("Apparent" = "dashed", "Optimism-corrected" = "solid"), name = NULL) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = c(0.01, 0.01)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = c(0.01, 0.01)) +
  coord_equal() + facet_wrap(~panel, nrow = 1) +
  labs(x = "Predicted risk of death by 100 days", y = "Observed risk of death by 100 days") + base_theme
save_all(p1, "Figure1_calibration", 170, 72)

# ---- Figure 2: decision curves at 100 days ----
dca <- read.csv("output/T15_dca_primary.csv")
dl <- rbind(data.frame(threshold = dca$threshold, nb = dca$primary, s = "Primary model"),
            data.frame(threshold = dca$threshold, nb = dca$secondary, s = "Secondary model"),
            data.frame(threshold = dca$threshold, nb = dca$treat_all, s = "Treat all"),
            data.frame(threshold = dca$threshold, nb = 0, s = "Treat none"))
dl$s <- factor(dl$s, levels = c("Primary model", "Secondary model", "Treat all", "Treat none"))
p2 <- ggplot(dl, aes(threshold, nb, colour = s, linetype = s)) +
  annotate("rect", xmin = 0.10, xmax = 0.30, ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.6) +
  geom_line(linewidth = 0.6) +
  scale_colour_manual(values = unname(OKABE[c("primary", "secondary", "all", "none")]), name = NULL) +
  scale_linetype_manual(values = c("solid", "longdash", "dotted", "solid"), name = NULL) +
  scale_x_continuous(breaks = seq(0, 0.6, 0.1), labels = function(x) paste0(100 * x, "%"), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 0.6), ylim = c(-0.05, 0.30)) +
  labs(x = "Threshold probability (risk of death by 100 days)", y = "Net benefit") +
  base_theme + guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
save_all(p2, "Figure2_decision_curve", 120, 95)

# ---- Additional file 3, Figure S1: prediction instability (needs the replicate predictions of R/11) ----
rf <- "output/bootstrap_ridge_B1000.rds"
if (file.exists(rf)) {
  br <- readRDS(rf); d <- prep_rcs(load_data(), br$knots)
  set.seed(SEED)
  sub <- do.call(rbind, lapply(names(LAB), function(p) {
    P <- sapply(br$res, function(r) r[[p]]$pred); a <- risk_at(br$apparent[[p]], d); k <- sample(ncol(P), 200)
    data.frame(panel = LAB[[p]], apparent = rep(a, length(k)), replicate = as.vector(P[, k]))
  }))
  sub$panel <- factor(sub$panel, levels = LAB)
  s1 <- ggplot(sub, aes(apparent, replicate)) + geom_point(alpha = 0.04, size = 0.3, shape = 16) +
    geom_abline(linetype = "dashed", colour = "grey30", linewidth = 0.3) + facet_wrap(~panel, nrow = 1) + coord_equal() +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    labs(x = "Predicted risk by 100 days, model developed in the full data", y = "Predicted risk, 200 bootstrap models") + base_theme
  save_all(s1, "FigureS1_prediction_instability", 170, 70)

  # ---- Figure S2: ridge penalty and calibration slope across replicates ----
  vd <- rbind(data.frame(q = "A  Ridge penalty (log10 scale)", v = log10(sapply(br$res, function(r) r$RIDGE$lambda))),
              data.frame(q = "B  Calibration slope in the original data", v = sapply(br$res, function(r) r$RIDGE$orig["slope"])))
  s2 <- ggplot(vd, aes(v)) + geom_histogram(bins = 40, fill = OKABE["primary"], colour = "white", linewidth = 0.1) +
    facet_wrap(~q, scales = "free_x") + labs(x = NULL, y = "Bootstrap replicates") + base_theme
  save_all(s2, "FigureS2_penalty_and_slope", 170, 70)
} else cat("output/bootstrap_ridge_B1000.rds not found: run R/11_ridge_primary.R first for Figures S1 and S2\n")

# ---- Figure S3: scaled Schoenfeld residuals against time in days (three-variable linear model of the original submission) ----
d0 <- load_data()
z <- cox.zph(fitcox(c("age", "ejection_fraction", "serum_creatinine"), d0), transform = "identity")
s3 <- function() {
  par(mfrow = c(1, 3), mar = c(3.2, 3.4, 1.6, 1.6), mgp = c(2, 0.6, 0), cex = 0.75, family = "sans")
  nm <- c("A  Age", "B  LVEF", "C  Serum creatinine")
  for (i in 1:3) { plot(z[i], resid = TRUE, se = TRUE, xlab = "Follow-up time (days)", ylab = "Beta(t)", lwd = 1, cex = 0.5)
    abline(h = coef(fitcox(c("age", "ejection_fraction", "serum_creatinine"), d0))[i], lty = 3, col = "grey40")
    mtext(nm[i], side = 3, adj = 0, line = 0.3, font = 2, cex = 0.8) }
}
save_all(s3, "FigureS3_schoenfeld_days", 170, 65, base = TRUE)

# ---- Figure S4: deviance residuals, original three-variable model and primary ridge model ----
lp_r <- if (file.exists(rf)) lp_of(br$apparent$RIDGE, d) else NULL
m3 <- fitcox(c("age", "ejection_fraction", "serum_creatinine"), d0)
dv <- data.frame(time = d0$time, died = factor(d0$DEATH_EVENT, 0:1, c("Censored", "Died")), r = residuals(m3, type = "deviance"),
                 panel = "A  Original three-variable model")
if (!is.null(lp_r)) {
  mr <- coxph(Surv(time, DEATH_EVENT) ~ lp, data = data.frame(time = d0$time, DEATH_EVENT = d0$DEATH_EVENT, lp = lp_r), init = 1, control = coxph.control(iter.max = 0))
  dv <- rbind(dv, data.frame(time = d0$time, died = factor(d0$DEATH_EVENT, 0:1, c("Censored", "Died")), r = residuals(mr, type = "deviance"),
                             panel = "B  Primary model"))
}
cat(sprintf("Deviance residuals: %s max %.2f, n > 3: %d\n", unique(dv$panel), tapply(dv$r, dv$panel, max)[unique(dv$panel)], tapply(dv$r > 3, dv$panel, sum)[unique(dv$panel)]), sep = "")
s4 <- ggplot(dv, aes(time, r, colour = died, shape = died)) + geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_hline(yintercept = c(-2, 2), linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  geom_hline(yintercept = c(-3, 3), linetype = "dotted", colour = "grey30", linewidth = 0.4) +
  geom_point(size = 0.8, alpha = 0.8) + facet_wrap(~panel, nrow = 1) +
  scale_colour_manual(values = unname(OKABE[c("primary", "secondary")]), name = NULL) + scale_shape_manual(values = c(16, 17), name = NULL) +
  labs(x = "Follow-up time (days)", y = "Deviance residual") + base_theme
save_all(s4, "FigureS4_deviance_residuals", 170, 75)
