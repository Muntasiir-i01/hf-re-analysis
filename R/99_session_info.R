# 99_session_info.R — record R and package versions used by the analysis (run last by run_all.sh)
suppressPackageStartupMessages({
  library(survival); library(rms); library(riskRegression); library(glmnet); library(Hmisc); library(mice)
  library(ggplot2); library(survminer); library(future); library(future.apply)
})
if (requireNamespace("pmsampsize", quietly = TRUE)) suppressPackageStartupMessages(library(pmsampsize))
writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")
pk <- c("survival", "rms", "riskRegression", "glmnet", "Hmisc", "mice", "ggplot2", "survminer", "future", "future.apply", "pmsampsize")
ver <- sapply(pk, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "not installed")
write.csv(data.frame(package = c("R", pk), version = c(paste(R.version$major, R.version$minor, sep = "."), ver)),
          "output/package_versions.csv", row.names = FALSE)
cat("Wrote output/sessionInfo.txt and output/package_versions.csv\n")
