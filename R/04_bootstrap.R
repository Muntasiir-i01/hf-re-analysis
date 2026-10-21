# 04_bootstrap.R — full-process optimism bootstrap for all development procedures (SAP §3-4)
# Each replicate re-runs every procedure from scratch on the bootstrap sample (incl. selection / CV).
source("R/00_functions.R")
d <- load_data()
B <- as.integer(Sys.getenv("BOOT_B", "1000"))
set.seed(SEED)
IDX <- replicate(B, sample(nrow(d), replace = TRUE))          # fixed indices -> reproducible

one_rep <- function(b) {
  # for cv.glmnet folds; kind pinned because parallel workers default to L'Ecuyer-CMRG (future.seed)
  set.seed(SEED + b, kind = "Mersenne-Twister")
  db <- d[IDX[, b], ]
  out <- lapply(names(PROCS), function(nm) catch_warnings({
    m <- tryCatch(PROCS[[nm]](db), error = function(e) NULL)
    if (is.null(m)) NULL else list(boot = perf(m, db), orig = perf(m, d), vars = m$vars)
  }))
  list(res  = setNames(lapply(out, `[[`, "value"), names(PROCS)),
       warn = setNames(lapply(out, `[[`, "warnings"), names(PROCS)))
}

# run in chunks (sandbox call-time limit); identical results regardless of chunking.
# COMBINE=1: run the chunk, then combine all chunks; COMBINE=only: combine without running a chunk.
FROM <- as.integer(Sys.getenv("FROM", "1")); TO <- as.integer(Sys.getenv("TO", as.character(B)))
dir.create("output/boot_chunks", showWarnings = FALSE)
if (Sys.getenv("COMBINE") != "only") {
  t0 <- Sys.time()
  out <- boot_lapply(FROM:TO, one_rep)
  saveRDS(lapply(out, `[[`, "res"),  sprintf("output/boot_chunks/B%d_%04d_%04d.rds", B, FROM, TO))
  saveRDS(lapply(out, `[[`, "warn"), sprintf("output/boot_chunks/W%d_%04d_%04d.rds", B, FROM, TO))
  cat("chunk", FROM, "-", TO, "time:", format(Sys.time() - t0), "\n")
}

if (Sys.getenv("COMBINE") %in% c("1", "only")) {
  read_chunks <- function(prefix) {
    files <- sort(list.files("output/boot_chunks", sprintf("^%s%d_", prefix, B), full.names = TRUE))
    do.call(c, lapply(files, readRDS))
  }
  res <- read_chunks("B"); warn <- read_chunks("W"); stopifnot(length(res) == B, length(warn) == B)
  set.seed(SEED, kind = "Mersenne-Twister")                   # cv.glmnet folds for the apparent fits
  apparent <- lapply(PROCS, function(f) { m <- f(d); list(model = m, perf = perf(m, d)) })
  saveRDS(list(B = B, IDX = IDX, res = res, apparent = apparent, warnings = warn, sessionInfo = capture.output(sessionInfo())),
          sprintf("output/bootstrap_B%d.rds", B))
  cat("combined", length(res), "replicates\n")
  ws <- warning_summary(res, warn, names(PROCS))
  cat("\n== Failed fits and warnings across bootstrap replicates ==\n"); print(ws$summary, row.names = FALSE)
  if (!is.null(ws$messages)) print(ws$messages, row.names = FALSE)
  write.csv(ws$summary, sprintf("output/bootstrap_warnings_B%d.csv", B), row.names = FALSE)
  if (!is.null(ws$messages)) write.csv(ws$messages, sprintf("output/bootstrap_warning_messages_B%d.csv", B), row.names = FALSE)
}
