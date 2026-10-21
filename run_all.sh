#!/usr/bin/env bash
# Reproduce the full revision analysis from the raw CSV. Approx. 25-35 min on 2 cores.
# Works on Linux/macOS and on Windows (Git Bash): bootstraps run in parallel via future.apply (background R sessions).
# Settings: RSCRIPT = path to Rscript (found automatically if on PATH or under C:/Program Files/R);
#           BOOT_CORES = parallel workers for the bootstraps in 04 and 06 (default 2).
set -euo pipefail
cd "$(dirname "$0")"
RSCRIPT="${RSCRIPT:-$(command -v Rscript || ls -d "/c/Program Files/R"/R-*/bin/Rscript.exe 2>/dev/null | sort -V | tail -n 1)}"
[ -n "$RSCRIPT" ] || { echo "Rscript not found: set RSCRIPT=/path/to/Rscript" >&2; exit 1; }
export BOOT_CORES="${BOOT_CORES:-2}"
"$RSCRIPT" R/01_audit_descriptives.R
"$RSCRIPT" R/02_univariable_pathway.R
"$RSCRIPT" R/03_samplesize.R                                    # uses CRAN pmsampsize if installed; writes output/ss_inputs.json
# optional cross-check with the official Python port: pip install pmsampsize; python3 py/03_samplesize.py
# full-process bootstrap (can also be run in chunks with FROM/TO; results identical regardless of chunking or workers)
rm -rf output/boot_chunks                                        # stale chunks would be combined too
BOOT_B=1000 FROM=1 TO=1000 COMBINE=1 "$RSCRIPT" R/04_bootstrap.R
"$RSCRIPT" R/05_results.R
"$RSCRIPT" R/06_rcs_bootstrap.R
"$RSCRIPT" R/07_sensitivity.R
"$RSCRIPT" R/08_final_flexible.R
"$RSCRIPT" R/09_calibration_h2h.R
"$RSCRIPT" R/10_final_model_checks.R
"$RSCRIPT" -e 'writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")'
