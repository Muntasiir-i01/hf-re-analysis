#!/usr/bin/env bash
# Reproduce every result. Usage: ./run_all.sh   (Linux/macOS, or Git Bash on Windows)
#   RSCRIPT=/path/to/Rscript  if Rscript is not on PATH
#   BOOT_CORES=4              parallel workers for the bootstraps (results do not depend on it)
#   PYTHON=python3            optional: Python with the pmsampsize port, for the sample-size cross-check
set -euo pipefail
cd "$(dirname "$0")"
RSCRIPT="${RSCRIPT:-Rscript}"
export BOOT_CORES="${BOOT_CORES:-2}"
mkdir -p output
rm -rf output/boot_chunks            # stale bootstrap chunks would be combined with new ones

run() { echo ">>> $1"; "$RSCRIPT" "$1" > "output/log_$(basename "$1" .R).log" 2>&1 || { echo "FAILED: $1 (see output/log_$(basename "$1" .R).log)"; exit 1; }; }

run R/01_audit_descriptives.R
run R/02_univariable_pathway.R
run R/03_samplesize.R
if command -v "${PYTHON:-python3}" > /dev/null 2>&1 && "${PYTHON:-python3}" -c "import pmsampsize" > /dev/null 2>&1; then
  echo ">>> py/03_samplesize.py"; "${PYTHON:-python3}" py/03_samplesize.py > output/03_samplesize_py.txt 2>&1
else
  echo "(skipped py/03_samplesize.py: Python pmsampsize not installed; optional cross-check)"
fi
echo ">>> R/04_bootstrap.R (B = 1000; the slow step)"
COMBINE=1 "$RSCRIPT" R/04_bootstrap.R > output/log_04_bootstrap.log 2>&1 || { echo "FAILED: R/04_bootstrap.R"; exit 1; }
run R/05_results.R
run R/06_rcs_bootstrap.R
run R/07_sensitivity.R
run R/08_final_flexible.R
run R/09_calibration_h2h.R
run R/10_final_model_checks.R
echo ">>> R/11_ridge_primary.R (primary model; second slow step)"
COMBINE=1 "$RSCRIPT" R/11_ridge_primary.R > output/log_11_ridge_primary.log 2>&1 || { echo "FAILED: R/11_ridge_primary.R"; exit 1; }
echo ">>> R/12_sensitivity_primary.R"
"$RSCRIPT" R/12_sensitivity_primary.R > output/log_12_sensitivity_primary.log 2>&1 || { echo "FAILED: R/12_sensitivity_primary.R"; exit 1; }
echo ">>> R/13_figures.R"
"$RSCRIPT" R/13_figures.R > output/log_13_figures.log 2>&1 || { echo "FAILED: R/13_figures.R"; exit 1; }
run R/99_session_info.R
echo "Done. Tables, text summaries and figures are in output/."
