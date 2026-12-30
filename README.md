# Revision analysis — parsimonious redevelopment of the Ahmad et al. (2017) heart-failure mortality model

Code, data, analysis plan and results for the revised manuscript.

- **Plan:** `SAP.md` (locked 2026-10-11; amendments after locking are listed in §11 and §12 and are declared in the paper).
- **Reproduce everything:** `./run_all.sh` (about 50–70 minutes with 2 cores; the three bootstraps are the slow steps).
- **Primary model (SAP §12 A10, 2026-11-20):** ridge-penalised Cox model with all 11 candidates, no variable selection;
  penalty re-tuned in every bootstrap replicate (folds by patient). Coefficients: `output/T11_primary_ridge_coefficients.csv`;
  performance: `output/T10_primary_secondary_performance.csv`; everything else: `output/11_ridge_primary.txt`.
- **Secondary (parsimonious) model:** age, LVEF, serum creatinine (3-knot splines), from the reconstructed submitted procedure,
  with heuristic shrinkage recomputed in every replicate: `output/T11b_secondary_model_specification.csv`. Paired comparison
  with the primary model ("cost of parsimony"): `output/T14_paired_vs_primary.csv`.
- **Sensitivity:** ridge with splines; the previous final model (BE11 + splines + shrinkage, SAP §12 A5; `output/T5_*`, `08_final_flexible.txt`).

## The submitted procedure is a reconstruction

The code used for variable screening in the originally submitted manuscript was exploratory and was not retained. `dev_ORIG()` in
`R/00_functions.R` re-implements that procedure from its description in the submitted manuscript: univariable Cox screening
of all 11 candidates (p < 0.05), anaemia added, high blood pressure excluded, then backward elimination (p < 0.05).
`R/02_univariable_pathway.R` verifies that this reconstruction reproduces the submitted univariable hazard ratios (CHECK 2)
and the submitted 5-variable starting model and 3-variable final model (CHECK 7).

## Data

`data/heart_failure_clinical_records_dataset.csv` — Heart Failure Clinical Records, 299 patients, 13 columns
(UCI Machine Learning Repository, DOI 10.24432/C5Z89R, CC BY 4.0). Original source: Ahmad T, Munir A, Bhatti SH, Aftab M,
Raza MA. Survival analysis of heart failure patients: a case study. PLoS ONE 2017;12(7):e0181001 (S1 Data, CC BY 4.0).
See `data/README.md` for how the file in this repository was obtained. The bootstrap samples rows by position, so the
row order of the file must not be changed.

## Software

R with survival, rms, riskRegression, glmnet, Hmisc, mice, ggplot2, survminer, future, future.apply; `pmsampsize`
(R package, or the Python port used by `py/03_samplesize.py`) for the sample-size criteria. The versions used for the
results in `output/` are recorded in `output/sessionInfo.txt` and `output/package_versions.csv`, written by
`R/99_session_info.R` after all packages are loaded. Model estimates and bootstrap results do not depend on the R or
package version except the ridge/LASSO rows, which depend on the glmnet version (SAP §11 A2).

Independent rerun (authors' machine, 2026-11-17; R 4.6.0, survival 3.8.6, rms 8.1.1, glmnet 5.1, against outputs generated with
R 4.3.3, survival 3.5.8, rms 6.7.1, glmnet 4.1.8): final model coefficients, shrinkage factors, baseline hazards and all
performance estimates of the non-penalised procedures agreed to at least 12 significant digits; selection frequencies of
BE11 and ORIG were identical. Ridge and LASSO rows differed by up to 0.004 in corrected C, 0.009 in corrected slope and
5.3 percentage points in LASSO selection frequency.
Seed 20261010; bootstrap B = 1000; resampling indices are fixed up-front, so results do not depend on the number of cores.

## Licence

Code: MIT License (`LICENSE`). Data in `data/`: CC BY 4.0, credited to the original authors (see Data above); the MIT
License does not apply to it.

## Use of an AI assistant

An AI assistant (Claude, Anthropic) was used to help plan the revised analyses and to write and check the analysis code;
most of its commits are labelled in the history, but the first scripts, also written with
the assistant, were committed under the first author's name. The authors reran the scripts on their own computer; the agreement between that
run and the earlier outputs is described under Software.

## Scripts

| Script | Produces |
|---|---|
| R/00_functions.R | shared definitions: candidates, development procedures (BE11, reconstructed ORIG, fixed models, ridge/LASSO), baseline hazard, performance measures |
| R/00_splines.R | restricted-cubic-spline coding (knots, spline columns), selection-then-spline procedures, the choice of final model, shrinkage |
| R/01_audit_descriptives.R | data audit (TS1), Table 1, KM summaries |
| R/02_univariable_pathway.R | Table 2, model-development pathway incl. the model with the adjusted hypertension effect (Table 3), backward-elimination traces, Ahmad reconstruction (TS2), centring check and prediction checks |
| R/03_samplesize.R | Riley et al. criteria: `pmsampsize` (CRAN) if installed, plus criteria (i)/(ii) by hand; writes inputs for the Python cross-check |
| py/03_samplesize.py | same, via the Python port of pmsampsize (optional) |
| R/04_bootstrap.R | full-process optimism bootstrap of 8 linear procedures (every step repeated from all 11 candidates in each replicate) |
| R/05_results.R | performance (T4), selection frequencies (TS3), head-to-head of linear procedures (T6), shrunken linear models, DCA |
| R/06_rcs_bootstrap.R | full-process bootstrap of the spline models, incl. selection-then-spline procedures (TS4, TS4b) |
| R/07_sensitivity.R | S1–S8: placeholder values, multiple imputation, LVEF < 50%, functional form, influence, proportional hazards, 200 days, variance inflation factors |
| R/08_final_flexible.R | final model and simplified alternative: coefficients, shrinkage, baseline, worked examples, risk groups, DCA, figures |
| R/09_calibration_h2h.R | optimism-corrected smooth calibration curve before shrinkage (TS5) and for the final shrunken model (TS5b), optimism-corrected performance of the final shrunken model incl. C restricted to 100 days (TS9), paired head-to-head vs Ahmad / full model / simplified model (T6b), calibration by quintile with baseline n and n at risk (TS6) |
| R/11_ridge_primary.R | primary (ridge), secondary (3-variable, heuristic shrinkage) and ridge-spline models: full bootstrap, all-strategy comparison (T10b), paired differences vs primary (T14), penalty/shrinkage/slope variability (TS11), prediction instability (TS12), calibration curves (TS13), coefficients (T11, T11b), worked examples (T12), risk thirds (T13), DCA (T15) |
| R/12_sensitivity_primary.R | primary and secondary models: exclusion of creatinine placeholder rows with bootstrap, multiple imputation of placeholder values (TS14, TS14b), leave-one-out influence for ridge (TS15) |
| R/13_figures.R | publication figures without titles in PDF, TIFF, PNG and JPEG (600 dpi) in output/figures: Figures 1-2 and S1-S4 |
| R/10_final_model_checks.R | final-model robustness: subsets (TS7), LVEF truncated at 60% (TS10), proportional hazards, influence, 200 days (exploratory), optimism including the linear-vs-spline choice (TS8) |
| R/99_session_info.R | R and package versions |

## Running

`./run_all.sh` works on Linux/macOS and on Windows under Git Bash. Set `RSCRIPT=/path/to/Rscript` if Rscript is not on
PATH; `BOOT_CORES` sets the number of parallel workers (default 2). The repository includes the result tables
(`output/*.csv`), text summaries (`output/NN_*.txt`) and figures; the large bootstrap result files (`output/*.rds`) and
logs are regenerated by `./run_all.sh` and are not tracked.

Failed fits and warnings in each bootstrap are counted per procedure (`output/bootstrap_warnings_B1000.csv`,
`output/bootstrap_rcs_warnings_B1000.csv`).

## Computing a prediction

Primary model: 100-day risk = 1 − exp(−exp(logH0(100) + LP)), LP = sum of ridge coefficient × predictor on the scales of the
data (log CPK; platelets per 10^5/µL), logH0(100) = log cumulative baseline hazard at LP = 0 (`output/11_ridge_primary.txt`).
Worked examples (checked against `survfit(newdata = )`): `output/T12_worked_examples_primary.csv`.

Secondary and previous models use the same formula with spline terms. For a spline variable x with knots k1 < k2 < k3
(10th/50th/90th percentiles, `output/T5_knots.csv`) the two terms are x itself and

    [ (x−k1)+^3 − (x−k2)+^3 (k3−k1)/(k3−k2) + (x−k3)+^3 (k2−k1)/(k3−k2) ] / (k3−k1)^2,   with (u)+ = max(u, 0).

Previous final model worked examples: `output/T5b_worked_examples_flexible.csv`.
The models have been validated internally only; it requires external validation before any clinical use.
