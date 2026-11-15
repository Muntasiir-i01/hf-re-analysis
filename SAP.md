# Statistical Analysis Plan (revision) — locked 2026-10-11, before any re-run of outcome models

Project: Parsimonious redevelopment of the Ahmad et al. (2017) heart-failure mortality model (UCI Heart Failure Clinical Records, n = 299, 96 deaths).
Software: R 4.3.3 (survival 3.5-8, rms 6.7-1, riskRegression 2023.12.21, glmnet 4.1-8, mice 3.16.0); Python pmsampsize 0.1.0 (Whittle & Ensor) for sample size.
Seed: 20261010. Bootstrap B = 1000 unless stated.

## 1. Data, outcome, population
- Data as distributed (UCI, DOI 10.24432/C5Z89R). No exclusions in primary analysis.
- Outcome: `DEATH_EVENT` during follow-up (`time`, days). Source paper attributes deaths to CHD; cause adjudication undocumented → label "mortality (death during follow-up)", not "all-cause".
- Population wording: age ≥ 40, NYHA III–IV, LV systolic dysfunction per source; recorded LVEF 14–80%, 60 (20.1%) LVEF ≥ 50%.
- Prediction horizon: **100 days (primary)**; 200 days exploratory only.

## 2. Candidate predictors (11; coding fixed before outcome modelling, outcome-blind)
age (years, linear); anaemia (0/1; source definition haematocrit < 36%); log(CPK); diabetes; LVEF (%, linear); high blood pressure (0/1); platelets (per 10^5); serum creatinine (mg/dL, linear); serum sodium (mEq/L, linear); sex; smoking.
Rationale for log(CPK): extreme right skew (descriptive, outcome-blind). Functional form checked by RCS in sensitivity analysis.

## 3. Models
| Label | Definition | Role |
|---|---|---|
| **BE11** | Backward elimination from all 11 candidates, Wald p < 0.05 | **Primary development algorithm** (fully reproducible) |
| ORIG | Original-submission rules coded: univariable screen of continuous candidates (p < 0.05) + anaemia forced + binary candidates (incl. HBP) excluded → backward elimination p < 0.05 | Transparency: shows optimism of submitted procedure |
| M3 | age + LVEF + SC (fixed) | Submitted model; simplified comparator |
| M4 | age + LVEF + SC + HBP (fixed) | Expected BE11 result (to be confirmed) |
| FULL11 | all 11 candidates, no selection | Benchmark |
| AHMAD | Reconstructed Ahmad 2017 coding (EF 3 levels, SC > 1.5, log CPK, platelets 3 levels, others as given; 13 parameters) | Reviewer-requested comparator |
| RIDGE / LASSO | glmnet Cox on 11 candidates, λ = lambda.min (10-fold CV inside each bootstrap replicate) | Penalised comparators |

## 4. Validation and performance (all at 100 days unless stated)
- Internal validation: Harrell optimism bootstrap, B = 1000; the **entire** development algorithm (incl. selection / CV) repeated in each replicate starting from all 11 candidates. Selection frequencies reported.
- Metrics: Harrell C; calibration slope (Cox regression of outcome on LP); O/E at 100 d (O = 1 − KM(100), E = mean predicted risk); IPCW Brier score and IPA at 100 d; ICI from smooth calibration curve (Austin et al. 2020); net benefit at thresholds 10/20/30%.
- Uncertainty: location-shifted bootstrap percentile intervals for optimism-corrected metrics; paired model differences computed within the same replicates.
- Shrinkage: uniform, factor = optimism-corrected calibration slope of the selection procedure; baseline hazard re-estimated with shrunken LP as offset.
- Absolute risk: S(100|x) = S0(100)^exp(LP), S0 = baseline at covariates = 0 (`survfit(newdata=)` / `basehaz(centered=FALSE)`); centred form reported too; ≥ 3 worked examples verified against `survfit(newdata=)`.

## 5. Decision curve analysis (exploratory)
Single decision: intensified specialist HF follow-up / early review within 100 days. Pre-specified threshold range of interest 10–30% (authors' clinical judgement). Net benefit via Kaplan–Meier at 100 d (Vickers et al. 2008 extension to survival). Interval of positive net benefit computed numerically (grid 0.01).

## 6. Sensitivity analyses (supplement)
S1 exclude 19 serum-creatinine placeholder rows (1.18 / 1.83); S2 set placeholder values (SC 1.18/1.83, platelets 263358.03, CPK 582) to missing → multiple imputation (mice, m = 20, event indicator + Nelson–Aalen in imputation model); S3 exclude LVEF ≥ 50%; S4 RCS (3 knots) for age, LVEF, SC; S5 dfbetas influence (|dfbetas| > 2/√n) and deviance residuals; S6 PH: cox.zph (km and identity time), LVEF × log(t), 0–100-day administratively censored model; S7 200-day exploratory performance.

## 7. Sample size
Retrospective adequacy using Riley et al. criteria (pmsampsize): parameters = 11 (primary) and 13 (Ahmad coding); R²cs inputs (a) Nagelkerke 0.15 → R²cs = 0.15 × max R²cs (conservative default when no prior estimate), (b) R²cs from FULL11 in these data (optimistic). Events per candidate parameter reported (96/11 = 8.7).

## 8. Statistical testing
Two-sided α = 0.05. p-values descriptive; no multiplicity correction (aim = prediction performance, not hypothesis testing).

## 9. Changes from the submitted manuscript (to be declared)
Development algorithm replaced by reproducible BE11 (original rules kept as ORIG for transparency); HBP adjusted HR reported (submitted text said it "approached 1.0" — not supported: HR 1.61, p = 0.026 in 6-variable model); absolute-risk equation corrected; post-hoc power analysis removed; anaemia definition corrected; endpoint and population wording corrected.

## 10. External validation (planned, conditional on data access)
Candidate cohort: Zigong Fourth People's Hospital HF cohort, PhysioNet (restricted access: registration + DUA), n = 2,008, Dec 2016 – Jun 2019, time to death available, LVEF and creatinine recorded. Variables to be checked (age format, hypertension availability, LVEF missingness, creatinine units µmol/L → mg/dL ÷ 88.4). If obtained by 15 Oct: validate final model(s) at 90/100 days (C, slope, O/E, calibration curve, recalibration). Otherwise: limitation + full equation published for others to validate.
**Outcome (2026-10-17):** access not obtained by 15 Oct; fallback applied (limitation stated; complete equation with knots and baseline cumulative hazard in Table 5; code public).

## 11. Amendments after locking (2026-10-14; all to be declared in the paper)
- **A1 Final model (post hoc).** The final model is the flexible 3-variable model: ORIG selection rules, then age, LVEF and serum creatinine refitted with restricted cubic splines (3 knots at the 10th/50th/90th percentiles of the full data), uniform shrinkage by the full-process corrected slope (0.886), baseline re-estimated. It was chosen after the bootstrap results were seen (optimism-corrected C 0.732 vs 0.704 for BE11; IPA 0.155 vs 0.112), prompted by the pre-specified functional-form check (S4: non-linearity p = 0.0001). BE11, the pre-specified primary algorithm, is reported alongside. Repeating the linear-vs-spline choice (likelihood-ratio test, p < 0.05) inside each bootstrap replicate leaves the corrected C at 0.732 (slope 0.884 vs 0.886; R/10); the choice between ORIG and BE11 selection rules is not included in that check.
- **A2 Penalised comparators.** `cv.glmnet(cox.ties = "breslow")` is now fixed explicitly (the glmnet 5.1 default). The apparent ridge/LASSO fits are now seeded (they were not in the 2026-10-11 run). Results are from R 4.6.0 / glmnet 5.1; ridge/LASSO rows differ slightly from the 2026-10-11 run (R 4.3.3 / glmnet 4.1-8).
- **A3 Analyses added at reviewer request.** Optimism-corrected smooth calibration curve; paired head-to-head of the final model vs AHMAD and FULL11; calibration by quintile with baseline n and n at risk; revised Fig S2 (deviance residuals vs time); Welch t-tests for mean (SD) rows of Table 1.
- **A4 DCA threshold range.** No author is a clinician. The 10–30% range for intensified specialist follow-up / early review within 100 days is justified decision-theoretically: a threshold p means accepting (1 − p)/p unnecessary reviews per patient correctly flagged (9 at 10%, 4 at 20%, 2.3 at 30%), which is reasonable for a low-harm intervention. No independent clinical confirmation could be obtained (2026-10-17), so the range is stated as the authors' judgement; the decision curve is shown over 0–60% so readers can apply their own threshold (Vickers, Van Calster & Steyerberg, BMJ 2016;352:i6). DCA remains exploratory.

## 12. Amendments of 2026-11-15 (all to be declared in the paper)
- **A5 Final model: BE11 selection, spline refit, shrinkage (supersedes A1).** The final model now follows the algorithm that was pre-specified as primary in §3: backward elimination from all 11 candidates (BE11), which retains age, LVEF, serum creatinine and high blood pressure. Age, LVEF and serum creatinine are refitted with restricted cubic splines (3 knots at the 10th/50th/90th percentiles of the full data), as prompted by the pre-specified functional-form check (S4); coefficients are multiplied by the full-process optimism-corrected calibration slope of this procedure (0.846) and the baseline cumulative hazard is re-estimated. Reasons for replacing A1: (i) A1 built the final model on the procedure of the submitted manuscript, which excludes high blood pressure by rule, although high blood pressure is selected by the pre-specified algorithm and its adjusted effect is not null (final model, unshrunk: HR 1.58, 95% CI 1.03–2.40); (ii) the comparison quoted in A1 (corrected C 0.732 vs 0.704) contrasted a spline model with a linear one; like for like, the two spline procedures do not differ (simplified minus final: ΔC 0.001, 95% CI −0.028 to 0.009; ΔIPA 0.007, −0.064 to 0.020). Optimism-corrected performance of the final procedure at 100 days: C 0.730 (0.694–0.791), calibration slope 0.846 (0.615–1.068), O/E 1.052 (1.015–1.087), IPA 0.145 (0.080–0.296), ICI 0.036 (0.016–0.060). Repeating the linear-vs-spline choice inside each bootstrap replicate leaves these unchanged (C 0.729, slope 0.844; R/10). The 3-variable spline model (reconstructed submitted procedure, then spline refit and shrinkage 0.880) is reported as a simplified alternative.
- **A6 The submitted procedure (ORIG) is a reconstruction, and was recoded.** The script used for variable screening in the submitted manuscript was not retained. ORIG is re-implemented from the description in the submitted manuscript: univariable Cox screening of all 11 candidates (p < 0.05), anaemia added, high blood pressure excluded, backward elimination (Wald p < 0.05). The earlier coding (screening of continuous candidates only, all binary candidates excluded, at most 96/20 variables) was replaced because it did not correspond to the submitted description. In the full data the reconstruction reproduces the submitted univariable hazard ratios, the 5-variable starting model and the 3-variable final model (R/02, CHECK 2 and CHECK 7). Full-process optimism-corrected performance of the recoded linear ORIG procedure: C 0.699, calibration slope 0.900 (previous coding: 0.701, 0.905).
- **A7 Reporting.** The band around the optimism-corrected calibration curve is labelled as the spread of the bootstrap optimism, not as a confidence interval. Decision-curve results are reported for the pre-specified 10–30% range only. Package versions are recorded after all packages are loaded (`R/99_session_info.R`).
- **A8 Additional checks requested by the reviewers (2026-11-15).** (i) *Calibration of the final (shrunken) model.* The optimism-corrected smooth calibration curve and performance are now also reported for the shrunken final model: selection, spline refit, shrinkage and baseline re-estimation are repeated in each bootstrap replicate. The shrinkage factor is held at its full-data value (0.846) in the replicates; re-estimating it in each replicate would need a nested bootstrap, so the remaining uncertainty in the shrinkage factor is not reflected (stated as a limitation). Result: corrected calibration slope 1.00, O/E 1.02, ICI 0.030 (R/09, TS5b, TS9). (ii) *Discrimination at the primary horizon.* Harrell's C is computed over the whole follow-up; C with follow-up administratively censored at 100 days is added (optimism-corrected 0.725; whole follow-up 0.730). (iii) *LVEF above the last spline knot.* The fitted LVEF effect rises above 60%, informed by 5 patients (3 deaths). A sensitivity analysis truncating LVEF at 60% changes predictions for patients with LVEF ≤ 60% by at most 0.019 (absolute) and leaves apparent C unchanged (0.758); the final model is not changed, and predictions above LVEF 60% are flagged as unreliable (R/10 A2, TS10). (iv) *Collinearity.* Variance inflation factors are reported for the linear terms (maximum 1.02 for the four selected variables, 1.39 among all 11 candidates; R/07 S8) and are interpreted only as absence of linear collinearity.
