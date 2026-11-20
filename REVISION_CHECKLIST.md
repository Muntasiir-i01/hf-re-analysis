# Revision checklist: reviewer comment -> what is done -> what the manuscript must say

Status key: **DONE (code)** = analysis is in this repository, numbers below come from `output/`.
**TEXT** = only the manuscript wording has to change; nothing more to compute.
**AUTHOR** = needs an action only the authors can take.

All performance numbers are optimism-corrected (full-process bootstrap, B = 1000, seed 20261010) at 100 days unless stated.

## Models (decision of 2026-11-20, SAP §12 A10; supersedes the BE11 final model)

Reference numbers: authors' run, R 4.6.0 / glmnet 5.1 (commit 5e8edb4). Optimism-corrected at 100 days, B = 1000, all steps
repeated in each replicate (penalty tuning, screening, selection, spline refit, shrinkage).

| Metric | Primary: ridge, 11 candidates | Secondary: age, LVEF, creatinine (splines, heuristic shrinkage) | Sensitivity: ridge + splines | Previous final (BE11 + splines + shrinkage) |
|---|---|---|---|---|
| Harrell C | 0.706 (0.672 to 0.773) | 0.731 (0.689 to 0.792) | 0.725 (0.672 to 0.779) | 0.730 |
| C, follow-up censored at 100 d | 0.700 | 0.724 | 0.718 | 0.725 |
| Calibration slope | 0.996 (0.636 to 1.295) | 1.100 (0.842 to 1.372) | 0.920 | 1.00 by construction |
| O/E | 1.009 | 1.014 | 1.022 | 1.018 |
| IPA | 0.129 | 0.155 | 0.162 | 0.153 |
| ICI (no interval) | 0.012 | 0.035 | 0.016 | 0.030 |
| Net benefit 10 / 20 / 30% | 0.170 / 0.114 / 0.052 | 0.172 / 0.123 / 0.078 | 0.174 / 0.116 / 0.073 | 0.175 / 0.124 / 0.078 |

Sources: `output/T10_primary_secondary_performance.csv`, `output/T10b_all_strategies_corrected.csv`, TS9.

- Cost of parsimony (secondary minus primary): C +0.025 (-0.019 to 0.056); Brier -0.005 (-0.024 to 0.007); NB20 +0.009 (-0.025 to 0.042) (`T14_paired_vs_primary.csv`). No measurable loss from reducing 11 predictors to 3.
- Splines vs linear (ridge + splines minus ridge): C +0.018 (-0.012 to 0.044).
- Other strategies minus primary, C: FULL11 -0.006, BE11 -0.002, LASSO -0.001, Ahmad 0.000, ORIG -0.007; all intervals include 0 (T14).
- Secondary model: heuristic shrinkage 0.805 in the full data (0.74 to 0.87 across replicates); corrected slope 1.10, so the heuristic factor (p = 17) shrinks somewhat too much (predictions slightly too close to the average). The full-data variable set (age, LVEF, creatinine) was selected in 31.0% of replicates; anaemia and/or sodium were often added (TS11 text in `11_ridge_primary.txt`).
- Ridge penalty: lambda 0.054 in the full data, 0.048 to 0.428 across replicates, at the grid edge in 0.1%. Ridge + splines: lambda at the lower grid edge in the full data and in 19.1% of replicates (nearly unpenalised): state for the sensitivity model.
- Calibration slope of replicate models in the original data, primary: median 1.22, 1.7% below 0.8 (TS11).
- Prediction instability: mean absolute prediction error 0.049 (primary), 0.053 (secondary), 0.060 (ridge + splines) (TS12, `FigS_prediction_instability.png`).
- Worked examples, predicted 100-day risk, primary / secondary (`T12_worked_examples_primary.csv`; other predictors at stated reference values; checked against `survfit(newdata=)`): A 6.9 / 10.0%; B 23.5 / 20.1%; C 54.5 / 57.3%; D 26.7 / 34.5%.
- Primary model: lambda.min 0.05413; log cumulative baseline hazard at 100 d (all predictors 0) -0.4379 (`11_ridge_primary.txt`, T11).
- Risk thirds (primary; illustration only): observed 100-day KM risk 10.4 / 19.0 / 45.6% vs mean predicted 10.2 / 21.4 / 43.8% (T13).
- DCA (apparent): primary above both default strategies from 4% to 99%, secondary from 6% to 94%; only 46 / 13 / 2 patients above 40 / 60 / 80% (primary). Main result = corrected NB at 10 to 30% (T15, `Fig_dca_primary.png`).
- Proportional hazards of the primary linear predictor: p = 0.077 (whole follow-up), 0.296 (0 to 100 d).
- Method detail to state: CV folds assigned by patient within bootstrap samples (otherwise duplicates leak between folds and too small a penalty is chosen; seen in a check).
- Ridge coefficients are penalised log hazard ratios: no p-values or confidence intervals (T11).
- Bootstrap warnings: 16 in the authors' run (content not logged); the script now logs them (`output/bootstrap_ridge_warnings_B1000.csv`) on the next run. In a check run (R 4.3.3) there were 2 warnings ("Loglik converged before variable 2"), no failed fits.

## Reviewer 2

| # | Comment | Status | What to write |
|---|---|---|---|
| 1 | Absolute risks in the worked example are wrong | DONE (code) | Risks recomputed with `survfit(newdata=)`; replace every worked example with `output/T12_worked_examples_primary.csv` (primary and secondary model). |
| 2 | Baseline survival was the centred one (0.7996 at covariate means, not at zero) | DONE (code) | State the error openly. Report S0(100) for the stated reference patient and the centring values in the model table (T5). |
| 3 | Model development: data-driven selection not included in validation; screening undocumented | DONE (code) + TEXT | Primary procedure = backward elimination from 11 candidates, repeated inside every bootstrap replicate. Say plainly that the original screening code was exploratory and was not retained, and that `ORIG` is a clean recoding that reproduces the submitted univariable estimates, starting model and final model (SAP A6). High blood pressure selected in 55.4% of replicates: report as selection instability. |
| 4 | Sample size inadequate; penalised regression or pre-specified model with shrinkage suggested | DONE (code) + TEXT | Riley criteria: 829 (conservative) or 372 (optimistic) needed for 11 parameters; 299 available, 8.7 events per candidate parameter. Delete all EPV wording. **Primary model is now ridge (all 11, no selection), as the reviewer suggested** (SAP A10); variable selection not recommended at this events-per-variable (Heinze et al. 2018). Pre-specification cannot be claimed (plan written after first analysis): say so. Variability of penalty and predictions reported (Martin 2021; Riley & Collins 2023). |
| 5 | Target population and endpoint ("systolic", "all-cause") | DONE (code) + TEXT | 60 of 299 have LVEF >= 50%: drop "systolic" from title and text. Describe as "patients hospitalised with heart failure (NYHA III to IV), described by the source study as having left ventricular systolic dysfunction; recorded LVEF 14 to 80%". Under the 2026 ESC guideline (HFrEF = LVEF < 50%, HFpEF = LVEF >= 50%; no HFmrEF) this is 239 HFrEF and 60 HFpEF. Sensitivity analysis restricted to LVEF < 50% (n = 239, 82 deaths): apparent C 0.776, O/E 0.98, ICI 0.046 (TS7). Cause of death was not adjudicated in the source study: write "death during follow-up", not "all-cause mortality" as a verified endpoint. Change the title. |
| 6 | Guideline citation (ESC 2026) | TEXT + AUTHOR | Cite: Køber L, Adamo M, et al. 2026 ESC Guidelines for the management of heart failure. Eur Heart J 2026;47(38):5346-5457. doi:10.1093/eurheartj/ehag100. Remove any LVEF 41 to 49% (HFmrEF) wording or label it as the 2021 definition. Every sentence attributed to the guideline must be checked against the guideline text by the authors (not checked here). |
| 7 | Novelty overstated | TEXT | Reframe as re-analysis and transparent validation of a public dataset already analysed by Ahmad 2017 and Chicco 2020; no claim of a new predictor set. |
| 8 | Head-to-head comparison / Table 10 with MAGGIC, SHFM, ML is not like-for-like | DONE (code) + TEXT | **Decision 2026-11-17: Table 10 is dropped.** Replace by the paired bootstrap comparison against the Ahmad model and the full model in the same data (T6b): Ahmad minus final, difference in C -0.024 (-0.051 to 0.013). MAGGIC and SHFM: one or two sentences of context in the Discussion only, no numbers side by side. If SHFM is mentioned: derived in 1125 patients, validated in 9942; it does not require BNP. |
| 9 | C-statistic reporting | DONE (code) + TEXT | Say which C (Harrell, whole follow-up) and add the 100-day restricted value (0.725). Intervals are bootstrap percentile intervals of the corrected estimate; say so. |
| 10 | Calibration assessment weak | DONE (code) | Smooth calibration curve (Austin 2020), ICI, O/E, quintile table with numbers at risk (TS5, TS5b, TS6, `Fig_calibration_corrected.png`). Now reported for the shrunken final model too. |
| 11 | Calibration slopes inconsistent / slope of 1 by construction | DONE (code) + TEXT | Report corrected slope before shrinkage (0.846) as the honest estimate of overfitting. Slope 1.00 after shrinkage is expected, since shrinkage factor = that slope; say this, and that the factor was held fixed in replicates (SAP A8). |
| 12 | Decision curve analysis | DONE (code) + TEXT | Range restricted to pre-specified 10 to 30% thresholds, optimism-corrected net benefit, treat-all and treat-none shown. Justify the range clinically or call it illustrative. |
| 13 | Coefficients read causally | TEXT | Remove causal language ("protective", "effect of"). Hazard ratios describe association in a prognostic model. The rising LVEF curve above 60% rests on 5 patients (3 deaths): flag as unreliable (TS10). |
| 14 | Supplement incomplete | DONE (code) | Supplementary tables TS1 to TS10 in `output/`; list in README. |
| 15 | Proportional hazards (Schoenfeld) | DONE (code) + TEXT | Final model: LVEF p = 0.046, global p = 0.31; within 0 to 100 d global p = 0.85 (`output/10_final_model_checks.txt`). Report, and say predictions are for 100 d only. |
| 16 | Anaemia definition | TEXT | Source definition is haematocrit < 36% (Ahmad 2017), not a WHO haemoglobin definition. Anaemia is not in the final model; state the definition in the variable table. |
| 17 | Post-hoc power analysis | TEXT | Delete it. Replace by the Riley sample-size assessment (item 4). |
| 18 | Reproducibility, TRIPOD | DONE (code) + AUTHOR | Code, data, SAP, session info in this repository; `./run_all.sh` reproduces all outputs. Authors: make repository public, tag a release, archive (e.g. Zenodo DOI), fill the TRIPOD+AI checklist with page numbers. |

## Reviewer 1 (all manuscript text)

| # | Comment | What to do |
|---|---|---|
| 1 | Abstract too detailed; conclusion too strong ("sufficient") | Methods in 2 to 3 sentences; Results: C, calibration slope, one net-benefit line. Conclusion: internally validated only, external validation needed before use. |
| 2 | Introduction: give numbers for early mortality | Sourced, see "Introduction numbers" below. |
| 3 | Emphasise advantages of interpretable Cox | Rewrite paragraph positively; drop criticism of other methods. |
| 4 | Last Introduction paragraph too long | One-sentence aim. |
| 5 | More literature; does HF type change mortality | Sourced, see "Introduction numbers" below. |
| 6 | Significance threshold; multiple comparisons; what "survival" is | Two-sided alpha 0.05. No multiplicity adjustment was applied: say so and that p-values are descriptive. "survival" is the R package (cite Therneau), not a correction method. |
| 7 | Define acronyms (HR); no results in Methods | Define at first use; move numbers to Results. |
| 8 | Reference for calibration-in-the-large and slope | Cite a calibration methods reference (candidates below). |
| 9 | Shorten Methods; move diagnostics, sensitivity, calibration detail to supplement; drop post-hoc power | Main text: data, outcome, candidates, selection, validation, performance measures. Rest to supplement (already there as TS tables). |
| 10 | Results: no interpretation | Move interpretation to Discussion. |
| 11 | MAGGIC / SHFM / ML comparison is descriptive | Move to Discussion (same as Reviewer 2 item 8). |
| 12 | Interpret cautiously | Reviewer wrote "in absence of internal validation"; the study has internal validation, so this probably means external. Answer politely and state the lack of external validation. |

Collinearity (not asked directly, added as a diagnostic): VIF maximum 1.02 for the four selected variables, 1.39 among all 11 (`output/07_sensitivity.txt`, S8).

## Introduction numbers (Reviewer 1, items 2 and 5)

Checked 2026-11-16 (publisher / PubMed abstracts via research task; INTER-CHF, G-CHF and Foroutan also seen in Consensus abstracts). Always give population and time window next to the number.

| Claim | Number | Population | Reference |
|---|---|---|---|
| Global prevalence | 64.3 million (2017 estimate) | worldwide | Savarese G, et al. Cardiovasc Res 2022;118(17):3272-87. doi:10.1093/cvr/cvac013 |
| Early death after admission | 30-day mortality 10.7% vs in-hospital 4.3% (2006) | 6.96 million US Medicare HF hospitalisations | Bueno H, et al. JAMA 2010;303(21):2141-7. doi:10.1001/jama.2010.748 |
| Pooled early death | 7.6% (95% CI 6.1 to 9.3) within 30 days; 23.3% (20.8 to 25.9) within 1 year | meta-analysis, about 1.5 million hospitalised HF patients | Foroutan F, et al. J Am Coll Cardiol 2023 (volume and pages to be completed by authors) |
| Acute vs stable | 1-year mortality 23.6% vs 6.4% | ESC-HF-LT registry, 12 440 patients | Crespo-Leiro MG, et al. Eur J Heart Fail 2016;18(6):613-25. doi:10.1002/ejhf.566 |
| 60 to 90 days after discharge | 9.8% (reduced) vs 9.5% (preserved systolic function) | OPTIMIZE-HF | Fonarow GC, et al. J Am Coll Cardiol 2007;50(8):768-77. doi:10.1016/j.jacc.2007.04.064 |
| HF type, mixed cohorts | HFpEF vs HFrEF adjusted HR 0.68 (0.64 to 0.71) | individual patient data meta-analysis | MAGGIC. Eur Heart J 2012;33(14):1750-7. doi:10.1093/eurheartj/ehr254 |
| HF type, outpatients | 1-year mortality 8.8% / 7.6% / 6.4% (reduced / mid-range / preserved) | ESC-HF-LT, 9134 outpatients | Chioncel O, et al. Eur J Heart Fail 2017;19(12):1574-85. doi:10.1002/ejhf.813 |
| HF type, hospitalised | 1-year 25.5% vs 22.2%, adjusted HR 1.13 (0.94 to 1.36) | Ontario, 2802 patients | Bhatia RS, et al. N Engl J Med 2006;355(3):260-9. doi:10.1056/NEJMoa051530 |
| HF type, hospitalised, long term | 5-year mortality about 75% in every LVEF group | GWTG-HF, 39 982 patients | Shah KS, et al. J Am Coll Cardiol 2017;70(20):2476-86. doi:10.1016/j.jacc.2017.08.074 |
| Region | 1-year mortality 16.5% overall; India 23%, Africa 34%, China 7% | INTER-CHF, 5823 patients, no Pakistani site | Dokainish H, et al. Lancet Glob Health 2017;5(7):e665-72. doi:10.1016/S2214-109X(17)30196-1 |
| Country income | 30-day case fatality after first admission 6.7% (high income) vs 21.1% (lower-middle income) vs 31.6% (low income) | G-CHF, 23 341 patients, 40 countries | G-CHF Investigators (Joseph P, et al.). JAMA 2023 (volume and pages to be completed by authors) |

Pakistan: no large peer-reviewed cohort with all-cause heart failure mortality was found (web research and Consensus search, 2026-11-16); only small single-centre in-hospital studies. Write this as a stated gap, and use INTER-CHF (India) and G-CHF (by country income) as the nearest evidence. Do not present any figure as a Pakistani national estimate.

Calibration references (Reviewer 1, item 8): Van Calster B, et al. J Clin Epidemiol 2016;74:167-76. doi:10.1016/j.jclinepi.2015.12.005; Van Calster B, et al. BMC Med 2019;17:230. doi:10.1186/s12916-019-1466-7; Crowson CS, et al. Stat Methods Med Res 2016;25(4):1692-706. doi:10.1177/0962280213497434; McLernon DJ, et al. Ann Intern Med 2023;176(1):105-14. doi:10.7326/M22-0844.

## References checked by web search on 2026-11-15

Verify each once more against the publisher page before submission.

- Pocock SJ, Ariti CA, McMurray JJV, et al. Predicting survival in heart failure: a risk score based on 39 372 patients from 30 studies. Eur Heart J 2013;34(19):1404-13. (MAGGIC)
- Levy WC, Mozaffarian D, Linker DT, et al. The Seattle Heart Failure Model. Circulation 2006;113(11):1424-33.
- Austin PC, Harrell FE, van Klaveren D. Graphical calibration curves and the integrated calibration index (ICI) for survival models. Stat Med 2020;39(21):2714-42. doi:10.1002/sim.8570
- Riley RD, Snell KIE, Ensor J, et al. Minimum sample size for developing a multivariable prediction model: Part II. Stat Med 2019;38(7):1276-96.
- Vickers AJ, Cronin AM, Elkin EB, Gonen M. Extensions to decision curve analysis. BMC Med Inform Decis Mak 2008;8:53.
- McClellan WM, Flanders WD, Langston RD, et al. J Am Soc Nephrol 2002;13(7):1928-36.
- Heidenreich PA, Bozkurt B, Aguilar D, et al. 2022 AHA/ACC/HFSA guideline for the management of heart failure. Circulation 2022;145(18):e895-e1032.
- Ahmad T, Munir A, Bhatti SH, Aftab M, Raza MA. PLOS ONE 2017;12(7):e0181001. (data source)

Not re-checked on 2026-11-15, verify before citing: Collins GS et al. TRIPOD+AI, BMJ 2024;385:e078378; Chicco D, Jurman G, BMC Med Inform Decis Mak 2020;20:16; the 2026 ESC heart failure guideline details.

## Issues the reviewers did not raise (fix in the new manuscript)

| # | Issue | Evidence | Wording / action for the manuscript |
|---|---|---|---|
| U1 | Probable placeholder (imputed) values in the public file: serum creatinine 1.18 and 1.83 (19 rows), platelets 263358.03, CPK 582. Submitted text says "no missing values" | `TS1_data_audit.csv` | Methods: "The public file has no empty cells, but several values recur in a way that suggests imputation by the data providers (serum creatinine 1.18 and 1.83 mg/dL in 19 patients; platelets 263 358.03; CPK 582)." Results: sensitivity analyses excluding these rows and with multiple imputation (`07_sensitivity.txt` S1, S2; TS7) |
| U2 | Submitted text says the adjusted hazard ratio of high blood pressure "approached 1.0". It is 1.606 (1.058 to 2.437) | `T3_pathway_models.csv`, `02_univariable_pathway.txt` | Withdraw the sentence and the claim of pre-specified exclusion. State the correct estimate. High blood pressure is in the final model |
| U3 | "Bedside formula computable with a calculator" no longer holds: the final model has spline terms | `T5_model_specification.csv`, `T5_knots.csv` | Present the full equation in a table plus a worked example; say that a spreadsheet or small web calculator is needed. Remove "without software" claims |
| U4 | Reference 2 (Savarese) carries the wrong journal and year; references 23 and 24 are cited for "EPV >= 20", which they do not support (Riley 2020 argues against fixed rules; Peduzzi 1995 supports 10 and its title lacks the subtitle "II. Accuracy and precision of regression estimates") | Checked against publisher / PubMed pages, 2026-11-17 | Use Savarese G, et al. Cardiovasc Res 2022;118(17):3272-87. Remove the EPV >= 20 statement and its citations; cite Riley et al. for the sample-size criteria instead |
| U5 | Table captions are shifted by one in the submitted file (Table 3 body carries the Table 4 caption, and so on) | submitted .docx | All tables are rebuilt; check numbering in Word before upload |
| U6 | "Ethics approval not required under our institutional guidelines" has no document behind it | - | Either obtain a written statement from the institution, or write: "This study used only publicly available, de-identified data released under a CC BY 4.0 licence; no new data were collected. Ethics approval and consent for the original study are reported by Ahmad et al." Authors decide with the supervisor |
| U7 | Thresholds without a source ("< 5% clinical threshold", "slope 0.90 to 1.10 excellent", "optimism < 0.01 excellent", "C > 0.70 acceptable") | submitted text | Delete all labels; report estimates with intervals |
| U8 | Hospital name differs from the source paper | Ahmad 2017 abstract: "Institute of Cardiology and Allied hospital Faisalabad-Pakistan" | Use the source wording |
| U9 | Use of an AI assistant for code and text revision is not declared | Journal Research-article page: LLM use to be documented in the Methods section; LLMs cannot be authors (checked 2026-11-17) | Methods: tool and version, what it was used for (analysis code, checking, text revision), and that the authors reviewed, ran and take responsibility for all code and text. Same statement in the repository README |
| U10 | Limitations not yet in the text: high blood pressure selected in 55.4% of bootstrap replicates; LVEF effect above 60% rests on 5 patients (3 deaths); shrinkage factor held fixed in replicates; low-risk third over-predicted (10.1% predicted vs 5.1% observed, 7 deaths); no external validation; no treatment data; LVEF p = 0.046 in the proportional-hazards test | TS3, TS10, SAP A8, `T8b_risk_groups_flexible.csv`, `10_final_model_checks.txt` | One limitations paragraph listing each with its number |
| U11 | Statements of pre-specification that cannot be documented ("analysis plan finalised before any regression modelling") | - | Delete. Say instead that the revised analysis followed a written plan dated 2026-10-11 with amendments A1 to A9, all made after seeing the data |
| U12 | DCA: reviewer asked for the numeric interval. Apparent net benefit of the final model exceeds both default strategies from 5% to 97%, but only 51 patients have predicted risk above 40% and 5 above 80% | `T7b_dca_flexible.csv` | Main result: pre-specified 10 to 30% range, optimism-corrected (TS9). Give the apparent interval with these patient counts and call it exploratory. **Decision context chosen 2026-11-17:** whether to arrange intensified early follow-up after discharge (an early clinic visit or telephone contact) for patients whose predicted 100-day risk exceeds the threshold. Reason: it is a monitoring decision, not a treatment, so the model is not asked to predict treatment benefit; the action is low-harm, which is what a low threshold range (10 to 30%) means; no patient is de-intensified. Guideline support for early post-discharge review must be cited from the guideline text by the authors (not checked here). Remove "aggressive diuresis" and "more conservative management" |

## Open items for the authors

1. Rewrite manuscript text (title, abstract, population and endpoint wording, causal language, post-hoc power, Table 10).
2. Declare amendments A1 to A8 (SAP section 12) in the paper, including that the original screening code was exploratory and is replaced by the clean ORIG recoding.
3. Ethics statement: secondary analysis of public, de-identified data (CC BY 4.0); original approval and consent as reported by Ahmad 2017. Ask the institution whether a local exemption letter is needed.
4. Rerun `./run_all.sh` on your own machine and confirm identical output.
5. Check the Ahmad model coefficients used in `AHMAD` against Table 2 of the published paper.
6. Make repository public, release, DOI; merge `revision-final-be11` into `main`.
7. TRIPOD+AI checklist with page numbers.
