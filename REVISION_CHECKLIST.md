# Revision checklist: reviewer comment -> what is done -> what the manuscript must say

Status key: **DONE (code)** = analysis is in this repository, numbers below come from `output/`.
**TEXT** = only the manuscript wording has to change; nothing more to compute.
**AUTHOR** = needs an action only the authors can take.

All performance numbers are optimism-corrected (full-process bootstrap, B = 1000, seed 20261010) at 100 days unless stated.

## Final model (replaces the submitted three-variable model)

Age, LVEF and serum creatinine (3-knot restricted cubic splines) plus high blood pressure, uniform shrinkage 0.846.
Specification: `output/T5_model_specification.csv`, `output/T5_knots.csv`. Worked examples: `output/08_final_model.txt`.

| Metric | Final model (shrunken) | Source |
|---|---|---|
| Harrell C, whole follow-up | 0.730 (percentile interval 0.694 to 0.791) | `output/09_calibration_h2h.txt`, TS9 |
| Harrell C, follow-up censored at 100 d | 0.725 (apparent 0.754) | TS9 |
| Calibration slope | 1.00 (0.846 before shrinkage) | TS9 |
| O/E at 100 d | 1.02 | TS9 |
| ICI | 0.030 | TS9 |
| IPA | 0.153 | TS9 |
| Net benefit at 10 / 20 / 30% | 0.175 / 0.124 / 0.078 | TS9 |

Simplified three-variable alternative (no high blood pressure, shrinkage 0.880): difference in C against the final model 0.001 (-0.028 to 0.009), table T6b.

## Reviewer 2

| # | Comment | Status | What to write |
|---|---|---|---|
| 1 | Absolute risks in the worked example are wrong | DONE (code) | Risks recomputed with `survfit(newdata=)`; replace every worked example with `output/08_final_model.txt`. |
| 2 | Baseline survival was the centred one (0.7996 at covariate means, not at zero) | DONE (code) | State the error openly. Report S0(100) for the stated reference patient and the centring values in the model table (T5). |
| 3 | Model development: data-driven selection not included in validation; screening undocumented | DONE (code) + TEXT | Primary procedure = backward elimination from 11 candidates, repeated inside every bootstrap replicate. Say plainly that the original screening script was lost and `ORIG` is a reconstruction (SAP A6). High blood pressure selected in 55.4% of replicates: report as selection instability. |
| 4 | Sample size inadequate | DONE (code) + TEXT | Riley criteria: 829 (conservative) or 372 (optimistic) needed for 11 parameters; available 299, 96 events, 8.7 events per parameter (`output/03_samplesize*.txt`). State as main limitation; shrinkage is the mitigation. |
| 5 | Target population and endpoint ("systolic", "all-cause") | TEXT | 60 of 299 have LVEF >= 50%: drop "systolic" or justify; subset result in TS7. Cause of death was not adjudicated in the source study: write "death during follow-up", not "all-cause mortality" as a verified endpoint. Change the title. |
| 6 | Guideline citation (ESC 2026) | TEXT | Cite the guideline actually used; check every statement attributed to it against the document itself. |
| 7 | Novelty overstated | TEXT | Reframe as re-analysis and transparent validation of a public dataset already analysed by Ahmad 2017 and Chicco 2020; no claim of a new predictor set. |
| 8 | Head-to-head comparison / Table 10 with MAGGIC, SHFM, ML is not like-for-like | DONE (code) + TEXT | Paired bootstrap against the Ahmad model and the full model in the same data (T6b): Ahmad minus final, difference in C -0.024 (-0.051 to 0.013). MAGGIC and SHFM cannot be computed in this dataset: move to Discussion as context, delete the ranking. |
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
| 2 | Introduction: give numbers for early mortality | Add a figure with a checked reference. Not yet sourced here: AUTHOR to pick and verify. |
| 3 | Emphasise advantages of interpretable Cox | Rewrite paragraph positively; drop criticism of other methods. |
| 4 | Last Introduction paragraph too long | One-sentence aim. |
| 5 | More literature; does HF type change mortality | Add references on HFrEF vs HFpEF prognosis. AUTHOR to source and verify. |
| 6 | Significance threshold; multiple comparisons; what "survival" is | Two-sided alpha 0.05. No multiplicity adjustment was applied: say so and that p-values are descriptive. "survival" is the R package (cite Therneau), not a correction method. |
| 7 | Define acronyms (HR); no results in Methods | Define at first use; move numbers to Results. |
| 8 | Reference for calibration-in-the-large and slope | Cite a calibration methods reference (candidates below). |
| 9 | Shorten Methods; move diagnostics, sensitivity, calibration detail to supplement; drop post-hoc power | Main text: data, outcome, candidates, selection, validation, performance measures. Rest to supplement (already there as TS tables). |
| 10 | Results: no interpretation | Move interpretation to Discussion. |
| 11 | MAGGIC / SHFM / ML comparison is descriptive | Move to Discussion (same as Reviewer 2 item 8). |
| 12 | Interpret cautiously | Reviewer wrote "in absence of internal validation"; the study has internal validation, so this probably means external. Answer politely and state the lack of external validation. |

Collinearity (not asked directly, added as a diagnostic): VIF maximum 1.02 for the four selected variables, 1.39 among all 11 (`output/07_sensitivity.txt`, S8).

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

## Open items for the authors

1. Rewrite manuscript text (title, abstract, population and endpoint wording, causal language, post-hoc power, Table 10).
2. Declare amendments A1 to A8 (SAP section 12) in the paper, including the lost screening script.
3. Ethics statement: secondary analysis of public, de-identified data (CC BY 4.0); original approval and consent as reported by Ahmad 2017. Ask the institution whether a local exemption letter is needed.
4. Rerun `./run_all.sh` on your own machine and confirm identical output.
5. Check the Ahmad model coefficients used in `AHMAD` against Table 2 of the published paper.
6. Make repository public, release, DOI; merge `revision-final-be11` into `main`.
7. TRIPOD+AI checklist with page numbers.
