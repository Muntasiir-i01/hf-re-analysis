# Data

`heart_failure_clinical_records_dataset.csv` — Heart Failure Clinical Records (299 patients, 96 deaths, 13 columns).

- Original source: Ahmad T, Munir A, Bhatti SH, Aftab M, Raza MA. Survival analysis of heart failure patients: a case
  study. PLoS ONE 2017;12(7):e0181001. S1 Data, licence CC BY 4.0.
- Public release used by most later work: UCI Machine Learning Repository, "Heart Failure Clinical Records" (2020),
  DOI 10.24432/C5Z89R, licence CC BY 4.0.

How this copy was made: the S1 Data file of Ahmad et al. (as redistributed in
https://github.com/davidechicco/cardiovascular_heart_disease, `data/S1Data.csv`) was converted to the UCI column names
and ordered by follow-up time, which is the row order of the UCI release. With this file the analysis reproduces, to
numerical precision, the results obtained earlier with the UCI download (all procedures except ridge/LASSO, which
depend on the glmnet version). Values are identical to the UCI file; number formatting may differ (for example `75`
rather than `75.0`).

Columns: age (years), anaemia (0/1; haematocrit < 36% in the source), creatinine_phosphokinase, diabetes (0/1),
ejection_fraction (%), high_blood_pressure (0/1), platelets, serum_creatinine (mg/dL), serum_sodium (mEq/L),
sex (1 = male), smoking (0/1), time (follow-up, days), DEATH_EVENT (1 = died during follow-up).

The file contains no direct identifiers.
