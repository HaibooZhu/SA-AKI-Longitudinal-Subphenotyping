# Software versions by analysis step

| Analysis | Software |
|---|---|
| Primary clustering in MIMIC-IV and AUMC | R 4.2.2 |
| Multiple-chain refits and eICU model with reconstructed urine output | R 4.4.3, mixAK 5.8, coda 0.19-4.1 |
| Propensity score matching | R 4.3.3, TriMatch 1.0.2, tableone 0.13.2 |
| Kaplan–Meier analysis and log-rank tests | R 4.3.3, survival 3.8-3 |
| Logistic regression | statsmodels |
| Final classifier and observation-window analyses | Python 3.12.14, AutoGluon Tabular 1.6.3, XGBoost 3.3.0, scikit-learn 1.9.1, pandas 2.3.3, NumPy 2.5.3, SciPy 1.18.1 |
| Calibration figure (Figure S8) | Matplotlib 3.10.0 |
