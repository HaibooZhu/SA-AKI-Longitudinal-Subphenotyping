# Longitudinal Kidney Function Trajectories Define Exploratory Subphenotypes of Sepsis-Associated Acute Kidney Injury Under the ADQI 28 Definition

[![License: MIT](https://img.shields.io/badge/license-MIT-yellow.svg)](LICENSE)

Analysis code for the study *Longitudinal Kidney Function Trajectories Define Exploratory Subphenotypes of Sepsis-Associated Acute Kidney Injury Under the ADQI 28 Definition*. The study included 8,313 adults with sepsis-associated acute kidney injury (SA-AKI) under the ADQI 28 definition from three ICU databases: MIMIC-IV v2.0 (n = 4,713), AmsterdamUMCdb v1.0.2 (AUMC, n = 2,183) and eICU-CRD v2.0 (n = 1,417). Serum creatinine, blood urea nitrogen, urine output and the ratio of serum creatinine to baseline were summarized in 6-hour windows from 12 hours before to 7 days after SA-AKI onset and modelled with a Bayesian generalized linear mixed model with a finite normal mixture for the random effects (R package `mixAK`; blood urea nitrogen was not used in AUMC). Three subphenotypes, Rapid Recovery (RR), Delayed Recovery (DR) and Progressive Worsening (PW), were identified in each cohort and described by clinical course, renal recovery and ICU mortality. Exploratory post-exposure analyses examined diuretic responsiveness, and an XGBoost research classifier used data from the first 24 hours after onset. The subphenotypes are exploratory, the diuretic analyses describe associations rather than treatment effects, and the classifier is not intended for clinical use.

## Data access

No data are distributed with this repository. The analyses require independent access to:

- [MIMIC-IV](https://physionet.org/content/mimiciv/) and the [eICU Collaborative Research Database](https://physionet.org/content/eicu-crd/), both through credentialed access on PhysioNet (completed human-subjects training and a signed data use agreement);
- [AmsterdamUMCdb](https://amsterdammedicaldatascience.nl/amsterdamumcdb/), through the access procedure of Amsterdam UMC.

The repository contains no patient-level data, derived patient-level tables, subphenotype assignments or fitted model files. Scripts write patient-level intermediate files only to private working folders (the paths configured below, or folders under the repository root that `.gitignore` excludes). Counts of 1–9 are suppressed (shown as `<10`) in the aggregate release files.

## Repository layout

```
01_cohort_and_data_preparation/
    notebooks/                     data-preparation notebooks for each database and the merge of 6-hour windows
    variable_list/                 builder of the study variable list (Supplementary Data 1)
02_preprocessing/
    eicu_urine_output/             eICU-CRD urine-output inputs (documented windows, reconstruction, ICU-discharge truncation)
    processing_scenarios/          inputs for the processing scenarios of Table S9
03_clustering/
    config/                        MCMC settings of the sensitivity fits
    number_of_clusters/            selection of the number of clusters and assignment uncertainty (Table S2A-B, Figure S3)
    multiple_chain_refits/         eight-chain refits of the three-cluster model and their summary (Table S2C)
    sensitivity_scenarios/         refits under alternative processing (Tables S8 and S9)
04_characterization/
    tables_and_figures/            Table 1, Figure 2 and 3 aggregates, Tables S11-S16
    early_events/                  early-event populations and renal-recovery summaries
05_outcomes/
    icu_death/                     ICU mortality models and survival curves (Table S10, Figures 3 and S7)
06_diuretic_exploratory/
    survival_by_diuretic_use/      ICU survival by diuretic use (Figure S6)
07_classifier/
    research_classifier/           first-24-hour classifier, calibration, observation windows and SHAP (Figure 4, Tables S7 and S20, Figures S8–S10)
08_literature_search/
    pubmed/                        reproducible PubMed searches
config/paths.example.env           template for local paths
tests/                             data-free unit tests
```

## Environment

See [software versions by analysis step](docs/software_versions.md) for the versions listed in the Supplementary Methods.

| Purpose | Software |
| --- | --- |
| Data-preparation notebooks | Python 3.9 (Jupyter) |
| Preprocessing, descriptive, outcome and summary scripts | Python 3.10 or later with the packages in [`requirements.txt`](requirements.txt) |
| Multiple-chain refits and eICU urine-output refit | R 4.4.3 with `mixAK` 5.8, `coda` 0.19-4.1, `posterior` 1.7.0, `Rcpp` 1.1.2, `jsonlite` 2.0.0, `digest` 0.6.39 |
| Kaplan–Meier curves and log-rank tests | R 4.3.3 with `survival` 3.8-3 |
| Research classifier | Python 3.12.14 with AutoGluon Tabular 1.6.3, XGBoost 3.3.0, scikit-learn 1.9.1, pandas 2.3.3, NumPy 2.5.3, SciPy 1.18.1 |

```bash
python -m pip install -r requirements.txt
```

Local paths are read from environment variables. Copy [`config/paths.example.env`](config/paths.example.env) to `config/paths.env` (ignored by git), set the paths, and load it before running a step:

```bash
set -a; . config/paths.env; set +a
```

Scripts that locate their inputs relative to the repository root expect a read-only copy of the data-preparation project at `00_frozen_inputs/data_snapshot/remote_project_snapshot/` and write to output folders excluded by `.gitignore`.

## Run order

The steps follow the order of the Methods. Each script states its inputs and outputs in its header; most scripts take the cohort, scenario or label set as command-line arguments.

1. **Cohort and data preparation** (`01_cohort_and_data_preparation/`)
   - Run the notebooks in `notebooks/` from the corresponding folders of the data-preparation project (`SAKI_SOURCE_ROOT`): the feature notebooks (`00.data_mimic/feature_data/feature_merge.ipynb`, `00.data_aumc/feature_data/generate_aumcdb_icu_feature.ipynb`), then the `step1` notebook of each database, then `04.other_feature_in_three_dataset/00.data_merge/Three_dataset_merge_6hwin.ipynb`. The notebooks were run on the authors' server and contain absolute paths of that server, which must be adapted.
   - `variable_list/build_variable_list_20260923_087.py` builds the study variable list (Supplementary Data 1), which cites notebook cells by position.
2. **Preprocessing** (`02_preprocessing/`)
   - `eicu_urine_output/build_eicu_uo_scenarios.py`: eICU-CRD inputs restricted to windows with documented urine output (≥4 and ≥15 documented windows).
   - `eicu_urine_output/O_setup.py`: eICU-CRD input in which 6-hour windows without documented urine output are set to missing instead of zero (reconstructed urine output); writes the model plan (example plans in `plans/`).
   - `eicu_urine_output/O_trunc_setup.py`: the same input truncated at ICU discharge.
   - `processing_scenarios/build_cross_cohort_scenarios.py`: complete follow-up, exclusion of documented RRT, forward fill / complete rows and the scaling scenarios.
3. **Clustering** (`03_clustering/`)
   - `number_of_clusters/`: `select_number_of_clusters.py` (with `extract_archived_eicu_k_diagnostics.R`) summarizes deviance, lag-1 autocorrelation and the composite Euclidean distance for 2–5 clusters; `uncertain_hpd.R` counts uncertain assignments (lower 95% HPD bound of the probability of the assigned component ≤0.5).
   - `multiple_chain_refits/`: `prepare_reference_labels.py` exports the primary assignments as the reference; `launch_cluster_batch.py` runs `fa5d5ab11e34_run_cluster_chain.R` for eight chains per model; `346cb2ebbbf6_summarize_cluster_batch.R` (with `41ff49653cbd_cluster_diagnostics.R`), `a33010eb29ec_repair_exact_label_permutations.R` and `2249e6152519_compare_cluster_scenarios.py` group chains into modes, compute diagnostics and agreement; `s2c_step1.py` and `s2c_step1_release.py` build Table S2C for the original inputs. For the reconstructed eICU-CRD urine output, `o_launch.sh`, `o_quick.sh` and `ot_launch.sh` launch the chains (`run_cluster_chain_quickprofiles.R` adds the short profile), and `s2c_setup_root.py` and `s2c_step2.py` summarize them.
   - `sensitivity_scenarios/`: `launch_w21.sh` with `run_mixak_converged_refit.R` (extended sampling) and `audit_recovered_w21_20260908.py`; `run_mixak_refit.R` with `summarize_robustness_refits.py` (short runs); `c3_c_setup.py`, `c3_c_launch.sh` and `c3_c_agreement.py` (truncation at the recorded death time); `extra_run_metrics.R` and `extra_agreement.py` (uncertainty, mixing and agreement summaries for Table S8D and the death-truncation row of Table S9B).
4. **Characterization** (`04_characterization/`)
   - `tables_and_figures/`: `table1_core.py` and `table1_comparisons.py` (Table 1 and Table S11 for MIMIC-IV and AUMC); `table1_eicu.py`, `course_eicu.py` and `fig2_eicu.py` (eICU-CRD columns, Figure 2 and Figure 3 aggregates, Table S14), followed by `release.py` (small-cell suppression); `regenerate_supplementary_tables.py` and `regenerate_supplementary_tables_20260922_aumc_ca_inr.py` (Tables S12 and S13).
   - `early_events/`: `c3_a_restricted_ids.py` (patients without death within 48 hours, ICU discharge alive within 24 hours or RRT), `c3_recovery.py` and `c3_release_recovery.py` (renal recovery after excluding early ICU discharge); `c3_common.py` holds shared loaders.
5. **Outcomes** (`05_outcomes/icu_death/`): `c4_icu_death.py` fits the adjusted logistic models for ICU death (functions in `adjusted_outcomes.py`; HC3 standard errors) and prepares Kaplan–Meier inputs, which `c4_survfit.R` analyses. `compose_fig3_fig4.py` assembles the artwork used for Figure 3 and Figure S7 from aggregate curves, risk counts and the original TIFFs. It also reads `fig3A_states_eicu_O_unsuppressed.csv` and `course_eicu_O.json` from the authorized eICU aggregate input directory. Configure the four compositor paths in `config/paths.example.env`.
6. **Exploratory diuretic analyses** (`06_diuretic_exploratory/`): `draw_figS6.py` draws ICU survival by diuretic use (Figure S6) from the aggregate survival curves of step 5. The matched response-group figure is Figure S7.
7. **Research classifier** (`07_classifier/research_classifier/`): `launch_refit.sh` fits the classifier for cumulative windows of 6–36 hours with `refit_window_O.py` (using `prepare.py`, `train.py` and `run_windows.py`); `launch_eval.sh` runs `evaluate_O.py` (with `analyze_windows.py`) and `verify_sparse_shap_24h.py`. Copy the aggregate evaluation and SHAP outputs to `$SAKI_CLASSIFIER_RELEASE_DIR/aggregate_O/`, then run `make_supp_S7_S20_O.py` (Tables S7 and S20, Figures S9 and S10) and `draw_figure5_O.py` (Figure 4). Generate Figure S8 as described under [Calibration and assignment boundary checks](#calibration-and-assignment-boundary-checks).
8. **Literature search** (`08_literature_search/pubmed/search_pubmed.py`).

## Tables and figures

Figure numbers follow the R3 manuscript. Script and output filenames retain their existing names.

| Item | Scripts |
| --- | --- |
| Table 1, MIMIC-IV and AUMC | `04_characterization/tables_and_figures/table1_core.py`, `table1_comparisons.py` |
| Table 1, eICU-CRD | `04_characterization/tables_and_figures/table1_eicu.py`, `release.py` |
| Table 1, ICU mortality | `05_outcomes/icu_death/c4_icu_death.py` |
| Figure 2, aggregates | `04_characterization/tables_and_figures/fig2_eicu.py` |
| Figure 3A–B, eICU-CRD | `04_characterization/tables_and_figures/course_eicu.py` |
| Figures 3C and S7, ICU survival | `05_outcomes/icu_death/c4_icu_death.py`, `c4_survfit.R` |
| Figures 3 and S7, assembled artwork | `05_outcomes/icu_death/compose_fig3_fig4.py` |
| Figure 4, classifier ROC curves | `07_classifier/research_classifier/launch_refit.sh`, `launch_eval.sh`, `draw_figure5_O.py` |
| Table S2A, Figure S3 | `03_clustering/number_of_clusters/select_number_of_clusters.py`, `extract_archived_eicu_k_diagnostics.R` |
| Table S2B, eICU-CRD | `03_clustering/number_of_clusters/uncertain_hpd.R` |
| Table S2B boundary breakdown, verified eICU-CRD inputs | `03_clustering/number_of_clusters/boundary_uncertainty.R` |
| Table S2C | `03_clustering/multiple_chain_refits/` |
| Figure S6 | `05_outcomes/icu_death/c4_icu_death.py`, `c4_survfit.R`; `06_diuretic_exploratory/survival_by_diuretic_use/draw_figS6.py` |
| Table S7, Table S20, Figure S9 (observation windows) and Figure S10 (SHAP) | `07_classifier/research_classifier/` (`launch_refit.sh`, `launch_eval.sh`, `make_supp_S7_S20_O.py`) |
| Figure S8, 24-hour calibration | `07_classifier/research_classifier/calibration_24h.py`, `draw_calibration.py` |
| Table S8A–C | `02_preprocessing/eicu_urine_output/build_eicu_uo_scenarios.py`; `03_clustering/sensitivity_scenarios/launch_w21.sh`, `run_mixak_converged_refit.R`, `audit_recovered_w21_20260908.py` |
| Table S8D | `02_preprocessing/eicu_urine_output/O_setup.py`, `O_trunc_setup.py`; `03_clustering/multiple_chain_refits/o_quick.sh`, `ot_launch.sh`; `03_clustering/sensitivity_scenarios/extra_run_metrics.R`, `extra_agreement.py` |
| Table S9A | `02_preprocessing/processing_scenarios/build_cross_cohort_scenarios.py`; `03_clustering/sensitivity_scenarios/launch_w21.sh`, `run_mixak_converged_refit.R`, `audit_recovered_w21_20260908.py` |
| Table S9B | `02_preprocessing/processing_scenarios/build_cross_cohort_scenarios.py`; `03_clustering/sensitivity_scenarios/run_mixak_refit.R`, `summarize_robustness_refits.py`; death truncation: `c3_c_setup.py`, `c3_c_launch.sh`, `c3_c_agreement.py`, `extra_run_metrics.R`, `extra_agreement.py` |
| Table S10 | `04_characterization/early_events/c3_a_restricted_ids.py`; `05_outcomes/icu_death/c4_icu_death.py`, `adjusted_outcomes.py` |
| Table S11 | `04_characterization/tables_and_figures/table1_core.py` (MIMIC-IV, AUMC), `course_eicu.py` (eICU-CRD) |
| Tables S12–S13 | `04_characterization/tables_and_figures/regenerate_supplementary_tables.py`, `regenerate_supplementary_tables_20260922_aumc_ca_inr.py` |
| Table S14 | `04_characterization/tables_and_figures/fig2_eicu.py` |
| Table S15, eICU-CRD | `04_characterization/tables_and_figures/course_eicu.py` |
| Table S16 | `04_characterization/tables_and_figures/course_eicu.py` (eICU-CRD); `04_characterization/early_events/c3_recovery.py`, `c3_release_recovery.py` |
| Supplementary Data 1 | `01_cohort_and_data_preparation/variable_list/build_variable_list_20260923_087.py` |

## Calibration and assignment boundary checks

- On the authorized data host, run `calibration_24h.py --predictions <terminal-eval-window-24h-directory> --table-s7 '<JSON>' --bins`. The reference JSON is keyed by `internal` and `external`, then by `RR`, `DR` and `PW`. Each class contains the published class count `n` and `beta` as the pair `[intercept, slope]`. A mismatch with Table S7 stops bin generation. The evaluation directory contains the calcium-as-missing external predictions used for Table S7. Copy only the protected aggregate JSON emitted on standard output. Pass it to `draw_calibration.py <aggregate.json> <figure-directory>` to produce Figure S8.
- On the authorized data host, run `Rscript 03_clustering/number_of_clusters/boundary_uncertainty.R <membership_draws.rds> <submitted-labels.csv> eICU 1417 188` with the reconstructed urine-output primary fit. The script checks the submitted assignment map and reproduces the S2B threshold and count before emitting protected aggregates. The saved posterior probability file and label file are restricted inputs.

## Seeds and MCMC settings

**Multiple-chain refits of the three-cluster model** (`03_clustering/multiple_chain_refits/fa5d5ab11e34_run_cluster_chain.R`)

- Eight chains per model. Chain *i* (1–8) uses seed 2026101800 + *i* (2026101801–2026101808); the mixAK initial values are computed after `set.seed(2026101800)`.
- Initialization scheme by chain: 1–2 k-means, 3–4 principal-component ordering, 5–6 farthest-point selection, 7–8 balanced random assignment.
- `base` profile (Table S2C): `nMCMC = c(burn = 40000, keep = 8000, thin = 50)`, that is a burn-in of 2,000,000 iterations followed by 400,000 iterations thinned by 50 (8,000 retained draws; 2.4 million iterations per chain).
- Short profile in `run_cluster_chain_quickprofiles.R`: `nMCMC = c(burn = 50, keep = 2000, thin = 50)`, that is a burn-in of 2,500 iterations followed by 100,000 iterations thinned by 50 (2,000 retained draws), the settings of the primary analysis. It was used with eight chains for truncation at ICU discharge (Table S8D) and at the recorded death time (Table S9B). The eICU-CRD assignments with reconstructed urine output are those of chain 1 of this profile (seed 2026101801, k-means initialization).
- Component labels are aligned within each chain with `NMixRelabel(type = "stephens")`. Chains are grouped into modes by complete linkage (every pair with ARI ≥0.90 and matched agreement ≥95%). A mode meets the rule when it contains at least four chains and every population parameter, including covariance terms, has a rank-normalized split R-hat ≤1.01 and bulk and tail ESS ≥400 (`posterior` package); among such modes, the one with the lowest mean deviance is selected.

**Sensitivity fits** (`03_clustering/config/`)

- Extended sampling (Tables S8A–C and S9A; `mixak_converged_config.json`, `converged_refit`): seeds 20260805, 20260806 and 20260807; burn-in of 1,000,000 iterations (`burn = 20000`, `thin = 50`) followed by 100,000 iterations thinned by 50 (`keep = 2000`; 2,000 retained draws).
- Short runs (Table S9B; `mixak_canonical_config.json`, `fresh_refit`): seed 20260805; burn-in of 100 iterations (`burn = 50`, `thin = 2`) followed by 200 iterations thinned by 2 (`keep = 100`; 100 retained draws).

**Research classifier**

- Model fitting: seed 20260921 (AutoGluon `random_state`).
- Confidence intervals for the 24-hour model (Table S7): 2,000 bootstrap resamples within each test set, seed 20261110.
- Observation-window confidence intervals and paired differences (Table S20, Figure S9): 1,000 class-stratified bootstrap resamples, seed 20260922.

## Tests

The unit tests use synthetic data only:

```bash
python -m pytest -q tests
```

## License

Code is released under the [MIT License](LICENSE). The licenses and data use agreements of the source databases remain separate and apply to any use of the data.
