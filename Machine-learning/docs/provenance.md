# Server execution provenance

The modeling code originates from the archived job that produced the three-metal results on 22–23 November 2026. The imputation comparison originates from the 01 foldwise sensitivity analysis. The modeling entry point preserves the historical settings for the *executed workflow*. Cite performance data only with the settings that generated them.

| Source within the LDH project on the server | SHA-256 of the server file |
|---|---|
| 3-严格折内审稿版/_reproducibility/R/03_严格折内审稿版.R | `931b5c1a5dc51344acc0806397fd0cc3c03208ad0b6fce202189cfbb9c7c9d8d` |
| 3-严格折内审稿版/_reproducibility/R/server_runtime.R | `09a141ed5e57552431a209da82cc3a7048af5d6412fe36d8b6c68eda2a4438fd` |
| 3-严格折内审稿版/_reproducibility/resume_03_pb_postprocessing.R | `79a656c3d897da00fed85f29e6ed00f1a9cbe9bece615628a325f286d40ec141` |
| 1-插补/_reproducibility/R/01_插补与插补敏感性.R | `aafc91d9294e9b4c5691e8c106ba54becf62e9c7ca5b9b90b374a58ebe320aaa` |
| 1-插补/_reproducibility/R/server_runtime.R | `26f301b06dac7135c8c802bb6e6a4a62a1bd8352cbd4764da05bb2457ff82` |

## Packaging changes

- The bundled 03 script and both runtime scripts are byte-for-byte copies. The launcher supplies paths and thread limits at runtime. The portable runner sets the candidate list to the nine algorithms available in the archived runs. The historical logs record that LightGBM was unavailable. The archived list of other algorithms and their settings are retained.
- The 03 runner adapts the original Pb recovery step for a user-supplied output path. A prediction error in the section 08 sensitivity analysis is logged and that fold's predictions are recorded as missing. Errors in the rest of the modeling pipeline retain the archived behavior. The one-worker mode uses the original runtime's sequential backend.
- The 01 module extracts the archived grouped-CV block. It reads the original workbook directly. The earlier full-data imputation and standalone completed-workbook exports have been removed from this entry point. Group assignment, imputation methods, RF settings, fold seeds, and scoring follow the executed comparison.
- Both scripts accept a study cohort prepared outside the repository. Server input fingerprints and the historical source grouping can be checked against the respective archive's run configuration and output tables. This package does not establish which publications were excluded before the historical input workbooks were assembled.

## Method versions

| Workflow | Actual settings |
|---|---|
| 03 modeling and holdout, packaged here | Main analysis uses fold-local median imputation of numeric variables and missing-category handling for categorical variables. Selection objective is RMSE. Outer grouped CV is 5 folds × 3 repeats. Inner CV and final development-set selection use 5 grouped folds. Bayesian budget is 6 initial evaluations and 12 iterations for the archived Bayesian searches. MICE sensitivity was disabled in this run. |
| 01 imputation comparison, packaged here | Grouped 5-fold CV × 3 repeats, fixed RF with 500 trees, and five full-coverage strategies. MICE–PMM uses one completed dataset per fold and five iterations. The per-repeat pooled OOF metrics are averaged across repeats. |
| Separate S4 implementation | Implements foldwise MICE–PMM with `m=5` and five-model prediction averaging. Use its own run outputs with that description. The archived 03 and 01 workflows packaged here do not generate those S4 results. |
| 1123-2 legacy run | Observation-level holdout and 10-fold observation-level CV with previously completed inputs. It has a separate archive. |

In the server's 03 archive, the final model was XGBoost for As, Elastic Net for Cd, and GBDT for Pb. `config_snapshot.txt`, `02_NestedCV_OuterFold_Metrics.csv`, `03_All_Models_Grouped_CV_Comparison.csv`, and `04_Final_Train_Test_Metrics.csv` are the corresponding audit sources.

## Environment

The server used R 4.5.3 on Ubuntu 22.04.5 LTS. Direct package versions observed in the archived sessions include caret 7.0-1, recipes 1.4.0, mice 3.19.0, randomForest 4.7-1.2, rBayesianOptimization 1.2.2, gbm 2.3.1, glmnet 5.0, earth 5.3.5, kernlab 0.9-33, kknn 1.4.1, fastshap 0.1.1, readxl 1.6.0, writexl 2.0.1, openxlsx 4.2.9, ggplot2 4.0.4, digest 0.6.39, dplyr 1.2.1, tidyr 1.3.2, doParallel 1.0.17, and foreach 1.5.2. All three 03 models used XGBoost 1.7.11.1 for the XGBoost candidate. The 01 session recorded XGBoost 3.4.2.1, while its fixed predictor was randomForest. See the archived per-metal `sessionInfo.txt` for the full transitive package inventory. The launcher records local versions when a new analysis runs.

## Package checks

The extracted 01 code was run at its full archived settings for As, Cd, and Pb. The fold metrics, pooled repeat metrics, first-repeat publication bootstrap, OOF predictions, and final strategy summaries matched all three archived results at numerical tolerance 1e-12. This check used existing study workbooks inside the controlled server environment. No source workbook or generated result is distributed here.

The portable 03 entry point completed an end-to-end As quick check. Publication assignments had no overlap between development and holdout. The run produced outer-fold metrics, held-out predictions, bootstrap intervals, learning curves, permutation results, imputation sensitivity, feature importance, and SHAP. The reduced-budget check logged candidate optimization warnings and skipped the observed-key-predictor subset because it contained fewer than five publications. Full-budget 03 performance comes from the historical server archive.
