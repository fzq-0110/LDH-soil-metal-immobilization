# LDHs soil immobilization modelling

This R repository reproduces the publication-grouped analyses executed on the LDHs server for arsenic (As), cadmium (Cd), and lead (Pb). It provides two entry points through the same launcher. Each accepts an original, unimputed workbook. Response values are referred to as immobilization efficiency (IE) in the manuscript and stored in the historical `RR` input column.

中文说明：此包收录服务器已执行的 03 出版物分组建模和 01 折内插补策略对照。两个入口均直接读取原始未插补数据。运行设置、源码指纹及与新版 S4 的差异见[运行来源](docs/provenance.md)。

## Requirements

Use R 4.4 or newer. The archived analyses ran on Linux with R 4.5.3. For numerical reproduction, match the archived package versions, in particular caret 7.0-1 and XGBoost 1.7.11.1 for 03 modeling. See [provenance](docs/provenance.md). The following commands install dependencies for a new environment using the configured CRAN releases.

```r
source("R/dependencies.R")
packages <- unique(c(required_packages("modeling", workers = 4L),
                     required_packages("imputation-sensitivity")))
missing <- setdiff(packages, rownames(installed.packages()))
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
```

Place the original soil-only Excel workbooks under `inputs/` or pass their paths directly. The expected sheet is `Sheet1`, with columns `ID` (publication identifier) and `RR` (response). The launcher also accepts `Article_ID` or `IE` via the environment variables `LDH_ARTICLE_COL` and `LDH_OUTCOME`. Use `LDH_SHEET` for a different sheet name.

Prepare the workbook with the intended inclusion criteria already applied. Any publications designated for a separate external application analysis must be removed upstream when that exclusion is part of the study design. The historical scripts assume that the supplied workbook defines the target cohort.

## 1. Foldwise imputation sensitivity

```sh
Rscript --vanilla run_analysis.R imputation-sensitivity as inputs/as-soil_only.xlsx results/imputation-as 4
Rscript --vanilla run_analysis.R imputation-sensitivity cd inputs/cd-soil_only.xlsx results/imputation-cd 4
Rscript --vanilla run_analysis.R imputation-sensitivity pb inputs/pb-soil_only.xlsx results/imputation-pb 4
```

- Five-fold cross-validation grouped by publication, repeated three times.
- A fixed 500-tree random forest compares hierarchical imputation with and without a first-author step, median/mode, mean/mode, and MICE–PMM. MICE–PMM uses one completed dataset per fold (`m=1`, `maxit=5`).
- Each fold fits its imputation using training data. MICE receives the validation rows with `ignore = TRUE` so those rows do not estimate the imputation model. Fold metrics, per-repeat pooled out-of-fold metrics, coverage, and failure records are exported.
- The complete-case and key-predictors-observed checks use smaller subsets. Report their coverage alongside their scores.

Outputs are under `Imputation_Sensitivity/<metal>/`. See `04_Foldwise_ArticleGrouped_ML_Sensitivity.xlsx` for predictions and fold results and `05_ML_Sensitivity_Summary.xlsx` for the strategy comparison.

## 2. Publication-grouped model development and evaluation

```sh
Rscript --vanilla run_analysis.R modeling as inputs/as-soil_only.xlsx results/model-as 4
Rscript --vanilla run_analysis.R modeling cd inputs/cd-soil_only.xlsx results/model-cd 4
Rscript --vanilla run_analysis.R modeling pb inputs/pb-soil_only.xlsx results/model-pb 4
```

1. Hold out approximately 20% of the publications using seed 42.
2. Fit numeric median imputation, category handling, scaling, one-hot encoding and zero-variance filtering on the relevant training subset.
3. Run nested grouped CV on the development publications, with five outer folds repeated three times and five inner folds. Use the archived `6 + 12` Bayesian search schedule for models with that search.
4. Select the final model by development-set, publication-grouped five-fold CV RMSE. Fit on the development data and evaluate on the publication holdout.
5. Export publication-cluster bootstrap intervals (2,000 draws), group-based learning curves, the performance null test (499 permutations of the response within publications), foldwise imputation checks, variable/grouped permutation importance, and approximate SHAP.

Outputs are under `<metal>/`. The main files are `01_Article_Group_Assignments.csv`, `02_NestedCV_OuterFold_Metrics.csv`, `03_All_Models_Grouped_CV_Comparison.csv`, `04_Independent_Test_Predictions.csv`, and `04_Final_Train_Test_Metrics.csv`. Prefixes `05`–`10` identify the supplementary analyses.

## Execution and traceability

The last argument sets the requested worker count. Use `1` for serial execution. Foldwise imputation uses fork workers on Linux and runs serially on Windows. Every invocation takes a new output path and writes a run log, input checksum, installed R package versions, and status. Add `--quick` at the end to use the original reduced-budget test settings. Use the standard invocation for analysis results.

| Path | Contents |
|---|---|
| `run_analysis.R` | Portable command-line entry point |
| `analysis/01_imputation/run.R` | Foldwise imputation sensitivity and fixed-model validation |
| `analysis/03_modeling/run.R` | Exact server archive covering grouped model development and supplementary analyses |
| `analysis/03_modeling/run_portable.R` | Launches 03 with the historical candidate set and preserves sensitivity failure logs |
| `docs/provenance.md` | Archive fingerprints, settings, and differences from the S4 implementation |

The two entry points are independent. Supply the original unimputed workbook to each. The repository contains code and documentation. Input workbooks, predictions, trained models, and run logs are stored outside the published package.
