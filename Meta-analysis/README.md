# LDH immobilization meta-analysis: reproducible R code

Analytical code accompanying **Layered Double Hydroxides for Co-Contaminated Soil Remediation: Transferability and Trade-Offs Revealed by Meta-Analysis and Machine Learning**.

This release covers the analyses previously performed for data-quality control and meta-analysis. It excludes machine learning, SHAP, favorable-domain identification, and held-out application-case prediction.

## Scope and starting data

The repository starts from the frozen, source-reviewed **3,182-row harmonized snapshot**. Literature searching, PDF digitisation and manual scientific adjudications are upstream activities; these scripts do not claim to regenerate them automatically. The historical distribution-screening cohort is supplied separately. All original Article_ID values remain intact: **one data-table ID is one model cluster**. No DOI-based cluster splitting is performed.

- Track A: positive observed-variance primary multilevel analysis.
- Track B: complete valid numerical IE; article-balanced summaries and CR1 moderator inference.
- Track C: observed-variance data plus the previously calibrated empirical-CV sensitivity extension.

IE = RR = 1 − treatment/control, on the proportion scale. This is not a log response ratio. The diagonal working sampling covariance does not resolve unobserved shared-control or repeated-time covariances.

## Environment

The analytical environment used R 4.4.3 and metafor 4.8-0. Exact dependency versions are recorded in `renv.lock` and `config/dependencies.csv`. Analysis scripts do not install packages.

From the repository root, optionally restore the recorded environment:

```r
source("scripts/install_dependencies.R")
```

Alternatively use an existing R installation with the recorded dependencies. Open `LDHs-meta-analysis.Rproj` in RStudio, or use Rscript from a terminal.

## Run by function

```sh
Rscript scripts/run.R --stage qc
Rscript scripts/run.R --stage screen
Rscript scripts/run.R --stage cv
Rscript scripts/run.R --stage model_selection
Rscript scripts/run.R --stage meta
Rscript scripts/run.R --stage moderators
Rscript scripts/run.R --stage soil
Rscript scripts/run.R --stage bias
Rscript scripts/run.R --stage influence
Rscript scripts/run.R --stage sensitivity
Rscript scripts/run.R --stage independence
Rscript scripts/run.R --stage figures
```

All outputs go to `results/main/` by default. Use `--out another_directory` to keep a separate run. `--tracks A,C` restricts applicable stages; the model-comparison cohort is a separate fixed input. Run `meta` before `bias`; run both `meta` and `moderators` before `influence` and `loo`.

Slow deletion analyses are explicit:

```sh
Rscript scripts/run.R --stage loo --slow
Rscript scripts/run.R --stage stratum_influence --slow
Rscript scripts/run.R --stage independence --slow
```

The last command additionally runs observation-level leave-one-out for Track A Overall. It is a single-level sensitivity analysis, not multilevel source-level deletion. `--stage all` runs the standard sequence; add `--slow` only when all deletion diagnostics are intended.

## Modules

| R module | Purpose |
|---|---|
| 01_effect_size_variance | IE, SD/SE propagation, variance arithmetic and dataset eligibility audit |
| 02_distribution_screen | Historical 3×IQR and modified robust-Z flags; no automatic deletion |
| 03_model_selection | ML/REML and article-only/nested model comparison |
| 03b_stratum_influence | Historical stratum-specific M4 diagnostics, Cook's distance with refitting |
| 04_meta_analysis | Multilevel pooled IE, variance components, Q, I² and prediction intervals |
| 05_moderators and 05b_joint_contrasts | Sequential moderator models, matched medium contrasts, BH/Holm and joint category estimates |
| 06_soil_subgroups and 06b_sparse_B_intervals | Soil × As/Cd/Pb × three tracks × categorical and fixed-interval variables |
| 07_publication_bias | Source-level aggregation, Knapp–Hartung Egger-type tests and funnel data |
| 08_influence_diagnostics | Core multilevel diagnostics with fixed-component Cook's distance; omission stress tests |
| 09_sensitivity | Variance source, working weights, empirical CV, cutoff and endpoint restrictions |
| 10_leave_one_source_out | Whole-source deletion and re-estimation of both variance components |
| 11_observation_independence | Single-level pooled effects, observation-level Egger, L0 trim-and-fill and optional deletion |
| 12_empirical_cv | Frozen donor calibration method for the existing variance-extension rows |
| 13_figures | Base-R pooled-effect and matched medium-contrast figures |

Helper files supply I/O and the previously executed numerical engines. Each function can be inspected independently.

## Interpretation and provenance

Read `docs/methods_and_scope.md` before reporting outputs. Separate independently pooled category estimates, joint-model category estimates, and descriptive means. Source-based bootstrap intervals from very few IDs are exploratory; singleton ranges are not confidence intervals. Thresholds are inherited project support rules, not universal mathematical requirements.

The supplied input snapshots contain the existing harmonisation and manual-review decisions. `docs/source_manifest.csv` records archive identities and SHA-256 hashes. No original PDFs, Word manuscripts or local workstation paths are included. Optional auxiliary publication-year models remain in the archived moderator engine because they belong to the original multiplicity families; they are not required manuscript display rows.

This release reorganises the executed analytical methods. It does not silently edit the manuscript or certify that every manually transcribed table value is numerically identical. Bootstrap Monte Carlo variation and software versions may change numerical output. Historical publication-splitting sensitivity is outside the frozen original-ID workflow in this release.

## Basic checks

```sh
Rscript tests/smoke.R
```

This checks R syntax and basic effect-size/variance functions. It does not rerun or numerically re-audit all manuscript models. Full model and deletion analyses can be computationally expensive.

## Citation and licensing

Cite the accompanying article; add its DOI and the repository release DOI once assigned. No DOI or repository URL is invented here. The authors should choose and add an appropriate LICENSE before granting reuse rights.
