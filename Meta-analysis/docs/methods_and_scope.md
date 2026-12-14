# Methods and scope

## Effect and variance definition

The effect is IE = RR = 1 − T/CK. For independent means, Var(IE) = SE_T²/CK² + T²SE_CK²/CK⁴. The SD utility uses each arm's own independent n. A covariance argument is explicit; no unreported covariance is estimated. SE is not divided by sqrt(n) twice. Direct IE SEs on a percentage scale are divided by 100 before squaring.

Capacity-to-residual conversion requires documented c0, treatment capacity, material loading and a common mass basis. The utility returns means only. Uncertain c0/loading and covariances must be addressed before interpreting a converted variance. The public audit writes arithmetic diagnostics without overwriting frozen adjudicated IE or vi.

## Units and inputs

The supplied `Dose_numeric`/`Material_Concentration` scale is g per 100 g soil or g per 100 mL liquid; `Dose_mass_units` is ten times that numeric value, in g/kg or g/L. Frozen `Reaction_Time` and `Time_d` are days. Regression uses log10(days) and log10(g/kg or g/L) centred within detailed medium. Soil numeric C0 intervals are separated by the archived measurement basis; unverified C0 definitions are coverage-only. No draft wording is used to re-interpret these fields automatically.

The raw category mapping and source adjudications already exist in the input. Missing competing-ion information is not experimentally confirmed absence. `Native background` is the archived label; single/multiple named-ion labels count reported field entries, not all species present in soil. They are retained for output traceability.

## Screening and selection

The historical screen is within metal × detailed medium, n≥15 and positive raw IQR and MAD, using quantile type 7, 3×IQR and |0.6745(y−median)/MAD|>3.5. Flags never trigger automatic exclusions.

The separate 1,265-row source-reviewed cohort supplies the four random-structure fits. AIC/BIC comparisons are within ML or REML on identical observations. Boundary variance components do not receive an ordinary chi-square LRT p value. Model comparison and final pooled analyses have different eligibility cohorts by design.

## Meta-analysis and heterogeneity

A/C use rma.mv with REML and ~1|Article/Observation random intercepts, with a diagonal working sampling V. Q is the model residual QE. Typical sampling variance is (k−p)/tr(P), with P = W−WX(X'WX)⁻¹X'W and W = diag(1/vi). I² partitions the sum of source- and observation-level heterogeneity relative to total heterogeneity plus this typical variance. Prediction intervals use μ ± 1.96 sqrt(SE_μ²+τ_source²+τ_observation²) and are not clipped to 0–1.

B pooled summaries first average within the original Article_ID and then equally average articles, with 2,000 article bootstrap samples. B moderator inference uses article-balanced WLS and the archived finite-sample CR1 covariance, with denominator df g−1. It has no invented sampling variances or inverse-variance QE/I²/τ².

## Moderator and subgroup inference

Moderator M1 is focal-only; M2 adds target metal; M3 additionally includes applicable medium, centred log-dose and log-time, omitting duplicated or constant covariates. Minimum support, rank and condition-number rules follow the executed engine. Medium M1/M2 matched to M3 share its observation IDs. Focal Wald blocks, raw p, stage-specific BH, and pairwise panel-specific Holm are separate outputs.

Categorical A/C metal-specific independent pools use the archived ≥3 Article_ID and k≥10 rules; B categorical primary summaries retain the ≥5-ID rule. Interval pools use the archived source tiers, with three-ID cases exploratory and fewer-ID cases descriptive. Additional B 2–4-ID bootstrap intervals remain separately labelled exploratory. All observed ranges are descriptive, never relabelled as mean confidence intervals. These project rules do not imply that a mean is mathematically impossible below a source-count threshold.

Joint category estimates use one fitted model and one source-balanced covariate distribution. They need not equal separate category-pool estimates. Within the soil-by-metal supplement, joint M1 is focal-only: these are not additionally covariate-adjusted estimates.

## Bias and sensitivity

Source-level aggregation uses w_i = 1/(vi_i+τ_observation²), IE_article = sum(w_i IE_i)/sum(w_i), and SE_article = sqrt(1/sum(w_i)). These are working aggregation SEs, not a recovered full shared-control covariance. Source-level Egger uses rma.uni with REML, predictor SE, Knapp–Hartung and at least ten original source groups. B is not subjected to conventional precision-based tests.

Observation-independent pooling, observation-level Egger, L0 trim-and-fill and observation-level leave-one-out are explicitly separate sensitivity methods. They are not the primary nested random-effects model. The retained profile-REML helpers are the numerical engine previously used for large observation-level sensitivity cohorts.

Core multilevel influence uses h>2p/k, |standardized residual|>3 and fixed-component Cook distance>4/k. The separate historical stratum diagnostic uses metafor Cook distances with variance re-estimation. These two distances must not be conflated. Omission outputs are stress tests only; input and primary cohorts remain unchanged.

Source deletion removes all observations for one original ID. A/C refit both variance components; B uses source bootstrap or CR1. Source-definition splitting is not enabled. The historical split-cluster sensitivity mentioned in some manuscript text is outside this original-ID release.

## What is not regenerated

Literature retrieval, source PDF/figure digitisation, manual endpoint/medium corrections, the earlier raw-4525-record harmonisation, final Word table layout, machine learning and external-case predictions are not reconstructed by these scripts. Frozen scientific eligibility and calibration ledgers are data inputs. This is an R reorganisation of executed analytical methods, not a numerical re-audit of the final manuscript.
