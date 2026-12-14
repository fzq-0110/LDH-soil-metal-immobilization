# LDH-Based Immobilization of Metal(loid)s in Soils

Data and analysis code accompanying the manuscript:

**Layered Double Hydroxides for Co-Contaminated Soil Remediation: Transferability and Trade-Offs Revealed by Meta-Analysis and Machine Learning**

## Overview

This study integrates literature-derived data, multilevel meta-analysis, and interpretable machine learning to distinguish candidate transferable structural screening domains from element-specific factors associated with As, Cd, and Pb immobilization by layered double hydroxides (LDHs) in soils.

## Repository Structure

| Directory | Description |
| --- | --- |
| [Data](./Data/) | Literature-extracted data and curated analytical datasets. |
| [Meta-analysis](./Meta-analysis/) | Data processing, multilevel meta-analysis, subgroup analysis, meta-regression, and sensitivity analyses. |
| [Machine-learning](./Machine-learning/) | Missing-data imputation, model development and evaluation, and model interpretation. |
| [Favorable-domains](./Favorable-domains/) | Element-specific favorable-domain identification using LOESS and weighted kernel density estimation, categorical enrichment analysis, bootstrap uncertainty assessment, and separate and joint publication-level cross-element overlap analyses. |

## Reproducibility

Refer to the individual workflow documentation for data requirements, software dependencies, analysis settings, and execution instructions:

- [Meta-analysis workflow](./Meta-analysis/README.md)
- [Machine learning workflow](./Machine-learning/README.md)
- [Favorable-domain analysis](./Favorable-domains/README.md)

Model selection and hyperparameter optimization were conducted within publication-grouped development datasets, with independent test datasets reserved for final evaluation. Favorable-domain analyses use non-imputed soil observations, with the source publications of held-out co-contamination application cases excluded before domain derivation.

Additional methodological details are available in the manuscript and Supporting Information.

## Data and Code Availability

The datasets and analysis code supporting this study are publicly available in this repository.
