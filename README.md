LDH-Based Immobilization of Metal(loid)s in Soils

Data and analysis code accompanying the manuscript:

Layered Double Hydroxides for Co-Contaminated Soil Remediation: Transferability and Trade-Offs Revealed by Meta-Analysis and Machine Learning

Overview

This study integrates literature-derived data, multilevel meta-analysis, and interpretable machine learning to identify transferable design domains and element-specific factors associated with As, Cd, and Pb immobilization by layered double hydroxides (LDHs) in soils.

Repository Structure

| Directory | Description |
| --- | --- |
| [Data](./Data/) | Literature-extracted data and curated analytical datasets. |
| [Meta-analysis](./Meta-analysis/) | Data processing, multilevel meta-analysis, subgroup analysis, meta-regression, and sensitivity analyses. |
| [Machine-learning](./Machine-learning/) | Missing-data imputation, model development and evaluation, model interpretation, favorable-domain identification, and held-out application-case assessment. |

Reproducibility

The analysis code and associated documentation are organized into two separate workflows:

- [Meta-analysis workflow](./Meta-analysis/README.md)
- [Machine learning workflow](./Machine-learning/README.md)

Please refer to the corresponding README files for data requirements, software dependencies, analytical procedures, and execution instructions.

Model selection and hyperparameter optimization were conducted within publication-grouped development datasets, with independent test datasets reserved for final evaluation.

Additional methodological details are available in the manuscript and Supporting Information.

## Data and Code Availability

The datasets and analysis code supporting this study are publicly available in this repository.
