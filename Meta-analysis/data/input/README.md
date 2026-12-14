# Frozen analytical inputs

- `analysis_snapshot.csv`: reviewed harmonized records and original-ID track flags. Scientific values are retained; workstation paths and private workflow notes are omitted.
- `distribution_screen_3182.csv`: earlier screening-stage observations; not replaced by the final Track B cohort.
- `model_comparison_1265.csv`: reviewed input for identical-cohort random-structure comparison.
- `variable_definitions.csv`: archived moderator fields and transformations.
- `moderator_membership.csv`: source-locked model membership, used for matched comparisons.
- `endpoint_ledger.csv`: reviewed operational-endpoint and IE-path classifications.
- `cv_donors.csv` and `cv_calibration_ledger.csv`: the existing calibration provenance for the sensitivity extension; not a license to fill arbitrary missing variances.
- `soil_subgroups/`: archived fixed categories, cutpoints, C0 basis strata and observation membership for the soil-specific supplement.

Data consumers should cite the underlying article collection and accompanying manuscript. Do not regenerate source grouping from DOI strings. The analysis runner checks the frozen dataset shape and original cluster counts before fitting.
