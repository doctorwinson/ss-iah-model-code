# R Reproducibility Notes

Run `run_reproducible_analysis_public.R` in RStudio or with `Rscript`.

## No Code Editing Required

The script detects the project root from its own location. For a standalone GitHub clone, it reads private database exports from:

`03_private_data_not_for_upload`

If the script is run from the original submission archive, it also detects:

`../../03_private_data_not_for_upload`

Alternatively, set the environment variable `SSIAH_DATA_DIR` to a folder containing the required private CSV exports.

Set `SSIAH_OUTPUT_DIR` to an empty run directory when comparing revisions. Existing outputs are not deleted wholesale. Use the current SQL exports; rerunning on historical CSVs does not correct extraction errors.

Run `005_test_analysis_functions.R` to check average precision with ties, fixed ROC direction, and calibration-bin invariance. AUPRC is non-interpolated average precision. Lasso uses shared outcome-stratified five-fold splits with fold-specific medians and scaling and a one-standard-error penalty rule.

Prediction-gap exclusions are exploratory case-removal analyses: they condition on future outcomes and must not be presented as validating a deployable six-hour advance warning rule. Recalibration performance is apparent performance on the same data used for recalibration. Fixed-model bootstrap optimism does not cover historical model selection.

## Required Private CSV Files

- `mimiciv_analysis_dataset_primary.csv`
- `eicu_analysis_dataset_external_validation.csv`

## Required Aggregate Flow Files

These can be stored in `04_submission_tables`, `../../04_submission_tables`, or the private data folder:

- `mimiciv_cohort_flow_counts.csv`
- `eicu_cohort_flow_counts.csv`

## Optional Private CSV Files

These are used for follow-up sodium-monitoring sensitivity summaries:

- `mimiciv_followup_sodium_monitoring_derived.csv`
- `eicu_followup_sodium_monitoring_derived.csv`

## Outputs

The script writes only aggregate tables and figures under the detected project root:

- `04_submission_tables`
- `05_submission_figures/PNG`
- `05_submission_figures/TIFF`
- `05_submission_figures/SVG`
- `05_submission_figures/PDF`
- `06_supplementary_materials`

It does not write patient-level prediction files by default.

## Figure Display

All figures are printed to the active R graphics device before being saved, so they are visible when the script is run from RStudio.
