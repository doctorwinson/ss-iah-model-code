# ss-iah-model-code

This repository contains the SQL and R scripts used for the manuscript:

**Prediction of ICU-acquired hypernatremia in adults with septic shock using the last serum sodium value during the first 24 hours of ICU admission: model development, temporal evaluation, and cross-database validation**

Fixed manuscript release: <https://github.com/doctorwinson/ss-iah-model-code/releases/tag/v2026-07-16-plos-v11>

The final locked model is a one-variable logistic regression model using the last laboratory serum sodium value measured during the first 24 hours after ICU admission. Candidate models were fitted in the MIMIC-IV training cohort and selected in the MIMIC-IV temporal model-selection cohort. After model selection, the last-sodium model was refitted in the combined training and temporal model-selection cohorts. The MIMIC-IV out-of-time cohort and eICU-CRD were not used for model selection, coefficient estimation, threshold selection, or model updating.

Centered model formula:

```text
logit(p) = -2.9678 + 0.5342 * (sodium_last_24h - 140)
```

where `sodium_last_24h` is measured in mmol/L and denotes the last laboratory serum sodium value within the first 24 hours after ICU admission.

## Repository contents

- `01_build_mimiciv_v31_analysis_dataset.sql`
  Builds the MIMIC-IV v3.1 derivation and temporal-validation analysis dataset.

- `02_build_eicu_external_validation_dataset.sql`
  Builds the eICU-CRD external-validation analysis dataset.

- `run_reproducible_analysis_public.R`
  Self-contained analysis script that reproduces candidate-model comparison, last-sodium model fitting, temporal and external validation, sensitivity analyses, tables, and figures from local derived CSV exports.

- `03_candidate_model_comparison.R` to `10_generate_tables_figures.R`
  Convenience entry-point scripts that document the public analysis workflow by stage. Each script sources the self-contained reproducibility script so that users can run the full analysis without editing code.

- `Figure1_cohort_flowchart/`
  Contains the fixed-coordinate script and JSON configuration used to generate
  the submitted cohort derivation flowchart.

## Data access

This repository does not contain patient-level data.

MIMIC-IV v3.1 and eICU-CRD are controlled-access clinical databases distributed through PhysioNet. Users must complete the required training and data use agreements before accessing the source databases. Derived patient-level CSV files generated from these databases should not be uploaded to GitHub or otherwise shared publicly.

## Expected database setup

The SQL scripts assume that the source databases have been loaded into PostgreSQL.

For MIMIC-IV v3.1, the expected schemas are:

- `mimiciv_hosp`
- `mimiciv_icu`
- `mimiciv_derived`

For eICU-CRD, the scripts assume that source tables are available through the configured eICU schema or search path used in the SQL file.

Both SQL scripts write derived objects into a working schema named `bdmcc`.

## Run order

Run the SQL scripts first:

```sql
\i 01_build_mimiciv_v31_analysis_dataset.sql
\i 02_build_eicu_external_validation_dataset.sql
```

The final derived modeling tables are:

- `bdmcc.mimic_final_model_dataset`
- `bdmcc.eicu_final_model_dataset`

The final tables include the last first-day sodium value (`sodium_last_24h`), the number of first-day sodium measurements (`sodium_n_24h`), the timing of the last first-day sodium measurement, and the first outcome-defining sodium time. These columns are required for reproducing the current manuscript results and prediction-interval sensitivity analyses.

Export these tables locally as:

- `mimiciv_analysis_dataset_primary.csv`
- `eicu_analysis_dataset_external_validation.csv`

The R script also expects the cohort-flow count files:

- `mimiciv_cohort_flow_counts.csv`
- `eicu_cohort_flow_counts.csv`

The submitted Figure 1 cohort flowchart can be regenerated from the aggregate
counts in `Figure1_cohort_flowchart/` after the cohort-flow counts have been
verified.

No patient-level derived CSV files are included in this repository.

## R analysis

Place the private CSV exports in a local folder that is not tracked by Git. For a standalone GitHub clone, the default expected folder is:

```text
03_private_data_not_for_upload
```

If this repository is located inside the original submission archive, the script also detects the archive-level private folder:

```text
../../03_private_data_not_for_upload
```

Alternatively, set the environment variable `SSIAH_DATA_DIR` to the folder containing the private CSV exports.

Then run:

```r
source("run_reproducible_analysis_public.R")
```

or:

```bash
Rscript run_reproducible_analysis_public.R
```

The script prints Table 1 and Table 2 during execution. In RStudio, these tables are also opened with `View()` when run interactively. Figures are printed to the active graphics device before being saved.

## Outputs

The R script writes aggregate outputs only, using the detected project root:

- `04_submission_tables`
- `05_submission_figures/PNG`
- `05_submission_figures/TIFF`
- `05_submission_figures/SVG`
- `05_submission_figures/PDF`
- `06_supplementary_materials`
- `sessionInfo.txt`

The Figure 1 flowchart script writes PDF, SVG, 600-dpi PNG, editable PPTX, and
a QC report in its selected output directory.

The script does not write patient-level prediction files by default.

Main output mapping:

- `04_submission_tables/table1_baseline_characteristics.csv` -> manuscript Table 1.
- `04_submission_tables/table2_final_model_performance.csv` -> manuscript Table 2.
- `05_submission_figures/TIFF/figure1_cohort_flowchart.tiff` -> manuscript Fig 1.
- `05_submission_figures/TIFF/figure2_roc_validation.tiff` -> manuscript Fig 2.
- `05_submission_figures/TIFF/figure3_calibration_validation.tiff` -> manuscript Fig 3.
- `05_submission_figures/TIFF/figure4_dca_validation.tiff` -> manuscript Fig 4.
- `05_submission_figures/TIFF/figure5_predicted_risk_curve.tiff` -> manuscript Fig 5.
- `06_supplementary_materials/*.csv` -> S1 Table workbook source sheets.

The reproducibility script includes 500-sample bootstrap confidence intervals for AUPRC and Brier score, 500-sample eICU hospital-cluster bootstrap intervals, strict 72-hour sodium-monitoring sensitivity analyses, 6-hour minimum prediction-interval analyses, restricted cubic spline linearity checks, eICU one-encounter-per-patient sensitivity analysis, and eICU recalibration sensitivity analyses.

## Software

The analyses were performed in PostgreSQL and R. The recorded R environment is provided in `sessionInfo.txt`. Required R packages include:

- `readr`
- `dplyr`
- `tidyr`
- `ggplot2`
- `pROC`
- `glmnet`
- `splines`

## Data sharing statement

The SQL and R scripts used for cohort construction, feature extraction, candidate-model comparison, last-sodium model fitting, temporal and external validation, sensitivity analyses, tables, and figures are publicly available in this repository. A fixed release corresponding to the submitted manuscript is available at <https://github.com/doctorwinson/ss-iah-model-code/releases/tag/v2026-07-16-plos-v11>. Because MIMIC-IV and eICU-CRD are controlled-access databases, patient-level derived datasets cannot be shared publicly. Credentialed users may reproduce the analysis after completing the required data use agreements.
