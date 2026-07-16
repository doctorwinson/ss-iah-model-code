# SQL Reproducibility Notes

These SQL scripts build the harmonized analysis datasets used in the manuscript.

## Expected local databases

- MIMIC-IV v3.1 loaded in PostgreSQL with the usual schemas:
  - `mimiciv_hosp`
  - `mimiciv_icu`
  - `mimiciv_derived`
- eICU-CRD loaded in PostgreSQL with source tables available through `eicu_icu` or the configured search path.

## Run order

Run the scripts in this order:

1. `01_build_mimiciv_v31_analysis_dataset.sql`
2. `02_build_eicu_external_validation_dataset.sql`

Both scripts write derived objects into the `bdmcc` schema. The final modeling tables are:

- `bdmcc.mimic_final_model_dataset`
- `bdmcc.eicu_final_model_dataset`

The final modeling tables include `sodium_last_24h` and `sodium_n_24h`. First and last first-day sodium values are ordered by laboratory time and stable laboratory event identifiers, not by sodium result magnitude.

The quality-control count tables are:

- `bdmcc.mimic_final_model_qc_counts`
- `bdmcc.eicu_final_model_qc_counts`

## Export names expected by the R script

After the SQL scripts finish, export the final analysis tables as CSV files and place them in:

`03_private_data_not_for_upload/`

Required filenames:

- `mimiciv_analysis_dataset_primary.csv`
- `eicu_analysis_dataset_external_validation.csv`
- `mimiciv_cohort_flow_counts.csv`
- `eicu_cohort_flow_counts.csv`

The follow-up sodium monitoring sensitivity analyses additionally require:

- `mimiciv_followup_sodium_monitoring_derived.csv`
- `eicu_followup_sodium_monitoring_derived.csv`

These exported CSV files contain patient-level derived data from controlled-access databases and must not be shared publicly.
