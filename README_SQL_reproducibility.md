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

The final modeling tables include `sodium_last_24h` and `sodium_n_24h`. Predictor lab records must be available by 24 hours: MIMIC storetime and eICU revision offset are used as conservative availability proxies. Within available records, first and last values are ordered by sampling time and stable event identifiers. Baseline hypernatremia exclusion considers all samples collected by 24 hours, including those reported later. The eICU revision timestamp is the latest revision and can conservatively exclude a result originally available earlier.

MIMIC age is calculated at ICU admission from anchor age and year. Both infection-pair components must occur by 24 hours. Dobutamine alone does not satisfy vasopressor eligibility. Both databases restrict outcomes to ICU discharge and 72 hours, whichever comes first. eICU SOFA remains a pragmatic proxy: its cardiovascular component assigns two points for a vasopressor, so SOFA >=2 is not an independent organ-dysfunction requirement among vasopressor-treated patients.

First-day derived MIMIC and eICU APACHE variables retain the source-concept windows, which are not guaranteed to be strictly 0-24-hour bedside availability windows. These limitations concern phenotype ascertainment and expanded benchmark predictors and must be disclosed. The primary sodium predictor has explicit collection and availability cutoffs.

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

## Complete export commands

Install `psycopg2-binary` and configure libpq credentials without adding passwords to code. Run each command against its own database. `--rebuild` executes the corresponding extraction SQL; omit it to export existing tables.

```text
python 003_export_reproducibility_inputs.py --source mimic --database mimic4_v31 --schema ssiah_audit --rebuild --output-dir ../03_private_data_not_for_upload
python 003_export_reproducibility_inputs.py --source eicu --database eicu --schema ssiah_audit --rebuild --output-dir ../03_private_data_not_for_upload
```

The helper creates sequential cohort-flow counts from joined eligibility criteria and monitoring counts using the same outcome window. The original QC tables are marginal diagnostic counts, not sequential flowchart counts. Each export includes a SHA-256 manifest.
