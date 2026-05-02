# ss-iah-model-code

This repository contains the SQL and R scripts used for the manuscript:

**A sodium-dynamics model for early prediction of ICU-acquired hypernatremia in septic shock: temporal and external validation using MIMIC-IV and eICU-CRD**

## Repository contents

- `01_build_mimiciv_v31_analysis_dataset.sql`  
  Builds the MIMIC-IV v3.1 derivation and temporal-validation analysis dataset.

- `02_build_eicu_external_validation_dataset.sql`  
  Builds the eICU-CRD external-validation analysis dataset.

- `run_reproducible_analysis_public.R`  
  Reproduces model development, validation analyses, sensitivity analyses, tables, and figures from local derived CSV exports.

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

Export these tables locally as:

- `mimiciv_analysis_dataset_primary.csv`
- `eicu_analysis_dataset_external_validation.csv`

The R script also expects the cohort-flow count files:

- `mimiciv_cohort_flow_counts.csv`
- `eicu_cohort_flow_counts.csv`

Optional follow-up sodium monitoring files can be used for sensitivity analyses:

- `mimiciv_followup_sodium_monitoring_derived.csv`
- `eicu_followup_sodium_monitoring_derived.csv`

## R analysis

Place the private CSV exports in a local folder that is not tracked by Git. If this repository is located inside the original submission archive, the default expected folder is:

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

The R script writes aggregate outputs only:

- `04_submission_tables`
- `05_submission_figures/PNG`
- `05_submission_figures/TIFF`
- `06_supplementary_materials`

The script does not write patient-level prediction files by default.

## Software

The analyses were performed in PostgreSQL and R. Required R packages include:

- `readr`
- `dplyr`
- `tidyr`
- `ggplot2`
- `pROC`
- `glmnet`

## Data sharing statement

The SQL and R scripts used for cohort construction, feature extraction, model development, validation analyses, sensitivity analyses, tables, and figures are publicly available in this repository. Because MIMIC-IV and eICU-CRD are controlled-access databases, patient-level derived datasets cannot be shared publicly. Credentialed users may reproduce the analysis after completing the required data use agreements.
