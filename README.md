# ss-iah-model-code

This repository contains the SQL and R scripts used for the manuscript:

**Last available serum sodium for prediction of ICU-acquired hypernatremia in adults meeting pragmatic septic shock criteria: temporal and cross-database evaluation**

This September 2026 revision supersedes the historical July analysis. Use the exact commit cited in the manuscript, not the July release. `PUBLIC_CODE_SHA256.json` records the reproducibility files in this revision.

The primary model is a one-variable logistic regression using the last eligible sodium result at the 24-hour landmark. Coefficients are fitted in combined training and temporal-selection data and evaluated without further fitting in later MIMIC and eICU data. These evaluation datasets were examined during earlier manuscript iterations; the current rerun must not be described as a prospectively untouched test. The revised extraction requires infection evidence by the landmark, lab-result availability, positive vasopressor exposure, and outcome sampling before ICU discharge.

Centered model formula:

```text
logit(p) = -3.2017 + 0.5909 * (sodium_last_24h - 140)
```

where `sodium_last_24h` is measured in mmol/L and denotes the last sample by collection time among first-day blood sodium results recorded as available by 24 hours. The manuscript reports a retrospective cohort with follow-up testing, not a universally eligible real-time ICU population.

The formula above corresponds to the 2026-09-26 audited extraction. Full-precision coefficients are written to `supp_table13_primary_last_sodium_coefficients.csv`. The probability scale underestimates external risk and is not ready for direct clinical use. AUPRC is computed as non-interpolated average precision over distinct risk thresholds; tied predictions enter together. ROC direction is fixed. Lasso imputation is fitted inside each cross-validation fold.

To export all six required cohort, flow, and monitoring files, use `SQL/003_export_reproducibility_inputs.py` (or the same file at the repository root in a flattened release). Credentials use libpq environment variables or a password file. Use a new `--schema` for audit rebuilds. The previous SQL scripts did not provide the flow and monitoring exports required for complete reproduction.

`SSIAH_OUTPUT_DIR` can direct R outputs to an isolated run folder. Figure 1 is generated with `Figure1_cohort_flowchart/004_render_from_exports.py`, which reads current exported counts and invokes the bundled fixed-coordinate renderer. The R script generates statistical Figures 2-5 and displays its tables and statistical plots in RStudio.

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

For a complete rebuild, install Python with psycopg2 and use the export helper. Authenticate through libpq environment variables or a local password file; do not put passwords in scripts or Git. Run these commands from the repository root, specifying your local database names:

```bash
python 003_export_reproducibility_inputs.py --source mimic --database mimic4_v31 --schema ssiah_reproduction --rebuild --output-dir 03_private_data_not_for_upload
python 003_export_reproducibility_inputs.py --source eicu --database eicu --schema ssiah_reproduction --rebuild --output-dir 03_private_data_not_for_upload
```

The local archive keeps the helper under `SQL/`; the public repository places it beside both SQL files. The examples write derived tables to a new schema in each database. Reusing that schema replaces named derived objects; source tables are not modified. MIMIC requires the official `mimiciv_derived` concepts in addition to hospital and ICU tables; eICU tables must be in `eicu_icu`. These are prerequisites, not datasets downloaded by the scripts.

The final derived modeling tables are:

- `<selected_schema>.mimic_final_model_dataset`
- `<selected_schema>.eicu_final_model_dataset`

The final tables include the last first-day sodium value (`sodium_last_24h`), the number of first-day sodium measurements (`sodium_n_24h`), the timing of the last first-day sodium measurement, and the first outcome-defining sodium time. These columns are required for reproducing the current manuscript results and prediction-interval sensitivity analyses.

Export these tables locally as:

- `mimiciv_analysis_dataset_primary.csv`
- `eicu_analysis_dataset_external_validation.csv`

The R script also expects the cohort-flow count files:

- `mimiciv_cohort_flow_counts.csv`
- `eicu_cohort_flow_counts.csv`

Full reproduction also uses `mimiciv_followup_sodium_monitoring_derived.csv` and `eicu_followup_sodium_monitoring_derived.csv`. The helper exports all six CSV files plus source hash manifests. Omitting the monitoring files skips those sensitivity analyses and is not full manuscript reproduction.

Generate Figure 1 from the new exports rather than the historical template counts:

```bash
python Figure1_cohort_flowchart/004_render_from_exports.py --data-dir 03_private_data_not_for_upload --output-dir flowchart_output
```

The wrapper prefers the global Scientific Cohort Flowchart renderer when installed and otherwise uses the bundled copy. Python dependencies are matplotlib, Pillow, and python-pptx. It does not implement replacement geometry.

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
install.packages(c("readr", "dplyr", "tidyr", "ggplot2", "pROC", "glmnet", "svglite", "ragg", "scales", "rstudioapi"))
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
- `Figure1_cohort_flowchart/004_render_from_exports.py` outputs -> manuscript Fig 1.
- `05_submission_figures/TIFF/figure2_roc_validation.tiff` -> manuscript Fig 2.
- `05_submission_figures/TIFF/figure3_calibration_validation.tiff` -> manuscript Fig 3.
- `05_submission_figures/TIFF/figure4_dca_validation.tiff` -> manuscript Fig 4.
- `05_submission_figures/TIFF/figure5_predicted_risk_curve.tiff` -> manuscript Fig 5.
- `06_supplementary_materials/*.csv` -> S1 Data aggregate CSV archive.
- `supp_table22_fixed_sodium_thresholds.csv` -> fixed last-sodium cutoffs, complete confusion matrices, and monitoring workload.
- `supp_table23_probability_to_sodium_thresholds.csv` -> exact mapping of existing probability thresholds to sodium cutoffs.
- `supp_table24_raw_sodium_ranking_equivalence.csv` -> verification that raw sodium and its positive-coefficient logistic transform have identical AUROC and average precision.

The reproducibility script includes 500-sample bootstrap confidence intervals for average precision and Brier score, 500-sample eICU hospital-cluster bootstrap intervals, strict 72-hour sodium-monitoring sensitivity analyses, exploratory early-case removal, natural cubic spline linearity checks, eICU one-encounter-per-patient sensitivity analysis, and same-sample recalibration. Early-case removal conditions on future outcomes and is not a validated minimum lead-time analysis.

## Interpretation of the threshold extension

The primary cohort definition, model specification, and coefficients are unchanged by the threshold extension and manuscript language revision. Fixed sodium cutoffs from 140 through 145 mmol/L are post hoc descriptive scenarios, not outcome-optimized or validated treatment thresholds. The script prints the three additional tables and opens them in RStudio when interactive.

With a positive sodium coefficient, logistic prediction is a strictly increasing transformation of last sodium. It adds no rank discrimination over the raw value. Original probability cutoffs convert to sodium using `(qlogis(t) - intercept) / slope`; use full precision rather than rounded values. The conversion does not correct underprediction after transport.

Eligibility means no first-day sodium >145 mmol/L, not normal sodium. Predictor collection and recorded availability must both be by 24 hours, while baseline exclusion also considers late-reported first-day specimens. Final eligibility additionally depends on post-landmark testing and is therefore retrospective. No follow-up measurement causes exclusion, not a negative outcome. The outcome window stops at recorded ICU departure or 72 hours; no separate death-time process or competing-risk model is implemented. Later MIMIC and eICU data were previously examined and are not untouched independent tests. Internal cohort identifiers retain their historical names for file compatibility; display labels use temporal and cross-database evaluation.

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

Patient-level derived datasets cannot be shared publicly. Credentialed users can reproduce the analysis after completing the source database training and data use agreements. Aggregate supplementary tables accompany the manuscript. The July release reproduces earlier results and must not be used for the September revision.

## Reproduction checks

Run `Rscript 005_test_analysis_functions.R run_reproducible_analysis_public.R` for metric and threshold regression tests. Expected final counts are MIMIC 1,900/81 events (training 1,575/52, selection 218/18, later 107/11) and eICU 1,300/145. The combined development fit uses 1,793/70. Expected unrounded coefficients are intercept -85.9304779552947 and last-sodium coefficient 0.5909199426991958. A mismatch should be investigated rather than corrected by changing the cohort counts manually.

Later MIMIC AUROC is 0.838068 and eICU AUROC 0.795656. Original model probabilities underestimate observed risk; neither these results nor same-sample recalibration justify clinical deployment. Fixed sodium cutoffs already express surveillance workload. The regression mapping adds a probability scale whose calibration must be checked locally, not new ranking information.
