# Figure 1 cohort flowchart

This folder contains the fixed-coordinate script and JSON configuration used to
generate the manuscript cohort derivation flowchart.

## Files

- `generate_scientific_cohort_flowchart.py`
  Generates the cohort-selection flowchart using fixed coordinates and built-in
  quality-control checks for sample-size consistency, connector geometry, text
  fitting, and export availability.

- `figure1_cohort_flowchart_config_plos_compact.json`
  Defines the MIMIC-IV v3.1 and eICU-CRD cohort counts, exclusion counts, final
  analytic cohorts, and compact layout parameters used for the PLOS ONE figure.

## Run

From this folder, run:

```bash
python generate_scientific_cohort_flowchart.py --config figure1_cohort_flowchart_config_plos_compact.json --output-dir outputs
```

The script writes PDF, SVG, 600-dpi PNG, editable PPTX, and a QC report. The
submitted TIFF figure was generated from the 600-dpi PNG and compressed with LZW.

## Notes

The flowchart contains aggregate cohort counts only. It does not contain
patient-level data.
