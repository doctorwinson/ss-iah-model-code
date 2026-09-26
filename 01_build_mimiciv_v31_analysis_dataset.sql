-- =============================================================================
-- Final harmonized extraction SQL for:
-- Early prediction of ICU-acquired hypernatremia in adult septic shock
-- Development / temporal validation dataset in MIMIC-IV v3.1
--
-- Output schema: bdmcc
-- Final modeling table: bdmcc.mimic_final_model_dataset
--
-- Core cohort logic
--   1) Adult first ICU stay
--   2) Sepsis-3 sepsis in first 24 h: suspected infection + SOFA >= 2
--   3) Septic shock in first 24 h: vasopressor exposure + lactate > 2 mmol/L
--   4) Landmark = 24 h
--   5) Primary label: first ICU-acquired hypernatremia in >24 to <=72 h
--
-- Important assumptions
--   * Official / locally built mimiciv_derived concepts are available:
--       - suspicion_of_infection
--       - first_day_sofa
--       - first_day_vitalsign
--       - first_day_gcs
--       - first_day_urine_output
--       - first_day_weight
--       - ventilation
--   * Lab extraction below is written against labevents + d_labitems for transparency.
--   * Diuretic / CRRT / vasopressor dictionaries should be QC'd locally before freezing.
-- =============================================================================

CREATE SCHEMA IF NOT EXISTS bdmcc;

-- -----------------------------------------------------------------------------
-- 00. Parameters
-- -----------------------------------------------------------------------------
DROP TABLE IF EXISTS bdmcc.ss_iah_params_final;
CREATE TABLE bdmcc.ss_iah_params_final AS
SELECT
    24::int AS feature_window_h,
    72::int AS outcome_window_h,
    145.0::numeric AS sodium_hyper_threshold,
    2.0::numeric AS lactate_shock_threshold;

-- -----------------------------------------------------------------------------
-- 01. Adult first ICU stay
-- -----------------------------------------------------------------------------
DROP TABLE IF EXISTS bdmcc.mimic_ss_iah_index_icu;
CREATE TABLE bdmcc.mimic_ss_iah_index_icu AS
WITH ranked AS (
    SELECT
        i.subject_id,
        i.hadm_id,
        i.stay_id,
        i.intime,
        i.outtime,
        a.admittime,
        a.dischtime,
        p.gender,
        p.anchor_age + EXTRACT(YEAR FROM i.intime)::int - p.anchor_year AS age,
        p.anchor_year,
        p.anchor_year_group,
        ROW_NUMBER() OVER (
            PARTITION BY i.subject_id
            ORDER BY i.intime, i.stay_id
        ) AS rn
    FROM mimiciv_icu.icustays i
    JOIN mimiciv_hosp.admissions a
      ON i.hadm_id = a.hadm_id
    JOIN mimiciv_hosp.patients p
      ON i.subject_id = p.subject_id
)
SELECT
    subject_id,
    hadm_id,
    stay_id,
    intime,
    outtime,
    admittime,
    dischtime,
    age,
    gender,
    CASE WHEN LOWER(gender) = 'm' THEN 1 ELSE 0 END AS sex_male,
    anchor_year,
    anchor_year_group,
    EXTRACT(EPOCH FROM (outtime - intime))/3600.0 AS icu_los_hours
FROM ranked
WHERE rn = 1
  AND age >= 18
  AND outtime IS NOT NULL
  AND EXTRACT(EPOCH FROM (outtime - intime))/3600.0 >= 24.0;

CREATE INDEX IF NOT EXISTS idx_mimic_ss_iah_index_icu_stay
    ON bdmcc.mimic_ss_iah_index_icu(stay_id);

-- -----------------------------------------------------------------------------
-- 02. Suspected infection in first 24 h
-- -----------------------------------------------------------------------------
DROP TABLE IF EXISTS bdmcc.mimic_ss_iah_soi_24h;
CREATE TABLE bdmcc.mimic_ss_iah_soi_24h AS
SELECT
    c.subject_id,
    c.hadm_id,
    c.stay_id,
    MIN(s.suspected_infection_time) AS soi_time,
    1 AS suspected_infection_flag,
    MAX(CASE WHEN COALESCE(s.positive_culture, 0) = 1 THEN 1 ELSE 0 END) AS positive_culture_flag
FROM bdmcc.mimic_ss_iah_index_icu c
JOIN mimiciv_derived.suspicion_of_infection s
  ON c.stay_id = s.stay_id
WHERE s.suspected_infection = 1
  AND s.suspected_infection_time >= c.intime
  AND s.suspected_infection_time <= c.intime + INTERVAL '24 hour'
  -- Both components of the infection pair must exist by the landmark.
  AND s.antibiotic_time <= c.intime + INTERVAL '24 hour'
  AND s.culture_time <= c.intime + INTERVAL '24 hour'
GROUP BY
    c.subject_id, c.hadm_id, c.stay_id;

CREATE INDEX IF NOT EXISTS idx_mimic_ss_iah_soi_24h_stay
    ON bdmcc.mimic_ss_iah_soi_24h(stay_id);

-- -----------------------------------------------------------------------------
-- 03. First-day SOFA
-- -----------------------------------------------------------------------------
DROP TABLE IF EXISTS bdmcc.mimic_ss_iah_sofa_24h;
CREATE TABLE bdmcc.mimic_ss_iah_sofa_24h AS
SELECT
    c.subject_id,
    c.hadm_id,
    c.stay_id,
    f.sofa AS sofa_24h,
    f.respiration,
    f.coagulation,
    f.liver,
    f.cardiovascular,
    f.cns,
    f.renal,
    CASE WHEN f.sofa >= 2 THEN 1 ELSE 0 END AS sofa_ge_2_flag
FROM bdmcc.mimic_ss_iah_index_icu c
LEFT JOIN mimiciv_derived.first_day_sofa f
  ON c.stay_id = f.stay_id;

CREATE INDEX IF NOT EXISTS idx_mimic_ss_iah_sofa_24h_stay
    ON bdmcc.mimic_ss_iah_sofa_24h(stay_id);

-- -----------------------------------------------------------------------------
-- 04. First-day derived vitals / GCS / urine / weight / ventilation
-- -----------------------------------------------------------------------------
DROP TABLE IF EXISTS bdmcc.mimic_ss_iah_core_derived_24h;
CREATE TABLE bdmcc.mimic_ss_iah_core_derived_24h AS
SELECT
    c.subject_id,
    c.hadm_id,
    c.stay_id,
    wt.weight AS admission_weight,
    g.gcs_min AS gcs_min_24h,
    v.mbp_min AS map_min_24h,
    v.mbp_mean AS map_mean_24h,
    v.heart_rate_max AS heart_rate_max_24h,
    v.resp_rate_mean AS resp_rate_mean_24h,
    v.temperature_max AS temp_max_24h,
    v.spo2_min AS spo2_min_24h,
    u.urineoutput AS urine_output_24h,
    CASE WHEN mv_any.stay_id IS NOT NULL THEN 1 ELSE 0 END AS mechanical_ventilation_24h
FROM bdmcc.mimic_ss_iah_index_icu c
LEFT JOIN mimiciv_derived.first_day_weight wt
  ON c.stay_id = wt.stay_id
LEFT JOIN mimiciv_derived.first_day_gcs g
  ON c.stay_id = g.stay_id
LEFT JOIN mimiciv_derived.first_day_vitalsign v
  ON c.stay_id = v.stay_id
LEFT JOIN mimiciv_derived.first_day_urine_output u
  ON c.stay_id = u.stay_id
LEFT JOIN (
    SELECT DISTINCT
        i.stay_id
    FROM bdmcc.mimic_ss_iah_index_icu i
    JOIN mimiciv_derived.ventilation ve
      ON i.stay_id = ve.stay_id
    WHERE ve.ventilation_status = 'InvasiveVent'
      AND ve.starttime <  i.intime + INTERVAL '24 hour'
      AND COALESCE(ve.endtime, ve.starttime) >= i.intime
) mv_any
  ON c.stay_id = mv_any.stay_id;

CREATE INDEX IF NOT EXISTS idx_mimic_ss_iah_core_derived_24h_stay
    ON bdmcc.mimic_ss_iah_core_derived_24h(stay_id);

-- -----------------------------------------------------------------------------
-- 05. Vasopressor exposure in first 24 h
-- Pragmatic any-exposure flag for septic shock definition and modeling.
-- -----------------------------------------------------------------------------
DROP TABLE IF EXISTS bdmcc.mimic_ss_iah_vaso_24h;
CREATE TABLE bdmcc.mimic_ss_iah_vaso_24h AS
SELECT
    c.subject_id,
    c.hadm_id,
    c.stay_id,
    MIN(ie.starttime) AS first_vaso_time,
    1 AS vasopressor_any_24h,
    1 AS vasopressor_shock_flag
FROM bdmcc.mimic_ss_iah_index_icu c
JOIN mimiciv_icu.inputevents ie
  ON c.stay_id = ie.stay_id
JOIN mimiciv_icu.d_items di
  ON ie.itemid = di.itemid
WHERE ie.starttime <  c.intime + INTERVAL '24 hour'
  AND COALESCE(ie.endtime, ie.starttime) >= c.intime
  AND COALESCE(ie.statusdescription, '') <> 'Rewritten'
  AND COALESCE(ie.rate, ie.amount, 0) > 0
  AND (
        LOWER(di.label) LIKE '%norepinephrine%'
     OR LOWER(di.label) LIKE '%levophed%'
     OR LOWER(di.label) LIKE '%epinephrine%'
     OR LOWER(di.label) LIKE '%phenylephrine%'
     OR LOWER(di.label) LIKE '%vasopressin%'
     OR LOWER(di.label) LIKE '%dopamine%'
  )
GROUP BY c.subject_id, c.hadm_id, c.stay_id;

CREATE INDEX IF NOT EXISTS idx_mimic_ss_iah_vaso_24h_stay
    ON bdmcc.mimic_ss_iah_vaso_24h(stay_id);

-- -----------------------------------------------------------------------------
-- 06. CRRT / dialysis exposure in first 24 h
-- -----------------------------------------------------------------------------
DROP TABLE IF EXISTS bdmcc.mimic_ss_iah_crrt_24h;
CREATE TABLE bdmcc.mimic_ss_iah_crrt_24h AS
SELECT DISTINCT
    c.subject_id,
    c.hadm_id,
    c.stay_id,
    1 AS crrt_any_24h
FROM bdmcc.mimic_ss_iah_index_icu c
JOIN mimiciv_icu.procedureevents pe
  ON c.stay_id = pe.stay_id
JOIN mimiciv_icu.d_items di
  ON pe.itemid = di.itemid
WHERE pe.starttime <  c.intime + INTERVAL '24 hour'
  AND COALESCE(pe.endtime, pe.starttime) >= c.intime
  AND (
        LOWER(di.label) LIKE '%crrt%'
     OR LOWER(di.label) LIKE '%cvvh%'
     OR LOWER(di.label) LIKE '%cvvhd%'
     OR LOWER(di.label) LIKE '%cvvhdf%'
     OR LOWER(di.label) LIKE '%dialysis%'
  );

CREATE INDEX IF NOT EXISTS idx_mimic_ss_iah_crrt_24h_stay
    ON bdmcc.mimic_ss_iah_crrt_24h(stay_id);

-- -----------------------------------------------------------------------------
-- 07. Diuretic exposure in first 24 h
-- Uses prescriptions as a portable hospital-level source.
-- -----------------------------------------------------------------------------
DROP TABLE IF EXISTS bdmcc.mimic_ss_iah_diuretic_24h;
CREATE TABLE bdmcc.mimic_ss_iah_diuretic_24h AS
SELECT DISTINCT
    c.subject_id,
    c.hadm_id,
    c.stay_id,
    1 AS diuretic_any_24h
FROM bdmcc.mimic_ss_iah_index_icu c
JOIN mimiciv_hosp.prescriptions p
  ON c.hadm_id = p.hadm_id
WHERE p.starttime <  c.intime + INTERVAL '24 hour'
  AND COALESCE(p.stoptime, p.starttime) >= c.intime
  AND (
        LOWER(p.drug) LIKE '%furosemide%'
     OR LOWER(p.drug) LIKE '%lasix%'
     OR LOWER(p.drug) LIKE '%bumetanide%'
     OR LOWER(p.drug) LIKE '%bumex%'
     OR LOWER(p.drug) LIKE '%torsemide%'
     OR LOWER(p.drug) LIKE '%demadex%'
     OR LOWER(p.drug) LIKE '%metolazone%'
     OR LOWER(p.drug) LIKE '%chlorothiazide%'
     OR LOWER(p.drug) LIKE '%hydrochlorothiazide%'
     OR LOWER(p.drug) LIKE '%spironolactone%'
     OR LOWER(p.drug) LIKE '%acetazolamide%'
  );

CREATE INDEX IF NOT EXISTS idx_mimic_ss_iah_diuretic_24h_stay
    ON bdmcc.mimic_ss_iah_diuretic_24h(stay_id);

-- -----------------------------------------------------------------------------
-- 08. Documented input volume in first 24 h and pragmatic fluid balance
-- net_fluid_balance_24h = documented ICU fluid/blood inputs (0-24 h) - urine_output_24h.
-- Limit inputs to mL-based fluid/blood item categories and exclude pre-admission
-- intake rows to avoid mixing medication doses or non-ICU intake into fluid balance.
-- -----------------------------------------------------------------------------
DROP TABLE IF EXISTS bdmcc.mimic_ss_iah_input_24h;
CREATE TABLE bdmcc.mimic_ss_iah_input_24h AS
SELECT
    c.subject_id,
    c.hadm_id,
    c.stay_id,
    SUM(
        CASE
            WHEN ie.amount > 0
             AND LOWER(COALESCE(ie.amountuom,'')) = 'ml'
             AND COALESCE(ie.ordercategoryname,'') <> '16-Pre Admission/Non-ICU'
             AND di.category IN ('Fluids/Intake','Blood Products/Colloids')
            THEN ie.amount * CASE
                WHEN ie.endtime > ie.starttime THEN
                    EXTRACT(EPOCH FROM (LEAST(ie.endtime, c.intime + INTERVAL '24 hour')
                        - GREATEST(ie.starttime, c.intime)))
                    / EXTRACT(EPOCH FROM (ie.endtime - ie.starttime))
                ELSE 1.0 END
            ELSE NULL
        END
    ) AS fluid_input_24h_ml
FROM bdmcc.mimic_ss_iah_index_icu c
LEFT JOIN mimiciv_icu.inputevents ie
  ON c.stay_id = ie.stay_id
 AND ie.starttime <  c.intime + INTERVAL '24 hour'
 AND COALESCE(ie.endtime, ie.starttime) >= c.intime
 AND COALESCE(ie.statusdescription, '') <> 'Rewritten'
LEFT JOIN mimiciv_icu.d_items di
  ON ie.itemid = di.itemid
GROUP BY
    c.subject_id, c.hadm_id, c.stay_id;

CREATE INDEX IF NOT EXISTS idx_mimic_ss_iah_input_24h_stay
    ON bdmcc.mimic_ss_iah_input_24h(stay_id);

-- -----------------------------------------------------------------------------
-- 09. Core labs in first 24 h
-- Wide table aligned to the harmonized final dictionary.
-- -----------------------------------------------------------------------------
DROP TABLE IF EXISTS bdmcc.mimic_ss_iah_lab24_long;
CREATE TABLE bdmcc.mimic_ss_iah_lab24_long AS
WITH raw AS (
    SELECT
        c.subject_id,
        c.hadm_id,
        c.stay_id,
        le.labevent_id,
        le.charttime,
        le.storetime,
        CASE WHEN le.storetime <= c.intime + INTERVAL '24 hour'
             THEN 1 ELSE 0 END AS available_by_landmark,
        le.valuenum,
        CASE
            WHEN LOWER(dl.label) = 'sodium' THEN 'sodium'
            WHEN LOWER(dl.label) = 'chloride' THEN 'chloride'
            WHEN LOWER(dl.label) = 'potassium' THEN 'potassium'
            WHEN LOWER(dl.label) IN ('bicarbonate','hco3','total co2') THEN 'bicarbonate'
            WHEN LOWER(dl.label) = 'creatinine' THEN 'creatinine'
            WHEN LOWER(dl.label) IN ('bun','urea nitrogen') THEN 'bun'
            WHEN LOWER(dl.label) = 'lactate' THEN 'lactate'
            WHEN LOWER(dl.label) IN ('platelet count','platelets') THEN 'platelet'
            WHEN LOWER(dl.label) IN ('bilirubin, total','total bilirubin') THEN 'bilirubin_total'
            WHEN LOWER(dl.label) IN ('glucose','glucose, serum') THEN 'glucose'
            WHEN LOWER(dl.label) IN ('wbc','white blood cells') THEN 'wbc'
            WHEN LOWER(dl.label) = 'albumin' THEN 'albumin'
            ELSE NULL
        END AS analyte
    FROM bdmcc.mimic_ss_iah_index_icu c
    JOIN mimiciv_hosp.labevents le
      ON c.hadm_id = le.hadm_id
    JOIN mimiciv_hosp.d_labitems dl
      ON le.itemid = dl.itemid
    WHERE le.charttime >= c.intime
      AND le.charttime <= c.intime + INTERVAL '24 hour'
      AND le.valuenum IS NOT NULL
      AND le.valuenum >= 0
      AND LOWER(dl.fluid) = 'blood'
)
SELECT
    *,
    ROW_NUMBER() OVER (
        PARTITION BY stay_id, analyte
        ORDER BY available_by_landmark DESC, charttime, labevent_id
    ) AS rn_first,
    ROW_NUMBER() OVER (
        PARTITION BY stay_id, analyte
        ORDER BY available_by_landmark DESC, charttime DESC, labevent_id DESC
    ) AS rn_last
FROM raw
WHERE analyte IS NOT NULL;

CREATE INDEX IF NOT EXISTS idx_mimic_ss_iah_lab24_long_stay_analyte
    ON bdmcc.mimic_ss_iah_lab24_long(stay_id, analyte);

DROP TABLE IF EXISTS bdmcc.mimic_ss_iah_labs_24h;
CREATE TABLE bdmcc.mimic_ss_iah_labs_24h AS
SELECT
    stay_id,
    MAX(CASE WHEN analyte = 'sodium'       AND rn_first = 1 THEN valuenum END) AS sodium_first_24h,
    MAX(CASE WHEN analyte = 'sodium'       AND rn_last  = 1 THEN valuenum END) AS sodium_last_24h,
    MAX(CASE WHEN analyte = 'sodium'                          THEN valuenum END) AS sodium_max_24h,
    MAX(CASE WHEN analyte = 'sodium'       AND rn_first = 1 THEN charttime END) AS sodium_first_time_24h,
    MAX(CASE WHEN analyte = 'sodium'       AND rn_last  = 1 THEN charttime END) AS sodium_last_time_24h,

    MAX(CASE WHEN analyte = 'chloride'     AND rn_first = 1 THEN valuenum END) AS chloride_first_24h,
    MAX(CASE WHEN analyte = 'potassium'    AND rn_first = 1 THEN valuenum END) AS potassium_first_24h,
    MAX(CASE WHEN analyte = 'bicarbonate'  AND rn_first = 1 THEN valuenum END) AS bicarbonate_first_24h,
    MAX(CASE WHEN analyte = 'creatinine'   AND rn_first = 1 THEN valuenum END) AS creatinine_first_24h,
    MAX(CASE WHEN analyte = 'creatinine'                      THEN valuenum END) AS creatinine_max_24h,
    MAX(CASE WHEN analyte = 'bun'          AND rn_first = 1 THEN valuenum END) AS bun_first_24h,
    MAX(CASE WHEN analyte = 'lactate'      AND rn_first = 1 THEN valuenum END) AS lactate_first_24h,
    MAX(CASE WHEN analyte = 'lactate'                         THEN valuenum END) AS lactate_max_24h,
    MIN(CASE WHEN analyte = 'platelet'                        THEN valuenum END) AS platelet_min_24h,
    MAX(CASE WHEN analyte = 'bilirubin_total'                 THEN valuenum END) AS bilirubin_max_24h,
    MAX(CASE WHEN analyte = 'glucose'                         THEN valuenum END) AS glucose_max_24h,
    MAX(CASE WHEN analyte = 'wbc'                             THEN valuenum END) AS wbc_max_24h,
    MAX(CASE WHEN analyte = 'albumin'      AND rn_first = 1 THEN valuenum END) AS albumin_first_24h,

    COUNT(*) FILTER (WHERE analyte = 'sodium') AS sodium_n_24h
FROM bdmcc.mimic_ss_iah_lab24_long
WHERE available_by_landmark = 1
GROUP BY stay_id;

ALTER TABLE bdmcc.mimic_ss_iah_labs_24h
    ADD COLUMN sodium_delta_24h numeric;

UPDATE bdmcc.mimic_ss_iah_labs_24h
SET sodium_delta_24h =
    CASE
        WHEN sodium_n_24h >= 2
         AND sodium_first_24h IS NOT NULL
         AND sodium_last_24h  IS NOT NULL
        THEN sodium_last_24h - sodium_first_24h
        ELSE NULL
    END;

CREATE INDEX IF NOT EXISTS idx_mimic_ss_iah_labs_24h_stay
    ON bdmcc.mimic_ss_iah_labs_24h(stay_id);

-- -----------------------------------------------------------------------------
-- 10. Septic shock cohort in first 24 h
-- -----------------------------------------------------------------------------
DROP TABLE IF EXISTS bdmcc.mimic_ss_iah_septic_shock_24h;
CREATE TABLE bdmcc.mimic_ss_iah_septic_shock_24h AS
SELECT
    c.subject_id,
    c.hadm_id,
    c.stay_id,
    c.intime,
    c.outtime,
    c.age,
    c.sex_male,
    c.gender,
    c.anchor_year,
    c.anchor_year_group,
    c.icu_los_hours,

    COALESCE(s.suspected_infection_flag, 0) AS suspected_infection_flag,
    s.soi_time,
    COALESCE(sf.sofa_24h, 0) AS sofa_24h,
    COALESCE(sf.sofa_ge_2_flag, 0) AS sofa_ge_2_flag,
    sf.respiration,
    sf.coagulation,
    sf.liver,
    sf.cardiovascular,
    sf.cns,
    sf.renal,

    COALESCE(vs.vasopressor_any_24h, 0) AS vasopressor_any_24h,
    COALESCE(vs.vasopressor_shock_flag, 0) AS vasopressor_shock_flag,
    vs.first_vaso_time,

    lb.lactate_first_24h,
    lb.lactate_max_24h,
    CASE WHEN COALESCE(lb.lactate_max_24h, lb.lactate_first_24h) > 2.0 THEN 1 ELSE 0 END AS lactate_gt2_flag,

    lb.sodium_first_24h AS baseline_sodium,
    -- Baseline exclusion uses all samples collected by 24 h, even late reports.
    CASE WHEN EXISTS (
        SELECT 1 FROM bdmcc.mimic_ss_iah_lab24_long bl
        WHERE bl.stay_id = c.stay_id AND bl.analyte = 'sodium' AND bl.valuenum > 145
    ) THEN 1 ELSE 0 END AS baseline_hypernatremia_24h_flag,

    CASE
        WHEN COALESCE(s.suspected_infection_flag,0) = 1
         AND COALESCE(sf.sofa_ge_2_flag,0) = 1
         AND COALESCE(vs.vasopressor_shock_flag,0) = 1
         AND COALESCE(lb.lactate_max_24h, lb.lactate_first_24h) > 2.0
        THEN 1 ELSE 0
    END AS septic_shock_24h_flag
FROM bdmcc.mimic_ss_iah_index_icu c
LEFT JOIN bdmcc.mimic_ss_iah_soi_24h s
  ON c.stay_id = s.stay_id
LEFT JOIN bdmcc.mimic_ss_iah_sofa_24h sf
  ON c.stay_id = sf.stay_id
LEFT JOIN bdmcc.mimic_ss_iah_vaso_24h vs
  ON c.stay_id = vs.stay_id
LEFT JOIN bdmcc.mimic_ss_iah_labs_24h lb
  ON c.stay_id = lb.stay_id;

CREATE INDEX IF NOT EXISTS idx_mimic_ss_iah_septic_shock_24h_stay
    ON bdmcc.mimic_ss_iah_septic_shock_24h(stay_id);

-- -----------------------------------------------------------------------------
-- 11. Outcome window sodium (24-72 h)
-- -----------------------------------------------------------------------------
DROP TABLE IF EXISTS bdmcc.mimic_ss_iah_outcome_24_72h;
CREATE TABLE bdmcc.mimic_ss_iah_outcome_24_72h AS
WITH sodium_followup AS (
    SELECT
        c.stay_id,
        le.charttime,
        le.valuenum AS sodium_value
    FROM bdmcc.mimic_ss_iah_index_icu c
    JOIN mimiciv_hosp.labevents le
      ON c.hadm_id = le.hadm_id
    JOIN mimiciv_hosp.d_labitems dl
      ON le.itemid = dl.itemid
    WHERE LOWER(dl.label) = 'sodium'
      AND LOWER(dl.fluid) = 'blood'
      AND le.valuenum > 0
      AND le.valuenum IS NOT NULL
      AND le.charttime >  c.intime + INTERVAL '24 hour'
      AND le.charttime <= c.intime + INTERVAL '72 hour'
      AND le.charttime <= c.outtime
),
agg AS (
    SELECT
        stay_id,
        COUNT(*) AS sodium_followup_n,
        1 AS sodium_measured_24_72h_flag,
        MAX(sodium_value) AS sodium_peak_24_72h,
        MIN(CASE WHEN sodium_value > 145 THEN charttime END) AS first_iah_time_24_72h,
        MAX(CASE WHEN sodium_value > 145 THEN 1 ELSE 0 END) AS iah_24_72h_flag
    FROM sodium_followup
    GROUP BY stay_id
)
SELECT
    c.stay_id,
    COALESCE(a.sodium_measured_24_72h_flag, 0) AS sodium_measured_24_72h_flag,
    COALESCE(a.sodium_followup_n, 0) AS sodium_followup_n,
    a.sodium_peak_24_72h,
    a.first_iah_time_24_72h,
    COALESCE(a.iah_24_72h_flag, 0) AS iah_24_72h_flag,
    CASE WHEN c.icu_los_hours >= 72 THEN 1 ELSE 0 END AS full_followup_72h_flag
FROM bdmcc.mimic_ss_iah_index_icu c
LEFT JOIN agg a
  ON c.stay_id = a.stay_id;

CREATE INDEX IF NOT EXISTS idx_mimic_ss_iah_outcome_24_72h_stay
    ON bdmcc.mimic_ss_iah_outcome_24_72h(stay_id);

-- -----------------------------------------------------------------------------
-- 12. Harmonized feature table
-- -----------------------------------------------------------------------------
DROP TABLE IF EXISTS bdmcc.mimic_ss_iah_feature_core_24h;
CREATE TABLE bdmcc.mimic_ss_iah_feature_core_24h AS
SELECT
    c.subject_id,
    c.hadm_id,
    c.stay_id,
    c.age,
    c.sex_male,
    d.admission_weight,
    ss.sofa_24h,
    d.gcs_min_24h,
    d.map_min_24h,
    d.map_mean_24h,
    d.heart_rate_max_24h,
    d.resp_rate_mean_24h,
    d.temp_max_24h,
    d.spo2_min_24h,
    d.urine_output_24h,
    CASE
        WHEN inp.fluid_input_24h_ml IS NOT NULL
         AND d.urine_output_24h IS NOT NULL
        THEN inp.fluid_input_24h_ml - d.urine_output_24h
        ELSE NULL
    END AS net_fluid_balance_24h,
    COALESCE(crrt.crrt_any_24h,0) AS crrt_any_24h,
    COALESCE(diur.diuretic_any_24h,0) AS diuretic_any_24h,
    COALESCE(d.mechanical_ventilation_24h,0) AS mechanical_ventilation_24h,
    COALESCE(ss.vasopressor_any_24h,0) AS vasopressor_any_24h,
    lb.sodium_first_24h,
    lb.sodium_last_24h,
    lb.sodium_max_24h,
    lb.sodium_n_24h,
    EXTRACT(EPOCH FROM (lb.sodium_first_time_24h - c.intime))/3600.0 AS sodium_first_time_24h_hour,
    EXTRACT(EPOCH FROM (lb.sodium_last_time_24h - c.intime))/3600.0 AS sodium_last_time_24h_hour,
    lb.sodium_delta_24h,
    lb.chloride_first_24h,
    lb.potassium_first_24h,
    lb.bicarbonate_first_24h,
    lb.creatinine_first_24h,
    lb.creatinine_max_24h,
    lb.bun_first_24h,
    lb.lactate_first_24h,
    lb.lactate_max_24h,
    lb.platelet_min_24h,
    lb.bilirubin_max_24h,
    lb.glucose_max_24h,
    lb.wbc_max_24h,
    lb.albumin_first_24h
FROM bdmcc.mimic_ss_iah_index_icu c
LEFT JOIN bdmcc.mimic_ss_iah_core_derived_24h d
  ON c.stay_id = d.stay_id
LEFT JOIN bdmcc.mimic_ss_iah_labs_24h lb
  ON c.stay_id = lb.stay_id
LEFT JOIN bdmcc.mimic_ss_iah_input_24h inp
  ON c.stay_id = inp.stay_id
LEFT JOIN bdmcc.mimic_ss_iah_crrt_24h crrt
  ON c.stay_id = crrt.stay_id
LEFT JOIN bdmcc.mimic_ss_iah_diuretic_24h diur
  ON c.stay_id = diur.stay_id
LEFT JOIN bdmcc.mimic_ss_iah_septic_shock_24h ss
  ON c.stay_id = ss.stay_id;

CREATE INDEX IF NOT EXISTS idx_mimic_ss_iah_feature_core_24h_stay
    ON bdmcc.mimic_ss_iah_feature_core_24h(stay_id);

-- -----------------------------------------------------------------------------
-- 13. Stay-level temporal split using anchor_year / anchor_year_group
-- -----------------------------------------------------------------------------
DROP TABLE IF EXISTS bdmcc.mimic_ss_iah_time_split;
CREATE TABLE bdmcc.mimic_ss_iah_time_split AS
WITH tm AS (
    SELECT
        c.subject_id,
        c.hadm_id,
        c.stay_id,
        EXTRACT(YEAR FROM c.intime)::int AS deid_year,
        c.anchor_year,
        c.anchor_year_group,
        split_part(c.anchor_year_group, ' - ', 1)::int AS group_start,
        split_part(c.anchor_year_group, ' - ', 2)::int AS group_end
    FROM bdmcc.mimic_ss_iah_index_icu c
)
SELECT
    subject_id,
    hadm_id,
    stay_id,
    group_start + (deid_year - anchor_year) AS approx_start,
    group_end   + (deid_year - anchor_year) AS approx_end,
    CASE
        WHEN group_end   + (deid_year - anchor_year) <= 2016 THEN 'train'
        WHEN group_start + (deid_year - anchor_year) >= 2017
         AND group_end   + (deid_year - anchor_year) <= 2019 THEN 'internal_temporal_val'
        WHEN group_start + (deid_year - anchor_year) >= 2020
         AND group_end   + (deid_year - anchor_year) <= 2022 THEN 'out_of_time_val'
        ELSE 'exclude_ambiguous'
    END AS time_split
FROM tm;

CREATE INDEX IF NOT EXISTS idx_mimic_ss_iah_time_split_stay
    ON bdmcc.mimic_ss_iah_time_split(stay_id);

-- -----------------------------------------------------------------------------
-- 14. Final harmonized modeling dataset
-- Main-analysis inclusion:
--   * septic_shock_24h_flag = 1
--   * at least one first-day laboratory sodium value available
--   * no hypernatremia in the first 24 h
--   * sodium measured in 24-72 h
--   * non-ambiguous temporal split
-- -----------------------------------------------------------------------------
DROP TABLE IF EXISTS bdmcc.mimic_final_model_dataset;
CREATE TABLE bdmcc.mimic_final_model_dataset AS
SELECT
    'mimic'::text AS source_db,
    c.subject_id::bigint AS person_id,
    c.hadm_id::bigint AS encounter_id,
    c.stay_id::bigint AS icu_stay_id,
    NULL::bigint AS hospital_id,

    f.age,
    c.sex_male,
    f.admission_weight,
    f.sofa_24h,
    f.gcs_min_24h,
    f.map_min_24h,
    f.map_mean_24h,
    f.heart_rate_max_24h,
    f.resp_rate_mean_24h,
    f.temp_max_24h,
    f.spo2_min_24h,
    f.urine_output_24h,
    f.net_fluid_balance_24h,
    f.crrt_any_24h,
    f.diuretic_any_24h,
    f.mechanical_ventilation_24h,
    f.vasopressor_any_24h,
    f.sodium_first_24h,
    f.sodium_last_24h,
    f.sodium_max_24h,
    f.sodium_n_24h,
    f.sodium_first_time_24h_hour,
    f.sodium_last_time_24h_hour,
    f.sodium_delta_24h,
    f.chloride_first_24h,
    f.potassium_first_24h,
    f.bicarbonate_first_24h,
    f.creatinine_first_24h,
    f.creatinine_max_24h,
    f.bun_first_24h,
    f.lactate_first_24h,
    f.lactate_max_24h,
    f.platelet_min_24h,
    f.bilirubin_max_24h,
    f.glucose_max_24h,
    f.wbc_max_24h,
    f.albumin_first_24h,

    s.suspected_infection_flag,
    s.sofa_ge_2_flag,
    s.vasopressor_shock_flag,
    s.lactate_gt2_flag,
    s.septic_shock_24h_flag,
    s.baseline_hypernatremia_24h_flag,

    o.sodium_measured_24_72h_flag,
    o.full_followup_72h_flag,
    o.iah_24_72h_flag,
    CASE
        WHEN o.first_iah_time_24_72h IS NOT NULL
        THEN EXTRACT(EPOCH FROM (o.first_iah_time_24_72h - c.intime))/3600.0
        ELSE NULL
    END AS first_iah_time_24_72h_hour,
    CASE
        WHEN o.first_iah_time_24_72h IS NOT NULL
         AND f.sodium_last_time_24h_hour IS NOT NULL
        THEN EXTRACT(EPOCH FROM (o.first_iah_time_24_72h - c.intime))/3600.0
             - f.sodium_last_time_24h_hour
        ELSE NULL
    END AS prediction_to_iah_hours,

    ts.approx_start,
    ts.approx_end,
    ts.time_split
FROM bdmcc.mimic_ss_iah_septic_shock_24h s
JOIN bdmcc.mimic_ss_iah_index_icu c
  ON s.stay_id = c.stay_id
LEFT JOIN bdmcc.mimic_ss_iah_feature_core_24h f
  ON s.stay_id = f.stay_id
LEFT JOIN bdmcc.mimic_ss_iah_outcome_24_72h o
  ON s.stay_id = o.stay_id
LEFT JOIN bdmcc.mimic_ss_iah_time_split ts
  ON s.stay_id = ts.stay_id
WHERE s.septic_shock_24h_flag = 1
  AND s.baseline_sodium IS NOT NULL
  AND f.sodium_last_24h IS NOT NULL
  AND COALESCE(s.baseline_hypernatremia_24h_flag, 0) = 0
  AND COALESCE(o.sodium_measured_24_72h_flag,0) = 1
  AND COALESCE(ts.time_split,'exclude_ambiguous') <> 'exclude_ambiguous';

CREATE INDEX IF NOT EXISTS idx_mimic_final_model_dataset_icu
    ON bdmcc.mimic_final_model_dataset(icu_stay_id);
CREATE INDEX IF NOT EXISTS idx_mimic_final_model_dataset_split
    ON bdmcc.mimic_final_model_dataset(time_split);

-- -----------------------------------------------------------------------------
-- 15. QC counts
-- -----------------------------------------------------------------------------
DROP TABLE IF EXISTS bdmcc.mimic_final_model_qc_counts;
CREATE TABLE bdmcc.mimic_final_model_qc_counts AS
SELECT '01_index_icu' AS step, COUNT(*)::bigint AS n FROM bdmcc.mimic_ss_iah_index_icu
UNION ALL
SELECT '02_soi_24h', COUNT(*)::bigint FROM bdmcc.mimic_ss_iah_soi_24h
UNION ALL
SELECT '03_sofa_24h', COUNT(*)::bigint FROM bdmcc.mimic_ss_iah_sofa_24h WHERE sofa_ge_2_flag = 1
UNION ALL
SELECT '04_vasopressor_24h', COUNT(*)::bigint FROM bdmcc.mimic_ss_iah_vaso_24h
UNION ALL
SELECT '05_lactate_gt2_24h', COUNT(*)::bigint FROM bdmcc.mimic_ss_iah_septic_shock_24h WHERE lactate_gt2_flag = 1
UNION ALL
SELECT '06_septic_shock_24h', COUNT(*)::bigint FROM bdmcc.mimic_ss_iah_septic_shock_24h WHERE septic_shock_24h_flag = 1
UNION ALL
SELECT '07_baseline_nonhypernatremia', COUNT(*)::bigint
FROM bdmcc.mimic_ss_iah_septic_shock_24h
WHERE septic_shock_24h_flag = 1 AND baseline_sodium IS NOT NULL AND COALESCE(baseline_hypernatremia_24h_flag, 0) = 0
UNION ALL
SELECT '08_sodium_measured_24_72h', COUNT(*)::bigint
FROM bdmcc.mimic_ss_iah_outcome_24_72h
WHERE sodium_measured_24_72h_flag = 1
UNION ALL
SELECT '09_nonambiguous_time_split', COUNT(*)::bigint
FROM bdmcc.mimic_ss_iah_time_split
WHERE time_split <> 'exclude_ambiguous'
UNION ALL
SELECT '10_final_model_dataset', COUNT(*)::bigint
FROM bdmcc.mimic_final_model_dataset
UNION ALL
SELECT '11_iah_events_24_72h', COUNT(*)::bigint
FROM bdmcc.mimic_final_model_dataset
WHERE iah_24_72h_flag = 1;

-- Handy checks
-- SELECT * FROM bdmcc.mimic_final_model_qc_counts ORDER BY step;
-- SELECT time_split, COUNT(*) FROM bdmcc.mimic_final_model_dataset GROUP BY 1 ORDER BY 1;
-- SELECT AVG(iah_24_72h_flag::numeric) AS event_rate FROM bdmcc.mimic_final_model_dataset;
