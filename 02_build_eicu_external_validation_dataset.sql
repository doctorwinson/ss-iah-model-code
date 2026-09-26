/* =============================================================================
   Final harmonized extraction SQL for:
   Early prediction of ICU-acquired hypernatremia in adult septic shock
   External-validation dataset in eICU-CRD v2.0

   Output schema: bdmcc
   Final modeling table: bdmcc.eicu_final_model_dataset

   Core cohort logic
     1) Adult first ICU stay within a hospitalization
     2) Pragmatic Sepsis-3 base in first 24 h:
          suspected infection proxy + SOFA >= 2
     3) Septic shock in first 24 h:
          vasopressor exposure + lactate > 2 mmol/L
     4) Landmark = 24 h
     5) Primary label: first ICU-acquired hypernatremia in >24 to <=72 h

   Important assumptions
     * eICU times are offsets in minutes from ICU admission. Negative offsets can occur.
     * Infection evidence may precede ICU admission by up to 360 min; labs use 0-1440 min.
     * infection proxy is pragmatic: antibiotic + (micro/culture OR infection-coded diagnosis).
     * microbiology coverage is limited across hospitals; inspect row counts locally.
     * vasopressor / diuretic / CRRT dictionaries should be QC'd locally before freezing.
============================================================================= */

CREATE SCHEMA IF NOT EXISTS bdmcc;
SET search_path = eicu_icu, public;

-- -----------------------------------------------------------------------------
-- 00. Parameters
-- -----------------------------------------------------------------------------
DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_params_final CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_params_final AS
SELECT
    360::int  AS pre_icu_fuzz_min,
    1440::int AS feature_window_min,
    1440::int AS landmark_min,
    4320::int AS outcome_end_min,
    145.0::numeric AS sodium_hyper_threshold,
    2.0::numeric AS lactate_shock_threshold;

-- -----------------------------------------------------------------------------
-- 01. Adult first ICU stay per hospitalization
-- In eICU, the first ICU stay within a hospitalization has the hospitalAdmitOffset
-- closest to 0, i.e. the largest value because offsets before ICU admission are negative.
-- -----------------------------------------------------------------------------
DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_index_icu CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_index_icu AS
WITH ranked AS (
    SELECT
        p.patientunitstayid,
        p.patienthealthsystemstayid,
        p.uniquepid,
        p.hospitalid,
        p.gender,
        p.age,
        CASE
            WHEN p.age = '> 89' THEN 91
            WHEN p.age ~ '^[0-9]+$' THEN p.age::int
            ELSE NULL
        END AS age_num,
        p.ethnicity,
        p.hospitaladmitoffset,
        p.hospitaldischargeoffset,
        p.unitdischargeoffset,
        p.unitdischargestatus,
        p.hospitaldischargestatus,
        p.unitadmitsource,
        p.admissionheight,
        p.admissionweight,
        ROW_NUMBER() OVER (
            PARTITION BY p.patienthealthsystemstayid
            ORDER BY p.hospitaladmitoffset DESC, p.patientunitstayid
        ) AS rn_first_icu
    FROM patient p
)
SELECT
    patientunitstayid,
    patienthealthsystemstayid,
    uniquepid,
    hospitalid,
    age_num AS age,
    gender,
    CASE WHEN LOWER(gender) = 'male' THEN 1
         WHEN LOWER(gender) = 'female' THEN 0 ELSE NULL END AS sex_male,
    ethnicity,
    hospitaladmitoffset,
    hospitaldischargeoffset,
    unitdischargeoffset,
    unitdischargestatus,
    hospitaldischargestatus,
    unitadmitsource,
    admissionheight,
    admissionweight,
    CASE WHEN unitdischargeoffset >= 4320 THEN 1 ELSE 0 END AS full_followup_72h_flag
FROM ranked
WHERE rn_first_icu = 1
  AND age_num >= 18
  AND unitdischargeoffset >= 1440;

CREATE INDEX IF NOT EXISTS idx_eicu_ss_iah_index_icu_stay
    ON bdmcc.eicu_ss_iah_index_icu(patientunitstayid);

-- -----------------------------------------------------------------------------
-- 02. Pragmatic suspected infection proxy in first 24 h
-- Rule: antibiotic order/start in [-360, 1440] and either
--       (a) microLab culture in [-360, 1440], or
--       (b) infection/sepsis diagnosis/admission diagnosis in [-360, 1440].
-- -----------------------------------------------------------------------------
DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_abx_24h CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_abx_24h AS
SELECT DISTINCT
    i.patientunitstayid,
    1 AS abx_flag
FROM bdmcc.eicu_ss_iah_index_icu i
JOIN medication m
  ON i.patientunitstayid = m.patientunitstayid
WHERE COALESCE(m.drugStartOffset, m.drugOrderOffset) BETWEEN -360 AND 1440
  AND COALESCE(m.drugOrderCancelled, 'No') <> 'Yes'
  AND (
        LOWER(m.drugName) LIKE '%cillin%'
     OR LOWER(m.drugName) LIKE '%cef%'
     OR LOWER(m.drugName) LIKE '%penem%'
     OR LOWER(m.drugName) LIKE '%floxacin%'
     OR LOWER(m.drugName) LIKE '%mycin%'
     OR LOWER(m.drugName) LIKE '%treonam%'
     OR LOWER(m.drugName) LIKE '%dazole%'
     OR LOWER(m.drugName) LIKE '%sulfa%'
     OR LOWER(m.drugName) LIKE '%linezolid%'
     OR LOWER(m.drugName) LIKE '%daptomycin%'
  );

DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_micro_24h CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_micro_24h AS
SELECT DISTINCT
    i.patientunitstayid,
    1 AS culture_flag
FROM bdmcc.eicu_ss_iah_index_icu i
JOIN microlab ml
  ON i.patientunitstayid = ml.patientunitstayid
WHERE ml.cultureTakenOffset BETWEEN -360 AND 1440;

DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_infection_dx_24h CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_infection_dx_24h AS
SELECT DISTINCT
    patientunitstayid,
    1 AS infection_dx_flag
FROM (
    SELECT
        d.patientunitstayid
    FROM diagnosis d
    WHERE d.diagnosisOffset BETWEEN -360 AND 1440
      AND (
            LOWER(d.diagnosisString) LIKE '%sepsis%'
         OR LOWER(d.diagnosisString) LIKE '%septic%'
         OR LOWER(d.diagnosisString) LIKE '%pneumonia%'
         OR LOWER(d.diagnosisString) LIKE '%infection%'
         OR LOWER(d.diagnosisString) LIKE '%bacteremia%'
         OR LOWER(d.diagnosisString) LIKE '%urosepsis%'
      )

    UNION

    SELECT
        a.patientunitstayid
    FROM admissiondx a
    WHERE a.admitDxEnteredOffset BETWEEN -360 AND 1440
      AND (
            LOWER(COALESCE(a.admitDxPath,'')) LIKE '%sepsis%'
         OR LOWER(COALESCE(a.admitDxPath,'')) LIKE '%septic%'
         OR LOWER(COALESCE(a.admitDxPath,'')) LIKE '%infection%'
         OR LOWER(COALESCE(a.admitDxName,'')) LIKE '%sepsis%'
         OR LOWER(COALESCE(a.admitDxName,'')) LIKE '%septic%'
         OR LOWER(COALESCE(a.admitDxName,'')) LIKE '%pneumonia%'
      )
) z;

DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_soi_24h CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_soi_24h AS
SELECT
    i.patientunitstayid,
    CASE
        WHEN COALESCE(a.abx_flag,0) = 1
         AND (COALESCE(m.culture_flag,0) = 1 OR COALESCE(d.infection_dx_flag,0) = 1)
        THEN 1 ELSE 0
    END AS suspected_infection_flag,
    COALESCE(a.abx_flag,0) AS abx_flag,
    COALESCE(m.culture_flag,0) AS culture_flag,
    COALESCE(d.infection_dx_flag,0) AS infection_dx_flag
FROM bdmcc.eicu_ss_iah_index_icu i
LEFT JOIN bdmcc.eicu_ss_iah_abx_24h a
  ON i.patientunitstayid = a.patientunitstayid
LEFT JOIN bdmcc.eicu_ss_iah_micro_24h m
  ON i.patientunitstayid = m.patientunitstayid
LEFT JOIN bdmcc.eicu_ss_iah_infection_dx_24h d
  ON i.patientunitstayid = d.patientunitstayid;

CREATE INDEX IF NOT EXISTS idx_eicu_ss_iah_soi_24h_stay
    ON bdmcc.eicu_ss_iah_soi_24h(patientunitstayid);

-- -----------------------------------------------------------------------------
-- 03. Core labs in first 24 h
-- Hospital-specific lab names are harmonized with lower-case pattern mapping.
-- -----------------------------------------------------------------------------
DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_lab24_long CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_lab24_long AS
WITH raw AS (
    SELECT
        i.patientunitstayid,
        l.labid,
        l.labResultOffset,
        l.labResultRevisedOffset,
        CASE WHEN l.labResultRevisedOffset <= 1440 THEN 1 ELSE 0 END AS available_by_landmark,
        l.labResult,
        CASE
            WHEN LOWER(l.labName) = 'sodium' THEN 'sodium'
            WHEN LOWER(l.labName) = 'chloride' THEN 'chloride'
            WHEN LOWER(l.labName) = 'potassium' THEN 'potassium'
            WHEN LOWER(l.labName) IN ('hco3','bicarbonate','total co2') THEN 'bicarbonate'
            WHEN LOWER(l.labName) = 'creatinine' THEN 'creatinine'
            WHEN LOWER(l.labName) = 'bun' THEN 'bun'
            WHEN LOWER(l.labName) = 'lactate' THEN 'lactate'
            WHEN LOWER(l.labName) = 'platelets x 1000' THEN 'platelet'
            WHEN LOWER(l.labName) IN ('total bilirubin','bilirubin total') THEN 'bilirubin_total'
            WHEN LOWER(l.labName) = 'glucose' THEN 'glucose'
            WHEN LOWER(l.labName) = 'wbc x 1000' THEN 'wbc'
            WHEN LOWER(l.labName) = 'albumin' THEN 'albumin'
            ELSE NULL
        END AS analyte
    FROM bdmcc.eicu_ss_iah_index_icu i
    JOIN lab l
      ON i.patientunitstayid = l.patientunitstayid
    WHERE l.labResultOffset BETWEEN 0 AND 1440
      AND l.labResult IS NOT NULL
      AND l.labResult >= 0
)
SELECT
    *,
    ROW_NUMBER() OVER (
        PARTITION BY patientunitstayid, analyte
        ORDER BY available_by_landmark DESC, labResultOffset, labid
    ) AS rn_first,
    ROW_NUMBER() OVER (
        PARTITION BY patientunitstayid, analyte
        ORDER BY available_by_landmark DESC, labResultOffset DESC, labid DESC
    ) AS rn_last
FROM raw
WHERE analyte IS NOT NULL;

CREATE INDEX IF NOT EXISTS idx_eicu_ss_iah_lab24_long_stay_analyte
    ON bdmcc.eicu_ss_iah_lab24_long(patientunitstayid, analyte);

DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_labs_24h CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_labs_24h AS
SELECT
    patientunitstayid,

    MAX(CASE WHEN analyte = 'sodium'       AND rn_first = 1 THEN labResult END) AS sodium_first_24h,
    MAX(CASE WHEN analyte = 'sodium'       AND rn_last  = 1 THEN labResult END) AS sodium_last_24h,
    MAX(CASE WHEN analyte = 'sodium'                          THEN labResult END) AS sodium_max_24h,
    MAX(CASE WHEN analyte = 'sodium'       AND rn_first = 1 THEN labResultOffset END) AS sodium_first_offset_24h_min,
    MAX(CASE WHEN analyte = 'sodium'       AND rn_last  = 1 THEN labResultOffset END) AS sodium_last_offset_24h_min,

    MAX(CASE WHEN analyte = 'chloride'     AND rn_first = 1 THEN labResult END) AS chloride_first_24h,
    MAX(CASE WHEN analyte = 'potassium'    AND rn_first = 1 THEN labResult END) AS potassium_first_24h,
    MAX(CASE WHEN analyte = 'bicarbonate'  AND rn_first = 1 THEN labResult END) AS bicarbonate_first_24h,
    MAX(CASE WHEN analyte = 'creatinine'   AND rn_first = 1 THEN labResult END) AS creatinine_first_24h,
    MAX(CASE WHEN analyte = 'creatinine'                      THEN labResult END) AS creatinine_max_24h,
    MAX(CASE WHEN analyte = 'bun'          AND rn_first = 1 THEN labResult END) AS bun_first_24h,
    MAX(CASE WHEN analyte = 'lactate'      AND rn_first = 1 THEN labResult END) AS lactate_first_24h,
    MAX(CASE WHEN analyte = 'lactate'                         THEN labResult END) AS lactate_max_24h,
    MIN(CASE WHEN analyte = 'platelet'                        THEN labResult END) AS platelet_min_24h,
    MAX(CASE WHEN analyte = 'bilirubin_total'                 THEN labResult END) AS bilirubin_max_24h,
    MAX(CASE WHEN analyte = 'glucose'                         THEN labResult END) AS glucose_max_24h,
    MAX(CASE WHEN analyte = 'wbc'                             THEN labResult END) AS wbc_max_24h,
    MAX(CASE WHEN analyte = 'albumin'      AND rn_first = 1 THEN labResult END) AS albumin_first_24h,

    COUNT(*) FILTER (WHERE analyte = 'sodium') AS sodium_n_24h
FROM bdmcc.eicu_ss_iah_lab24_long
WHERE available_by_landmark = 1
GROUP BY patientunitstayid;

-- A separate delta view avoids ALTER COLUMN UPDATE complexity with materialized views.
DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_labs_24h_final CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_labs_24h_final AS
SELECT
    *,
    CASE
        WHEN sodium_n_24h >= 2
         AND sodium_first_24h IS NOT NULL
         AND sodium_last_24h  IS NOT NULL
        THEN sodium_last_24h - sodium_first_24h
        ELSE NULL
    END AS sodium_delta_24h
FROM bdmcc.eicu_ss_iah_labs_24h;

CREATE INDEX IF NOT EXISTS idx_eicu_ss_iah_labs_24h_final_stay
    ON bdmcc.eicu_ss_iah_labs_24h_final(patientunitstayid);

-- -----------------------------------------------------------------------------
-- 04. Vital signs in first 24 h
-- -----------------------------------------------------------------------------
DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_vitals_24h CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_vitals_24h AS
SELECT
    i.patientunitstayid,
    MIN(v.systemicMean) FILTER (WHERE v.systemicMean > 0) AS map_min_24h,
    AVG(v.systemicMean) FILTER (WHERE v.systemicMean > 0) AS map_mean_24h,
    MAX(v.heartRate) FILTER (WHERE v.heartRate > 0) AS heart_rate_max_24h,
    AVG(v.respiration) FILTER (WHERE v.respiration > 0) AS resp_rate_mean_24h,
    MAX(v.temperature) FILTER (WHERE v.temperature > 0) AS temp_max_24h,
    MIN(v.saO2) FILTER (WHERE v.saO2 > 0 AND v.saO2 <= 100) AS spo2_min_24h
FROM bdmcc.eicu_ss_iah_index_icu i
JOIN vitalperiodic v
  ON i.patientunitstayid = v.patientunitstayid
WHERE v.observationOffset BETWEEN 0 AND 1440
GROUP BY i.patientunitstayid;

CREATE INDEX IF NOT EXISTS idx_eicu_ss_iah_vitals_24h_stay
    ON bdmcc.eicu_ss_iah_vitals_24h(patientunitstayid);

-- -----------------------------------------------------------------------------
-- 05. Vasopressor exposure in first 24 h
-- -----------------------------------------------------------------------------
DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_vaso_24h CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_vaso_24h AS
SELECT
    i.patientunitstayid,
    MIN(d.infusionOffset) AS first_vaso_offset,
    1 AS vasopressor_any_24h,
    1 AS vasopressor_shock_flag
FROM bdmcc.eicu_ss_iah_index_icu i
JOIN infusiondrug d
  ON i.patientunitstayid = d.patientunitstayid
WHERE d.infusionOffset BETWEEN 0 AND 1440
  -- A stopped (zero-rate) record is not evidence of active vasopressor support.
  AND CASE WHEN TRIM(d.drugRate) ~ '^[+]?[0-9]*[.]?[0-9]+$'
           THEN TRIM(d.drugRate)::numeric > 0
           WHEN TRIM(d.infusionRate) ~ '^[+]?[0-9]*[.]?[0-9]+$'
           THEN TRIM(d.infusionRate)::numeric > 0
           ELSE FALSE END
  AND (
        LOWER(d.drugName) LIKE '%norepinephrine%'
     OR LOWER(d.drugName) LIKE '%levophed%'
     OR LOWER(d.drugName) LIKE '%epinephrine%'
     OR LOWER(d.drugName) LIKE '%phenylephrine%'
     OR LOWER(d.drugName) LIKE '%vasopressin%'
     OR LOWER(d.drugName) LIKE '%dopamine%'
  )
GROUP BY i.patientunitstayid;

CREATE INDEX IF NOT EXISTS idx_eicu_ss_iah_vaso_24h_stay
    ON bdmcc.eicu_ss_iah_vaso_24h(patientunitstayid);

-- -----------------------------------------------------------------------------
-- 06. CRRT / dialysis and diuretic exposure in first 24 h
-- -----------------------------------------------------------------------------
DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_crrt_24h CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_crrt_24h AS
SELECT DISTINCT
    i.patientunitstayid,
    1 AS crrt_any_24h
FROM bdmcc.eicu_ss_iah_index_icu i
WHERE EXISTS (
    SELECT 1 FROM treatment t WHERE t.patientunitstayid = i.patientunitstayid
    AND t.treatmentOffset BETWEEN 0 AND 1440 AND (
        LOWER(COALESCE(t.treatmentString,'')) LIKE '%crrt%'
     OR LOWER(COALESCE(t.treatmentString,'')) LIKE '%cvvh%'
     OR LOWER(COALESCE(t.treatmentString,'')) LIKE '%cvvhd%'
     OR LOWER(COALESCE(t.treatmentString,'')) LIKE '%dialysis%'
    )
) OR EXISTS (
    SELECT 1 FROM intakeoutput io WHERE io.patientunitstayid = i.patientunitstayid
    AND io.intakeOutputOffset BETWEEN 0 AND 1440 AND (
        LOWER(COALESCE(io.cellPath,'')) LIKE '%dialysis%'
     OR LOWER(COALESCE(io.cellLabel,'')) LIKE '%dialysis%'
    )
);

DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_diuretic_24h CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_diuretic_24h AS
SELECT DISTINCT
    i.patientunitstayid,
    1 AS diuretic_any_24h
FROM bdmcc.eicu_ss_iah_index_icu i
JOIN medication m
  ON i.patientunitstayid = m.patientunitstayid
WHERE COALESCE(m.drugStartOffset, m.drugOrderOffset) BETWEEN 0 AND 1440
  AND COALESCE(m.drugOrderCancelled, 'No') <> 'Yes'
  AND (
        LOWER(m.drugName) LIKE '%furosemide%'
     OR LOWER(m.drugName) LIKE '%lasix%'
     OR LOWER(m.drugName) LIKE '%bumetanide%'
     OR LOWER(m.drugName) LIKE '%bumex%'
     OR LOWER(m.drugName) LIKE '%torsemide%'
     OR LOWER(m.drugName) LIKE '%metolazone%'
     OR LOWER(m.drugName) LIKE '%chlorothiazide%'
     OR LOWER(m.drugName) LIKE '%hydrochlorothiazide%'
     OR LOWER(m.drugName) LIKE '%spironolactone%'
     OR LOWER(m.drugName) LIKE '%acetazolamide%'
  );

CREATE INDEX IF NOT EXISTS idx_eicu_ss_iah_crrt_24h_stay
    ON bdmcc.eicu_ss_iah_crrt_24h(patientunitstayid);
CREATE INDEX IF NOT EXISTS idx_eicu_ss_iah_diuretic_24h_stay
    ON bdmcc.eicu_ss_iah_diuretic_24h(patientunitstayid);

-- -----------------------------------------------------------------------------
-- 07. Mechanical ventilation, GCS, urine output, and pragmatic net fluid balance
-- Mechanical ventilation: prefer day1 out-of-bed intubated / vent variables.
-- Urine output:
--   1) apacheApsVar.urine when non-negative
--   2) otherwise recover from summed urine rows in intakeoutput
-- Net fluid balance:
--   sum the recorded mL intake increments within 0-24 h minus urine output.
--   Cumulative daily totals may reset and must not be maximized or summed.
-- -----------------------------------------------------------------------------
DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_support_24h CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_support_24h AS
WITH urine_io AS (
    SELECT
        io.patientunitstayid,
        SUM(
            CASE
                WHEN io.cellvaluenumeric > 0 THEN io.cellvaluenumeric
                ELSE 0
            END
        ) AS urine_output_io_24h
    FROM intakeoutput io
    WHERE io.intakeOutputOffset BETWEEN 0 AND 1440
      AND (
            LOWER(COALESCE(io.cellLabel,'')) LIKE '%urine%'
         OR LOWER(COALESCE(io.cellPath,''))  LIKE '%urine%'
      )
    GROUP BY io.patientunitstayid
),
io_agg AS (
    SELECT
        io.patientunitstayid,
        SUM(io.cellValueNumeric) FILTER (
            WHERE LOWER(TRIM(split_part(io.cellPath,'|',4))) = 'intake (ml)'
            AND io.cellValueNumeric >= 0
        ) AS intake_total_24h
    FROM intakeoutput io
    WHERE io.intakeOutputOffset BETWEEN 0 AND 1440
    GROUP BY io.patientunitstayid
),
support_base AS (
    SELECT
        i.patientunitstayid,
        CASE
            WHEN COALESCE(NULLIF(p.day1meds,-1), NULLIF(p.meds,-1), -1) = 1 THEN NULL
            WHEN COALESCE(NULLIF(p.day1eyes,-1), NULLIF(p.eyes,-1)) NOT BETWEEN 1 AND 4
              OR COALESCE(NULLIF(p.day1motor,-1), NULLIF(p.motor,-1)) NOT BETWEEN 1 AND 6
              OR COALESCE(NULLIF(p.day1verbal,-1), NULLIF(p.verbal,-1)) NOT BETWEEN 1 AND 5
            THEN NULL
            ELSE COALESCE(NULLIF(p.day1eyes,-1), NULLIF(p.eyes,-1))
               + COALESCE(NULLIF(p.day1motor,-1), NULLIF(p.motor,-1))
               + COALESCE(NULLIF(p.day1verbal,-1), NULLIF(p.verbal,-1))
        END AS gcs_min_24h,
        CASE
            WHEN COALESCE(NULLIF(p.oOBIntubDay1,-1), NULLIF(a.intubated,-1), 0) = 1 THEN 1
            ELSE 0
        END AS mechanical_ventilation_24h,
        CASE
            WHEN a.urine IS NOT NULL AND a.urine >= 0 THEN a.urine
            WHEN u.urine_output_io_24h IS NOT NULL THEN u.urine_output_io_24h
            ELSE NULL
        END AS urine_output_24h,
        ioa.intake_total_24h
    FROM bdmcc.eicu_ss_iah_index_icu i
    LEFT JOIN apachepredvar p
      ON i.patientunitstayid = p.patientunitstayid
    LEFT JOIN apacheapsvar a
      ON i.patientunitstayid = a.patientunitstayid
    LEFT JOIN urine_io u
      ON i.patientunitstayid = u.patientunitstayid
    LEFT JOIN io_agg ioa
      ON i.patientunitstayid = ioa.patientunitstayid
)
SELECT
    s.patientunitstayid,
    s.gcs_min_24h,
    s.mechanical_ventilation_24h,
    s.urine_output_24h,
    CASE
        WHEN s.intake_total_24h IS NOT NULL AND s.urine_output_24h IS NOT NULL
        THEN s.intake_total_24h - s.urine_output_24h
        ELSE NULL
    END AS net_fluid_balance_24h
FROM support_base s;

CREATE INDEX IF NOT EXISTS idx_eicu_ss_iah_support_24h_stay
    ON bdmcc.eicu_ss_iah_support_24h(patientunitstayid);

-- -----------------------------------------------------------------------------
-- 08. Pragmatic SOFA in first 24 h
-- Uses available APACHE and lab variables to reconstruct a publication-grade proxy.
-- Cardiovascular component is conservative because exact vasopressor dose harmonization
-- is difficult across hospitals; any vasopressor = score 2, MAP <70 = score 1.
-- -----------------------------------------------------------------------------
DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_sofa_24h CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_sofa_24h AS
WITH ap AS (
    SELECT
        i.patientunitstayid,
        CASE WHEN a.meanBp > 0 THEN a.meanBp END AS meanBp,
        COALESCE(
            sup.urine_output_24h,
            CASE WHEN a.urine >= 0 THEN a.urine ELSE NULL END
        ) AS urine_output_24h_for_sofa,
        NULLIF(a.creatinine,-1) AS apache_creatinine,
        NULLIF(a.bilirubin,-1) AS apache_bilirubin,
        COALESCE(NULLIF(p.day1eyes,-1), NULLIF(p.eyes,-1)) AS eyes,
        COALESCE(NULLIF(p.day1motor,-1), NULLIF(p.motor,-1)) AS motor,
        COALESCE(NULLIF(p.day1verbal,-1), NULLIF(p.verbal,-1)) AS verbal,
        COALESCE(NULLIF(p.day1meds,-1), NULLIF(p.meds,-1)) AS meds_flag,
        COALESCE(NULLIF(p.day1pao2,-1), NULLIF(p.pao2,-1)) AS pao2,
        COALESCE(NULLIF(p.day1fio2,-1), NULLIF(p.fio2,-1), NULLIF(a.fio2,-1)) AS fio2,
        COALESCE(NULLIF(p.oOBVentDay1,-1), NULLIF(p.ventDay1,-1), NULLIF(a.vent,-1), NULLIF(a.intubated,-1), 0) AS vent_day1
    FROM bdmcc.eicu_ss_iah_index_icu i
    LEFT JOIN apacheapsvar a
      ON i.patientunitstayid = a.patientunitstayid
    LEFT JOIN apachepredvar p
      ON i.patientunitstayid = p.patientunitstayid
    LEFT JOIN bdmcc.eicu_ss_iah_support_24h sup
      ON i.patientunitstayid = sup.patientunitstayid
),
scorecomp AS (
    SELECT
        i.patientunitstayid,

        CASE
            WHEN ap.pao2 > 0
             AND ap.fio2 IS NOT NULL
             AND (CASE WHEN ap.fio2 > 1 THEN ap.fio2/100.0 ELSE ap.fio2 END) > 0
            THEN
                CASE
                    WHEN ap.pao2 / (CASE WHEN ap.fio2 > 1 THEN ap.fio2/100.0 ELSE ap.fio2 END) < 100
                         AND COALESCE(ap.vent_day1,0) = 1 THEN 4
                    WHEN ap.pao2 / (CASE WHEN ap.fio2 > 1 THEN ap.fio2/100.0 ELSE ap.fio2 END) < 200
                         AND COALESCE(ap.vent_day1,0) = 1 THEN 3
                    WHEN ap.pao2 / (CASE WHEN ap.fio2 > 1 THEN ap.fio2/100.0 ELSE ap.fio2 END) < 300 THEN 2
                    WHEN ap.pao2 / (CASE WHEN ap.fio2 > 1 THEN ap.fio2/100.0 ELSE ap.fio2 END) < 400 THEN 1
                    ELSE 0
                END
            ELSE NULL
        END AS sofa_resp,

        CASE
            WHEN l.platelet_min_24h IS NULL THEN NULL
            WHEN l.platelet_min_24h < 20 THEN 4
            WHEN l.platelet_min_24h < 50 THEN 3
            WHEN l.platelet_min_24h < 100 THEN 2
            WHEN l.platelet_min_24h < 150 THEN 1
            ELSE 0
        END AS sofa_coag,

        CASE
            WHEN COALESCE(l.bilirubin_max_24h, ap.apache_bilirubin) IS NULL THEN NULL
            WHEN COALESCE(l.bilirubin_max_24h, ap.apache_bilirubin) >= 12.0 THEN 4
            WHEN COALESCE(l.bilirubin_max_24h, ap.apache_bilirubin) >= 6.0  THEN 3
            WHEN COALESCE(l.bilirubin_max_24h, ap.apache_bilirubin) >= 2.0  THEN 2
            WHEN COALESCE(l.bilirubin_max_24h, ap.apache_bilirubin) >= 1.2  THEN 1
            ELSE 0
        END AS sofa_liver,

        CASE
            WHEN COALESCE(v.vasopressor_any_24h,0) = 1 THEN 2
            WHEN ap.meanBp IS NULL THEN NULL
            WHEN ap.meanBp < 70 THEN 1
            ELSE 0
        END AS sofa_cv,

        CASE
            WHEN COALESCE(ap.meds_flag,0) = 1 THEN NULL
            WHEN ap.eyes IS NULL OR ap.motor IS NULL OR ap.verbal IS NULL THEN NULL
            WHEN ap.eyes NOT BETWEEN 1 AND 4 OR ap.motor NOT BETWEEN 1 AND 6
              OR ap.verbal NOT BETWEEN 1 AND 5 THEN NULL
            ELSE
                CASE
                    WHEN (ap.eyes + ap.motor + ap.verbal) < 6  THEN 4
                    WHEN (ap.eyes + ap.motor + ap.verbal) <= 9 THEN 3
                    WHEN (ap.eyes + ap.motor + ap.verbal) <= 12 THEN 2
                    WHEN (ap.eyes + ap.motor + ap.verbal) <= 14 THEN 1
                    ELSE 0
                END
        END AS sofa_cns,

        CASE
            WHEN COALESCE(l.creatinine_max_24h, ap.apache_creatinine) IS NULL
             AND ap.urine_output_24h_for_sofa IS NULL THEN NULL
            WHEN COALESCE(l.creatinine_max_24h, ap.apache_creatinine) >= 5.0
              OR ap.urine_output_24h_for_sofa < 200 THEN 4
            WHEN COALESCE(l.creatinine_max_24h, ap.apache_creatinine) >= 3.5
              OR ap.urine_output_24h_for_sofa < 500 THEN 3
            WHEN COALESCE(l.creatinine_max_24h, ap.apache_creatinine) >= 2.0 THEN 2
            WHEN COALESCE(l.creatinine_max_24h, ap.apache_creatinine) >= 1.2 THEN 1
            ELSE 0
        END AS sofa_renal
    FROM bdmcc.eicu_ss_iah_index_icu i
    LEFT JOIN ap
      ON i.patientunitstayid = ap.patientunitstayid
    LEFT JOIN bdmcc.eicu_ss_iah_labs_24h_final l
      ON i.patientunitstayid = l.patientunitstayid
    LEFT JOIN bdmcc.eicu_ss_iah_vaso_24h v
      ON i.patientunitstayid = v.patientunitstayid
)
SELECT
    patientunitstayid,
    COALESCE(sofa_resp,0)
      + COALESCE(sofa_coag,0)
      + COALESCE(sofa_liver,0)
      + COALESCE(sofa_cv,0)
      + COALESCE(sofa_cns,0)
      + COALESCE(sofa_renal,0) AS sofa_24h,
    CASE
        WHEN COALESCE(sofa_resp,0)
           + COALESCE(sofa_coag,0)
           + COALESCE(sofa_liver,0)
           + COALESCE(sofa_cv,0)
           + COALESCE(sofa_cns,0)
           + COALESCE(sofa_renal,0) >= 2
        THEN 1 ELSE 0
    END AS sofa_ge_2_flag
FROM scorecomp;

CREATE INDEX IF NOT EXISTS idx_eicu_ss_iah_sofa_24h_stay
    ON bdmcc.eicu_ss_iah_sofa_24h(patientunitstayid);

-- -----------------------------------------------------------------------------
-- 09. Septic shock cohort in first 24 h
-- -----------------------------------------------------------------------------
DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_septic_shock_24h CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_septic_shock_24h AS
SELECT
    i.patientunitstayid,
    i.patienthealthsystemstayid,
    i.uniquepid,
    i.hospitalid,
    i.age,
    i.sex_male,
    i.gender,
    i.ethnicity,
    i.unitadmitsource,
    i.admissionheight,
    i.admissionweight,
    i.unitdischargeoffset,
    i.full_followup_72h_flag,

    COALESCE(s.suspected_infection_flag,0) AS suspected_infection_flag,
    COALESCE(sf.sofa_24h,0) AS sofa_24h,
    COALESCE(sf.sofa_ge_2_flag,0) AS sofa_ge_2_flag,
    COALESCE(v.vasopressor_any_24h,0) AS vasopressor_any_24h,
    COALESCE(v.vasopressor_shock_flag,0) AS vasopressor_shock_flag,

    l.sodium_first_24h AS baseline_sodium,
    CASE WHEN EXISTS (
        SELECT 1 FROM bdmcc.eicu_ss_iah_lab24_long bl
        WHERE bl.patientunitstayid=i.patientunitstayid AND bl.analyte='sodium' AND bl.labResult>145
    ) THEN 1 ELSE 0 END AS baseline_hypernatremia_24h_flag,
    l.lactate_first_24h,
    l.lactate_max_24h,
    CASE WHEN COALESCE(l.lactate_max_24h, l.lactate_first_24h) > 2.0 THEN 1 ELSE 0 END AS lactate_gt2_flag,

    CASE
        WHEN COALESCE(s.suspected_infection_flag,0) = 1
         AND COALESCE(sf.sofa_ge_2_flag,0) = 1
         AND COALESCE(v.vasopressor_shock_flag,0) = 1
         AND COALESCE(l.lactate_max_24h, l.lactate_first_24h) > 2.0
        THEN 1 ELSE 0
    END AS septic_shock_24h_flag
FROM bdmcc.eicu_ss_iah_index_icu i
LEFT JOIN bdmcc.eicu_ss_iah_soi_24h s
  ON i.patientunitstayid = s.patientunitstayid
LEFT JOIN bdmcc.eicu_ss_iah_sofa_24h sf
  ON i.patientunitstayid = sf.patientunitstayid
LEFT JOIN bdmcc.eicu_ss_iah_vaso_24h v
  ON i.patientunitstayid = v.patientunitstayid
LEFT JOIN bdmcc.eicu_ss_iah_labs_24h_final l
  ON i.patientunitstayid = l.patientunitstayid;

CREATE INDEX IF NOT EXISTS idx_eicu_ss_iah_septic_shock_24h_stay
    ON bdmcc.eicu_ss_iah_septic_shock_24h(patientunitstayid);

-- -----------------------------------------------------------------------------
-- 10. Outcome window sodium (24-72 h)
-- -----------------------------------------------------------------------------
DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_outcome_24_72h CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_outcome_24_72h AS
WITH sodium_followup AS (
    SELECT
        i.patientunitstayid,
        l.labResultOffset,
        l.labResult AS sodium_value
    FROM bdmcc.eicu_ss_iah_index_icu i
    JOIN lab l
      ON i.patientunitstayid = l.patientunitstayid
    WHERE LOWER(l.labName) = 'sodium'
      AND l.labResult IS NOT NULL
      AND l.labResultOffset > 1440
      AND l.labResultOffset <= 4320
      AND l.labResultOffset <= i.unitdischargeoffset
      AND l.labResult > 0
),
agg AS (
    SELECT
        patientunitstayid,
        COUNT(*) AS sodium_followup_n,
        1 AS sodium_measured_24_72h_flag,
        MAX(sodium_value) AS sodium_peak_24_72h,
        MIN(CASE WHEN sodium_value > 145 THEN labResultOffset END) AS first_iah_offset_24_72h,
        MAX(CASE WHEN sodium_value > 145 THEN 1 ELSE 0 END) AS iah_24_72h_flag
    FROM sodium_followup
    GROUP BY patientunitstayid
)
SELECT
    i.patientunitstayid,
    COALESCE(a.sodium_measured_24_72h_flag,0) AS sodium_measured_24_72h_flag,
    COALESCE(a.sodium_followup_n,0) AS sodium_followup_n,
    a.sodium_peak_24_72h,
    a.first_iah_offset_24_72h,
    COALESCE(a.iah_24_72h_flag,0) AS iah_24_72h_flag,
    i.full_followup_72h_flag
FROM bdmcc.eicu_ss_iah_index_icu i
LEFT JOIN agg a
  ON i.patientunitstayid = a.patientunitstayid;

CREATE INDEX IF NOT EXISTS idx_eicu_ss_iah_outcome_24_72h_stay
    ON bdmcc.eicu_ss_iah_outcome_24_72h(patientunitstayid);

-- -----------------------------------------------------------------------------
-- 11. Harmonized core feature table
-- -----------------------------------------------------------------------------
DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_ss_iah_feature_core_24h CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_ss_iah_feature_core_24h AS
SELECT
    i.patientunitstayid,
    i.age,
    i.sex_male,
    i.admissionweight AS admission_weight,
    sf.sofa_24h,
    sup.gcs_min_24h,
    vit.map_min_24h,
    vit.map_mean_24h,
    vit.heart_rate_max_24h,
    vit.resp_rate_mean_24h,
    vit.temp_max_24h,
    vit.spo2_min_24h,
    sup.urine_output_24h,
    sup.net_fluid_balance_24h,
    COALESCE(crrt.crrt_any_24h,0) AS crrt_any_24h,
    COALESCE(diur.diuretic_any_24h,0) AS diuretic_any_24h,
    COALESCE(sup.mechanical_ventilation_24h,0) AS mechanical_ventilation_24h,
    COALESCE(v.vasopressor_any_24h,0) AS vasopressor_any_24h,
    l.sodium_first_24h,
    l.sodium_last_24h,
    l.sodium_max_24h,
    l.sodium_n_24h,
    l.sodium_first_offset_24h_min / 60.0 AS sodium_first_time_24h_hour,
    l.sodium_last_offset_24h_min / 60.0 AS sodium_last_time_24h_hour,
    l.sodium_delta_24h,
    l.chloride_first_24h,
    l.potassium_first_24h,
    l.bicarbonate_first_24h,
    l.creatinine_first_24h,
    l.creatinine_max_24h,
    l.bun_first_24h,
    l.lactate_first_24h,
    l.lactate_max_24h,
    l.platelet_min_24h,
    l.bilirubin_max_24h,
    l.glucose_max_24h,
    l.wbc_max_24h,
    l.albumin_first_24h
FROM bdmcc.eicu_ss_iah_index_icu i
LEFT JOIN bdmcc.eicu_ss_iah_labs_24h_final l
  ON i.patientunitstayid = l.patientunitstayid
LEFT JOIN bdmcc.eicu_ss_iah_vitals_24h vit
  ON i.patientunitstayid = vit.patientunitstayid
LEFT JOIN bdmcc.eicu_ss_iah_support_24h sup
  ON i.patientunitstayid = sup.patientunitstayid
LEFT JOIN bdmcc.eicu_ss_iah_crrt_24h crrt
  ON i.patientunitstayid = crrt.patientunitstayid
LEFT JOIN bdmcc.eicu_ss_iah_diuretic_24h diur
  ON i.patientunitstayid = diur.patientunitstayid
LEFT JOIN bdmcc.eicu_ss_iah_vaso_24h v
  ON i.patientunitstayid = v.patientunitstayid
LEFT JOIN bdmcc.eicu_ss_iah_sofa_24h sf
  ON i.patientunitstayid = sf.patientunitstayid;

CREATE INDEX IF NOT EXISTS idx_eicu_ss_iah_feature_core_24h_stay
    ON bdmcc.eicu_ss_iah_feature_core_24h(patientunitstayid);

-- -----------------------------------------------------------------------------
-- 12. Final harmonized modeling dataset
-- Main-analysis inclusion:
--   * septic_shock_24h_flag = 1
--   * at least one first-day laboratory sodium value available
--   * no hypernatremia in the first 24 h
--   * sodium measured in 24-72 h
-- -----------------------------------------------------------------------------
DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_final_model_dataset CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_final_model_dataset AS
SELECT
    'eicu'::text AS source_db,
    c.uniquepid::text AS person_id,
    c.patienthealthsystemstayid::bigint AS encounter_id,
    c.patientunitstayid::bigint AS icu_stay_id,
    c.hospitalid::bigint AS hospital_id,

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

    c.suspected_infection_flag,
    c.sofa_ge_2_flag,
    c.vasopressor_shock_flag,
    c.lactate_gt2_flag,
    c.septic_shock_24h_flag,
    c.baseline_hypernatremia_24h_flag,

    o.sodium_measured_24_72h_flag,
    o.full_followup_72h_flag,
    o.iah_24_72h_flag,
    o.first_iah_offset_24_72h / 60.0 AS first_iah_time_24_72h_hour,
    CASE
        WHEN o.first_iah_offset_24_72h IS NOT NULL
         AND f.sodium_last_time_24h_hour IS NOT NULL
        THEN o.first_iah_offset_24_72h / 60.0 - f.sodium_last_time_24h_hour
        ELSE NULL
    END AS prediction_to_iah_hours,

    NULL::int AS approx_start,
    NULL::int AS approx_end,
    NULL::text AS time_split
FROM bdmcc.eicu_ss_iah_septic_shock_24h c
LEFT JOIN bdmcc.eicu_ss_iah_feature_core_24h f
  ON c.patientunitstayid = f.patientunitstayid
LEFT JOIN bdmcc.eicu_ss_iah_outcome_24_72h o
  ON c.patientunitstayid = o.patientunitstayid
WHERE c.septic_shock_24h_flag = 1
  AND c.baseline_sodium IS NOT NULL
  AND f.sodium_last_24h IS NOT NULL
  AND COALESCE(c.baseline_hypernatremia_24h_flag, 0) = 0
  AND COALESCE(o.sodium_measured_24_72h_flag,0) = 1;

CREATE INDEX IF NOT EXISTS idx_eicu_final_model_dataset_icu
    ON bdmcc.eicu_final_model_dataset(icu_stay_id);
CREATE INDEX IF NOT EXISTS idx_eicu_final_model_dataset_hosp
    ON bdmcc.eicu_final_model_dataset(hospital_id);

-- -----------------------------------------------------------------------------
-- 13. QC counts
-- -----------------------------------------------------------------------------
DROP MATERIALIZED VIEW IF EXISTS bdmcc.eicu_final_model_qc_counts CASCADE;
CREATE MATERIALIZED VIEW bdmcc.eicu_final_model_qc_counts AS
SELECT '01_index_icu' AS step, COUNT(*)::bigint AS n FROM bdmcc.eicu_ss_iah_index_icu
UNION ALL
SELECT '02_soi_24h', COUNT(*)::bigint
FROM bdmcc.eicu_ss_iah_soi_24h WHERE suspected_infection_flag = 1
UNION ALL
SELECT '03_sofa_ge_2', COUNT(*)::bigint
FROM bdmcc.eicu_ss_iah_sofa_24h WHERE sofa_ge_2_flag = 1
UNION ALL
SELECT '04_vasopressor_24h', COUNT(*)::bigint
FROM bdmcc.eicu_ss_iah_vaso_24h
UNION ALL
SELECT '05_lactate_gt2_24h', COUNT(*)::bigint
FROM bdmcc.eicu_ss_iah_septic_shock_24h WHERE lactate_gt2_flag = 1
UNION ALL
SELECT '06_septic_shock_24h', COUNT(*)::bigint
FROM bdmcc.eicu_ss_iah_septic_shock_24h WHERE septic_shock_24h_flag = 1
UNION ALL
SELECT '07_baseline_nonhypernatremia', COUNT(*)::bigint
FROM bdmcc.eicu_ss_iah_septic_shock_24h
WHERE septic_shock_24h_flag = 1 AND baseline_sodium IS NOT NULL AND COALESCE(baseline_hypernatremia_24h_flag, 0) = 0
UNION ALL
SELECT '08_sodium_measured_24_72h', COUNT(*)::bigint
FROM bdmcc.eicu_ss_iah_outcome_24_72h
WHERE sodium_measured_24_72h_flag = 1
UNION ALL
SELECT '09_final_model_dataset', COUNT(*)::bigint
FROM bdmcc.eicu_final_model_dataset
UNION ALL
SELECT '10_iah_events_24_72h', COUNT(*)::bigint
FROM bdmcc.eicu_final_model_dataset
WHERE iah_24_72h_flag = 1;

-- Handy checks
-- SELECT * FROM bdmcc.eicu_final_model_qc_counts ORDER BY step;
-- SELECT AVG(iah_24_72h_flag::numeric) AS event_rate FROM bdmcc.eicu_final_model_dataset;
-- SELECT hospital_id, COUNT(*) AS n, AVG(iah_24_72h_flag::numeric) AS event_rate
-- FROM bdmcc.eicu_final_model_dataset GROUP BY hospital_id ORDER BY n DESC;
