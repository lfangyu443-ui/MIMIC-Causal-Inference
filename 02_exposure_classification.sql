-- SPH5104 Group 2 | Step 2: Build cohort + classify exposure
-- IMV vs NonInvasive within 24hrs of ICU admission
-- Save result as: cancer_icu_cohort

WITH cancer_admissions AS (
  SELECT DISTINCT hadm_id
  FROM `physionet-data.mimiciv_3_1_hosp.diagnoses_icd`
  WHERE 
    (icd_version = 10 AND REGEXP_CONTAINS(icd_code, r'^C[0-9]'))
    OR
    (icd_version = 9 AND SAFE_CAST(icd_code AS INT64) BETWEEN 140 AND 208)
),

first_icu AS (
  SELECT 
    i.subject_id, i.hadm_id, i.stay_id,
    i.intime AS icu_intime, i.outtime AS icu_outtime,
    TIMESTAMP_DIFF(i.outtime, i.intime, HOUR) AS icu_los_hours,
    EXTRACT(YEAR FROM i.intime) - p.anchor_year + p.anchor_age AS age_at_icu,
    p.gender, p.dod
  FROM `physionet-data.mimiciv_3_1_icu.icustays` i
  INNER JOIN cancer_admissions c ON i.hadm_id = c.hadm_id
  INNER JOIN `physionet-data.mimiciv_3_1_hosp.patients` p ON i.subject_id = p.subject_id
  WHERE 
    (EXTRACT(YEAR FROM i.intime) - p.anchor_year + p.anchor_age) >= 18
    AND TIMESTAMP_DIFF(i.outtime, i.intime, HOUR) >= 24
  QUALIFY ROW_NUMBER() OVER (PARTITION BY i.subject_id ORDER BY i.intime ASC) = 1
),

-- IMV: endotracheal intubation or tracheostomy
imv AS (
  SELECT DISTINCT p.stay_id, p.starttime AS event_time, 'IMV' AS vent_type
  FROM `physionet-data.mimiciv_3_1_icu.procedureevents` p
  INNER JOIN first_icu f ON p.stay_id = f.stay_id
  WHERE p.itemid IN (225792, 224385, 225448, 226237)
    AND TIMESTAMP_DIFF(p.starttime, f.icu_intime, HOUR) BETWEEN 0 AND 24
),

-- NIV/BiPAP from procedureevents
niv AS (
  SELECT DISTINCT p.stay_id, p.starttime AS event_time, 'NonInvasive' AS vent_type
  FROM `physionet-data.mimiciv_3_1_icu.procedureevents` p
  INNER JOIN first_icu f ON p.stay_id = f.stay_id
  WHERE p.itemid = 225794
    AND TIMESTAMP_DIFF(p.starttime, f.icu_intime, HOUR) BETWEEN 0 AND 24
),

-- HFNC: O2 flow >= 15 L/min from chartevents
hfnc AS (
  SELECT DISTINCT c.stay_id, c.charttime AS event_time, 'NonInvasive' AS vent_type
  FROM `physionet-data.mimiciv_3_1_icu.chartevents` c
  INNER JOIN first_icu f ON c.stay_id = f.stay_id
  WHERE c.itemid = 223834
    AND SAFE_CAST(c.value AS FLOAT64) >= 15
    AND TIMESTAMP_DIFF(c.charttime, f.icu_intime, HOUR) BETWEEN 0 AND 24
),

all_vent AS (
  SELECT stay_id, event_time, vent_type FROM imv
  UNION ALL
  SELECT stay_id, event_time, vent_type FROM niv
  UNION ALL
  SELECT stay_id, event_time, vent_type FROM hfnc
),

first_vent AS (
  SELECT stay_id, vent_type
  FROM all_vent
  QUALIFY ROW_NUMBER() OVER (PARTITION BY stay_id ORDER BY event_time ASC) = 1
)

SELECT 
  f.subject_id, f.hadm_id, f.stay_id,
  f.age_at_icu, f.gender, f.icu_los_hours,
  v.vent_type AS exposure,
  CASE WHEN f.dod IS NOT NULL 
    AND TIMESTAMP_DIFF(f.dod, f.icu_intime, DAY) <= 28 THEN 1 ELSE 0 END AS mortality_28day,
  CASE WHEN f.dod IS NOT NULL THEN 1 ELSE 0 END AS hospital_mortality
FROM first_icu f
INNER JOIN first_vent v ON f.stay_id = v.stay_id
ORDER BY f.subject_id;
