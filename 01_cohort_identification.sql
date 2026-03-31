-- SPH5104 Group 2 | Step 1: Identify cancer ICU cohort
-- Count total ICU stays and cancer patients

WITH cancer_admissions AS (
  SELECT DISTINCT hadm_id
  FROM `physionet-data.mimiciv_3_1_hosp.diagnoses_icd`
  WHERE 
    (icd_version = 10 AND REGEXP_CONTAINS(icd_code, r'^C[0-9]'))
    OR
    (icd_version = 9 AND SAFE_CAST(icd_code AS INT64) BETWEEN 140 AND 208)
)
SELECT 
  COUNT(DISTINCT i.stay_id)    AS total_icu_stays,
  COUNT(DISTINCT i.hadm_id)    AS total_icu_admissions,
  COUNT(DISTINCT c.hadm_id)    AS cancer_icu_admissions,
  COUNT(DISTINCT i.subject_id) AS unique_cancer_patients
FROM `physionet-data.mimiciv_3_1_icu.icustays` i
LEFT JOIN cancer_admissions c ON i.hadm_id = c.hadm_id;
