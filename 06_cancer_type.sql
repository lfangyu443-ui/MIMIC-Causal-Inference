-- SPH5104 Group 2 | Step 6: Classify cancer type and metastatic status
-- Save result as: cohort_cancer_type

SELECT 
  c.subject_id, c.stay_id,
  CASE
    WHEN EXISTS (
      SELECT 1 FROM `physionet-data.mimiciv_3_1_hosp.diagnoses_icd` d
      WHERE d.hadm_id = c.hadm_id
      AND ((d.icd_version = 10 AND REGEXP_CONTAINS(d.icd_code, r'^C[0-7]'))
        OR (d.icd_version = 9 AND SAFE_CAST(d.icd_code AS INT64) BETWEEN 140 AND 199)))
    THEN 'Solid'
    WHEN EXISTS (
      SELECT 1 FROM `physionet-data.mimiciv_3_1_hosp.diagnoses_icd` d
      WHERE d.hadm_id = c.hadm_id
      AND ((d.icd_version = 10 AND REGEXP_CONTAINS(d.icd_code, r'^C[89]|^C7[0-9]'))
        OR (d.icd_version = 9 AND SAFE_CAST(d.icd_code AS INT64) BETWEEN 200 AND 208)))
    THEN 'Haematological'
    ELSE 'Other'
  END AS cancer_type,
  CASE
    WHEN EXISTS (
      SELECT 1 FROM `physionet-data.mimiciv_3_1_hosp.diagnoses_icd` d
      WHERE d.hadm_id = c.hadm_id
      AND ((d.icd_version = 10 AND REGEXP_CONTAINS(d.icd_code, r'^C77|^C78|^C79|^C80'))
        OR (d.icd_version = 9 AND SAFE_CAST(d.icd_code AS INT64) BETWEEN 196 AND 199)))
    THEN 1 ELSE 0
  END AS metastatic
FROM `[YOUR_PROJECT].mimic_analysis.cancer_icu_cohort` c;
