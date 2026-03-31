-- SPH5104 Group 2 | Step 5: Calculate SOFA score from vitals and labs
-- Save result as: cohort_sofa

SELECT
  c.stay_id,
  CASE WHEN v.spo2_mean < 90 THEN 3 WHEN v.spo2_mean < 95 THEN 2
       WHEN v.spo2_mean < 98 THEN 1 ELSE 0 END AS sofa_respiratory,
  CASE WHEN l.platelets_mean < 50 THEN 3 WHEN l.platelets_mean < 100 THEN 2
       WHEN l.platelets_mean < 150 THEN 1 ELSE 0 END AS sofa_coagulation,
  CASE WHEN l.creatinine_mean >= 5.0 THEN 4 WHEN l.creatinine_mean >= 3.5 THEN 3
       WHEN l.creatinine_mean >= 2.0 THEN 2 WHEN l.creatinine_mean >= 1.2 THEN 1
       ELSE 0 END AS sofa_renal,
  CASE WHEN v.map_mean < 70 THEN 1 ELSE 0 END AS sofa_cardiovascular,
  0 AS sofa_liver,
  CASE WHEN v.spo2_mean < 90 THEN 3 WHEN v.spo2_mean < 95 THEN 2
       WHEN v.spo2_mean < 98 THEN 1 ELSE 0 END +
  CASE WHEN l.platelets_mean < 50 THEN 3 WHEN l.platelets_mean < 100 THEN 2
       WHEN l.platelets_mean < 150 THEN 1 ELSE 0 END +
  CASE WHEN l.creatinine_mean >= 5.0 THEN 4 WHEN l.creatinine_mean >= 3.5 THEN 3
       WHEN l.creatinine_mean >= 2.0 THEN 2 WHEN l.creatinine_mean >= 1.2 THEN 1
       ELSE 0 END +
  CASE WHEN v.map_mean < 70 THEN 1 ELSE 0 END AS sofa_total
FROM `[YOUR_PROJECT].mimic_analysis.cancer_icu_cohort` c
LEFT JOIN `[YOUR_PROJECT].mimic_analysis.cohort_vitals` v ON c.stay_id = v.stay_id
LEFT JOIN `[YOUR_PROJECT].mimic_analysis.cohort_labs` l ON c.stay_id = l.stay_id;
