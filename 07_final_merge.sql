-- SPH5104 Group 2 | Step 7: Merge all tables into final analysis table
-- Save result as: final_analysis_table_v2

SELECT
  c.*,
  v.hr_mean, v.spo2_mean, v.rr_mean, v.map_mean,
  l.lactate_mean, l.creatinine_mean, l.wbc_mean,
  l.hb_mean, l.platelets_mean, l.sodium_mean,
  l.pao2_mean, l.ph_mean,
  s.sofa_total,
  ct.cancer_type,
  ct.metastatic
FROM `[YOUR_PROJECT].mimic_analysis.cancer_icu_cohort` c
LEFT JOIN `[YOUR_PROJECT].mimic_analysis.cohort_vitals` v ON c.stay_id = v.stay_id
LEFT JOIN `[YOUR_PROJECT].mimic_analysis.cohort_labs` l ON c.stay_id = l.stay_id
LEFT JOIN `[YOUR_PROJECT].mimic_analysis.cohort_sofa` s ON c.stay_id = s.stay_id
LEFT JOIN `[YOUR_PROJECT].mimic_analysis.cohort_cancer_type` ct ON c.stay_id = ct.stay_id
ORDER BY c.subject_id;
