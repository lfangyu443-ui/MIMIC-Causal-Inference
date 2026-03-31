-- SPH5104 Group 2 | Step 4: Extract first 24hr lab values
-- Save result as: cohort_labs

SELECT
  l.subject_id, cohort.stay_id,
  AVG(CASE WHEN l.itemid = 50813 THEN l.valuenum END) AS lactate_mean,
  AVG(CASE WHEN l.itemid = 50912 THEN l.valuenum END) AS creatinine_mean,
  AVG(CASE WHEN l.itemid = 51301 THEN l.valuenum END) AS wbc_mean,
  AVG(CASE WHEN l.itemid = 51222 THEN l.valuenum END) AS hb_mean,
  AVG(CASE WHEN l.itemid = 51265 THEN l.valuenum END) AS platelets_mean,
  AVG(CASE WHEN l.itemid = 50983 THEN l.valuenum END) AS sodium_mean,
  AVG(CASE WHEN l.itemid = 50821 THEN l.valuenum END) AS pao2_mean,
  AVG(CASE WHEN l.itemid = 50820 THEN l.valuenum END) AS ph_mean
FROM `physionet-data.mimiciv_3_1_hosp.labevents` l
INNER JOIN `[YOUR_PROJECT].mimic_analysis.cancer_icu_cohort` cohort ON l.subject_id = cohort.subject_id
INNER JOIN `physionet-data.mimiciv_3_1_icu.icustays` i ON cohort.stay_id = i.stay_id
WHERE
  l.itemid IN (50813, 50912, 51301, 51222, 51265, 50983, 50821, 50820)
  AND TIMESTAMP_DIFF(l.charttime, i.intime, HOUR) BETWEEN 0 AND 24
  AND l.valuenum IS NOT NULL AND l.valuenum > 0
GROUP BY l.subject_id, cohort.stay_id;
