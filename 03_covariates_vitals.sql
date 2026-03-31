-- SPH5104 Group 2 | Step 3: Extract first 24hr vital signs
-- Save result as: cohort_vitals

SELECT
  c.stay_id,
  AVG(CASE WHEN ce.itemid = 220045 THEN SAFE_CAST(ce.value AS FLOAT64) END) AS hr_mean,
  AVG(CASE WHEN ce.itemid = 220277 THEN SAFE_CAST(ce.value AS FLOAT64) END) AS spo2_mean,
  AVG(CASE WHEN ce.itemid = 220210 THEN SAFE_CAST(ce.value AS FLOAT64) END) AS rr_mean,
  AVG(CASE WHEN ce.itemid = 220052 THEN SAFE_CAST(ce.value AS FLOAT64) END) AS map_mean,
  AVG(CASE WHEN ce.itemid = 223762 THEN SAFE_CAST(ce.value AS FLOAT64) END) AS temp_mean,
  AVG(CASE WHEN ce.itemid = 220739 THEN SAFE_CAST(ce.value AS FLOAT64) END) AS gcs_mean
FROM `physionet-data.mimiciv_3_1_icu.chartevents` ce
INNER JOIN `[YOUR_PROJECT].mimic_analysis.cancer_icu_cohort` c ON ce.stay_id = c.stay_id
INNER JOIN `physionet-data.mimiciv_3_1_icu.icustays` i ON ce.stay_id = i.stay_id
WHERE 
  ce.itemid IN (220045, 220277, 220210, 220052, 223762, 220739)
  AND TIMESTAMP_DIFF(ce.charttime, i.intime, HOUR) BETWEEN 0 AND 24
  AND ce.value IS NOT NULL
GROUP BY c.stay_id;
