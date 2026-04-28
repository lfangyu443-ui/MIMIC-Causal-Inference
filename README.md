# SPH5104 Group Project — Causal Inference Study
## IMV vs Non-Invasive Ventilation in Cancer ICU Patients
### A Causal Inference Study Using MIMIC-IV

**Group 2 | NUS SPH5104 Analytics for Better Health | AY2025/26**

---

## Research Question
Among adult malignant cancer patients admitted to the ICU requiring respiratory support, what is the causal effect of initial invasive mechanical ventilation (IMV) vs initial non-invasive oxygen delivery (HFNC/NIV/BiPAP) on 28-day all-cause mortality?

## Dataset
- **MIMIC-IV v3.1** — Medical Information Mart for Intensive Care
- Accessed via Google BigQuery (`physionet-data` public dataset)
- 94,458 total ICU stays | 1,669 eligible cancer patients

## Repository Structure
```
├── sql/
│   ├── 01_cohort_identification.sql
│   ├── 02_exposure_classification.sql
│   ├── 03_covariates_vitals.sql
│   ├── 04_covariates_labs.sql
│   ├── 05_sofa_score.sql
│   ├── 06_cancer_type.sql
│   └── 07_final_merge.sql
├── python/
│   └── causal_inference_analysis.py
├── results/
│   └── (figures and balance tables)
└── README.md
```

## Methods
- **Primary:** Inverse Probability of Treatment Weighting (IPTW)
- **Sensitivity 1:** Propensity Score Matching (PSM) — 1:1 nearest neighbour, caliper 0.2 SD log-odds PS
- **Sensitivity 2:** Augmented IPTW (AIPW) — doubly robust estimation

## Results Summary

| Method | Mort IMV | Mort NonInvasive | Risk Difference | 95% CI | RR |
|--------|----------|-----------------|-----------------|--------|----|
| Unadjusted | 29.8% | 36.9% | -7.1% | — | 0.81 |
| IPTW | 33.0% | 31.0% | +2.0% | -3.8%, +7.6% | 1.06 |
| PSM | 32.7% | 30.7% | +2.0% | -5.2%, +9.3% | 1.06 |
| AIPW | 31.9% | 26.2% | +5.8% | +1.3%, +11.3% | 1.22 |

## Key Finding
After adjusting for confounding by indication, IPTW and PSM showed no statistically significant difference in 28-day mortality between IMV and non-invasive ventilation (RD = +2.0%, 95% CI crosses zero). The AIPW doubly robust estimator suggested a possible small increase in mortality with IMV (RD = +5.8%, 95% CI: 1.3%–11.3%).

## Requirements
```
Python 3.8+
pandas
numpy
scikit-learn
matplotlib
```
## Tools Used
![BigQuery](https://img.shields.io/badge/BigQuery-4285F4?style=flat&logo=google-cloud&logoColor=white)
![Python](https://img.shields.io/badge/Python-3776AB?style=flat&logo=python&logoColor=white)
![pandas](https://img.shields.io/badge/pandas-150458?style=flat&logo=pandas&logoColor=white)

## How to Run
1. Run SQL scripts in order (01 → 07) in Google BigQuery
2. Download final_analysis_table_v2 as CSV
3. Run `python/causal_inference_analysis.py`

## Cohort Flowchart
- Total ICU stays: 94,458
- Cancer ICU admissions: 6,940
- First ICU stay + age ≥18: 5,793
- After excluding LOS <24hrs: 4,703
- After exposure classification: 1,669
- After overlap trimming (IPTW): 1,504
- Matched pairs (PSM): 303 pairs
