-- Classify every case from its ICD-O-3 codes alone (no cancer label is stored in the case file).
CREATE OR REPLACE TABLE cases AS
WITH raw AS (
    SELECT * FROM read_csv_auto('data/synthetic/registry_cases.csv', all_varchar = true)
),
typed AS (
    SELECT patient_id,
           CAST(age_at_dx AS INTEGER) AS age_at_dx, sex, CAST(year_of_dx AS INTEGER) AS year_of_dx,
           CAST(dx_date AS DATE) AS dx_date, chemotherapy,
           CAST(survival_months AS INTEGER) AS survival_months, vital_status, cause_of_death,
           primary_site_icdo3, CAST(histology_icdo3 AS INTEGER) AS histology, CAST(behavior_icdo3 AS INTEGER) AS behavior,
           NULLIF(seer_summary_stage, '') AS seer_summary_stage, NULLIF(ann_arbor_stage, '') AS ann_arbor_stage,
           NULLIF(ajcc_t, '') AS ajcc_t, NULLIF(ajcc_n, '') AS ajcc_n, NULLIF(ajcc_m, '') AS ajcc_m,
           NULLIF(ajcc_stage_group, '') AS ajcc_stage_group
    FROM raw
)
SELECT *,
       -- Hematopoietic and lymphoid neoplasms use ICD-O-3 histology codes 9590-9992.
       CASE WHEN histology BETWEEN 9590 AND 9992 THEN 'Blood cancer' ELSE 'Solid tumor' END AS cancer_group,
       CASE WHEN histology BETWEEN 9590 AND 9739 OR histology BETWEEN 9811 AND 9837 THEN 'Lymphoid'
            WHEN histology BETWEEN 9740 AND 9992 THEN 'Myeloid'
            ELSE 'Solid' END AS lineage,
       CASE WHEN histology = 9823 THEN 'CLL'
            WHEN histology = 9732 THEN 'Multiple myeloma'
            WHEN histology = 9680 THEN 'DLBCL'
            WHEN histology = 9875 THEN 'CML'
            WHEN primary_site_icdo3 LIKE 'C50%' AND sex = 'Female' THEN 'Breast (female)'
            WHEN primary_site_icdo3 LIKE 'C34%' THEN 'Lung and bronchus'
            WHEN primary_site_icdo3 = 'C61.9' THEN 'Prostate'
            WHEN primary_site_icdo3 SIMILAR TO 'C(18|19|20).*' THEN 'Colorectal'
       END AS cancer,
       COALESCE(seer_summary_stage, ann_arbor_stage) AS stage,
       survival_months / 12.0 AS survival_years,
       CASE WHEN vital_status = 'Dead' THEN 1 ELSE 0 END AS death_any_cause,
       CASE WHEN cause_of_death = 'Cancer' THEN 1 ELSE 0 END AS death_cancer
FROM typed;

-- Data quality checks: each must return 0 failures.
CREATE OR REPLACE TABLE dq AS
SELECT 'malignant behavior code (3)' AS check_name, COUNT(*) FILTER (WHERE behavior <> 3) AS failures FROM cases
UNION ALL SELECT 'case mapped to a cancer type', COUNT(*) FILTER (WHERE cancer IS NULL) FROM cases
UNION ALL SELECT 'survival months not negative', COUNT(*) FILTER (WHERE survival_months < 0) FROM cases
UNION ALL SELECT 'diagnosis year 2015-2019', COUNT(*) FILTER (WHERE year_of_dx NOT BETWEEN 2015 AND 2019) FROM cases
UNION ALL SELECT 'distant stage has M1', COUNT(*) FILTER (WHERE seer_summary_stage = 'Distant' AND cancer_group = 'Solid tumor' AND ajcc_m <> 'M1') FROM cases
UNION ALL SELECT 'duplicate patient IDs', COUNT(*) - COUNT(DISTINCT patient_id) FROM cases;
