-- name: case_mix
-- Cases by cancer group, lineage, cancer type, and stage, with share of each cancer's cases.
SELECT cancer_group, lineage, cancer, stage,
       COUNT(*) AS cases,
       COUNT(*) / SUM(COUNT(*)) OVER (PARTITION BY cancer) AS share_of_cancer,
       ROUND(AVG(age_at_dx), 1) AS mean_age
FROM cases
GROUP BY cancer_group, lineage, cancer, stage
ORDER BY cancer_group, lineage, cancer, stage;

-- name: crude_outcomes
-- Deaths and median follow-up by cancer and stage.
SELECT cancer, stage, COUNT(*) AS cases,
       SUM(death_any_cause) AS deaths_any_cause,
       SUM(death_cancer) AS deaths_cancer,
       MEDIAN(survival_months) AS median_followup_months
FROM cases
GROUP BY cancer, stage
ORDER BY cancer, stage;
