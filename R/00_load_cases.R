# Load the registry case file and classify each case from its ICD-O-3 codes alone.
# Same rules as sql/01_classify.sql, written in R so the R analysis has no Python or SQL dependency.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

load_cases <- function(root = ".") {
  raw <- read_csv(file.path(root, "data/synthetic/registry_cases.csv"),
                  col_types = cols(.default = col_character()), na = c(""))
  cases <- raw %>%
    mutate(
      age_at_dx = as.integer(age_at_dx),
      year_of_dx = as.integer(year_of_dx),
      survival_months = as.integer(survival_months),
      histology = as.integer(histology_icdo3),
      behavior = as.integer(behavior_icdo3),
      # Hematopoietic and lymphoid neoplasms use ICD-O-3 histology codes 9590-9992.
      cancer_group = if_else(histology >= 9590 & histology <= 9992, "Blood cancer", "Solid tumor"),
      lineage = case_when(
        (histology >= 9590 & histology <= 9739) | (histology >= 9811 & histology <= 9837) ~ "Lymphoid",
        histology >= 9740 & histology <= 9992 ~ "Myeloid",
        TRUE ~ "Solid"),
      cancer = case_when(
        histology == 9823 ~ "CLL",
        histology == 9732 ~ "Multiple myeloma",
        histology == 9680 ~ "DLBCL",
        histology == 9875 ~ "CML",
        startsWith(primary_site_icdo3, "C50") & sex == "Female" ~ "Breast (female)",
        startsWith(primary_site_icdo3, "C34") ~ "Lung and bronchus",
        primary_site_icdo3 == "C61.9" ~ "Prostate",
        grepl("^C(18|19|20)", primary_site_icdo3) ~ "Colorectal"),
      stage = coalesce(seer_summary_stage, ann_arbor_stage),
      survival_years = survival_months / 12,
      death_any_cause = as.integer(vital_status == "Dead"),
      death_cancer = as.integer(cause_of_death == "Cancer"),
      # Competing-risks status: 0 = alive or censored, 1 = died of cancer, 2 = died of another cause
      status_cr = case_when(cause_of_death == "Cancer" ~ 1L, cause_of_death == "Other cause" ~ 2L, TRUE ~ 0L)
    )

  # Same data quality checks as the SQL version; stop if any fail.
  dq <- c(
    "malignant behavior code (3)" = sum(cases$behavior != 3),
    "case mapped to a cancer type" = sum(is.na(cases$cancer)),
    "survival months not negative" = sum(cases$survival_months < 0),
    "diagnosis year 2015-2019" = sum(cases$year_of_dx < 2015 | cases$year_of_dx > 2019),
    "duplicate patient IDs" = nrow(cases) - n_distinct(cases$patient_id)
  )
  if (any(dq > 0)) stop("Data quality checks failed: ", paste(names(dq)[dq > 0], collapse = ", "))
  cases
}

# 5-year estimate from a survfit object (value of the step function at 5 years).
at_5y <- function(fit) summary(fit, times = 5, extend = TRUE)$surv
