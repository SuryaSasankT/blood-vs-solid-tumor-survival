# Kaplan-Meier 5-year survival by cancer and stage, and a Cox model for solid tumors.
# Each result is written next to the Python result so the two implementations can be compared.

suppressPackageStartupMessages({
  library(survival)
  library(survminer)
  library(ggplot2)
})

run_km_cox <- function(cases, root = ".") {
  tables <- file.path(root, "outputs/tables")
  charts <- file.path(root, "outputs/charts")

  # 1. Kaplan-Meier at 5 years, overall and cancer-specific, for every SEER benchmark group
  bench <- read_csv(file.path(root, "data/reference/seer_benchmarks.csv"), show_col_types = FALSE)
  py_cal <- read_csv(file.path(tables, "calibration_vs_seer.csv"), show_col_types = FALSE)
  km <- do.call(rbind, lapply(seq_len(nrow(bench)), function(i) {
    b <- bench[i, ]
    sub <- if (b$stage == "All") cases[cases$cancer == b$cancer, ] else cases[cases$cancer == b$cancer & cases$stage == b$stage, ]
    data.frame(cancer = b$cancer, stage = b$stage, cases = nrow(sub),
               seer_relative_5yr = b$seer_5yr_relative_survival_pct / 100,
               r_cancer_specific_5yr = at_5y(survfit(Surv(survival_years, death_cancer) ~ 1, data = sub)),
               r_overall_5yr = at_5y(survfit(Surv(survival_years, death_any_cause) ~ 1, data = sub)))
  }))
  km$python_cancer_specific_5yr <- py_cal$synthetic_net_5yr
  km$python_overall_5yr <- py_cal$synthetic_overall_5yr
  km$max_abs_difference_r_vs_python <- pmax(abs(km$r_cancer_specific_5yr - km$python_cancer_specific_5yr),
                                            abs(km$r_overall_5yr - km$python_overall_5yr))
  write_csv(km, file.path(tables, "r_km_5yr_vs_python.csv"))

  # 2. Cox model: all-cause mortality, solid tumors with known stage (reference: localized, breast)
  cx <- cases[cases$cancer_group == "Solid tumor" & cases$stage != "Unknown", ]
  cx$age_per_10y <- cx$age_at_dx / 10
  cx$male <- as.integer(cx$sex == "Male")
  cx$stage <- relevel(factor(cx$stage), ref = "Localized")
  cx$cancer <- relevel(factor(cx$cancer), ref = "Breast (female)")
  fit <- coxph(Surv(survival_years, death_any_cause) ~ age_per_10y + male + stage + cancer, data = cx, ties = "efron")
  s <- summary(fit)
  cox <- data.frame(covariate = rownames(s$conf.int), r_hazard_ratio = s$conf.int[, "exp(coef)"],
                    r_ci_low = s$conf.int[, "lower .95"], r_ci_high = s$conf.int[, "upper .95"],
                    r_p = s$coefficients[, "Pr(>|z|)"], row.names = NULL)
  # Match R's term names (stageDistant, cancerColorectal) to the Python names (stage_Distant, cancer_Colorectal)
  cox$covariate <- sub("^stage", "stage_", sub("^cancer", "cancer_", cox$covariate))
  py_cox <- read_csv(file.path(tables, "cox_all_cause_solid.csv"), show_col_types = FALSE)
  cox$python_hazard_ratio <- py_cox$hazard_ratio[match(cox$covariate, py_cox$covariate)]
  # Proportional hazards check (Schoenfeld residuals)
  ph <- cox.zph(fit)$table
  cox$ph_test_p <- ph[match(sub("^(stage|cancer)_.*", "\\1", cox$covariate), rownames(ph)), "p"]
  write_csv(cox, file.path(tables, "r_cox_all_cause_solid.csv"))

  # 3. Chart: overall survival by stage for each solid tumor (survminer)
  solid <- cases[cases$cancer_group == "Solid tumor", ]
  solid$stage <- factor(solid$stage, levels = c("Localized", "Regional", "Distant", "Unknown"))
  p <- ggsurvplot_facet(survfit(Surv(survival_years, death_any_cause) ~ stage, data = solid), data = solid,
                        facet.by = "cancer", conf.int = FALSE, xlim = c(0, 8), break.time.by = 2,
                        # survminer orders the strata alphabetically: Distant, Localized, Regional, Unknown
                        palette = c("#B4436C", "#2F9E77", "#2E6DB4", "#8C8C8C"), censor = FALSE, short.panel.labs = TRUE,
                        legend.title = "Stage", xlab = "Years since diagnosis", ylab = "Overall survival",
                        ggtheme = theme_minimal(base_size = 11))
  ggsave(file.path(charts, "r_solid_overall_survival_by_stage.png"), p, width = 10, height = 7, dpi = 150)

  list(km = km, cox = cox, cox_fit = fit)
}
