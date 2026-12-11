# Propensity score matching with MatchIt: chemotherapy in regional breast cancer.
# Same design as the Python version: logistic propensity on age and diagnosis year, 1:1 nearest neighbor
# on the logit of the propensity score, caliper of 0.2 standard deviations, no replacement.
# Hazard ratios after matching use robust standard errors clustered on the matched pair.

suppressPackageStartupMessages({
  library(MatchIt)
  library(survival)
  library(ggplot2)
})

CHEMO_TRUE_HR <- 0.75  # true cancer-specific effect built into the synthetic data

run_psm <- function(cases, root = ".") {
  tables <- file.path(root, "outputs/tables")
  charts <- file.path(root, "outputs/charts")

  rb <- cases[cases$cancer == "Breast (female)" & cases$stage == "Regional", ]
  rb$treated <- as.integer(rb$chemotherapy == "Yes")

  # More patients got chemotherapy than not, so some treated patients go unmatched (MatchIt warns about this).
  set.seed(1)
  m <- suppressWarnings(matchit(treated ~ age_at_dx + year_of_dx, data = rb, method = "nearest", distance = "glm",
               link = "linear.logit", caliper = 0.2, std.caliper = TRUE, m.order = "random", replace = FALSE))
  matched <- match.data(m)

  # Covariate balance: standardized mean difference before and after matching
  sm <- summary(m, standardize = TRUE)
  bal <- data.frame(covariate = c("age_at_dx", "year_of_dx"),
                    smd_before = sm$sum.all[c("age_at_dx", "year_of_dx"), "Std. Mean Diff."],
                    smd_after = sm$sum.matched[c("age_at_dx", "year_of_dx"), "Std. Mean Diff."])
  write_csv(bal, file.path(tables, "r_psm_balance.csv"))

  hr <- function(formula, data, cluster = FALSE) {
    fit <- if (cluster) coxph(formula, data = data, cluster = subclass) else coxph(formula, data = data)
    ci <- summary(fit)$conf.int["treated", ]
    c(hazard_ratio = unname(ci["exp(coef)"]), ci_low = unname(ci["lower .95"]), ci_high = unname(ci["upper .95"]))
  }
  rows <- list()
  for (ev in c("death_any_cause", "death_cancer")) {
    label <- if (ev == "death_any_cause") "All-cause death" else "Cancer death"
    f0 <- as.formula(paste0("Surv(survival_years, ", ev, ") ~ treated"))
    f1 <- as.formula(paste0("Surv(survival_years, ", ev, ") ~ treated + age_at_dx + year_of_dx"))
    rows[[length(rows) + 1]] <- c(method = "Unadjusted (all patients)", outcome = label, n = nrow(rb), hr(f0, rb))
    rows[[length(rows) + 1]] <- c(method = "Adjusted for age and year", outcome = label, n = nrow(rb), hr(f1, rb))
    rows[[length(rows) + 1]] <- c(method = "Propensity matched (MatchIt, robust SE)", outcome = label,
                                  n = nrow(matched), hr(f0, matched, cluster = TRUE))
  }
  est <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  est[, c("n", "hazard_ratio", "ci_low", "ci_high")] <- lapply(est[, c("n", "hazard_ratio", "ci_low", "ci_high")], as.numeric)
  est <- est[order(est$outcome != "All-cause death"), ]
  py <- read_csv(file.path(tables, "chemo_effect_estimates.csv"), show_col_types = FALSE)
  est$python_hazard_ratio <- py$hazard_ratio[match(paste(sub(" \\(MatchIt.*", "", est$method), est$outcome),
                                                   paste(py$method, py$outcome))]
  write_csv(est, file.path(tables, "r_chemo_effect_estimates.csv"))

  # Stability: greedy matching depends on the order treated patients are matched in. Repeat with 50 orders.
  stab <- do.call(rbind, lapply(1:50, function(seed) {
    set.seed(seed)
    mm <- match.data(suppressWarnings(matchit(treated ~ age_at_dx + year_of_dx, data = rb, method = "nearest", distance = "glm",
                             link = "linear.logit", caliper = 0.2, std.caliper = TRUE, m.order = "random", replace = FALSE)))
    ci_all <- summary(coxph(Surv(survival_years, death_any_cause) ~ treated, data = mm, cluster = subclass))$conf.int["treated", ]
    ci_can <- summary(coxph(Surv(survival_years, death_cancer) ~ treated, data = mm, cluster = subclass))$conf.int["treated", ]
    data.frame(seed = seed, pairs = nrow(mm) / 2,
               hr_all_cause = unname(ci_all["exp(coef)"]), hr_cancer = unname(ci_can["exp(coef)"]),
               cancer_ci_covers_true = unname(ci_can["lower .95"] <= CHEMO_TRUE_HR & ci_can["upper .95"] >= CHEMO_TRUE_HR))
  }))
  stab_summary <- data.frame(outcome = c("All-cause death", "Cancer death"),
                             median_hr = c(median(stab$hr_all_cause), median(stab$hr_cancer)),
                             min_hr = c(min(stab$hr_all_cause), min(stab$hr_cancer)),
                             max_hr = c(max(stab$hr_all_cause), max(stab$hr_cancer)),
                             match_orders = nrow(stab),
                             ci_includes_true_0_75 = c(NA, sum(stab$cancer_ci_covers_true)))
  write_csv(stab_summary, file.path(tables, "r_psm_match_order_stability.csv"))

  # Love plot (balance chart)
  lp <- rbind(data.frame(covariate = bal$covariate, sample = "Before matching", smd = bal$smd_before),
              data.frame(covariate = bal$covariate, sample = "After matching", smd = bal$smd_after))
  p <- ggplot(lp, aes(abs(smd), covariate, color = sample)) +
    geom_vline(xintercept = 0.1, linetype = "dashed", color = "grey50") +
    geom_point(size = 3) +
    scale_color_manual(values = c("Before matching" = "#8C8C8C", "After matching" = "#2E6DB4")) +
    labs(x = "Absolute standardized mean difference (under 0.1 = balanced)", y = NULL, color = NULL,
         title = "Covariate balance before and after propensity matching") +
    theme_minimal(base_size = 11) + theme(legend.position = "bottom")
  ggsave(file.path(charts, "r_psm_love_plot.png"), p, width = 7, height = 3.2, dpi = 150)

  list(balance = bal, estimates = est, n_pairs = nrow(matched) / 2, matched = matched, rb = rb, stability = stab_summary)
}
