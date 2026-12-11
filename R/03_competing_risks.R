# Competing risks: cancer death and death from other causes.
# The Python analysis estimates cancer-specific survival with Kaplan-Meier, treating other-cause deaths as
# censored. That answers "what if no one could die of anything else" and overstates the real chance of
# dying of cancer when other-cause deaths are common. The cumulative incidence function (Aalen-Johansen,
# cmprsk::cuminc) gives the actual probability of each kind of death. Fine-Gray regression (cmprsk::crr)
# models covariate effects on that cumulative incidence.

suppressPackageStartupMessages({
  library(cmprsk)
  library(survival)
  library(ggplot2)
})

cif_at <- function(ftime, fstatus, t = 5) {
  ci <- cuminc(ftime, fstatus, cencode = 0)
  tp <- timepoints(ci, t)$est
  c(cancer = unname(tp[grep(" 1$", rownames(tp)), 1]), other = unname(tp[grep(" 2$", rownames(tp)), 1]))
}

run_competing_risks <- function(cases, psm, root = ".") {
  tables <- file.path(root, "outputs/tables")
  charts <- file.path(root, "outputs/charts")

  # 1. 5-year risk of cancer death: 1 - Kaplan-Meier (other deaths censored) vs cumulative incidence
  groups <- unique(cases[, c("cancer", "stage")])
  groups <- groups[order(groups$cancer, groups$stage), ]
  rows <- lapply(seq_len(nrow(groups)), function(i) {
    sub <- cases[cases$cancer == groups$cancer[i] & cases$stage == groups$stage[i], ]
    km_cancer <- 1 - at_5y(survfit(Surv(survival_years, death_cancer) ~ 1, data = sub))
    cif <- cif_at(sub$survival_years, sub$status_cr)
    data.frame(cancer = groups$cancer[i], stage = groups$stage[i], cases = nrow(sub), mean_age = round(mean(sub$age_at_dx), 1),
               one_minus_km_cancer_death_5yr = km_cancer, cif_cancer_death_5yr = cif[["cancer"]],
               cif_other_cause_death_5yr = cif[["other"]],
               km_overstatement_pts = 100 * (km_cancer - cif[["cancer"]]))
  })
  cr <- do.call(rbind, rows)
  write_csv(cr, file.path(tables, "r_competing_risks_5yr.csv"))

  # 2. Chemotherapy in regional breast cancer: cause-specific Cox vs Fine-Gray subdistribution hazard
  fg_row <- function(d, label, adjust) {
    X <- if (adjust) as.matrix(d[, c("treated", "age_at_dx", "year_of_dx")]) else as.matrix(d[, "treated", drop = FALSE])
    fg <- summary(crr(d$survival_years, d$status_cr, cov1 = X, failcode = 1, cencode = 0))$conf.int["treated", ]
    cs <- summary(coxph(Surv(survival_years, death_cancer) ~ ., data = data.frame(d[, c("survival_years", "death_cancer")], X)))$conf.int["treated", ]
    data.frame(sample = label,
               cause_specific_hr = cs["exp(coef)"], cs_ci_low = cs["lower .95"], cs_ci_high = cs["upper .95"],
               fine_gray_subdistribution_hr = fg["exp(coef)"], fg_ci_low = fg["2.5%"], fg_ci_high = fg["97.5%"],
               row.names = NULL)
  }
  fg <- rbind(fg_row(psm$rb, "All regional breast, unadjusted", FALSE),
              fg_row(psm$rb, "All regional breast, adjusted for age and year", TRUE),
              fg_row(as.data.frame(psm$matched), "Propensity matched", FALSE))
  write_csv(fg, file.path(tables, "r_chemo_fine_gray.csv"))

  # 3. Chart: stacked cumulative incidence (cancer death, other-cause death) for regional-stage solid tumors
  solid <- c("Breast (female)", "Lung and bronchus", "Prostate", "Colorectal")
  curves <- do.call(rbind, lapply(solid, function(cn) {
    sub <- cases[cases$cancer == cn & cases$stage == "Regional", ]
    grid <- seq(0, 7.5, by = 0.05)   # within follow-up for every group
    tp <- timepoints(cuminc(sub$survival_years, sub$status_cr, cencode = 0), grid)$est
    # Cumulative incidence never falls, so carry the last value forward past the last event time
    fill <- function(x) cummax(ifelse(is.na(x), 0, x))
    data.frame(cancer = cn, years = grid, cancer_death = fill(tp[grep(" 1$", rownames(tp)), ]),
               other_death = fill(tp[grep(" 2$", rownames(tp)), ]))
  }))
  # Cancer deaths from 0 up; other-cause deaths stacked on top
  p <- ggplot(curves, aes(years)) +
    geom_ribbon(aes(ymin = 0, ymax = cancer_death, fill = "Cancer death")) +
    geom_ribbon(aes(ymin = cancer_death, ymax = cancer_death + other_death, fill = "Other-cause death")) +
    facet_wrap(~cancer) +
    scale_fill_manual(values = c("Cancer death" = "#B4436C", "Other-cause death" = "#A6A6A6")) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    labs(x = "Years since diagnosis", y = "Cumulative incidence", fill = NULL,
         title = "Regional stage: who dies of cancer and who dies of something else") +
    theme_minimal(base_size = 11) + theme(legend.position = "bottom")
  ggsave(file.path(charts, "r_cumulative_incidence_regional.png"), p, width = 9, height = 6.5, dpi = 150)

  list(cr = cr, fine_gray = fg)
}
