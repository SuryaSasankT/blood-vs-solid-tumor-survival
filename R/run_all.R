# Run the R survival analysis end to end.
#   Rscript R/run_all.R          (from the project root, after python src/generate_registry.py
#                                 and python src/run_analysis.py, whose tables the R results are compared with)
# Packages: survival, survminer, MatchIt, cmprsk, ggplot2, dplyr, readr
#   install.packages(c("survival", "survminer", "MatchIt", "cmprsk", "ggplot2", "dplyr", "readr"))

root <- "."
for (f in c("00_load_cases.R", "01_km_cox.R", "02_propensity_matching.R", "03_competing_risks.R")) source(file.path(root, "R", f))
dir.create(file.path(root, "outputs/tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "outputs/charts"), recursive = TRUE, showWarnings = FALSE)

cases <- load_cases(root)
cat(sprintf("%d cases loaded and classified\n", nrow(cases)))

kc <- run_km_cox(cases, root)
cat(sprintf("Kaplan-Meier 5-year estimates: largest difference from Python = %.2e\n", max(kc$km$max_abs_difference_r_vs_python)))
cat(sprintf("Cox model: largest hazard ratio difference from Python = %.2e\n",
            max(abs(kc$cox$r_hazard_ratio - kc$cox$python_hazard_ratio))))

psm <- run_psm(cases, root)
cat(sprintf("Propensity matching: %d pairs; age SMD %.3f -> %.3f\n", psm$n_pairs,
            psm$balance$smd_before[1], psm$balance$smd_after[1]))
print(psm$estimates[, c("method", "outcome", "hazard_ratio", "ci_low", "ci_high", "python_hazard_ratio")], row.names = FALSE)
cat("\nMatched hazard ratio across 50 match orders:\n"); print(psm$stability, row.names = FALSE)

cr <- run_competing_risks(cases, psm, root)
top <- head(cr$cr[order(-cr$cr$km_overstatement_pts), c("cancer", "stage", "one_minus_km_cancer_death_5yr", "cif_cancer_death_5yr", "km_overstatement_pts")], 5)
cat("\nWhere Kaplan-Meier overstates 5-year cancer death most:\n"); print(top, row.names = FALSE)
cat("\nChemotherapy, regional breast cancer (cancer death):\n"); print(cr$fine_gray, row.names = FALSE)
