# 1. Load libraries ------------------------------------------------------

library(data.table)
library(here)
library(sandwich)

# Q3. Robustness Modeling and Comparisons

# 2. Load final cleaned data ---------------------------------------------

dat <- fread(here("data", "clean", "final_cleaned_data.csv"))

output_dir <- "report/models/q3"

dir.create(
  output_dir, 
  recursive = TRUE, 
  showWarnings = FALSE
)

# 3. Verify sample and required variables --------------------------------

main_vars <- c(
  "auc_irinotecan", 
  "slfn11", 
  "cancer_type"
)

required_vars <- c(
  "ModelID", 
  "slfn11_group", 
  "slfn11_group_cut2", 
  "primary_disease", 
  main_vars
)

# Check required columns
stopifnot(all(required_vars %in% names(dat)))

# Check sample size, missing values, and duplicate IDs
stopifnot(
  nrow(dat) == 711,
  !anyNA(dat[, ..main_vars]),
  !anyDuplicated(dat$ModelID)
)

# Verify that explicitly non-cancerous cell lines were excluded
stopifnot(
  !any(
    dat$primary_disease == "Non-Cancerous"
  )
)

# 4. Set reference categories ----------------------------------

# cancer_type
dat$cancer_type <- as.factor(dat$cancer_type)
stopifnot("Lung" %in% levels(dat$cancer_type))
dat$cancer_type <- relevel(dat$cancer_type, ref = "Lung")

# slfn11_group
dat$slfn11_group <- as.factor(dat$slfn11_group)
stopifnot(setequal(levels(dat$slfn11_group), c("Absent", "Present")))
dat$slfn11_group <- relevel(dat$slfn11_group, ref = "Absent")

# slfn11_group_cut2
dat$slfn11_group_cut2 <- as.factor(dat$slfn11_group_cut2)
stopifnot(setequal(levels(dat$slfn11_group_cut2), c("High", "Low")))
dat$slfn11_group_cut2 <- relevel(dat$slfn11_group_cut2, ref = "Low")

# Print data information
cat("\n--- Robust analysis sample size ---\n")
print(nrow(dat))

cat("\n--- Cancer type counts ---\n")
print(table(dat$cancer_type))

cat("\n--- Number of cancer types ---\n")
print(nlevels(dat$cancer_type))

cat("\n--- Reference categories ---\n")
cat("cancer_type:    ", levels(dat$cancer_type)[1], "\n")
cat("slfn11_group:    ", levels(dat$slfn11_group)[1], "\n")
cat("slfn11_group_cut2:    ", levels(dat$slfn11_group_cut2)[1], "\n")



# 5. Group balance with cancer types ---------------------------------------
tab_group <- table(dat$cancer_type, dat$slfn11_group)
tab_cut2  <- table(dat$cancer_type, dat$slfn11_group_cut2)

cat("\n--- Cancer type x slfn11_group ---\n")
print(tab_group)

cat("\n--- Cancer type x slfn11_group_cut2 ---\n")
print(tab_cut2)

cat("\n--- Cancer types missing a slfn11_group level ---\n")
print(rownames(tab_group)[apply(tab_group == 0, 1, any)])

cat("\n--- Cancer types missing a slfn11_group_cut2 level ---\n")
print(rownames(tab_cut2)[apply(tab_cut2 == 0, 1, any)])

write.csv(
  as.data.frame.matrix(tab_group),
  file.path(output_dir, "q3_cancer_type_by_slfn11_group.csv")
)

write.csv(
  as.data.frame.matrix(tab_cut2),
  file.path(output_dir, "q3_cancer_type_by_slfn11_group_cut2.csv")
)

# 6. Fit main model for comparison --------------------------------------

main_model <- lm(
  auc_irinotecan ~ slfn11 + cancer_type, 
  data = dat
)
s_mm <- summary(main_model)

# 7. Fit the robust models -----------------------------------------------

# Cancer baseline (what change does slfn11 grouping have)
m0 <- lm(
  auc_irinotecan ~ cancer_type, 
  data = dat
)
s_m0 <- summary(m0)

# Model 1: slfn11_group + cancer type
m1 <- lm(
  auc_irinotecan ~ slfn11_group + cancer_type, 
  data = dat
)
s_m1 <- summary(m1)

# Model 2 (m1 sensitivity check): slfn11_group_cut2 + cancer_type
m2 <- lm(
  auc_irinotecan ~ slfn11_group_cut2 + cancer_type,
  data = dat
)
s_m2 <- summary(m2)

# Model 3: slfn11 * cancer_type
m3 <- lm(
  auc_irinotecan ~ slfn11 * cancer_type,
  data = dat
)
s_m3 <- summary(m3)

# Model 4: slfn11_group * cancer_type
m4 <- lm(
  auc_irinotecan ~ slfn11_group * cancer_type,
  data = dat
)
s_m4 <- summary(m4)


# Model 5: slfn11_group_cut2 * cancer_type
m5 <- lm(
  auc_irinotecan ~ slfn11_group_cut2 * cancer_type,
  data = dat
)
s_m5 <- summary(m5)

# Print model summaries

model_summaries <- list(
  "Cancer baseline: cancer_type" = s_m0,
  "Main model: slfn11 + cancer_type" = s_mm,
  "Model 1: slfn11_group + cancer_type" = s_m1,
  "Model 2: slfn11_group_cut2 + cancer_type" = s_m2,
  "Model 3: slfn11 * cancer_type" = s_m3,
  "Model 4: slfn11_group * cancer_type" = s_m4,
  "Model 5: slfn11_group_cut2 * cancer_type" = s_m5
)

for (nm in names(model_summaries)) {
  cat("\n---", nm, "---\n")
  print(model_summaries[[nm]])
}

# Save as text file
writeLines(
  capture.output(
    for (nm in names(model_summaries)) {
      cat("\n---", nm, "---\n")
      print(model_summaries[[nm]])
    }
  ),
  file.path(output_dir, "q3_model_summaries.txt")
)

# 8. Comparing slfn11 effect across additive models-----------------------

# Helper function
extract_term <- function(model, s, term, label, scale) { 
  
  ci <- confint(model, parm = term, level = 0.95)
  
  data.frame(
    model = label, 
    slfn11_term = term, 
    scale = scale, 
    n = nobs(model), 
    estimate = coef(s)[term, "Estimate"], 
    se = coef(s)[term, "Std. Error"], 
    ci_lower = ci[1], 
    ci_upper = ci[2], 
    p_value = coef(s)[term, "Pr(>|t|)"], 
    adjusted_r2 = s$adj.r.squared, 
    aic = AIC(model),
    row.names = NULL
  )
}

comparison <- rbind(
  extract_term(main_model, s_mm, "slfn11",
               "Main: continuous SLFN11 + cancer type",
               "AUC change per 1-unit log2(TPM+1) SLFN11"),
  extract_term(m1, s_m1, "slfn11_groupPresent",
               "M1: SLFN11 group + cancer type",
               "Present vs Absent"),
  extract_term(m2, s_m2, "slfn11_group_cut2High",
               "M2: SLFN11 cutoff group + cancer type",
               "High vs Low")
)

comparison$direction <- ifelse(
  comparison$estimate < 0,
  "Higher SLFN11 -> Lower AUC (more sensitive)", 
  "Higher SLFN11 -> Higher AUC (less sensitive)"
)

cat("\n--- SLFN11 Effect across Additive Models ---\n")
print(comparison)

write.csv(
  comparison, 
  file.path(output_dir, "q3_slfn11_additive_effect_comparison.csv"), 
  row.names = FALSE
)

# 9. ANOVA and explanatory value -----------------------------------------

# Helper function
add_value <- function(base, full, label) { 
  
  a <- anova(base, full)
  
  data.frame(
    comparison = label, 
    f_stat = a$F[2], 
    df_num = a$Df[2], 
    df_den = a$Res.Df[2], 
    p_value = a$'Pr(>F)'[2], 
    adj_r2_base = summary(base)$adj.r.squared, 
    adj_r2_full = summary(full)$adj.r.squared, 
    adj_r2_change = summary(full)$adj.r.squared - 
                    summary(base)$adj.r.squared, 
    aic_change = AIC(full) - AIC(base), 
    row.names = NULL
  )
}

added_value <- rbind( 
  add_value(m0, main_model, "Cancer type vs continuous SLFN11"), 
  add_value(m0, m1, "Cancer type vs SLFN11 group"), 
  add_value(m0, m2, "Cancer type vs SLFN11 group cutoff 2")
)

cat("\n--- Added value of SLFN11 ---\n")
print(added_value)

write.csv(
  added_value,
  file.path(output_dir, "q3_added_value_of_slfn11.csv"),
  row.names = FALSE
)

# 10. Effects of interaction terms ---------------------------------------

# Helper function
interaction_test <- function(additive, interaction, label) {
  
  a <- anova(additive, interaction)
  
  data.frame(
    comparison  = label,
    f_statistic = a$F[2],
    df_num      = a$Df[2],
    df_denom    = a$Res.Df[2],
    p_value     = a$`Pr(>F)`[2],
    adj_r2_additive    = summary(additive)$adj.r.squared,
    adj_r2_interaction = summary(interaction)$adj.r.squared,
    row.names   = NULL
  )
}

interaction_results <- rbind(
  interaction_test(main_model, m3,
                   "Continuous: main_model vs m3"),
  interaction_test(m1, m4,
                   "Group: m1 vs m4"),
  interaction_test(m2, m5,
                   "Cutoff 2: m2 vs m5")
)

cat("\n--- Interaction tests ---\n")
print(interaction_results)

write.csv(
  interaction_results,
  file.path(output_dir, "q3_interaction_tests.csv"),
  row.names = FALSE
)

# 11. Robust standard-error check ----------------------------------------

if (requireNamespace("sandwich", quietly = TRUE) &&
    requireNamespace("lmtest", quietly = TRUE)) {
  
  # Helper function
  robust_term <- function(model, term, label) {
    
    ct <- lmtest::coeftest(
      model,
      vcov. = sandwich::vcovHC(model, type = "HC3")
    )
    
    est <- ct[term, "Estimate"]
    se  <- ct[term, "Std. Error"]
    tcrit <- qt(0.975, df = model$df.residual)
    
    data.frame(
      model       = label,
      slfn11_term = term,
      estimate    = est,
      robust_se   = se,
      ci_lower    = est - tcrit * se,
      ci_upper    = est + tcrit * se,
      p_value     = ct[term, "Pr(>|t|)"],
      row.names   = NULL
    )
  }
  
  robust_results <- rbind(
    robust_term(main_model, "slfn11", "Main: continuous SLFN11"),
    robust_term(m1, "slfn11_groupPresent", "M1: Present vs Absent"),
    robust_term(m2, "slfn11_group_cut2High", "M2: High vs Low")
  )
  
  cat("\n--- HC3 robust standard errors for the SLFN11 term ---\n")
  print(robust_results)
  
  write.csv(
    robust_results,
    file.path(output_dir, "q3_robust_se_results.csv"),
    row.names = FALSE
  )
  
} else {
  message("Install the 'sandwich' and 'lmtest' packages for robust SEs.")
}

# 12. Plot SLFN11 trend within cancer types (Claude assisted) ------------
overall_fit <- lm(auc_irinotecan ~ slfn11, data = dat)

n_col <- 5
n_row <- ceiling(nlevels(dat$cancer_type) / n_col)

png(
  file.path(output_dir, "q3_auc_vs_slfn11_by_cancer_type.png"),
  width = 2400,
  height = 2000,
  res = 170
)

par(mfrow = c(n_row, n_col), mar = c(4, 4, 3, 1))

for (ct in levels(dat$cancer_type)) {
  
  sub <- dat[dat$cancer_type == ct, ]
  
  plot(
    sub$slfn11,
    sub$auc_irinotecan,
    xlim = range(dat$slfn11),
    ylim = range(dat$auc_irinotecan),
    xlab = "SLFN11 (log2(TPM+1))",
    ylab = "Irinotecan AUC",
    main = paste0(ct, " (n=", nrow(sub), ")"),
    pch = 16,
    cex.main = 0.9
  )
  
  # Only draw a within-type line if the type has enough variation to fit one
  if (nrow(sub) >= 3 && length(unique(sub$slfn11)) > 1) {
    abline(lm(auc_irinotecan ~ slfn11, data = sub), col = "red", lwd = 2)
  }
  
  abline(overall_fit, col = "blue", lty = 2, lwd = 2)
}

dev.off()

### Sensitivity check without influential points (Claude assisted) -------

# 13. Identify influential observations (Cook's distance) ----------------

cooks_d <- cooks.distance(main_model)
cooks_cutoff <- 4 / nrow(dat)

influential <- !is.na(cooks_d) & cooks_d > cooks_cutoff

cat("\n--- Cook's distance cutoff (4/n) ---\n")
print(cooks_cutoff)

cat("\n--- Number of influential observations ---\n")
print(sum(influential))

influential_data <- data.frame(
  ModelID = dat$ModelID,
  cancer_type = as.character(dat$cancer_type),
  slfn11 = dat$slfn11,
  auc = dat$auc_irinotecan,
  cooks_distance = unname(cooks_d)
)

influential_data <- influential_data[influential, ]

influential_data <- influential_data[
  order(
    influential_data$cooks_distance,
    decreasing = TRUE
  ),
]

cat("\n--- Top 10 observations by Cook's distance ---\n")
print(head(influential_data, 10))

# Are the flagged points concentrated in particular cancer types?
cat("\n--- Influential observations by cancer type ---\n")
print(table(influential_data$cancer_type))

write.csv(
  influential_data,
  file.path(output_dir, "q3_influential_observations.csv"),
  row.names = FALSE
)

# 14. Refit the models without the influential observations --------------

dat_trim <- dat[!influential, ]

cat("\n--- Sample size after removing influential observations ---\n")
print(nrow(dat_trim))

main_trim <- lm(
  auc_irinotecan ~ slfn11 + cancer_type, 
  data = dat_trim
)
s_mm_trim <- summary(main_trim)

m1_trim <- lm(
  auc_irinotecan ~ slfn11_group + cancer_type, 
  data = dat_trim
)
s_m1_trim <- summary(m1_trim)

m3_trim <- lm(
  auc_irinotecan ~ slfn11 * cancer_type,
  data = dat_trim
)

m4_trim <- lm(
  auc_irinotecan ~ slfn11_group * cancer_type,
  data = dat_trim
)

# 15. Compare full-data and trimmed-data results -------------------------

# SLFN11 effect: does it change when influential points are removed?
ci_mm_trim <- confint(main_trim, parm = "slfn11", level = 0.95)
ci_m1_trim <- confint(m1_trim, parm = "slfn11_groupPresent", level = 0.95)

sensitivity_results <- data.frame(
  model = c("Main: continuous SLFN11", "M1: Present vs Absent"),
  n_full = c(nobs(main_model), nobs(m1)),
  n_trimmed = c(nobs(main_trim), nobs(m1_trim)),
  estimate_full = c(
    coef(s_mm)["slfn11", "Estimate"],
    coef(s_m1)["slfn11_groupPresent", "Estimate"]
  ),
  estimate_trimmed = c(
    coef(s_mm_trim)["slfn11", "Estimate"],
    coef(s_m1_trim)["slfn11_groupPresent", "Estimate"]
  ),
  ci_lower_trimmed = c(ci_mm_trim[1], ci_m1_trim[1]),
  ci_upper_trimmed = c(ci_mm_trim[2], ci_m1_trim[2]),
  p_full = c(
    coef(s_mm)["slfn11", "Pr(>|t|)"],
    coef(s_m1)["slfn11_groupPresent", "Pr(>|t|)"]
  ),
  p_trimmed = c(
    coef(s_mm_trim)["slfn11", "Pr(>|t|)"],
    coef(s_m1_trim)["slfn11_groupPresent", "Pr(>|t|)"]
  )
)

cat("\n--- SLFN11 effect: full vs trimmed data ---\n")
print(sensitivity_results)

# Interaction tests: does the conclusion change?
a_cont_trim  <- anova(main_trim, m3_trim)
a_group_trim <- anova(m1_trim, m4_trim)

interaction_sensitivity <- data.frame(
  comparison = c("Continuous: main vs m3", "Group: m1 vs m4"),
  p_full = interaction_results$p_value[1:2],
  p_trimmed = c(a_cont_trim$`Pr(>F)`[2], a_group_trim$`Pr(>F)`[2])
)

cat("\n--- Interaction test: full vs trimmed data ---\n")
print(interaction_sensitivity)

write.csv(
  sensitivity_results,
  file.path(output_dir, "q3_sensitivity_slfn11_effect.csv"),
  row.names = FALSE
)

write.csv(
  interaction_sensitivity,
  file.path(output_dir, "q3_sensitivity_interaction_tests.csv"),
  row.names = FALSE
)