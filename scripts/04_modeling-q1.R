# Install in your bash : install.packages(c("lmtest", "sandwich"))

# Q1. Main regression and diagnostics
# Model: AUC ~ SLFN11 + cancer type

# 1. Load final cleaned data --------------------------------------------

dat <- read.csv(
  "data/clean/final_cleaned_data.csv",
  na.strings = c("", "NA"),
  stringsAsFactors = FALSE
)

output_dir <- "report/models/q1"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# 2. Verify sample and required variables -------------------------------

main_vars <- c(
  "auc_irinotecan",
  "slfn11",
  "cancer_type"
)

required_vars <- c(
  "ModelID",
  "primary_disease",
  main_vars
)

# Check required columns
stopifnot(all(required_vars %in% names(dat)))

# Check sample size, missing values, and duplicate IDs
stopifnot(
  nrow(dat) == 711,
  !anyNA(dat[, main_vars]),
  !anyDuplicated(dat$ModelID)
)

# Verify that explicitly non-cancerous cell lines were excluded
stopifnot(
  !any(
    dat$primary_disease == "Non-Cancerous",
    na.rm = TRUE
  )
)


# 3. Set Lung as the reference category ---------------------------------

dat$cancer_type <- factor(dat$cancer_type)

stopifnot("Lung" %in% levels(dat$cancer_type))

dat$cancer_type <- relevel(
  dat$cancer_type,
  ref = "Lung"
)

# Print data information
cat("\n--- Main analysis sample size ---\n")
print(nrow(dat))

cat("\n--- Cancer type counts ---\n")
print(table(dat$cancer_type))

cat("\n--- Number of cancer types ---\n")
print(nlevels(dat$cancer_type))

cat("\n--- Reference category ---\n")
print(levels(dat$cancer_type)[1])


# 4. Fit the main regression model --------------------------------------

model_q1 <- lm(
  auc_irinotecan ~ slfn11 + cancer_type,
  data = dat
)


# 5. Inspect model results ----------------------------------------------

cat("\n--- Q1 Main Model Summary ---\n")
print(summary(model_q1))

cat("\n--- 95% Confidence Intervals ---\n")
print(confint(model_q1))

cat("\n--- Aliased Coefficients (if any) ---\n")
print(alias(model_q1))

# 6. Extract the primary SLFN11 coefficient
s <- summary(model_q1)

beta <- coef(s)["slfn11", "Estimate"]
se <- coef(s)["slfn11", "Std. Error"]
p_value <- coef(s)["slfn11", "Pr(>|t|)"]
ci <- confint(model_q1, parm = "slfn11", level = 0.95)

q1_results <- data.frame(
  model = "Q1_Main_Adjusted",
  n = nobs(model_q1),
  beta_slfn11 = beta,
  se = se,
  ci_lower = ci[1],
  ci_upper = ci[2],
  p_value = p_value,
  adjusted_r2 = s$adj.r.squared
)

print(q1_results)

write.csv(
  q1_results,
  file.path(output_dir, "q1_main_model_results.csv"),
  row.names = FALSE
)

# 7. Standard diagnostic plots
png(
  file.path(output_dir, "q1_model_diagnostics.png"),
  width = 2000,
  height = 1600,
  res = 170
)

par(mfrow = c(2, 2))

plot(model_q1, which = c(1, 2, 3, 4))

dev.off()

# 8. Observation-level diagnostics ---------------------------------------

diagnostic_data <- data.frame(
  ModelID = dat$ModelID,
  cell_line_name = dat$cell_line_name,
  cancer_type = as.character(dat$cancer_type),
  slfn11 = dat$slfn11,
  auc = dat$auc_irinotecan,
  fitted_value = fitted(model_q1),
  residual = residuals(model_q1),
  leverage = hatvalues(model_q1),
  cooks_distance = cooks.distance(model_q1),
  studentized_residual = rstudent(model_q1)
)

diagnostic_data <- diagnostic_data[
  order(
    diagnostic_data$cooks_distance,
    decreasing = TRUE,
    na.last = TRUE
  ),
]

write.csv(
  diagnostic_data,
  file.path(output_dir, "q1_observation_diagnostics.csv"),
  row.names = FALSE
)

cat("\n--- Top 10 observations by Cook's distance ---\n")
print(head(diagnostic_data, 10))

cat("\n--- Leverage summary ---\n")
print(summary(hatvalues(model_q1)))

cat("\n--- Top 10 leverage values ---\n")
print(head(sort(hatvalues(model_q1), decreasing = TRUE), 10))

cat("\n--- Observations with leverage > 0.99 ---\n")
print(sum(hatvalues(model_q1) > 0.99))

# 9. Variance Inflation Factors
if (requireNamespace("car", quietly = TRUE)) {
  print(car::vif(model_q1))
} else {
  message("Install the 'car' package to calculate VIF.")
}


# 10. Heteroscedasticity and robust inference -------------------------
library(lmtest)
library(sandwich)

cat("\n--- Breusch-Pagan Test ---\n")
bp <- lmtest::bptest(model_q1)
print(bp)

# HC3 robust standard errors
vcov_hc3 <- sandwich::vcovHC(model_q1, type = "HC3")

hc3_results <- lmtest::coeftest(
  model_q1,
  vcov. = vcov_hc3
)

cat("\n--- HC3 Robust Inference ---\n")
print(hc3_results)

# Extract SLFN11 results
b <- hc3_results["slfn11", "Estimate"]
se_hc3 <- hc3_results["slfn11", "Std. Error"]
p_hc3 <- hc3_results["slfn11", "Pr(>|t|)"]

critical_t <- qt(0.975, df.residual(model_q1))

robust_summary <- data.frame(
  model = "Q1_Main_HC3",
  n = nobs(model_q1),
  beta_slfn11 = b,
  se_hc3 = se_hc3,
  ci_lower = b - critical_t * se_hc3,
  ci_upper = b + critical_t * se_hc3,
  p_value = p_hc3
)

print(robust_summary)

write.csv(
  robust_summary,
  file.path(output_dir, "q1_hc3_results.csv"),
  row.names = FALSE
)

# 11. Influence sensitivity analysis ---------------------------------

# Identify the top 5 observations by Cook's distance
top5_ids <- head(diagnostic_data$ModelID, 5)

cat("\n--- Top 5 influential observations ---\n")
print(top5_ids)

# Refit without these observations (sensitivity analysis only)
dat_sensitivity <- dat[
  !(dat$ModelID %in% top5_ids),
]

model_sensitivity <- lm(
  auc_irinotecan ~ slfn11 + cancer_type,
  data = dat_sensitivity
)

# Compare SLFN11 coefficients
sensitivity_results <- data.frame(
  model = c("Original", "Without_Top5_Cooks"),
  n = c(nobs(model_q1), nobs(model_sensitivity)),
  beta_slfn11 = c(
    coef(model_q1)["slfn11"],
    coef(model_sensitivity)["slfn11"]
  ),
  p_value = c(
    coef(summary(model_q1))["slfn11", "Pr(>|t|)"],
    coef(summary(model_sensitivity))["slfn11", "Pr(>|t|)"]
  )
)

print(sensitivity_results)

write.csv(
  sensitivity_results,
  file.path(output_dir, "q1_influence_sensitivity.csv"),
  row.names = FALSE
)

# Important: original data and main model remain unchanged

# 12. Inspect large studentized residuals -----------------------------

flagged_residuals <- subset(
  diagnostic_data,
  abs(studentized_residual) > 3
)

cat("\n--- Observations with |Studentized residual| > 3 ---\n")
print(flagged_residuals)

write.csv(
  flagged_residuals,
  file.path(output_dir, "q1_flagged_residuals.csv"),
  row.names = FALSE
)

# 13. Q-Q comparison: original vs. without two flagged cell lines

flagged_ids <- c("ACH-000728", "ACH-001129")

dat_without2 <- dat[
  !(dat$ModelID %in% flagged_ids),
]

model_without2 <- lm(
  auc_irinotecan ~ slfn11 + cancer_type,
  data = dat_without2
)

png(
  file.path(output_dir, "q1_qq_sensitivity.png"),
  width = 1800,
  height = 850,
  res = 150
)

par(mfrow = c(1, 2))

qqnorm(
  rstandard(model_q1),
  main = "Original (n = 711)"
)
qqline(rstandard(model_q1), col = "red")

qqnorm(
  rstandard(model_without2),
  main = "Without 2 flagged lines (n = 709)"
)
qqline(rstandard(model_without2), col = "red")

dev.off()

# Check whether the SLFN11 coefficient changes
print(c(
  Original = coef(model_q1)["slfn11"],
  Without_2 = coef(model_without2)["slfn11"]
))

# 14. Residual distribution by cancer type ----------------------------

png(
  file.path(output_dir, "q1_residuals_by_cancer_type.png"),
  width = 2000,
  height = 1500,
  res = 170
)

# Leave enough room for long cancer type labels
par(mar = c(5, 15, 4, 2))

boxplot(
  residuals(model_q1) ~ dat$cancer_type,
  horizontal = TRUE,
  las = 1,
  col = "lightblue",
  border = "gray40",
  main = "Residuals by Cancer Type",
  xlab = "Residuals (Observed AUC - Predicted AUC)",
  ylab = "",
  outline = TRUE
)

# Reference line at residual = 0
abline(v = 0, col = "red", lty = 2, lwd = 2)

dev.off()

cat("\nResidual boxplot saved to:\n")
cat(file.path(output_dir, "q1_residuals_by_cancer_type.png"), "\n")

# 15. Residual variability by cancer type ------------------------------

residual_data <- data.frame(
  cancer_type = dat$cancer_type,
  residual = residuals(model_q1)
)

residual_sd <- aggregate(
  residual ~ cancer_type,
  data = residual_data,
  FUN = sd
)

names(residual_sd)[2] <- "residual_sd"

residual_n <- as.data.frame(
  table(dat$cancer_type)
)

names(residual_n) <- c("cancer_type", "n")

residual_summary <- merge(
  residual_n,
  residual_sd,
  by = "cancer_type"
)

residual_summary <- residual_summary[
  order(residual_summary$residual_sd, decreasing = TRUE),
]

print(residual_summary, row.names = FALSE)

write.csv(
  residual_summary,
  file.path(output_dir, "q1_residual_variance_by_cancer_type.csv"),
  row.names = FALSE
)

# Breusch-Pagan test with cancer type as variance predictors
cat("\n--- BP Test: Variance by Cancer Type ---\n")

print(
  lmtest::bptest(
    model_q1,
    varformula = ~ cancer_type,
    data = dat
  )
)

# Additional heteroscedasticity sensitivity check

flagged_ids <- c("ACH-000728", "ACH-001129")

dat_without2 <- dat[
  !(dat$ModelID %in% flagged_ids),
]

model_without2 <- lm(
  auc_irinotecan ~ slfn11 + cancer_type,
  data = dat_without2
)

cat("\n--- BP Test: Full sample ---\n")

print(
  lmtest::bptest(
    model_q1,
    varformula = ~ cancer_type,
    data = dat
  )
)

cat("\n--- BP Test: Without 2 flagged lines ---\n")

print(
  lmtest::bptest(
    model_without2,
    varformula = ~ cancer_type,
    data = dat_without2
  )
)

# 16. Exploratory WLS: cancer-type-specific variances --------------------

# 1. Confirm group sizes
group_counts <- table(dat$cancer_type)

stopifnot(
  nrow(dat) == 711,
  all(group_counts >= 10)
)

# 2. Estimate residual variance within each cancer type
#    using the original OLS model
group_var <- tapply(
  residuals(model_q1),
  dat$cancer_type,
  var
)

stopifnot(
  !anyNA(group_var),
  all(group_var > 0)
)

# 3. Create inverse-variance weights
w_raw <- 1 / unname(
  group_var[as.character(dat$cancer_type)]
)

# Normalize weights to have mean 1
# (Does not change the WLS coefficient estimates)
w <- w_raw / mean(w_raw)

# Save group-level variance and weight information
weight_summary <- data.frame(
  cancer_type = names(group_var),
  n = as.integer(group_counts[names(group_var)]),
  residual_sd = sqrt(as.numeric(group_var)),
  residual_variance = as.numeric(group_var),
  relative_weight = as.numeric(1 / group_var) / mean(w_raw)
)

weight_summary <- weight_summary[
  order(weight_summary$residual_sd, decreasing = TRUE),
]

cat("\n--- Cancer-type WLS weights ---\n")
print(weight_summary, row.names = FALSE)

write.csv(
  weight_summary,
  file.path(output_dir, "q1_wls_weights_by_cancer_type.csv"),
  row.names = FALSE
)


# 4. Fit WLS using the same 711 observations
model_wls <- lm(
  auc_irinotecan ~ slfn11 + cancer_type,
  data = dat,
  weights = w
)

cat("\n--- WLS Model Summary ---\n")
print(summary(model_wls))


# 5. Compare OLS and WLS, including HC3 inference
ols_hc3 <- lmtest::coeftest(
  model_q1,
  vcov. = sandwich::vcovHC(model_q1, type = "HC3")
)

wls_hc3 <- lmtest::coeftest(
  model_wls,
  vcov. = sandwich::vcovHC(model_wls, type = "HC3")
)

wls_standard <- coef(summary(model_wls))

comparison <- data.frame(
  model = c("OLS_HC3", "WLS_Standard_SE", "WLS_HC3"),
  n = c(nobs(model_q1), nobs(model_wls), nobs(model_wls)),
  beta_slfn11 = c(
    coef(model_q1)["slfn11"],
    coef(model_wls)["slfn11"],
    coef(model_wls)["slfn11"]
  ),
  se = c(
    ols_hc3["slfn11", "Std. Error"],
    wls_standard["slfn11", "Std. Error"],
    wls_hc3["slfn11", "Std. Error"]
  ),
  p_value = c(
    ols_hc3["slfn11", "Pr(>|t|)"],
    wls_standard["slfn11", "Pr(>|t|)"],
    wls_hc3["slfn11", "Pr(>|t|)"]
  )
)

# Approximate 95% confidence intervals
critical_t <- qt(0.975, df.residual(model_wls))

comparison$ci_lower <- comparison$beta_slfn11 -
  critical_t * comparison$se

comparison$ci_upper <- comparison$beta_slfn11 +
  critical_t * comparison$se

cat("\n--- OLS vs WLS Comparison ---\n")
print(comparison, row.names = FALSE)

write.csv(
  comparison,
  file.path(output_dir, "q1_ols_vs_wls.csv"),
  row.names = FALSE
)


# 6. WLS diagnostic plots
# Weighted residuals reflect the variance weights
weighted_residuals <- sqrt(w) * residuals(model_wls)

png(
  file.path(output_dir, "q1_wls_diagnostics.png"),
  width = 1800,
  height = 850,
  res = 150
)

par(mfrow = c(1, 2))

plot(
  fitted(model_wls),
  weighted_residuals,
  xlab = "WLS Fitted AUC",
  ylab = "Weighted Residuals",
  main = "WLS: Weighted Residuals vs Fitted",
  pch = 16,
  col = rgb(0.2, 0.5, 0.7, 0.45)
)

abline(h = 0, col = "red", lty = 2)

qqnorm(
  weighted_residuals,
  main = "WLS: Q-Q of Weighted Residuals"
)

qqline(weighted_residuals, col = "red")

dev.off()

cat("\nWLS analysis completed.\n")

# Weighted residual variability by cancer type

wls_weighted_residuals <- sqrt(w) * residuals(model_wls)

wls_residual_sd <- tapply(
  wls_weighted_residuals,
  dat$cancer_type,
  sd
)

print(sort(wls_residual_sd, decreasing = TRUE))

# 17. HC3 confidence intervals for sensitivity models ------------

# Model A: Exclude 2 large studentized residuals
dat_no2 <- dat[
  !(dat$ModelID %in% c("ACH-000728", "ACH-001129")),
]

model_no2 <- lm(
  auc_irinotecan ~ slfn11 + cancer_type,
  data = dat_no2
)


# Model B: Exclude observations with Cook's D > 4/n
# Use Cook's distances from the ORIGINAL OLS model

stopifnot(nrow(dat) == nobs(model_q1))

cooks_d <- cooks.distance(model_q1)

flagged48 <- which(
  cooks_d > 4 / nobs(model_q1)
)

dat_no48 <- dat[-flagged48, , drop = FALSE]

model_no48 <- lm(
  auc_irinotecan ~ slfn11 + cancer_type,
  data = dat_no48
)


# Function to extract HC3-robust estimates and CIs
get_hc3_ci <- function(model, model_name) {

  result <- lmtest::coeftest(
    model,
    vcov. = sandwich::vcovHC(model, type = "HC3")
  )

  beta <- result["slfn11", "Estimate"]
  se   <- result["slfn11", "Std. Error"]
  p    <- result["slfn11", "Pr(>|t|)"]

  tcrit <- qt(0.975, df = df.residual(model))

  data.frame(
    model = model_name,
    n = nobs(model),
    beta = beta,
    hc3_se = se,
    ci_lower = beta - tcrit * se,
    ci_upper = beta + tcrit * se,
    p_value = p
  )
}


# Compare both sensitivity analyses
sensitivity_ci <- rbind(
  get_hc3_ci(model_no2, "Drop 2 large residuals"),
  get_hc3_ci(model_no48, "Drop 48 Cook's D > 4/n")
)

print(sensitivity_ci, row.names = FALSE)

write.csv(
  sensitivity_ci,
  file.path(output_dir, "q1_additional_sensitivity_ci.csv"),
  row.names = FALSE
)

# 18. Recheck Slide Results: Main, Cook's D, WLS ----------------

# ------------------------------------------------------------
# 1. Main OLS model (HC3)
# ------------------------------------------------------------

model_main <- model_q1


# ------------------------------------------------------------
# 2. Drop top-5 Cook's distance observations
# ------------------------------------------------------------

# Cook's D from original OLS model
cooks_d <- cooks.distance(model_q1)

# Identify the 5 largest Cook's D observations
top5_idx <- order(cooks_d, decreasing = TRUE)[1:5]

cat("\n--- Top 5 Cook's D Observations ---\n")

print(data.frame(
  cell_line = dat$cell_line_name[top5_idx],
  cooks_d = cooks_d[top5_idx]
))

# Exclude the 5 observations
dat_no5 <- dat[-top5_idx, , drop = FALSE]

model_no5 <- lm(
  auc_irinotecan ~ slfn11 + cancer_type,
  data = dat_no5
)


# ------------------------------------------------------------
# 3. Refit WLS with cancer-type-specific variance weights
# ------------------------------------------------------------

# Estimate within-cancer-type residual variances from OLS
group_var <- tapply(
  residuals(model_q1),
  dat$cancer_type,
  var
)

# Match group variance to each observation
w_raw <- 1 / unname(
  group_var[as.character(dat$cancer_type)]
)

# Normalize to mean 1
w <- w_raw / mean(w_raw)

model_wls_check <- lm(
  auc_irinotecan ~ slfn11 + cancer_type,
  data = dat,
  weights = w
)


# ------------------------------------------------------------
# 4. Function: HC3 coefficient, SE, 95% CI, p-value
# ------------------------------------------------------------

extract_hc3 <- function(model, label) {

  robust_table <- lmtest::coeftest(
    model,
    vcov. = sandwich::vcovHC(model, type = "HC3")
  )

  beta <- robust_table["slfn11", "Estimate"]
  se <- robust_table["slfn11", "Std. Error"]
  p <- robust_table["slfn11", "Pr(>|t|)"]

  df <- df.residual(model)
  tcrit <- qt(0.975, df)

  data.frame(
    Model = label,
    N = nobs(model),
    Beta = beta,
    HC3_SE = se,
    CI_lower = beta - tcrit * se,
    CI_upper = beta + tcrit * se,
    P_value = p
  )
}


# ------------------------------------------------------------
# 5. Combine results
# ------------------------------------------------------------

slide_results <- rbind(
  extract_hc3(model_main, "1b Main OLS + HC3"),
  extract_hc3(model_no5, "3c Drop top-5 Cook's D + HC3"),
  extract_hc3(model_wls_check, "3d WLS + HC3")
)

cat("\n========== SLIDE RESULTS ==========\n")
print(slide_results, row.names = FALSE, digits = 9)

write.csv(
  slide_results,
  file.path(output_dir, "q1_slide_results_verified.csv"),
  row.names = FALSE
)

cat("\nSlide results saved.\n")

# # Last :
# # Exploratory nonlinear model comparisons

# # Existing linear model
# m_linear <- model_q1

# # Quadratic model
# m_quad <- lm(
#   auc_irinotecan ~ slfn11 + I(slfn11^2) + cancer_type,
#   data = dat
# )

# # Natural cubic spline model
# m_spline <- lm(
#   auc_irinotecan ~ splines::ns(slfn11, df = 3) + cancer_type,
#   data = dat
# )

# # Model fit summaries
# data.frame(
#   Model = c("Linear", "Quadratic", "Spline"),
#   Adjusted_R2 = c(
#     summary(m_linear)$adj.r.squared,
#     summary(m_quad)$adj.r.squared,
#     summary(m_spline)$adj.r.squared
#   )
# )

# # Conventional nested F-test
# # Interpret cautiously because heteroscedasticity was detected.
# anova(m_linear, m_quad)

# # HC3 robust test for the quadratic term
# lmtest::coeftest(
#   m_quad,
#   vcov. = sandwich::vcovHC(m_quad, type = "HC3")
# )