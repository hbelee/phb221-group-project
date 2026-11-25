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

# Exploratory nonlinear model comparisons

# Existing linear model
m_linear <- model_q1

# Quadratic model
m_quad <- lm(
  auc_irinotecan ~ slfn11 + I(slfn11^2) + cancer_type,
  data = dat
)

# Natural cubic spline model
m_spline <- lm(
  auc_irinotecan ~ splines::ns(slfn11, df = 3) + cancer_type,
  data = dat
)

# Model fit summaries
data.frame(
  Model = c("Linear", "Quadratic", "Spline"),
  Adjusted_R2 = c(
    summary(m_linear)$adj.r.squared,
    summary(m_quad)$adj.r.squared,
    summary(m_spline)$adj.r.squared
  )
)

# Conventional nested F-test
# Interpret cautiously because heteroscedasticity was detected.
anova(m_linear, m_quad)

# HC3 robust test for the quadratic term
lmtest::coeftest(
  m_quad,
  vcov. = sandwich::vcovHC(m_quad, type = "HC3")
)