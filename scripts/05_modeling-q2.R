
# Q2. Comparison of the following models: 

# A. AUC ~ SLFN11 (all 711 lines)
# B. AUC ~ SLFN11 + cancer_type (doubling-time subset, n = 528)
# C. AUC ~ SLFN11 + cancer_type + log2_doubling_time (doubling-time subset, n = 528)

# 1. Load final cleaned data, and create output directory:

file.exists("221 Project/data/final_cleaned_data.csv") 

dat <- read.csv(
  "221 Project/data/final_cleaned_data.csv",
  na.strings = c("", "NA"),
  stringsAsFactors = FALSE
)

output_dir <- "report/models/q2"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# 2. Verify sample and required variables:

q2_req_vars <- c(
  "auc_irinotecan",
  "slfn11",
  "cancer_type"
)

dt_vars <- c(
  "log2_doubling_time",
  "in_dt_subset"
)

required_vars <- c(
  "ModelID",
  "primary_disease",
  q2_req_vars,
  dt_vars
)

# Check if required columns exist

stopifnot(all(required_vars %in% names(dat)))

# Check full sample integrity (n = 711)

stopifnot(
  nrow(dat) == 711,
  !anyNA(dat[, q2_req_vars]),
  !anyNA(dat$in_dt_subset),
  !anyDuplicated(dat$ModelID),
  !any(dat$primary_disease == "Non-Cancerous", na.rm = TRUE)
)

# Verify in_dt_subset matches non-missing log2_doubling_time exactly

stopifnot(
  identical(dat$in_dt_subset, !is.na(dat$log2_doubling_time))
)

# Set lungs as the reference category before subsetting

dat$cancer_type <- factor(dat$cancer_type)
stopifnot("Lung" %in% levels(dat$cancer_type))
dat$cancer_type <- relevel(dat$cancer_type, ref = "Lung")

# Create and check the doubling-time subset

dat_dt <- dat[dat$in_dt_subset, ]

stopifnot(
  nrow(dat_dt) == sum(!is.na(dat$log2_doubling_time)),
  !anyNA(dat_dt[, c(q2_req_vars, "log2_doubling_time")]),
  all(is.finite(dat_dt$log2_doubling_time)),
  nlevels(droplevels(dat_dt$cancer_type)) == nlevels(dat$cancer_type)
)

# 3. Fit Q2 comparison models: 

# Model A: SLFN11 on all 711 cell lines (not adjusted)

m_q2_a <- lm(
  auc_irinotecan ~ slfn11,
  data = dat
)

# Full-sample adjusted model (required for overall cancer_type ANOVA on n = 711)

m_q1_full <- lm(
  auc_irinotecan ~ slfn11 + cancer_type,
  data = dat
)

# Model B: adjusted for cancer_type on doubling-time subset (n = 528)

m_q2_b <- lm(
  auc_irinotecan ~ slfn11 + cancer_type,
  data = dat_dt
)

# Model C: adjusted for cancer_type + log2(doubling time) on doubling-time subset (n = 528)

m_q2_c <- lm(
  auc_irinotecan ~ slfn11 + cancer_type + log2_doubling_time,
  data = dat_dt
)

# 4. Model summaries (+ 95% CIs)

cat("\n--- Model a: AUC ~ SLFN11 (n = 711) ---\n")
print(summary(m_q2_a))
print(confint(m_q2_a, parm = "slfn11", level = 0.95))

cat("\n--- Model b: AUC ~ SLFN11 + cancer_type (DT subset, n = 528) ---\n")
print(summary(m_q2_b))
print(confint(m_q2_b, parm = "slfn11", level = 0.95))

cat("\n--- Model c: AUC ~ SLFN11 + cancer_type + log2_doubling_time (DT subset, n = 528) ---\n")
print(summary(m_q2_c))
print(confint(m_q2_c, parm = "slfn11", level = 0.95))

# 5. Extracting required metric for every model: 

extract_slfn11_summary <- function(model, model_label) {
  s <- summary(model)
  ci <- confint(model, parm = "slfn11", level = 0.95)
  
  data.frame(
    model = model_label,
    n = nobs(model),
    beta_1 = coef(s)["slfn11", "Estimate"],
    se = coef(s)["slfn11", "Std. Error"],
    ci_95_lower = ci[1],
    ci_95_upper = ci[2],
    p_value = coef(s)["slfn11", "Pr(>|t|)"],
    adj_r2 = s$adj.r.squared,
    stringsAsFactors = FALSE
  )
}

q2_results <- rbind(
  extract_slfn11_summary(m_q2_a, "Q2_a_Unadjusted_n711"),
  extract_slfn11_summary(m_q2_b, "Q2_b_CancerType_DT_n528"),
  extract_slfn11_summary(m_q2_c, "Q2_c_CancerType_GrowthRate_DT_n528")
)

cat("\n--- Q2 Comparison Summary Table ---\n")
print(q2_results, row.names = FALSE)

write.csv(
  q2_results,
  file.path(output_dir, "q2_comparison_models_summary.csv"),
  row.names = FALSE
)

# 6. ANOVA: 

cat("\n--- ANOVA: Overall effect of cancer_type (n = 711) ---\n")
anova_cancer_type <- anova(m_q2_a, m_q1_full)
print(anova_cancer_type)

cat("\n--- ANOVA: Adding log2_doubling_time on DT subset (n = 528) ---\n")
anova_growth_rate <- anova(m_q2_b, m_q2_c)
print(anova_growth_rate)

anova_lines <- c(
  "=== ANOVA 1: Unadjusted (n = 711) vs. + cancer_type (n = 711) ===",
  capture.output(print(anova_cancer_type)),
  "",
  "=== ANOVA 2: DT subset without log2_doubling_time vs. with log2_doubling_time (n = 528) ===",
  capture.output(print(anova_growth_rate))
)

writeLines(
  anova_lines,
  file.path(output_dir, "q2_anova_tests.txt")
)


