# 04_models.R
# Owner:
# Purpose: Fit and diagnose linear models
#
# Scope : linear regression only (course scope)
# Input : data/processed/analysis_data.rds
# Output: outputs/models.rds

library(here)
library(tidyverse)
library(broom)
library(car)

analysis_data <- readRDS(here("data", "processed", "analysis_data.rds"))
dir.create(here("outputs"), recursive = TRUE, showWarnings = FALSE)

# --- unadjusted -----------------------------------------------------------
# m1 <- lm(outcome ~ expression, data = analysis_data)

# --- adjusted -------------------------------------------------------------
# Covariate set is an open group decision - document the rationale here.
# m2 <- lm(outcome ~ expression + <covariates>, data = analysis_data)

# --- diagnostics ----------------------------------------------------------
# par(mfrow = c(2, 2)); plot(m2)
# car::vif(m2)

# --- save -----------------------------------------------------------------
# saveRDS(list(m1 = m1, m2 = m2), here("outputs", "models.rds"))
