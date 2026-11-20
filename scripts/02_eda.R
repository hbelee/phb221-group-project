# 03_eda.R
# Owner:
# Purpose: Describe the data before modeling
#
# Input: data/processed/analysis_data.rds

library(here)
library(tidyverse)

analysis_data <- readRDS(here("data", "processed", "analysis_data.rds"))

# Checklist:
#   - Sample size after filtering; how many cell lines dropped and why
#   - Distribution of the outcome and of SLFN11 expression
#   - Missingness pattern
#   - Bivariate scatter + loess, to check linearity before assuming it
#   - Whether any transformation is warranted
