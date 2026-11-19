# 02_clean_merge.R
# Owner:
# Purpose: Build the analysis dataset
#
# Input  : data/raw/*
# Output : data/processed/analysis_data.rds
#
# Record these decisions in comments as you make them:
#   - Which PRISM sensitivity metric is the outcome
#   - Cell line inclusion / exclusion criteria
#   - Handling of missing expression or sensitivity values

library(here)
library(tidyverse)

TARGET_GENE <- "SLFN11"
TARGET_DRUG <- "irinotecan"

# --- load raw -------------------------------------------------------------
# prism <- read_csv(here("data", "raw", "<prism file>"))
# expr  <- read_csv(here("data", "raw", "<expression file>"))
# meta  <- read_csv(here("data", "raw", "<metadata file>"))

# --- filter to the drug and gene of interest ------------------------------

# --- join -----------------------------------------------------------------
# analysis_data <- ...

# --- save -----------------------------------------------------------------
# saveRDS(analysis_data, here("data", "processed", "analysis_data.rds"))
