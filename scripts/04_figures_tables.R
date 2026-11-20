# 05_figures_tables.R
# Owner:
# Purpose: Produce every figure and table the report displays
#
# Input : data/processed/analysis_data.rds, outputs/models.rds
# Output: outputs/figures/, outputs/tables/

library(here)
library(tidyverse)
library(broom)

dir.create(here("outputs", "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(here("outputs", "tables"),  recursive = TRUE, showWarnings = FALSE)

# Nothing in the report should be made by hand. If it appears in the
# write-up, it is generated here.
