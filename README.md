# PHB 221 Group Project - Fall 2026

Replicating a reported drug-gene expression biomarker association using
DepMap PRISM data.


## Data

- Source: DepMap PRISM
- Release version: [FILL IN]
- Not tracked in git. Run `scripts/01_download_data.R` to fetch.

## How to run

1. Open the `.Rproj` file in RStudio
2. `renv::restore()`
3. Run scripts in order 
4. Render `report/report.qmd`


## Required packages

install.packages(c("tidyverse", "broom", "car", "here", "janitor"))
install.packages(c("lmtest", "sandwich"))

R version used: 4.6.2
