# 03_data_cleaning.R

# Apply the EDA decisions and create the final analysis dataset
#   Input:  data/clean/cleaned_data.csv
#   Output: data/clean/final_cleaned_data.csv
#
# Decisions applied:
#   1. Keep the main sample (AUC + SLFN11 + cancer type)
#   2. Remove the 3 non-cancer lines
#   3. Merge cancer types with fewer than 10 lines into "Other"
#   4. SLFN11 group: "Absent" (below 0.5) vs. "Present" (0.5 or above)
#   5. SLFN11 3 groups: Absent (< 0.5), Intermediate (0.5 to < 3.5), High (>= 3.5)   # NEW
#   6. log2-transform doubling time

library(here)
here::i_am("scripts/03_data_cleaning.R")
library(data.table)

# Settings (change here only)
slfn11_cutoff      <- 0.5         # main cutoff
slfn11_cutoff_sens <- 2           # sensitivity-check cutoff (S2)
slfn11_cutoffs_3grp <- c(0.5, 3.5) # 3-group cutoffs (from histogram)   # NEW
min_type_n         <- 10          # types with fewer lines -> "Other"
reference_type     <- "Lung"

steps <- list()


dat <- fread(here("data", "clean", "cleaned_data.csv"))
steps$loaded <- nrow(dat)

dat <- dat[complete_main == TRUE]
steps$main_sample <- nrow(dat)


# Remove non-cancer lines 
non_cancer <- dat[primary_disease == "Non-Cancerous",
                  .(ModelID, cell_line_name, lineage_raw)]


dat <- dat[primary_disease != "Non-Cancerous"]
steps$non_cancer_removed <- nrow(dat)


# Verify that all 3 non-cancer cell lines were removed
cat("Non-cancer lines identified:", nrow(non_cancer), "\n")
cat("Non-cancer lines remaining:",
    sum(dat$primary_disease == "Non-Cancerous"), "\n")

# Check whether any of the 3 ModelIDs remain
dat[ModelID %in% non_cancer$ModelID, .(ModelID, cell_line_name, primary_disease)]

# Stop execution if any non-cancer lines remain
stopifnot(
  nrow(non_cancer) == 3,
  !any(dat$ModelID %in% non_cancer$ModelID)
)


# Merge rare cancer types into "Other" 
# Counted AFTER removing non-cancer lines (Fibroblast disappears)
type_n <- dat[, .N, by = lineage_raw]
rare   <- type_n[N < min_type_n, lineage_raw]


dat[, cancer_type := fifelse(lineage_raw %in% rare, "Other", lineage_raw)]


# SLFN11 groups 
dat[, slfn11_group := fifelse(slfn11 < slfn11_cutoff, "Absent", "Present")]
dat[, slfn11_group_cut2 := fifelse(slfn11 < slfn11_cutoff_sens, "Low", "High")]

# SLFN11 3 groups                                                         
dat[, slfn11_group3 := fcase(                                              
  slfn11 <  slfn11_cutoffs_3grp[1],              "Absent",                 
  slfn11 <  slfn11_cutoffs_3grp[2],              "Intermediate",     
  slfn11 >= slfn11_cutoffs_3grp[2],              "High"                   
)]                                                                        

# Check the 3 groups                                                      
cat("SLFN11 3 groups")                                        
print(dat[, .(n = .N, min = min(slfn11), max = max(slfn11)),               
          by = slfn11_group3][order(min)])                                 
stopifnot(!anyNA(dat$slfn11_group3))                                       


# Log-transform doubling time
dat[, log2_doubling_time := log2(doubling_time)]   # NA stays NA
dat[, in_dt_subset := !is.na(doubling_time)]


# Keep and order columns 
keep <- c("ModelID", "cell_line_name", "ccle_name",
          "auc_irinotecan",
          "slfn11", "slfn11_group", "slfn11_group_cut2",
          "slfn11_group3",                                           
          "cancer_type", "primary_disease",
          "log2_doubling_time", "in_dt_subset")
final <- dat[, ..keep]



out_file <- here("data", "clean", "final_cleaned_data.csv")
fwrite(final, out_file)
cat("\nSaved:", out_file, "\n")