# 01_clean_merge.R

# Builds data/clean/cleaned_data.csv: one row per cell line with irinotecan response

library(here)
library(data.table)

raw_dir   <- here("data", "raw")
clean_dir <- here("data", "clean")
dir.create(clean_dir, showWarnings = FALSE, recursive = TRUE)

counts <- list()  

# Rename cell-line ID column "ModelID"
set_model_id <- function(dt) {
  if ("ModelID" %in% names(dt)) return(dt)
  is_id <- vapply(dt, function(x) is.character(x) && any(grepl("^ACH-", x)), logical(1))
  stopifnot(any(is_id))
  setnames(dt, names(dt)[which(is_id)[1]], "ModelID")
  dt
}

# 1. PRISM drug response (outcome)
auc <- fread(file.path(raw_dir, "PRISM_Repurposing_Secondary_(AUC)_subsetted_NAsdropped.csv"))
auc <- set_model_id(auc)
stopifnot("IRINOTECAN" %in% names(auc), !anyDuplicated(auc$ModelID))
counts$prism_rows <- nrow(auc)

auc <- auc[!is.na(IRINOTECAN), .(ModelID, auc_irinotecan = IRINOTECAN)]
counts$irinotecan_nonmissing <- nrow(auc)

# 2. SLFN11 expression (predictor)
expr_file <- file.path(raw_dir, "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv")
expr <- fread(expr_file, select = c("ModelID", "IsDefaultEntryForModel", "SLFN11 (91607)"))
counts$expr_rows_all <- nrow(expr)

# Keep DepMap's default measurement for each cell line (some were sequenced more than once)
expr <- expr[IsDefaultEntryForModel == "Yes", .(ModelID, slfn11 = `SLFN11 (91607)`)]
stopifnot(!anyDuplicated(expr$ModelID))
counts$expr_rows_default <- nrow(expr)

# 3. Cell-line information (cancer type + possible future covariates)
model_cols <- c("ModelID", "CellLineName", "CCLEName", "OncotreeLineage",
                "OncotreePrimaryDisease", "OncotreeSubtype",
                "Age", "Sex", "GrowthPattern", "PrimaryOrMetastasis")
model_hdr <- names(fread(file.path(raw_dir, "Model.csv"), nrows = 0))
model <- fread(file.path(raw_dir, "Model.csv"), select = intersect(model_cols, model_hdr))
stopifnot(!anyDuplicated(model$ModelID))

model[OncotreeLineage == "", OncotreeLineage := NA]   # blank cancer type -> missing
setnames(model,
         c("CellLineName", "CCLEName", "OncotreeLineage", "OncotreePrimaryDisease",
           "OncotreeSubtype", "Age", "Sex", "GrowthPattern", "PrimaryOrMetastasis"),
         c("cell_line_name", "ccle_name", "lineage_raw", "primary_disease",
           "subtype", "age", "sex", "growth_pattern", "primary_or_metastasis"),
         skip_absent = TRUE)

# 4. Doubling time (growth-rate covariate)
conf <- fread(file.path(raw_dir, "CRISPRConfounders.csv"))
conf <- set_model_id(conf)
stopifnot("ScreenDoublingTime" %in% names(conf), !anyDuplicated(conf$ModelID))
conf <- conf[, .(ModelID, doubling_time = ScreenDoublingTime)]

# 5. Merge by ModelID (start from cell lines with irinotecan response)
dat <- merge(auc, expr,  by = "ModelID", all.x = TRUE)
dat <- merge(dat, model, by = "ModelID", all.x = TRUE)
dat <- merge(dat, conf,  by = "ModelID", all.x = TRUE)
stopifnot(nrow(dat) == counts$irinotecan_nonmissing, !anyDuplicated(dat$ModelID))


# TRUE = has irinotecan response, SLFN11 and cancer type (used in main models)
dat[, complete_main := !is.na(auc_irinotecan) & !is.na(slfn11) & !is.na(lineage_raw)]

counts$with_slfn11   <- dat[!is.na(slfn11), .N]
counts$complete_main <- dat[complete_main == TRUE, .N]
counts$with_doubling <- dat[complete_main == TRUE & !is.na(doubling_time), .N]

# Save cleaned data
setcolorder(dat, c("ModelID", "auc_irinotecan", "slfn11", "lineage_raw",
                   "doubling_time", "complete_main"))
fwrite(dat, file.path(clean_dir, "cleaned_data.csv"))

# Save row counts (with number and % dropped)
start_main <- counts$prism_rows
start_expr <- counts$expr_rows_all

counts_dt <- data.table(
  step = c("Starting cell lines (PRISM file)",
           "Have irinotecan response",
           "Also have SLFN11 expression",
           "Also have cancer type (main analysis sample)",
           "Also have doubling time (M3 subset)",
           "Starting rows (expression file)",
           "One row per cell line (DepMap default)"),
  n     = c(counts$prism_rows, counts$irinotecan_nonmissing, counts$with_slfn11,
            counts$complete_main, counts$with_doubling,
            counts$expr_rows_all, counts$expr_rows_default),
  prev  = c(NA, counts$prism_rows, counts$irinotecan_nonmissing,
            counts$with_slfn11, counts$complete_main,
            NA, counts$expr_rows_all),
  start = c(rep(start_main, 5), rep(start_expr, 2))
)

counts_dt[, dropped_this_step    := prev - n]
counts_dt[, total_dropped        := start - n]
counts_dt[, pct_dropped_of_start := round(100 * total_dropped / start, 1)]
counts_dt[, c("prev", "start") := NULL]

fwrite(counts_dt, file.path(clean_dir, "cleaned_data_counts.csv"))

# Quick check
print(counts_dt)

print(dat[complete_main == TRUE, .N, by = lineage_raw][order(-N)])

summary(dat[complete_main == TRUE, .(auc_irinotecan, slfn11, doubling_time)])