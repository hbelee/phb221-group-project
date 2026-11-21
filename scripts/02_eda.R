# 02_eda.R
# Exploratory data analysis

# Print warnings immediately where they occur
options(warn = 1)

# 1. Load merged data -----------------------------------------------------
dat <- read.csv(
  "data/clean/cleaned_data.csv",
  na.strings = c("", "NA"),
  stringsAsFactors = FALSE
)

# 2. Inspect data structure -----------------------------------------------
cat("\n--- Data dimensions: rows and columns ---\n")
print(dim(dat))

cat("\n--- Column names and data types ---\n")
str(dat)

# 3. Check cell-line IDs --------------------------------------------------
cat("\n--- Missing ModelIDs ---\n")
print(sum(is.na(dat$ModelID)))

cat("\n--- Duplicated ModelIDs ---\n")
print(sum(duplicated(dat$ModelID)))

# 4. Check main-analysis eligibility --------------------------------------
cat("\n--- complete_main counts ---\n")
print(table(dat$complete_main, useNA = "ifany"))

# 5. Summarize missingness ------------------------------------------------
missing_summary <- data.frame(
  variable = names(dat),
  n_missing = colSums(is.na(dat)),
  pct_missing = round(colMeans(is.na(dat)) * 100, 1),
  row.names = NULL
)

cat("\n--- Missing values by column ---\n")
print(missing_summary)

# 6. Check doubling-time availability -------------------------------------
cat("\n--- Doubling time available: all rows ---\n")
print(table(available = !is.na(dat$doubling_time)))

cat("\n--- Doubling time availability by complete_main ---\n")
print(table(
  complete_main = dat$complete_main,
  doubling_time_available = !is.na(dat$doubling_time),
  useNA = "ifany"
))

# 7. Verify the main-analysis flag ----------------------------------------

main_vars <- c("auc_irinotecan", "slfn11", "lineage_raw")

expected_main <- complete.cases(dat[, main_vars])

cat("\n--- Does complete_main match main-variable completeness? ---\n")
print(all(dat$complete_main == expected_main))

# Stop if the flag does not match
stopifnot(
  !anyNA(dat$complete_main),
  all(dat$complete_main == expected_main)
)

# Keep the full dataset in dat; create a separate EDA dataset
eda <- dat[dat$complete_main, ]

cat("\n--- Main EDA sample size ---\n")
print(nrow(eda))

cat("\n--- Missing values in the main EDA sample ---\n")
print(data.frame(
  variable = names(eda),
  n_missing = colSums(is.na(eda)),
  pct_missing = round(colMeans(is.na(eda)) * 100, 1),
  row.names = NULL
))

# 8. Doubling-time missingness by cancer type ------------------------------

lineage_groups <- split(eda, eda$lineage_raw)

dt_missing_by_lineage <- do.call(
  rbind,
  lapply(names(lineage_groups), function(lineage) {
    x <- lineage_groups[[lineage]]

    data.frame(
      lineage = lineage,
      n_total = nrow(x),
      n_dt_available = sum(!is.na(x$doubling_time)),
      n_dt_missing = sum(is.na(x$doubling_time)),
      pct_dt_missing = round(
        mean(is.na(x$doubling_time)) * 100, 1
      )
    )
  })
)

rownames(dt_missing_by_lineage) <- NULL

# Display cancer types with the highest missingness first
dt_missing_by_lineage <- dt_missing_by_lineage[
  order(
    -dt_missing_by_lineage$pct_dt_missing,
    -dt_missing_by_lineage$n_total
  ),
]

cat("\n--- Doubling-time missingness by cancer type ---\n")
print(dt_missing_by_lineage, row.names = FALSE)

# Verify that group counts add up correctly
stopifnot(
  sum(dt_missing_by_lineage$n_total) == nrow(eda),
  sum(dt_missing_by_lineage$n_dt_available) ==
    sum(!is.na(eda$doubling_time))
)

# 9. Compare cell lines by doubling-time availability ---------------------

eda$dt_status <- factor(
  ifelse(
    is.na(eda$doubling_time),
    "Missing",
    "Available"
  ),
  levels = c("Available", "Missing")
)

compare_vars <- c("auc_irinotecan", "slfn11")

dt_comparison <- do.call(
  rbind,
  lapply(compare_vars, function(v) {
    do.call(
      rbind,
      lapply(levels(eda$dt_status), function(g) {

        x <- eda[eda$dt_status == g, v]
        x <- x[!is.na(x)]

        data.frame(
          variable = v,
          dt_status = g,
          n = length(x),
          mean = mean(x),
          sd = sd(x),
          median = median(x),
          q1 = unname(quantile(x, 0.25)),
          q3 = unname(quantile(x, 0.75)),
          min = min(x),
          max = max(x)
        )
      })
    )
  })
)

rownames(dt_comparison) <- NULL

cat("\n--- AUC and SLFN11 by doubling-time availability ---\n")
print(dt_comparison, digits = 4, row.names = FALSE)

# 10. Save EDA tables -----------------------------------------------------

eda_output <- "report/eda"
dir.create(eda_output, recursive = TRUE, showWarnings = FALSE)

write.csv(
  dt_missing_by_lineage,
  file.path(eda_output, "doubling_time_missingness_by_lineage.csv"),
  row.names = FALSE
)

write.csv(
  dt_comparison,
  file.path(eda_output, "auc_slfn11_by_doubling_time_availability.csv"),
  row.names = FALSE
)

# 11. Boxplots comparing the two groups -----------------------------------

png(
  file.path(eda_output, "auc_slfn11_by_doubling_time_availability.png"),
  width = 1800,
  height = 900,
  res = 150
)

par(mfrow = c(1, 2), mar = c(5, 5, 4, 1))

group_labels <- paste0(
  levels(eda$dt_status),
  "\n(n = ",
  as.integer(table(eda$dt_status)),
  ")"
)

boxplot(
  auc_irinotecan ~ dt_status,
  data = eda,
  names = group_labels,
  col = c("#80B1D3", "#FDB462"),
  main = "Irinotecan AUC",
  xlab = "Doubling time",
  ylab = "AUC (lower = greater sensitivity)"
)

boxplot(
  slfn11 ~ dt_status,
  data = eda,
  names = group_labels,
  col = c("#80B1D3", "#FDB462"),
  main = "SLFN11 expression",
  xlab = "Doubling time",
  ylab = "SLFN11 expression"
)

dev.off()

cat("\nEDA tables and plots saved to:", eda_output, "\n")

# 12. Summary statistics for the three continuous variables ---------------

continuous_vars <- c("auc_irinotecan", "slfn11", "doubling_time")

continuous_summary <- do.call(
  rbind,
  lapply(continuous_vars, function(v) {

    x <- eda[[v]]
    observed <- x[!is.na(x)]

    data.frame(
      variable = v,
      n_available = length(observed),
      n_missing = sum(is.na(x)),
      mean = mean(observed),
      sd = sd(observed),
      median = median(observed),
      q1 = unname(quantile(observed, 0.25)),
      q3 = unname(quantile(observed, 0.75)),
      min = min(observed),
      max = max(observed)
    )
  })
)

cat("\n--- Continuous-variable summary ---\n")
print(continuous_summary, digits = 4, row.names = FALSE)

write.csv(
  continuous_summary,
  file.path(eda_output, "continuous_variable_summary.csv"),
  row.names = FALSE
)

# 13. Histograms ----------------------------------------------------------

plot_titles <- c(
  "Irinotecan AUC",
  "SLFN11 expression",
  "Doubling time"
)

axis_labels <- c(
  "AUC (lower = greater sensitivity)",
  "SLFN11 expression",
  "Doubling time (source units)"
)

plot_colors <- c("#80B1D3", "#B3DE69", "#FDB462")

png(
  file.path(eda_output, "continuous_variable_histograms.png"),
  width = 2400,
  height = 900,
  res = 150
)

par(mfrow = c(1, 3), mar = c(5, 5, 4, 1))

for (i in seq_along(continuous_vars)) {

  x <- eda[[continuous_vars[i]]]
  x <- x[!is.na(x)]

  hist(
    x,
    breaks = 25,
    col = plot_colors[i],
    border = "white",
    main = paste0(plot_titles[i], "\n(n = ", length(x), ")"),
    xlab = axis_labels[i],
    ylab = "Number of cell lines"
  )
}

dev.off()

# 14. Flag values for review; do not remove any rows -----------------------

range_flags <- data.frame(
  check = c(
    "AUC outside 0-1: review against source definition",
    "Negative SLFN11 expression",
    "Non-positive doubling time",
    "Non-finite observed values in continuous variables"
  ),
  n_flagged = c(
    sum(
      eda$auc_irinotecan < 0 | eda$auc_irinotecan > 1,
      na.rm = TRUE
    ),
    sum(eda$slfn11 < 0, na.rm = TRUE),
    sum(eda$doubling_time <= 0, na.rm = TRUE),
    sum(vapply(
      eda[continuous_vars],
      function(x) sum(!is.na(x) & !is.finite(x)),
      numeric(1)
    ))
  )
)

cat("\n--- Value-range checks ---\n")
print(range_flags, row.names = FALSE)

write.csv(
  range_flags,
  file.path(eda_output, "value_range_checks.csv"),
  row.names = FALSE
)

# 15. Number of cell lines by cancer type ---------------------------------

lineage_counts <- as.data.frame(
  table(eda$lineage_raw),
  stringsAsFactors = FALSE
)

names(lineage_counts) <- c("lineage", "n")

# Ascending order: the largest group appears at the top
# of the horizontal bar chart
lineage_counts <- lineage_counts[
  order(lineage_counts$n, lineage_counts$lineage),
]

cat("\n--- Cell lines per cancer type ---\n")
print(
  lineage_counts[order(-lineage_counts$n), ],
  row.names = FALSE
)

write.csv(
  lineage_counts,
  file.path(eda_output, "cell_lines_per_lineage.csv"),
  row.names = FALSE
)

png(
  file.path(eda_output, "cell_lines_per_lineage.png"),
  width = 1800,
  height = 1500,
  res = 150
)

par(mar = c(5, 15, 4, 3))

bar_positions <- barplot(
  lineage_counts$n,
  names.arg = lineage_counts$lineage,
  horiz = TRUE,
  las = 1,
  col = "#80B1D3",
  border = NA,
  xlim = c(0, max(lineage_counts$n) * 1.18),
  xlab = "Number of cell lines",
  main = paste0("Cell lines by cancer type (n = ", nrow(eda), ")"),
  cex.names = 0.8
)

text(
  x = lineage_counts$n,
  y = bar_positions,
  labels = lineage_counts$n,
  pos = 4,
  cex = 0.8
)

dev.off()


# 16. SLFN11 expression by cancer type ------------------------------------

# Order cancer types by median SLFN11 expression
lineage_medians <- tapply(
  eda$slfn11,
  eda$lineage_raw,
  median
)

lineage_order <- names(sort(lineage_medians))

plot_data <- eda
plot_data$lineage_plot <- factor(
  plot_data$lineage_raw,
  levels = lineage_order
)

lineage_n <- table(plot_data$lineage_plot)

lineage_labels <- paste0(
  lineage_order,
  " (n = ",
  as.integer(lineage_n),
  ")"
)

png(
  file.path(eda_output, "slfn11_by_lineage.png"),
  width = 1800,
  height = 1500,
  res = 150
)

par(mar = c(5, 17, 4, 2))

boxplot(
  slfn11 ~ lineage_plot,
  data = plot_data,
  horizontal = TRUE,
  las = 1,
  names = lineage_labels,
  col = "#B3DE69",
  border = "#555555",
  outline = FALSE,
  xlab = "SLFN11 expression",
  ylab = "",
  main = "SLFN11 expression by cancer type",
  cex.axis = 0.75
)

# Add all observations, including points beyond the boxplot whiskers
set.seed(221)

stripchart(
  slfn11 ~ lineage_plot,
  data = plot_data,
  method = "jitter",
  jitter = 0.15,
  vertical = FALSE,
  add = TRUE,
  pch = 16,
  cex = 0.4,
  col = adjustcolor("black", alpha.f = 0.35)
)

dev.off()

# 17. SLFN11 expression versus doubling time -------------------------------

dt_data <- eda[!is.na(eda$doubling_time), ]

png(
  file.path(eda_output, "slfn11_vs_doubling_time.png"),
  width = 1500,
  height = 1100,
  res = 150
)

par(mar = c(5, 5, 4, 2))

plot(
  dt_data$slfn11,
  dt_data$doubling_time,
  pch = 16,
  col = adjustcolor("#377EB8", alpha.f = 0.45),
  xlab = "SLFN11 expression",
  ylab = "Doubling time (source units)",
  main = paste0(
    "SLFN11 versus doubling time (n = ",
    nrow(dt_data), ")"
  )
)

dev.off()

# 18. Check lineage labels without changing the original data -------------

lineage_labels_check <- data.frame(
  original = sort(unique(eda$lineage_raw)),
  stringsAsFactors = FALSE
)

lineage_labels_check$normalized <- tolower(
  trimws(lineage_labels_check$original)
)

cat("\n--- Lineage labels with leading/trailing spaces ---\n")
print(
  subset(
    lineage_labels_check,
    original != trimws(original)
  ),
  row.names = FALSE
)

same_label <- duplicated(lineage_labels_check$normalized) |
  duplicated(lineage_labels_check$normalized, fromLast = TRUE)

cat("\n--- Labels differing only by case or surrounding spaces ---\n")
print(lineage_labels_check[same_label, ], row.names = FALSE)

cat("\n--- Blank lineage labels ---\n")
print(sum(trimws(eda$lineage_raw) == ""))


# 19. List records for review; do not exclude them -------------------------

review_cols <- c(
  "ModelID", "cell_line_name", "lineage_raw",
  "primary_disease", "subtype",
  "auc_irinotecan", "slfn11", "doubling_time"
)

cat("\n--- Fibroblast record: review study eligibility ---\n")
print(
  eda[eda$lineage_raw == "Fibroblast", review_cols],
  row.names = FALSE
)

# Show the ten largest observed doubling times
largest_dt <- dt_data[
  order(dt_data$doubling_time, decreasing = TRUE),
  review_cols
]

cat("\n--- Ten largest doubling times: review, not automatic exclusion ---\n")
print(head(largest_dt, 10), row.names = FALSE)

write.csv(
  head(largest_dt, 10),
  file.path(eda_output, "largest_doubling_times_for_review.csv"),
  row.names = FALSE
)

# 20. Main relationship: SLFN11 versus irinotecan AUC ----------------------

png(
  file.path(eda_output, "slfn11_vs_irinotecan_auc.png"),
  width = 1500,
  height = 1100,
  res = 150
)

par(mar = c(5, 5, 4, 2))

plot(
  eda$slfn11,
  eda$auc_irinotecan,
  pch = 16,
  col = adjustcolor("#377EB8", alpha.f = 0.35),
  xlab = "SLFN11 expression",
  ylab = "Irinotecan AUC (lower = greater sensitivity)",
  main = paste0("SLFN11 versus irinotecan AUC (n = ", nrow(eda), ")")
)

# Unadjusted straight-line summary
abline(
  lm(auc_irinotecan ~ slfn11, data = eda),
  col = "#D95F02",
  lwd = 2
)

# Exploratory smooth curve
lines(
  lowess(eda$slfn11, eda$auc_irinotecan, f = 2 / 3),
  col = "#1B9E77",
  lwd = 2
)

legend(
  "topright",
  legend = c("Unadjusted linear fit", "LOWESS"),
  col = c("#D95F02", "#1B9E77"),
  lwd = 2,
  bty = "n"
)

dev.off()

# 21. Irinotecan AUC by cancer type ---------------------------------------

png(
  file.path(eda_output, "irinotecan_auc_by_lineage.png"),
  width = 1800,
  height = 1500,
  res = 150
)

par(mar = c(5, 17, 4, 2))

boxplot(
  auc_irinotecan ~ lineage_plot,
  data = plot_data,
  horizontal = TRUE,
  las = 1,
  names = lineage_labels,
  col = "#80B1D3",
  border = "#555555",
  outline = FALSE,
  xlab = "Irinotecan AUC (lower = greater sensitivity)",
  ylab = "",
  main = "Irinotecan AUC by cancer type",
  cex.axis = 0.75
)

set.seed(221)

stripchart(
  auc_irinotecan ~ lineage_plot,
  data = plot_data,
  method = "jitter",
  jitter = 0.15,
  vertical = FALSE,
  add = TRUE,
  pch = 16,
  cex = 0.4,
  col = adjustcolor("black", alpha.f = 0.35)
)

dev.off()

# 22. Summarize SLFN11 and AUC by cancer type ------------------------------

lineage_summary <- do.call(
  rbind,
  lapply(lineage_order, function(g) {

    x <- eda[eda$lineage_raw == g, ]

    data.frame(
      lineage = g,
      n = nrow(x),
      slfn11_mean = mean(x$slfn11),
      slfn11_median = median(x$slfn11),
      auc_mean = mean(x$auc_irinotecan),
      auc_median = median(x$auc_irinotecan),
      auc_q1 = unname(quantile(x$auc_irinotecan, 0.25)),
      auc_q3 = unname(quantile(x$auc_irinotecan, 0.75))
    )
  })
)

cat("\n--- SLFN11 and AUC summary by cancer type ---\n")
print(lineage_summary, digits = 4, row.names = FALSE)

write.csv(
  lineage_summary,
  file.path(eda_output, "slfn11_auc_summary_by_lineage.csv"),
  row.names = FALSE
)

# 23. SLFN11-AUC scatterplots within cancer types -------------------------

# Display threshold only; do not change the analysis dataset
min_n_display <- 20

lineage_sizes <- sort(
  table(eda$lineage_raw),
  decreasing = TRUE
)

selected_lineages <- names(
  lineage_sizes[lineage_sizes >= min_n_display]
)

# Use identical axes across all panels
x_limits <- range(eda$slfn11)
y_limits <- range(eda$auc_irinotecan)

# Six panels per image
panels_per_page <- 6
n_pages <- ceiling(length(selected_lineages) / panels_per_page)

for (page in seq_len(n_pages)) {

  first <- (page - 1) * panels_per_page + 1
  last <- min(page * panels_per_page, length(selected_lineages))

  page_lineages <- selected_lineages[first:last]

  png(
    file.path(
      eda_output,
      sprintf("slfn11_auc_by_lineage_page_%02d.png", page)
    ),
    width = 2100,
    height = 1500,
    res = 150
  )

  par(
    mfrow = c(2, 3),
    mar = c(4, 4, 3, 1),
    oma = c(0, 0, 3, 0)
  )

  for (g in page_lineages) {

    d <- eda[eda$lineage_raw == g, ]

    plot(
      d$slfn11,
      d$auc_irinotecan,
      xlim = x_limits,
      ylim = y_limits,
      pch = 16,
      col = adjustcolor("#377EB8", alpha.f = 0.55),
      xlab = "SLFN11 expression",
      ylab = "Irinotecan AUC",
      main = paste0(g, " (n = ", nrow(d), ")"),
      cex.main = 0.95
    )

    if (length(unique(d$slfn11)) >= 2) {

      fit <- lm(auc_irinotecan ~ slfn11, data = d)

      x_grid <- seq(
        min(d$slfn11),
        max(d$slfn11),
        length.out = 100
      )

      lines(
        x_grid,
        predict(fit, newdata = data.frame(slfn11 = x_grid)),
        col = "#D95F02",
        lwd = 2
      )
    }
  }

  # Fill unused panels on the final page
  if (length(page_lineages) < panels_per_page) {
    for (i in seq_len(panels_per_page - length(page_lineages))) {
      plot.new()
    }
  }

  mtext(
    "Within-lineage patterns: exploratory linear fits",
    outer = TRUE,
    cex = 1.2
  )

  dev.off()
}

# 24. Doubling time versus irinotecan AUC ---------------------------------

png(
  file.path(eda_output, "doubling_time_vs_irinotecan_auc.png"),
  width = 1500,
  height = 1100,
  res = 150
)

par(mar = c(5, 5, 4, 2))

plot(
  dt_data$doubling_time,
  dt_data$auc_irinotecan,
  pch = 16,
  col = adjustcolor("#377EB8", alpha.f = 0.4),
  xlab = "Doubling time (source units)",
  ylab = "Irinotecan AUC (lower = greater sensitivity)",
  main = paste0(
    "Doubling time versus irinotecan AUC (n = ",
    nrow(dt_data), ")"
  )
)

lines(
  lowess(dt_data$doubling_time, dt_data$auc_irinotecan),
  col = "#D95F02",
  lwd = 2
)

dev.off()


# 25. Cancer-type composition by doubling-time availability ---------------

composition <- dt_missing_by_lineage[
  , c("lineage", "n_total", "n_dt_available", "n_dt_missing")
]

# Each percentage uses its own group's total as the denominator
composition$pct_all <- round(
  100 * composition$n_total / sum(composition$n_total), 1
)

composition$pct_available <- round(
  100 * composition$n_dt_available /
    sum(composition$n_dt_available), 1
)

composition$pct_missing <- round(
  100 * composition$n_dt_missing /
    sum(composition$n_dt_missing), 1
)

composition <- composition[order(-composition$n_total), ]

cat("\n--- Cancer-type composition within each sample ---\n")
print(composition, row.names = FALSE)

write.csv(
  composition,
  file.path(eda_output, "lineage_composition_by_dt_availability.csv"),
  row.names = FALSE
)

# Check records explicitly annotated as non-cancerous
non_cancer <- eda[
  !is.na(eda$primary_disease) &
    grepl("non-cancer", eda$primary_disease, ignore.case = TRUE),
]

print(non_cancer[
  , c("ModelID", "cell_line_name", "lineage_raw", "primary_disease")
])

# # List all primary disease categories
# sort(unique(eda$primary_disease))

# # Count cell lines by primary disease
# sort(table(eda$primary_disease), decreasing = TRUE)
# Review potentially non-malignant or non-invasive diagnoses

# review_diseases <- c(
#   "Non-Cancerous",
#   "Intraductal Papillary Neoplasm of the Bile Duct",
#   "Intracholecystic Papillary Neoplasm",
#   "Meningothelial Tumor",
#   "Breast Ductal Carcinoma In Situ"
# )

# review_cells <- eda[
#   eda$primary_disease %in% review_diseases,
#   c(
#     "ModelID",
#     "cell_line_name",
#     "lineage_raw",
#     "primary_disease",
#     "subtype"
#   )
# ]

# print(review_cells, row.names = FALSE)
# cat("Number of records for review:", nrow(review_cells), "\n")