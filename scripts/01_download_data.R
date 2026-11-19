# 01_download_data.R
# Owner:
# Purpose: Fetch raw DepMap files into data/raw/
#
# DepMap release version: [FILL IN]
# Portal: https://depmap.org/portal/data_page/
#
# Files are large and gitignored. Each group member runs this once.

library(here)

dir.create(here("data", "raw"), recursive = TRUE, showWarnings = FALSE)
dir.create(here("data", "processed"), recursive = TRUE, showWarnings = FALSE)

# Download from the portal and place in data/raw/:
#   - PRISM drug sensitivity        -> [filename]
#   - Gene expression (log2 TPM+1)  -> [filename]
#   - Cell line / model metadata    -> [filename]
#
# If direct URLs are available, record them here so the fetch is reproducible:
# download.file(url = "...", destfile = here("data", "raw", "..."))

# Record exactly what was used. This is what makes the replication checkable.
# writeLines(
#   c("DepMap release: ...",
#     "Downloaded: <date>",
#     "Files: ..."),
#   here("data", "raw", "PROVENANCE.txt")
# )
