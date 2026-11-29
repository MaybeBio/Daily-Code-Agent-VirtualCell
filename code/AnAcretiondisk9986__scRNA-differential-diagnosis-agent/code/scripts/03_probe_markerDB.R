# Inspect structure of CellMarker 2.0 xlsx and PanglaoDB tsv
suppressPackageStartupMessages(library(openxlsx))

cm_file <- "D:/探索/data/CellMarker/Cell_marker_Human.xlsx"
cat("=== CellMarker sheets ===\n")
cat(getSheetNames(cm_file), sep = "\n"); cat("\n")

cat("\n=== CellMarker head (first 4 rows, all cols) ===\n")
cm_raw <- read.xlsx(cm_file, sheet = 1, startRow = 1, colNames = FALSE, skipEmptyRows = FALSE)
cat("dim:", paste(dim(cm_raw), collapse = " x "), "\n")
print(head(cm_raw, 4))

cat("\n=== CellMarker read with colNames=TRUE (guess header row) ===\n")
for (hr in c(1, 2, 4, 5)) {
  x <- tryCatch(read.xlsx(cm_file, sheet = 1, startRow = hr, colNames = TRUE, skipEmptyRows = TRUE),
                error = function(e) NULL)
  if (!is.null(x)) {
    cat("--- startRow", hr, "dim:", paste(dim(x), collapse = " x "), "---\n")
    cat("cols:", paste(colnames(x), collapse = " | "), "\n\n")
  }
}

p <- "D:/探索/data/PanglaoDB/PanglaoDB_markers_27_Mar_2020.tsv.gz"
cat("=== PanglaoDB ===\n")
pd <- read.delim(gzfile(p), stringsAsFactors = FALSE, check.names = FALSE)
cat("dim:", paste(dim(pd), collapse = " x "), "\n")
cat("cols:", paste(colnames(pd), collapse = " | "), "\n")
print(head(pd, 3))
cat("\nspecies table:\n"); print(table(pd[[1]]))
