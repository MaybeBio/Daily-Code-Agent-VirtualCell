# ============================================================
# 14_install_scrnaseq.R
# Safely install Bioconductor `scRNAseq` (+ SingleCellExperiment)
# into isolated project library D:/探索/r_lib WITHOUT touching
# global ggplot2 3.5.2 (required for Seurat 6.0 compatibility).
# ============================================================
proj_lib <- "D:/探索/r_lib"
dir.create(proj_lib, showWarnings = FALSE, recursive = TRUE)
.libPaths(c(proj_lib, .libPaths()))

options(timeout = 600)
repos <- c(
  BioCsoft = "https://bioconductor.org/packages/3.22/bioc",
  BioCann  = "https://bioconductor.org/packages/3.22/data/annotation",
  BioCexp  = "https://bioconductor.org/packages/3.22/data/experiment",
  CRAN     = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"
)

need <- setdiff(c("SingleCellExperiment", "scRNAseq"), rownames(installed.packages()))
cat("Packages needed:", paste(need, collapse = ", "), "\n")
if (length(need) > 0) {
  install.packages(need, lib = proj_lib, repos = repos, dependencies = NA)
}

cat("\n=== Post-install Verification ===\n")
for (p in c("ggplot2", "Seurat", "SingleR", "celldex", "SingleCellExperiment", "scRNAseq")) {
  ok <- p %in% rownames(installed.packages())
  ver <- if (ok) as.character(packageVersion(p)) else "MISSING"
  cat(sprintf("  %-22s: %s\n", p, ver))
}
if ("scRNAseq" %in% rownames(installed.packages())) {
  suppressPackageStartupMessages(library(scRNAseq))
  cat("\nscRNAseq available datasets (human sample):\n")
  ds <- tryCatch(surveyDatasets(), error = function(e) NULL)
  if (!is.null(ds)) {
    h <- ds[grepl("9606|human", as.character(ds$taxonomy), ignore.case = TRUE) |
            grepl("human", as.character(ds$title), ignore.case = TRUE), ]
    print(head(h[, intersect(c("name", "version", "title", "cells"), colnames(h))], 25))
  } else {
    print(head(ls("package:scRNAseq"), 30))
  }
}
