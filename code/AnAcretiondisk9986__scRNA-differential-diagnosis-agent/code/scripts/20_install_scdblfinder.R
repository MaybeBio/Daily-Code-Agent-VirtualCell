# ============================================================
# 20_install_scdblfinder.R
# Safely install Bioconductor `scDblFinder` (+ `bluster`) into
# isolated project library D:/探索/r_lib WITHOUT ever upgrading
# or shadowing global ggplot2 3.5.2 (Seurat 6.0 invariant).
# ============================================================
proj_lib <- "D:/探索/r_lib"
dir.create(proj_lib, showWarnings = FALSE, recursive = TRUE)
.libPaths(c(proj_lib, .libPaths()))

options(timeout = 600)
gg_before <- as.character(packageVersion("ggplot2"))
cat("ggplot2 before install:", gg_before, "\n")
cat("make:", Sys.which("make"), "| g++:", Sys.which("g++"), "\n")

if (!requireNamespace("bluster", quietly = TRUE)) {
  cat("Trying Windows binary of 'bluster' from bioc.r-universe.dev...\n")
  tryCatch({
    install.packages(
      "bluster",
      lib = proj_lib,
      repos = c(biocuniv = "https://bioc.r-universe.dev",
                CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"),
      type = "win.binary",
      dependencies = FALSE
    )
  }, error = function(e) cat("bioc.r-universe.dev binary attempt failed:", conditionMessage(e), "\n"))
}

if (!requireNamespace("bluster", quietly = TRUE)) {
  cat("Trying source install of 'bluster' from Bioconductor 3.22...\n")
  BiocManager::install(
    "bluster",
    lib = proj_lib,
    update = FALSE,
    ask = FALSE,
    type = "source",
    INSTALL_opts = "--no-multiarch"
  )
}

if (!requireNamespace("scDblFinder", quietly = TRUE)) {
  BiocManager::install(
    "scDblFinder",
    lib = proj_lib,
    update = FALSE,
    ask = FALSE,
    type = "binary",
    INSTALL_opts = "--no-multiarch"
  )
}

# Safety check: never allow a newer ggplot2 copy inside project-local r_lib
gg_local <- file.path(proj_lib, "ggplot2")
if (dir.exists(gg_local)) {
  cat("Removing shadowed ggplot2 from project-local r_lib to preserve global 3.5.2...\n")
  unlink(gg_local, recursive = TRUE, force = TRUE)
}

cat("\n=== Post-install Verification ===\n")
for (p in c("ggplot2", "Seurat", "SingleCellExperiment", "bluster", "scDblFinder", "xgboost")) {
  ok <- requireNamespace(p, quietly = TRUE)
  ver <- if (ok) as.character(packageVersion(p)) else "MISSING"
  cat(sprintf("  %-22s: %s\n", p, ver))
}
stopifnot(as.character(packageVersion("ggplot2")) == "3.5.2")
stopifnot(requireNamespace("scDblFinder", quietly = TRUE))
cat("HARD INVARIANT VERIFIED: ggplot2 == 3.5.2 & scDblFinder LOADED!\n")
