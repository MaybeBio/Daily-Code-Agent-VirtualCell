# ============================================================
# 08_install_singler.R
# Install rlang (>=1.3.0) + celldex into project-local library D:/探索/r_lib
# so an open RStudio session locking global rlang.dll never blocks installation
# and global ggplot2 3.5.2 stays completely untouched.
# ============================================================
options(
  repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"),
  install.packages.check.source = "no",
  timeout = 300
)

proj_lib <- "D:/探索/r_lib"
dir.create(proj_lib, showWarnings = FALSE, recursive = TRUE)
.libPaths(c(proj_lib, .libPaths()))

cat("R:", R.version.string, "\n")
cat("libPaths:\n"); cat(.libPaths(), sep = "\n")

if (!file.exists(file.path(proj_lib, "rlang", "DESCRIPTION"))) {
  cat("Installing rlang 1.3.0 binary into project-local r_lib...\n")
  install.packages("rlang", lib = proj_lib, type = "binary", quiet = FALSE)
}

inst_all <- rownames(installed.packages())
if (!("SingleR" %in% inst_all)) {
  BiocManager::install("SingleR", lib = proj_lib, update = FALSE, ask = FALSE,
                       type = "binary", INSTALL_opts = "--no-multiarch")
}
if (!("scrapper" %in% inst_all)) {
  BiocManager::install("scrapper", lib = proj_lib, update = FALSE, ask = FALSE,
                       type = "binary", INSTALL_opts = "--no-multiarch")
}
if (!("celldex" %in% inst_all)) {
  BiocManager::install("celldex", lib = proj_lib, update = FALSE, ask = FALSE,
                       type = "both", INSTALL_opts = "--no-multiarch")
}

cat("\n=== Verification ===\n")
for (p in c("rlang", "SingleR", "celldex", "Seurat", "ggplot2")) {
  ver <- tryCatch(as.character(packageVersion(p)), error = function(e) "MISSING")
  cat(sprintf("%-12s %s\n", p, ver))
}
