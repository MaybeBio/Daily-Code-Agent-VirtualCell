# Install Seurat and helper packages into the writable user library
repos <- "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"
options(repos = c(CRAN = repos), install.packages.check.source = "no")
lib <- .libPaths()[1]
cat("install lib:", lib, "\n")
cat("R:", R.version.string, "\n")

pkgs <- c("Seurat", "openxlsx", "hdf5r", "presto", "R.utils")
for (p in pkgs) {
  cat("\n=== installing:", p, "===\n")
  ok <- tryCatch({
    install.packages(p, lib = lib, type = "binary", dependencies = c("Depends", "Imports", "LinkingTo"),
                     quiet = FALSE, INSTALL_opts = "--no-multiarch")
    TRUE
  }, error = function(e) { cat("ERROR:", conditionMessage(e), "\n"); FALSE })
  cat("install", p, "returned:", ok, "\n")
}

cat("\n=== verify ===\n")
for (p in pkgs) {
  cat(sprintf("%-14s %s\n", p, if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "MISSING"))
}
