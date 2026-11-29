# Probe R environment: writability, network, mirrors
cat("R.version:", R.version.string, "\n")
cat("libPaths:\n"); cat(.libPaths(), sep = "\n"); cat("\n")
for (p in .libPaths()) {
  cat(sprintf("write_access=%s  exists=%s  %s\n", file.access(p, 2) == 0, dir.exists(p), p))
}
cat("R_LIBS_USER:", Sys.getenv("R_LIBS_USER"), "\n")
cat("locale:", Sys.getlocale(), "\n")

# CRAN mirror reachability
repos <- c(
  tuna    = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/",
  ustc    = "https://mirrors.ustc.edu.cn/CRAN/",
  cran    = "https://cloud.r-project.org/"
)
for (nm in names(repos)) {
  ok <- tryCatch({
    con <- url(paste0(repos[[nm]], "src/contrib/PACKAGES.gz"), open = "rb", timeout = 15)
    close(con)
    TRUE
  }, error = function(e) FALSE, warning = function(w) FALSE)
  cat(sprintf("mirror %-6s %s  %s\n", nm, if (ok) "OK" else "FAIL", repos[[nm]]))
}

# package availability on CRAN
av <- tryCatch(available.packages(repos = repos[["tuna"]], type = "win.binary")[, "Version", drop = FALSE],
               error = function(e) NULL)
if (!is.null(av)) {
  for (p in c("Seurat", "SeuratObject", "hdf5r", "openxlsx", "data.table", "Matrix", "Rcpp", "patchwork", "presto")) {
    cat(sprintf("CRAN %-14s %s\n", p, if (p %in% rownames(av)) av[p, 1] else "NOT FOUND"))
  }
}
