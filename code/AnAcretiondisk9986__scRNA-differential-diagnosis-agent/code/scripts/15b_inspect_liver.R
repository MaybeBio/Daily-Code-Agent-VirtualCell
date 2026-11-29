# Quick inspector for MacParland et al. 2018 HumanLiver.RData (BaderLab/HumanLiver)
proj_lib <- "D:/探索/r_lib"
if (dir.exists(proj_lib)) .libPaths(c(proj_lib, .libPaths()))
suppressPackageStartupMessages(library(Seurat))

rdata_files <- list.files("D:/探索/data/Liver_MacParland_GSE115469",
                          pattern = "\\.RData$", recursive = TRUE, full.names = TRUE)
cat("Found RData files:\n")
print(rdata_files)

env <- new.env()
for (f in rdata_files) {
  objs <- load(f, envir = env)
  cat("\nFile:", basename(f), "-> objects:", paste(objs, collapse = ", "), "\n")
  for (nm in objs) {
    o <- get(nm, envir = env)
    cat("  ", nm, "class:", paste(class(o), collapse = "/"), "\n")
    if (is.list(o) && !is.data.frame(o) && length(o) < 30) {
      cat("    names:", paste(names(o), collapse = ", "), "\n")
    }
    if (inherits(o, "Seurat") || "seurat" %in% tolower(class(o))) {
      cat("    Seurat slots:", paste(slotNames(o), collapse = ", "), "\n")
      if ("meta.data" %in% slotNames(o)) {
        md <- slot(o, "meta.data")
        cat("    meta.data dims:", nrow(md), "x", ncol(md), "| cols:", paste(colnames(md), collapse = ", "), "\n")
        for (cn in colnames(md)) {
          if (is.factor(md[[cn]]) || is.character(md[[cn]])) {
            u <- unique(as.character(md[[cn]]))
            if (length(u) <= 30) {
              cat("      ", cn, "(", length(u), "):", paste(head(u, 22), collapse = " | "), "\n")
            }
          }
        }
      }
      if ("raw.data" %in% slotNames(o)) {
        rd <- slot(o, "raw.data")
        cat("    raw.data dim:", paste(dim(rd), collapse = " x "), "class:", class(rd)[1], "\n")
      }
      if ("ident" %in% slotNames(o)) {
        cat("    ident table:\n")
        print(table(slot(o, "ident")))
      }
    }
  }
}
