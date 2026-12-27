#!/usr/bin/env Rscript
# Export Seurat / SingleCellExperiment / dgCMatrix .rds(.gz) to MTX + TSV + CSV
suppressPackageStartupMessages({
  library(Matrix)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: export_rds.R <input.rds[.gz]> <out_dir>")
in_path <- args[1]
out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

obj <- tryCatch(
  readRDS(in_path),
  error = function(e1) {
    tryCatch({
      con <- gzcon(gzfile(in_path, "rb"))
      on.exit(close(con), add = TRUE)
      readRDS(con)
    }, error = function(e2) {
      # Decompress once to temp file and readRDS
      tf <- tempfile(fileext = ".rds")
      on.exit(unlink(tf), add = TRUE)
      system2("pigz", c("-dc", in_path), stdout = tf)
      readRDS(tf)
    })
  }
)

mat <- NULL
meta <- NULL

if (inherits(obj, "Seurat")) {
  suppressPackageStartupMessages(library(SeuratObject))
  meta <- obj@meta.data
  meta$barcode <- rownames(meta)
  assay_name <- if ("RNA" %in% names(obj@assays)) "RNA" else names(obj@assays)[1]
  a <- obj@assays[[assay_name]]
  if (inherits(a, "Assay5")) {
    # Seurat v5 Assay5
    lyrs <- Layers(a)
    if ("counts" %in% lyrs) {
      mat <- LayerData(a, layer = "counts")
    } else {
      clyrs <- grep("^counts", lyrs, value = TRUE)
      if (length(clyrs) == 1) {
        mat <- LayerData(a, layer = clyrs[1])
      } else if (length(clyrs) > 1) {
        a <- JoinLayers(a)
        mat <- LayerData(a, layer = "counts")
      } else {
        mat <- LayerData(a, layer = lyrs[1])
      }
    }
  } else {
    mat <- slot(a, "counts")
    if (length(mat) == 0 || nrow(mat) == 0) mat <- slot(a, "data")
  }
} else if (inherits(obj, "SingleCellExperiment")) {
  meta <- as.data.frame(obj@colData)
  meta$barcode <- rownames(meta)
  ad <- obj@assays@data
  if ("counts" %in% names(ad)) {
    mat <- ad[["counts"]]
  } else {
    mat <- ad[[1]]
  }
} else if (inherits(obj, "dgCMatrix") || is.matrix(obj)) {
  mat <- as(obj, "dgCMatrix")
  meta <- data.frame(barcode = colnames(mat))
} else {
  stop(paste("Unsupported RDS class:", paste(class(obj), collapse = ",")))
}

if (!inherits(mat, "dgCMatrix")) mat <- as(mat, "dgCMatrix")
writeMM(mat, file.path(out_dir, "counts.mtx"))
writeLines(rownames(mat), file.path(out_dir, "features.tsv"))
writeLines(colnames(mat), file.path(out_dir, "barcodes.tsv"))
write.csv(meta, file.path(out_dir, "metadata.csv"), row.names = FALSE)
cat(sprintf("EXPORTED %s -> %d genes x %d cells\n", basename(in_path), nrow(mat), ncol(mat)))
