# Downgrade ggplot2 to 3.5.2 (Seurat 6.0.0 DotPlot/DoHeatmap are incompatible with ggplot2 4.x)
lib <- .libPaths()[1]
cat("lib:", lib, "\n")

# check current dependents' declared requirements
for (p in c("patchwork", "cowplot", "ggrepel", "ggridges", "sctransform", "uwot")) {
  d <- tryCatch(packageDescription(p), error = function(e) NULL)
  if (!is.null(d)) {
    cat(p, d[["Version"]], "| Depends:", d[["Depends"]], "| Imports(gg):",
        grep("ggplot2", strsplit(d[["Imports"]], ",")[[1]], value = TRUE), "\n")
  }
}

zip <- "D:/探索/data/ggplot2_3.5.2.zip"
if (!file.exists(zip)) {
  utils::download.file(
    "https://packagemanager.posit.co/cran/2025-09-01/bin/windows/contrib/4.5/ggplot2_3.5.2.zip",
    zip, mode = "wb", quiet = FALSE)
}
cat("zip size:", file.size(zip), "\n")
install.packages(zip, repos = NULL, type = "binary", lib = lib, INSTALL_opts = "--no-multiarch")
cat("installed ggplot2:", as.character(packageVersion("ggplot2")), "\n")

# verify Seurat plots
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })
cat("ggplot2 loaded:", as.character(packageVersion("ggplot2")), "\n")
pbmc <- readRDS("D:/探索/results/pbmc3k_seurat.rds")
genes <- intersect(c("IL7R", "CD14", "MS4A1", "CD8A", "GNLY", "FCER1A", "PPBP", "CD3D"), rownames(pbmc))
ok1 <- tryCatch({
  png("D:/探索/results/canonical_markers_dotplot.png", width = 1400, height = 520, res = 125, type = "cairo")
  print(DotPlot(pbmc, features = genes, group.by = "seurat_clusters") + RotatedAxis() +
          ggtitle("Canonical PBMC markers"))
  dev.off(); TRUE
}, error = function(e) { try(dev.off(), silent = TRUE); cat("dotplot FAIL:", conditionMessage(e), "\n"); FALSE })
cat("dotplot ok:", ok1, "\n")
ok2 <- tryCatch({
  top5 <- read.csv("D:/探索/results/markers_top20_by_cluster.csv")
  top5 <- top5[top5$rank_in_cluster <= 5, ]
  png("D:/探索/results/top5_markers_heatmap.png", width = 1200, height = 1000, res = 130, type = "cairo")
  print(DoHeatmap(pbmc, features = unique(top5$gene), size = 3, draw.lines = FALSE))
  dev.off(); TRUE
}, error = function(e) { try(dev.off(), silent = TRUE); cat("heatmap FAIL:", conditionMessage(e), "\n"); FALSE })
cat("heatmap ok:", ok2, "\n")
