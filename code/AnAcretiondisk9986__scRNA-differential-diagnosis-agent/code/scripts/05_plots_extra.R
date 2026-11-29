# Extra figures from the saved object (dotplot + heatmap)
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(data.table)
})

base    <- "D:/探索"
out_dir <- file.path(base, "results")
pbmc <- readRDS(file.path(out_dir, "pbmc3k_seurat.rds"))
cat("loaded:", ncol(pbmc), "cells,", nrow(pbmc), "genes\n")

canonical <- c("IL7R", "CCR7", "CD14", "LYZ", "S100A8", "MS4A1", "CD8A", "CD8B",
               "FCGR3A", "MS4A7", "GNLY", "NKG7", "FCER1A", "CST3", "PPBP", "CD3D", "CD3E", "CD79A")
canonical <- intersect(canonical, rownames(pbmc))
cat("canonical present:", paste(canonical, collapse = ","), "\n")

# --- dotplot, several strategies ---
p <- tryCatch({
  DotPlot(pbmc, features = canonical, group.by = "seurat_clusters") + RotatedAxis()
}, error = function(e) { cat("strategy A failed:", conditionMessage(e), "\n"); NULL })
if (is.null(p)) {
  p <- tryCatch({
    DotPlot(pbmc, features = canonical) + RotatedAxis()
  }, error = function(e) { cat("strategy B failed:", conditionMessage(e), "\n"); NULL })
}
if (!is.null(p)) {
  cat("dotplot class:", paste(class(p), collapse = ","), "\n")
  png(file.path(out_dir, "canonical_markers_dotplot.png"), width = 1500, height = 550, res = 130, type = "cairo")
  print(p + ggtitle("Canonical PBMC markers by cluster"))
  dev.off()
  cat("dotplot written\n")
} else {
  cat("dotplot unavailable\n")
}

# --- heatmap of top 5 markers per cluster ---
top20 <- fread(file.path(out_dir, "markers_top20_by_cluster.csv"))
top5 <- top20[top20$rank_in_cluster <= 5]
genes <- unique(top5$gene)
cat("heatmap genes:", length(genes), "\n")
p2 <- tryCatch(DoHeatmap(pbmc, features = genes, size = 3, draw.lines = FALSE),
               error = function(e) { cat("heatmap failed:", conditionMessage(e), "\n"); NULL })
if (!is.null(p2)) {
  png(file.path(out_dir, "top5_markers_heatmap.png"), width = 1200, height = 1000, res = 130, type = "cairo")
  print(p2)
  dev.off()
  cat("heatmap written\n")
}

# --- UMAP with predicted cell type labels (annotation table) ---
ann <- fread(file.path(out_dir, "cluster_annotation_unified.csv"))
manual <- c(
  "0" = "T cells (naive/memory CD4)",
  "1" = "CD14+ Monocytes",
  "2" = "T cells (memory CD4)",
  "3" = "B cells",
  "4" = "CD8+ T cells",
  "5" = "FCGR3A+ Monocytes",
  "6" = "NK cells",
  "7" = "Dendritic cells",
  "8" = "Platelets"
)
lab <- manual[as.character(Idents(pbmc))]
lab <- unname(lab)
names(lab) <- colnames(pbmc)
pbmc$manual_annotation <- factor(lab, levels = manual)
p3 <- tryCatch(DimPlot(pbmc, reduction = "umap", group.by = "manual_annotation",
                       label = TRUE, repel = TRUE, label.size = 3) +
                 ggtitle("PBMC 3k annotation (classic markers + CellMarker/PanglaoDB)"),
               error = function(e) { cat("umap-annotation failed:", conditionMessage(e), "\n"); NULL })
if (!is.null(p3)) {
  png(file.path(out_dir, "UMAP_annotated.png"), width = 1250, height = 900, res = 130, type = "cairo")
  print(p3 + theme(legend.text = element_text(size = 7)))
  dev.off()
  cat("annotated UMAP written\n")
}
cat("DONE extra plots\n")
