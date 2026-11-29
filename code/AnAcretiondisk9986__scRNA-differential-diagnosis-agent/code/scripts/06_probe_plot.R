# Minimal probe: which ggplot combination renders under ggplot2 4.x
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })
pbmc <- readRDS("D:/探索/results/pbmc3k_seurat.rds")
cat("ggplot2:", as.character(packageVersion("ggplot2")), "\n")
genes <- c("IL7R","CD14","MS4A1","CD8A","GNLY","FCER1A","PPBP","CD3D")
genes <- intersect(genes, rownames(pbmc))

try_plot <- function(label, f, file) {
  cat("\n---", label, "---\n")
  r <- tryCatch({
    png(file, width = 1200, height = 500, res = 120, type = "cairo")
    print(f())
    dev.off()
    TRUE
  }, error = function(e) { try(dev.off(), silent = TRUE); cat("FAIL:", conditionMessage(e), "\n"); FALSE })
  cat(if (r) "OK" else "NO", "\n")
}

d <- DotPlot(pbmc, features = genes, group.by = "seurat_clusters")
cat("A class:", paste(class(d), collapse = ","), "\n")
try_plot("A raw dotplot", function() d, "D:/探索/results/t_A.png")

try_plot("B dotplot + theme", function() DotPlot(pbmc, features = genes, group.by = "seurat_clusters") +
           theme(axis.text.x = element_text(angle = 45, hjust = 1)), "D:/探索/results/t_B.png")

try_plot("C heatmap", function() DoHeatmap(pbmc, features = genes, size = 3, draw.lines = FALSE),
         "D:/探索/results/t_C.png")

try_plot("D dimplot", function() DimPlot(pbmc, reduction = "umap", label = TRUE),
         "D:/探索/results/t_D.png")

try_plot("E dotplot split by ident", function() DotPlot(pbmc, features = genes),
         "D:/探索/results/t_E.png")
cat("\nfile sizes:\n")
for (f in c("t_A.png","t_B.png","t_C.png","t_D.png","t_E.png")) {
  p <- file.path("D:/探索/results", f)
  cat(f, if (file.exists(p)) file.size(p) else NA, "\n")
}
