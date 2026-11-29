# ============================================================
# Seurat standard pipeline on 10x PBMC 3k (2,700 PBMC)
# Steps: read sparse matrix -> QC -> normalize/cluster -> markers -> export
# ============================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(ggplot2)
})
options(future.globals.maxSize = 4 * 1024^3, Seurat.warn.v5 = FALSE)
set.seed(1234)

base     <- "D:/探索"
data_dir <- file.path(base, "data", "filtered_gene_bc_matrices", "hg19")
out_dir  <- file.path(base, "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out_dir, "clusters"), showWarnings = FALSE, recursive = TRUE)

cat("Seurat:", as.character(packageVersion("Seurat")), "| SeuratObject:", as.character(packageVersion("SeuratObject")), "\n")

# ---------- Step 1: read sparse matrix ----------
cat("\n[1/5] Read10X ...\n")
counts <- Read10X(data.dir = data_dir)
cat("matrix dim (genes x cells):", paste(dim(counts), collapse = " x "), "\n")
cat("cells:", ncol(counts), " genes:", nrow(counts), "\n")

pbmc <- CreateSeuratObject(counts = counts, project = "pbmc3k", min.cells = 3, min.features = 200)
cat("After min.cells=3 / min.features=200 -> cells:", ncol(pbmc), "genes:", nrow(pbmc), "\n")

# ---------- Step 2: QC filtering ----------
cat("\n[2/5] QC filtering ...\n")
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
qc_before <- data.frame(
  cell = colnames(pbmc),
  nCount_RNA = pbmc$nCount_RNA,
  nFeature_RNA = pbmc$nFeature_RNA,
  percent.mt = pbmc$percent.mt
)
fwrite(qc_before, file.path(out_dir, "QC_metrics_before_filter.csv"), bom = TRUE)

qc_stats <- function(x) c(n = length(x), min = min(x), q25 = quantile(x, .25),
                          median = median(x), mean = mean(x), q75 = quantile(x, .75), max = max(x))
summary_tbl <- rbind(
  nCount_RNA   = qc_stats(qc_before$nCount_RNA),
  nFeature_RNA = qc_stats(qc_before$nFeature_RNA),
  percent.mt   = qc_stats(qc_before$percent.mt)
)
fwrite(as.data.frame(summary_tbl), file.path(out_dir, "QC_summary_before_filter.csv"), row.names = TRUE, bom = TRUE)

# Standard PBMC 3k thresholds (Seurat tutorial): 200 < nFeature < 2500, percent.mt < 5
pbmc <- subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)
cat("After QC (nFeature 200-2500, percent.mt<5) -> cells:", ncol(pbmc), "genes:", nrow(pbmc), "\n")
fwrite(data.frame(cells_before = nrow(qc_before), cells_after = ncol(pbmc),
                  removed = nrow(qc_before) - ncol(pbmc)),
       file.path(out_dir, "QC_filter_counts.csv"), bom = TRUE)

# ---------- Step 3: normalize, HVG, scale, PCA, cluster ----------
cat("\n[3/5] Normalize / HVG / PCA / cluster / UMAP ...\n")
pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
top10 <- head(VariableFeatures(pbmc), 10)
cat("Top 10 variable features:", paste(top10, collapse = ", "), "\n")

pbmc <- ScaleData(pbmc, features = rownames(pbmc), verbose = FALSE)
pbmc <- RunPCA(pbmc, features = VariableFeatures(pbmc), npcs = 50, verbose = FALSE)

# elbow stats saved for reference
pca_sd <- Stdev(pbmc, reduction = "pca")
fwrite(data.frame(PC = seq_along(pca_sd), stdev = pca_sd), file.path(out_dir, "PCA_stdev.csv"), bom = TRUE)

pbmc <- FindNeighbors(pbmc, dims = 1:10, verbose = FALSE)
pbmc <- FindClusters(pbmc, resolution = 0.5, verbose = FALSE)
pbmc <- RunUMAP(pbmc, dims = 1:10, verbose = FALSE)

n_clusters <- length(levels(Idents(pbmc)))
cat("clusters (resolution 0.5):", n_clusters, "\n")
print(table(Idents(pbmc)))

cluster_counts <- as.data.frame(table(cluster = Idents(pbmc)))
colnames(cluster_counts) <- c("cluster", "n_cells")
cluster_counts$pct <- round(100 * cluster_counts$n_cells / sum(cluster_counts$n_cells), 2)
fwrite(cluster_counts, file.path(out_dir, "cluster_cell_counts.csv"), bom = TRUE)

# ---------- Step 4: FindAllMarkers ----------
cat("\n[4/5] FindAllMarkers (wilcox, only.pos) ...\n")
markers <- FindAllMarkers(pbmc, only.pos = TRUE, min.pct = 0.25,
                          logfc.threshold = 0.25, test.use = "wilcox",
                          verbose = FALSE)
cat("total marker rows:", nrow(markers), "\n")
fwrite(markers, file.path(out_dir, "markers_all.csv"), bom = TRUE)

# ---------- Step 5: Top 20 per cluster -> CSV ----------
cat("\n[5/5] Export top 20 markers per cluster ...\n")
markers$cluster <- as.character(markers$cluster)
use <- markers[markers$p_val_adj < 0.05, ]
use <- use[order(use$cluster, -use$avg_log2FC, use$p_val_adj), ]

top20 <- do.call(rbind, lapply(split(use, use$cluster), function(d) {
  d <- d[order(-d$avg_log2FC, d$p_val_adj), ]
  head(d, 20)
}))
top20$rank_in_cluster <- ave(seq_len(nrow(top20)), top20$cluster, FUN = seq_along)
top20 <- top20[, c("cluster", "rank_in_cluster", "gene", "avg_log2FC", "pct.1", "pct.2",
                   "p_val", "p_val_adj")]
fwrite(top20, file.path(out_dir, "markers_top20_by_cluster.csv"), bom = TRUE)

for (cl in sort(unique(top20$cluster))) {
  d <- top20[top20$cluster == cl, ]
  fwrite(d, file.path(out_dir, "clusters", sprintf("Cluster_%s_top20_markers.csv", cl)), bom = TRUE)
}
cat("per-cluster CSV files:", length(unique(top20$cluster)), "\n")

# ---------- save object first, then plots (plot failures must not lose data) ----------
saveRDS(pbmc, file.path(out_dir, "pbmc3k_seurat.rds"))
cat("\nsaved RDS\n")

png(file.path(out_dir, "QC_violin.png"), width = 1200, height = 400, res = 110, type = "cairo")
print(VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0))
dev.off()

png(file.path(out_dir, "PCA_ElbowPlot.png"), width = 800, height = 600, res = 110, type = "cairo")
print(ElbowPlot(pbmc, ndims = 50))
dev.off()

png(file.path(out_dir, "UMAP_clusters.png"), width = 1100, height = 850, res = 130, type = "cairo")
print(DimPlot(pbmc, reduction = "umap", label = TRUE, repel = TRUE) + ggtitle("PBMC 3k - clusters (res 0.5)"))
dev.off()

# canonical marker dot plot (Seurat v6: group by the cluster column explicitly)
canonical <- c("IL7R", "CD14", "LYZ", "MS4A1", "CD8A", "FCGR3A", "MS4A7", "GNLY", "NKG7",
               "FCER1A", "CST3", "PPBP", "CD3E", "CD79A")
canonical <- intersect(canonical, rownames(pbmc))
if (length(canonical) > 0) {
  tryCatch({
    png(file.path(out_dir, "canonical_markers_dotplot.png"), width = 1400, height = 500, res = 120, type = "cairo")
    print(DotPlot(pbmc, features = canonical, group.by = "seurat_clusters") +
            RotatedAxis() + ggtitle("Canonical PBMC markers"))
    dev.off()
  }, error = function(e) { try(dev.off(), silent = TRUE); cat("dotplot skipped:", conditionMessage(e), "\n") })
}

cat("\nDONE.\n")
cat("Cells final:", ncol(pbmc), "| genes:", nrow(pbmc), "| clusters:", n_clusters, "\n")
