# Seurat v5 reciprocal-PCA baseline on the exact same cells and genes.
suppressMessages({library(Seurat); library(Matrix)})
args <- commandArgs(trailingOnly = TRUE)
cohort <- ifelse(length(args) >= 1, args[1], "validation")
set.seed(0)
indir <- file.path("/mnt/data3/STrnaseq/script/SCbatch/revision1_final/real50k", cohort, "seurat_input")
mat <- as(readMM(file.path(indir, "matrix.mtx")), "dgCMatrix")
rownames(mat) <- readLines(file.path(indir, "features.tsv"))
colnames(mat) <- readLines(file.path(indir, "barcodes.tsv"))
meta <- read.csv(file.path(indir, "meta.csv"), row.names = 1)
stopifnot(identical(colnames(mat), rownames(meta)))
obj <- CreateSeuratObject(counts = mat, meta.data = meta)
rm(mat); gc()
obj[["RNA"]] <- split(obj[["RNA"]], f = obj$Batch)
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, npcs = 50, verbose = FALSE)
min_cells <- min(table(obj$Batch))
dims_use <- min(30, min_cells - 1)
k_anchor <- min(20, min_cells - 1)
k_weight <- min(100, min_cells - 1)
stopifnot(dims_use >= 5, k_anchor >= 5, k_weight >= 5)
cat("Adaptive RPCA settings: min cells =", min_cells, "; dims =", dims_use,
    "; k.anchor =", k_anchor, "\n")
start <- Sys.time()
obj <- IntegrateLayers(object = obj, method = RPCAIntegration,
                       normalization.method = "LogNormalize",
                       features = NULL, dims = 1:dims_use,
                       new.reduction = "integrated.rpca",
                       k.anchor = k_anchor, k.weight = k_weight, verbose = TRUE)
seconds <- as.numeric(difftime(Sys.time(), start, units = "secs"))
emb <- Embeddings(obj, reduction = "integrated.rpca")
write.csv(emb, file.path(indir, "seurat_rpca_embedding.csv"))
writeLines(c(paste0("cohort,", cohort), paste0("method,Seurat-RPCA"),
             paste0("integration_seconds,", seconds), paste0("cells,", nrow(emb)),
             paste0("dimensions,", ncol(emb)), paste0("seed,", 0),
             paste0("min_cells_per_batch,", min_cells),
             paste0("integration_dims,", dims_use), paste0("k_anchor,", k_anchor),
             paste0("k_weight,", k_weight)),
           file.path(indir, "seurat_rpca_runtime.csv"))
cat("SEURAT RPCA DONE", cohort, nrow(emb), ncol(emb), seconds, "\n")
