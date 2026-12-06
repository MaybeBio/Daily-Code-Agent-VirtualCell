# Seurat v5 RPCA integration across the eight Visium slides.
suppressMessages({library(Seurat); library(Matrix)})
set.seed(0)
indir <- "/mnt/data3/STrnaseq/script/SCbatch/revision1_final/spatial/seurat_input"
mat <- as(readMM(file.path(indir, "matrix.mtx")), "dgCMatrix")
rownames(mat) <- readLines(file.path(indir, "features.tsv"))
colnames(mat) <- readLines(file.path(indir, "barcodes.tsv"))
meta <- read.csv(file.path(indir, "meta.csv"), row.names = 1)
obj <- CreateSeuratObject(counts = mat, meta.data = meta)
rm(mat); gc()
obj[["RNA"]] <- split(obj[["RNA"]], f = obj$Batch)
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, npcs = 50, verbose = FALSE)
start <- Sys.time()
obj <- IntegrateLayers(obj, method = RPCAIntegration, normalization.method = "LogNormalize",
                       dims = 1:30, new.reduction = "integrated.rpca", k.anchor = 20,
                       verbose = TRUE)
seconds <- as.numeric(difftime(Sys.time(), start, units = "secs"))
emb <- Embeddings(obj, "integrated.rpca")
write.csv(emb, file.path(indir, "seurat_rpca_embedding.csv"))
writeLines(c(paste0("integration_seconds,", seconds), paste0("spots,", nrow(emb)),
             paste0("dimensions,", ncol(emb))), file.path(indir, "seurat_rpca_runtime.csv"))
cat("SPATIAL SEURAT DONE", seconds, "\n")
