# ============================================================
# Convert CellMarker 2.0 / PanglaoDB tables to CSV and annotate
# clustered PBMC 3k clusters by marker enrichment
# ============================================================
suppressPackageStartupMessages({
  library(openxlsx)
  library(data.table)
  library(Seurat)
})
set.seed(1)

base     <- "D:/探索"
out_dir  <- file.path(base, "results")
cm_file  <- file.path(base, "data", "CellMarker", "Cell_marker_Human.xlsx")
pd_file  <- file.path(base, "data", "PanglaoDB", "PanglaoDB_markers_27_Mar_2020.tsv.gz")

# ---------- 1. CellMarker 2.0 human -> CSV ----------
cat("[1/4] CellMarker 2.0 -> CSV\n")
cm <- as.data.table(read.xlsx(cm_file, sheet = "human", startRow = 1, colNames = TRUE, skipEmptyRows = TRUE))
# NOTE: 'cell_type' is Normal/Cancer; the specific cell name is 'cell_name'
cm[, gene := toupper(trimws(Symbol))]
cm <- cm[!is.na(gene) & nzchar(gene)]
keep <- c("species", "tissue_class", "tissue_type", "cancer_type", "cell_type",
          "cell_name", "gene", "marker", "Genetype", "marker_source", "PMID")
keep <- intersect(keep, colnames(cm))
cm <- cm[, ..keep]
setnames(cm, old = c("cancer_type", "cell_type", "cell_name", "marker", "Genetype", "marker_source", "PMID"),
         new = c("cancer_type", "sample_class", "cell_name", "marker_name", "gene_type", "marker_source", "pmid"),
         skip_absent = TRUE)
fwrite(cm, file.path(base, "data", "CellMarker", "CellMarker2.0_Human_markers.csv"), bom = TRUE)
cat("  CellMarker rows:", nrow(cm), "| unique genes:", uniqueN(cm$gene),
    "| unique cell_name:", uniqueN(cm$cell_name), "\n")
cat("  top cell_name:\n"); print(head(sort(table(cm$cell_name), decreasing = TRUE), 10))

# ---------- 2. PanglaoDB -> CSV (human) ----------
cat("\n[2/4] PanglaoDB -> CSV\n")
pd <- fread(pd_file, sep = "\t", quote = "", check.names = FALSE)
setnames(pd, c("species", "gene", "cell_type", "nicknames", "ubiquitousness_index",
               "product_description", "gene_type", "canonical_marker", "germ_layer", "organ",
               "sensitivity_human", "sensitivity_mouse", "specificity_human", "specificity_mouse"))
pd_h <- pd[grepl("Hs", species)]
pd_h[, gene := toupper(trimws(gene))]
fwrite(pd_h, file.path(base, "data", "PanglaoDB", "PanglaoDB_markers_human.csv"), bom = TRUE)
cat("  PanglaoDB human rows:", nrow(pd_h), "| unique genes:", uniqueN(pd_h$gene),
    "| unique cell types:", uniqueN(pd_h$cell_type), "\n")

# ---------- 3. cluster marker sets ----------
cat("\n[3/4] load cluster markers & background\n")
top20 <- fread(file.path(out_dir, "markers_top20_by_cluster.csv"))
markers_all <- fread(file.path(out_dir, "markers_all.csv"))
markers_all <- markers_all[p_val_adj < 0.05]
clusters <- sort(unique(markers_all$cluster))
obj <- readRDS(file.path(out_dir, "pbmc3k_seurat.rds"))
bg_genes <- toupper(rownames(obj))
rm(obj); invisible(gc())
N <- length(unique(bg_genes))
cat("  clusters:", length(clusters), "| background genes:", N, "\n")

score_db <- function(db, db_name) {
  db <- as.data.table(db)[gene %in% bg_genes]
  out <- list()
  for (cl in clusters) {
    q <- unique(top20[cluster == cl]$gene)
    q <- q[q %in% bg_genes]
    n <- length(q)
    if (n == 0) next
    ct <- db[, .(K = uniqueN(gene),
                 hits = list(intersect(unique(gene), q)),
                 n_hit = length(intersect(unique(gene), q)),
                 organs = paste(sort(unique(organ)), collapse = ";")),
             by = cell_type]
    ct[, p := phyper(n_hit - 1, K, N - K, n, lower.tail = FALSE)]
    ct[, score := round(-log10(p), 3)]
    ct <- ct[n_hit > 0][order(-n_hit, -score)]
    if (nrow(ct) == 0) next
    ct[, cluster := cl]
    ct[, library := db_name]
    out[[as.character(cl)]] <- head(ct, 10)
  }
  rbindlist(out, fill = TRUE)
}

cm_db <- cm[, .(gene = gene, cell_type = cell_name, organ = tissue_class)]
pd_db <- pd_h[, .(gene = gene, cell_type = cell_type, organ = organ)]
cm_res <- score_db(cm_db, "CellMarker2.0")
pd_res <- score_db(pd_db, "PanglaoDB")
all_res <- rbindlist(list(cm_res, pd_res), fill = TRUE)
all_res[, hits := vapply(hits, function(x) paste(x, collapse = ","), character(1))]
cols <- c("cluster", "library", "cell_type", "n_hit", "K", "p", "score", "organs", "hits")
all_res <- all_res[, ..cols]
setorder(all_res, cluster, library, -n_hit, -score)
fwrite(all_res, file.path(out_dir, "cluster_annotation_candidates.csv"), bom = TRUE)

# best per library
best <- all_res[, .SD[1], by = .(cluster, library)][order(cluster, library)]
fwrite(best, file.path(out_dir, "cluster_annotation_best.csv"), bom = TRUE)

# unified best: highest n_hit, tie-break by score
uni <- best[, .SD[which.max(n_hit * 1000 + score)][1], by = cluster][order(as.integer(cluster))]
fwrite(uni, file.path(out_dir, "cluster_annotation_unified.csv"), bom = TRUE)

cat("\n[4/4] annotation summary\n")
print(uni[, .(cluster, library, cell_type, n_hit, score, hits)])

# ---------- 4. merged table: top20 + annotation ----------
top20_ann <- merge(top20, uni[, .(cluster, predicted_cell_type = cell_type,
                                  evidence_library = library, matched_markers = hits)],
                   by = "cluster", all.x = TRUE)
fwrite(top20_ann, file.path(out_dir, "markers_top20_with_annotation.csv"), bom = TRUE)

cat("\nDONE annotation. files written.\n")
