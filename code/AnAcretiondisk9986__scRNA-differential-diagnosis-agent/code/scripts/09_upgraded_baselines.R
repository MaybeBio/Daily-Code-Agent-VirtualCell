# ============================================================
# 09_upgraded_baselines.R
# Strengthen classical annotation baselines on PBMC 3k:
#   1) CellMarker 2.0 raw (n_hit-first, reproduces NKT K=4331 hijacking)
#   2) CellMarker 2.0 Normal + Blood + FDR-ranked (ablation fix)
#   3) CellMarker 2.0 Normal + Blood + PMID>=2 fallback + FDR-ranked
#   4) PanglaoDB Immune/Blood + FDR-ranked
#   5) SingleR (MonacoImmuneData + HumanPrimaryCellAtlasData)
# ============================================================
proj_lib <- "D:/探索/r_lib"
if (dir.exists(proj_lib)) .libPaths(c(proj_lib, .libPaths()))

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(SingleR)
  library(celldex)
})
options(timeout = 300)
set.seed(2026)

base     <- "D:/探索"
res_dir  <- file.path(base, "results")
bench_dir <- file.path(base, "benchmark")
dir.create(bench_dir, showWarnings = FALSE, recursive = TRUE)

cat("[1/4] Loading PBMC 3k Seurat object & marker databases...\n")
pbmc <- readRDS(file.path(res_dir, "pbmc3k_seurat.rds"))
top20 <- fread(file.path(res_dir, "markers_top20_by_cluster.csv"))
cm <- fread(file.path(base, "data", "CellMarker", "CellMarker2.0_Human_markers.csv"))
pd <- fread(file.path(base, "data", "PanglaoDB", "PanglaoDB_markers_human.csv"))

bg_genes <- unique(toupper(rownames(pbmc)))
N <- length(bg_genes)
clusters <- sort(unique(as.integer(top20$cluster)))

# Canonical reference ground truth for PBMC 3k (Seurat tutorial + canonical DotPlot verified)
gt <- data.table(
  cluster = 0:8,
  ground_truth = c(
    "Naive CD4+ T cell",
    "CD14+ Monocyte",
    "Memory CD4+ T cell",
    "B cell",
    "CD8+ T cell",
    "FCGR3A+ Monocyte",
    "NK cell",
    "Dendritic cell (cDC2)",
    "Platelet"
  )
)

# ---------- Enrichment helper ----------
run_enrichment <- function(db_dt, label, sort_mode = c("fdr", "nhit")) {
  sort_mode <- match.arg(sort_mode)
  db_dt <- unique(db_dt[gene %in% bg_genes, .(gene, cell_type)])
  out <- list()
  for (cl in clusters) {
    q <- unique(toupper(top20[cluster == cl]$gene))
    q <- intersect(q, bg_genes)
    n <- length(q)
    ct <- db_dt[, .(
      K = uniqueN(gene),
      n_hit = length(intersect(gene, q)),
      hits = paste(intersect(gene, q), collapse = ",")
    ), by = cell_type]
    ct <- ct[n_hit > 0]
    if (nrow(ct) == 0) next
    ct[, p := phyper(n_hit - 1, K, N - K, n, lower.tail = FALSE)]
    ct[, fdr := p.adjust(p, method = "BH")]
    ct[, neg_log10_p := round(-log10(pmax(p, 1e-300)), 3)]
    if (sort_mode == "nhit") {
      setorder(ct, -n_hit, p)
    } else {
      setorder(ct, fdr, p, -n_hit)
    }
    top1 <- ct[1]
    top1[, `:=`(cluster = cl, method = label)]
    out[[as.character(cl)]] <- top1
  }
  rbindlist(out, fill = TRUE)
}

cat("[2/4] Running enrichment ablations (Raw vs Normal+Blood+FDR)...\n")
# Arm A: original CellMarker raw sorted by n_hit (shows K=4331 NKT hijacking)
res_cm_raw <- run_enrichment(
  cm[, .(gene = toupper(gene), cell_type = cell_name)],
  label = "CM_raw_nhit", sort_mode = "nhit"
)

# Arm B: CellMarker Normal + Blood + FDR ranking
cm_nb <- cm[sample_class == "Normal cell" & tissue_class == "Blood"]
res_cm_nb <- run_enrichment(
  cm_nb[, .(gene = toupper(gene), cell_type = cell_name)],
  label = "CM_normal_blood_fdr", sort_mode = "fdr"
)

# Arm C: CellMarker Normal + Blood + PMID>=2 reliability filter (with fallback for small sets)
cm_nb_pmid <- cm_nb[, .(pmid_n = uniqueN(pmid[!is.na(pmid) & nzchar(as.character(pmid))])), by = .(cell_name, gene)]
ct_sizes <- cm_nb_pmid[pmid_n >= 2, .N, by = cell_name]
reliable_cts <- ct_sizes[N >= 3]$cell_name
cm_nb_rel <- rbind(
  cm_nb_pmid[cell_name %in% reliable_cts & pmid_n >= 2, .(gene = toupper(gene), cell_type = cell_name)],
  cm_nb_pmid[!(cell_name %in% reliable_cts), .(gene = toupper(gene), cell_type = cell_name)]
)
res_cm_rel <- run_enrichment(cm_nb_rel, label = "CM_blood_pmid2_fdr", sort_mode = "fdr")

# Arm D: PanglaoDB Immune/Blood + FDR ranking
pd_ib <- pd[organ %in% c("Immune system", "Blood")]
res_pd_ib <- run_enrichment(
  pd_ib[, .(gene = toupper(gene), cell_type = cell_type)],
  label = "Panglao_immune_fdr", sort_mode = "fdr"
)

enrich_all <- rbindlist(list(res_cm_raw, res_cm_nb, res_cm_rel, res_pd_ib), fill = TRUE)
fwrite(enrich_all, file.path(bench_dir, "enrichment_ablation_pbmc3k.csv"), bom = TRUE)

# ---------- SingleR classical reference-based strong baseline ----------
cat("[3/4] Running SingleR (MonacoImmuneData & HumanPrimaryCellAtlasData)...\n")
expr_mat <- tryCatch(
  GetAssayData(pbmc, assay = "RNA", layer = "data"),
  error = function(e) GetAssayData(pbmc, assay = "RNA", slot = "data")
)
cl_vec <- as.character(Idents(pbmc))

run_singler_ref <- function(ref_obj, label_col, ref_name) {
  # Cluster-level prediction
  pred_cl <- SingleR(test = expr_mat, ref = ref_obj, labels = ref_obj[[label_col]], clusters = cl_vec)
  # Cell-level prediction (for majority vote purity)
  pred_cell <- SingleR(test = expr_mat, ref = ref_obj, labels = ref_obj[[label_col]])
  cell_dt <- data.table(cluster = as.integer(cl_vec), pred = pred_cell$pruned.labels)
  cell_dt[is.na(pred), pred := "Pruned/Unknown"]
  maj <- cell_dt[, .N, by = .(cluster, pred)][order(cluster, -N)][, .(
    cell_majority = pred[1],
    purity = round(N[1] / sum(N), 3)
  ), by = cluster]

  cl_dt <- data.table(
    cluster = as.integer(rownames(pred_cl)),
    ref = ref_name,
    singler_label = pred_cl$labels,
    singler_pruned = ifelse(is.na(pred_cl$pruned.labels), "PRUNED", pred_cl$pruned.labels),
    delta_next = round(pred_cl$delta.next, 4)
  )
  merge(cl_dt, maj, by = "cluster", all.x = TRUE)[order(cluster)]
}

singler_list <- list()

monaco_ok <- tryCatch({
  cat("  Downloading/loading MonacoImmuneData...\n")
  ref_monaco <- celldex::MonacoImmuneData()
  singler_list[["Monaco_fine"]] <- run_singler_ref(ref_monaco, "label.fine", "SingleR_Monaco_fine")
  singler_list[["Monaco_main"]] <- run_singler_ref(ref_monaco, "label.main", "SingleR_Monaco_main")
  TRUE
}, error = function(e) { cat("  MonacoImmuneData failed:", conditionMessage(e), "\n"); FALSE })

hpca_ok <- tryCatch({
  cat("  Downloading/loading HumanPrimaryCellAtlasData...\n")
  ref_hpca <- celldex::HumanPrimaryCellAtlasData()
  singler_list[["HPCA_main"]] <- run_singler_ref(ref_hpca, "label.main", "SingleR_HPCA_main")
  TRUE
}, error = function(e) { cat("  HPCA failed:", conditionMessage(e), "\n"); FALSE })

singler_df <- if (length(singler_list) > 0) rbindlist(singler_list, fill = TRUE) else data.table()
if (nrow(singler_df) > 0) {
  fwrite(singler_df, file.path(bench_dir, "singler_pbmc3k_details.csv"), bom = TRUE)
}

# ---------- Build side-by-side summary table ----------
cat("[4/4] Building side-by-side baseline comparison table...\n")
comp <- copy(gt)
for (m in unique(enrich_all$method)) {
  sub <- enrich_all[method == m, .(cluster, val = sprintf("%s (K=%d, hit=%d, -lgP=%.1f)", cell_type, K, n_hit, neg_log10_p))]
  setnames(sub, "val", m)
  comp <- merge(comp, sub, by = "cluster", all.x = TRUE)
}
if (nrow(singler_df) > 0) {
  for (r in unique(singler_df$ref)) {
    sub <- singler_df[ref == r, .(cluster, val = sprintf("%s (purity=%.2f, delta=%.3f)", singler_label, purity, delta_next))]
    setnames(sub, "val", r)
    comp <- merge(comp, sub, by = "cluster", all.x = TRUE)
  }
}
setorder(comp, cluster)
fwrite(comp, file.path(bench_dir, "baseline_comparison_pbmc3k.csv"), bom = TRUE)

cat("\n=== PBMC 3k Upgraded Baselines Summary ===\n")
print(comp[, .(cluster, ground_truth, CM_raw_nhit, CM_normal_blood_fdr, Panglao_immune_fdr)])
if ("SingleR_Monaco_fine" %in% names(comp)) {
  cat("\n=== SingleR Predictions ===\n")
  print(comp[, .(cluster, ground_truth, SingleR_Monaco_main, SingleR_Monaco_fine, SingleR_HPCA_main)])
}
cat("\nDONE 09_upgraded_baselines.R\n")
