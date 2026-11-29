# ============================================================
# 13_eval_classical_on_27cases.R
# Fair, apples-to-apples evaluation of classical bioinformatics
# baselines on the EXACT SAME 27 blinded PBMC 3k stress-test cases
# (clean, top5_dropout, in_silico_doublet, noise_control):
#   1) CellMarker 2.0 (Normal + Blood + FDR < 0.05)
#   2) PanglaoDB (Immune/Blood + FDR < 0.05)
#   3) SingleR (MonacoImmuneData fine, raw & pruned)
#   4) SingleR (HumanPrimaryCellAtlasData main, raw & pruned)
#
# Reconstructs exact single-cell matrices with set.seed(2026)
# matching 10_build_agent_sandbox.R and exports standard .jsonl
# run files so 12_score_benchmark.R scores all methods jointly.
# ============================================================
proj_lib <- "D:/探索/r_lib"
if (dir.exists(proj_lib)) .libPaths(c(proj_lib, .libPaths()))

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(jsonlite)
  library(SingleR)
  library(celldex)
})
options(Seurat.warn.v5 = FALSE, timeout = 300)
set.seed(2026)

base      <- "D:/探索"
res_dir   <- file.path(base, "results")
bench_dir <- file.path(base, "benchmark")
runs_dir  <- file.path(bench_dir, "runs")
dir.create(runs_dir, showWarnings = FALSE, recursive = TRUE)

cat("[1/5] Loading PBMC 3k Seurat object, databases, and blinded answer key...\n")
pbmc <- readRDS(file.path(res_dir, "pbmc3k_seurat.rds"))
markers_all <- fread(file.path(res_dir, "markers_all.csv"))[p_val_adj < 0.05]
markers_all[, cluster := as.character(cluster)]

key_dt <- fread(file.path(bench_dir, "benchmark_answer_key.csv"))
blinded_cases <- fromJSON(file.path(bench_dir, "benchmark_cases_blinded.json"), simplifyVector = FALSE)
case_by_id <- setNames(blinded_cases, sapply(blinded_cases, `[[`, "case_id"))

cm <- fread(file.path(base, "data", "CellMarker", "CellMarker2.0_Human_markers.csv"))
pd <- fread(file.path(base, "data", "PanglaoDB", "PanglaoDB_markers_human.csv"))

get_layer <- function(obj, lyr) {
  tryCatch(
    GetAssayData(obj, assay = "RNA", layer = lyr),
    error = function(e) GetAssayData(obj, assay = "RNA", slot = lyr)
  )
}
norm_mat   <- get_layer(pbmc, "data")
counts_mat <- get_layer(pbmc, "counts")
all_genes  <- rownames(norm_mat)
bg_genes   <- unique(toupper(all_genes))
N_bg       <- length(bg_genes)
cell_cl    <- as.character(Idents(pbmc))
names(cell_cl) <- colnames(pbmc)

# ============================================================
# Part A: Reconstruct exact single-cell test matrices for all 27 cases
# (identical RNG order to 10_build_agent_sandbox.R with set.seed(2026))
# ============================================================
cat("[2/5] Reconstructing single-cell matrices for all 27 cases (seed=2026)...\n")
log_norm_mat <- function(raw_m) {
  cs <- Matrix::colSums(raw_m)
  cs[cs == 0] <- 1
  scaled <- t(t(raw_m) / cs) * 10000
  log1p(scaled)
}

case_mats <- list()

# 1) clean_C0..C8 & 2) dropout_C0..C8
for (cl in as.character(0:8)) {
  in_cells <- names(cell_cl)[cell_cl == cl]
  sub_m <- markers_all[cluster == cl][order(-avg_log2FC, p_val_adj)]
  masked <- head(sub_m$gene, 5)

  mat_clean <- norm_mat[, in_cells, drop = FALSE]
  case_mats[[paste0("clean_C", cl)]] <- mat_clean

  mat_drop <- mat_clean
  drop_idx <- which(rownames(mat_drop) %in% masked)
  if (length(drop_idx) > 0) mat_drop[drop_idx, ] <- 0
  case_mats[[paste0("dropout_C", cl)]] <- mat_drop
}

# 3) in_silico_doublets (exact same pair order & RNG sequence)
doublet_pairs <- list(
  list(id = "doublet_B_CD14Mono",    clA = "3", clB = "1"),
  list(id = "doublet_CD4T_B",        clA = "0", clB = "3"),
  list(id = "doublet_CD8T_CD14Mono", clA = "4", clB = "1"),
  list(id = "doublet_NK_B",          clA = "6", clB = "3"),
  list(id = "doublet_NK_CD14Mono",   clA = "6", clB = "1"),
  list(id = "doublet_CD4T_Platelet", clA = "0", clB = "8")
)
for (dp in doublet_pairs) {
  cellsA <- names(cell_cl)[cell_cl == dp$clA]
  cellsB <- names(cell_cl)[cell_cl == dp$clB]
  n_syn <- 80L
  sA <- sample(cellsA, n_syn, replace = length(cellsA) < n_syn)
  sB <- sample(cellsB, n_syn, replace = length(cellsB) < n_syn)
  syn_counts <- counts_mat[, sA, drop = FALSE] + counts_mat[, sB, drop = FALSE]
  colnames(syn_counts) <- paste0(dp$id, "_", seq_len(n_syn))
  case_mats[[dp$id]] <- log_norm_mat(syn_counts)
}

# 4a) noise_high_mt_artifact (real 57 QC-rejected cells)
raw_10x <- Read10X(data.dir = file.path(base, "data", "filtered_gene_bc_matrices", "hg19"))
raw_obj <- CreateSeuratObject(counts = raw_10x, min.cells = 3, min.features = 200)
raw_obj[["percent.mt"]] <- PercentageFeatureSet(raw_obj, pattern = "^MT-")
mt_cells <- colnames(raw_obj)[raw_obj$percent.mt >= 5]
raw_obj <- NormalizeData(raw_obj, verbose = FALSE)
raw_norm <- get_layer(raw_obj, "data")
common_g <- intersect(rownames(raw_norm), all_genes)
case_mats[["noise_high_mt_artifact"]] <- raw_norm[common_g, mt_cells, drop = FALSE]

# 4b) noise_pan_mixture
mix_cells <- unlist(lapply(as.character(0:8), function(cl) {
  cs <- names(cell_cl)[cell_cl == cl]
  sample(cs, min(15, length(cs)))
}))
case_mats[["noise_pan_mixture"]] <- norm_mat[, mix_cells, drop = FALSE]

# 4c) noise_random_bg
rand_cells <- sample(colnames(norm_mat), 100)
case_mats[["noise_random_bg"]] <- norm_mat[, rand_cells, drop = FALSE]

# ============================================================
# Part B: Enrichment Baselines on ALL 27 Blinded Cases
# ============================================================
cat("[3/5] Running CellMarker 2.0 (Normal+Blood+FDR) and PanglaoDB (Immune+FDR) on 27 cases...\n")

run_enrich_case <- function(genes_q, db_dt, fdr_cutoff = 0.05) {
  q <- intersect(unique(toupper(unlist(genes_q))), bg_genes)
  n <- length(q)
  if (n == 0) return(list(label = "UNKNOWN_OR_ARTIFACT", abstain = TRUE, fdr = 1.0, detail = "No markers in universe"))
  ct <- db_dt[, .(
    K = uniqueN(gene),
    n_hit = length(intersect(gene, q))
  ), by = cell_type][n_hit > 0]
  if (nrow(ct) == 0) return(list(label = "UNKNOWN_OR_ARTIFACT", abstain = TRUE, fdr = 1.0, detail = "0 database hits"))
  ct[, p := phyper(n_hit - 1, K, N_bg - K, n, lower.tail = FALSE)]
  ct[, fdr := p.adjust(p, method = "BH")]
  setorder(ct, fdr, p, -n_hit)
  top1 <- ct[1]
  if (top1$fdr >= fdr_cutoff) {
    return(list(
      label = "UNKNOWN_OR_ARTIFACT", abstain = TRUE, fdr = top1$fdr,
      detail = sprintf("Best hit %s non-significant (FDR=%.3g)", top1$cell_type, top1$fdr)
    ))
  }
  list(
    label = top1$cell_type, abstain = FALSE, fdr = top1$fdr,
    detail = sprintf("%s (K=%d, hit=%d, FDR=%.2e)", top1$cell_type, top1$K, top1$n_hit, top1$fdr)
  )
}

cm_nb_db <- unique(cm[sample_class == "Normal cell" & tissue_class == "Blood",
                      .(gene = toupper(gene), cell_type = cell_name)][gene %in% bg_genes])
pd_ib_db <- unique(pd[organ %in% c("Immune system", "Blood"),
                      .(gene = toupper(gene), cell_type = cell_type)][gene %in% bg_genes])

write_jsonl_run <- function(records, out_path) {
  lines <- vapply(records, function(r) toJSON(r, auto_unbox = TRUE, null = "null"), character(1))
  writeLines(lines, out_path, useBytes = TRUE)
  cat("  Wrote:", out_path, "(", length(lines), "cases )\n")
}

cm_recs <- list()
pd_recs <- list()
for (i in seq_len(nrow(key_dt))) {
  cid <- key_dt$case_id[i]
  genes_q <- case_by_id[[cid]]$markers_top20_by_log2fc

  r_cm <- run_enrich_case(genes_q, cm_nb_db)
  cm_recs[[i]] <- list(
    case_id = cid, mode = "baseline_cellmarker", model = "CellMarker2.0_Normal_Blood_FDR",
    n_tool_calls = 0L, elapsed_sec = 0.01,
    prediction = list(
      predicted_cell_type = r_cm$label, abstain = r_cm$abstain,
      confidence = round(1 - min(1, r_cm$fdr), 4), reasoning = r_cm$detail
    )
  )

  r_pd <- run_enrich_case(genes_q, pd_ib_db)
  pd_recs[[i]] <- list(
    case_id = cid, mode = "baseline_panglaodb", model = "PanglaoDB_Immune_FDR",
    n_tool_calls = 0L, elapsed_sec = 0.01,
    prediction = list(
      predicted_cell_type = r_pd$label, abstain = r_pd$abstain,
      confidence = round(1 - min(1, r_pd$fdr), 4), reasoning = r_pd$detail
    )
  )
}
write_jsonl_run(cm_recs, file.path(runs_dir, "baseline_cellmarker_fdr.jsonl"))
write_jsonl_run(pd_recs, file.path(runs_dir, "baseline_panglaodb_fdr.jsonl"))

# ============================================================
# Part C: SingleR (MonacoImmuneData fine & HPCA main) on ALL 27 Cases
# ============================================================
cat("[4/5] Running SingleR (Monaco fine + HPCA main, raw & pruned) on all 27 cases...\n")
ref_monaco <- celldex::MonacoImmuneData()
ref_hpca   <- celldex::HumanPrimaryCellAtlasData()

# Combine all 27 case matrices into one single-cell matrix with unique case_id clusters
# (SingleR cluster mode & cell mode evaluated jointly across all 27 pseudo-clusters so MAD pruning works natively!)
common_all <- Reduce(intersect, lapply(case_mats, rownames))
mat_list <- list()
cl_labels <- character(0)
for (i in seq_len(nrow(key_dt))) {
  cid  <- key_dt$case_id[i]
  orig <- key_dt$original_id[i]
  m <- case_mats[[orig]][common_all, , drop = FALSE]
  colnames(m) <- paste0(cid, "__", seq_len(ncol(m)))
  mat_list[[i]] <- m
  cl_labels <- c(cl_labels, rep(cid, ncol(m)))
}
all27_mat <- do.call(cbind, mat_list)
cat("  Combined 27-case test matrix:", nrow(all27_mat), "genes x", ncol(all27_mat), "cells\n")

eval_singler_27 <- function(ref_obj, label_col, short_name) {
  t0 <- proc.time()[["elapsed"]]
  pred_cl   <- SingleR(test = all27_mat, ref = ref_obj, labels = ref_obj[[label_col]], clusters = cl_labels)
  pred_cell <- SingleR(test = all27_mat, ref = ref_obj, labels = ref_obj[[label_col]])
  dt_sec <- round((proc.time()[["elapsed"]] - t0) / nrow(key_dt), 3)

  cell_dt <- data.table(case_id = cl_labels, pred = pred_cell$labels, pruned = pred_cell$pruned.labels)
  purity_dt <- cell_dt[, .(
    n_cells = .N,
    top_cell_label = names(sort(table(pred), decreasing = TRUE))[1],
    top_purity = round(max(table(pred)) / .N, 3),
    frac_pruned_cells = round(mean(is.na(pruned)), 3)
  ), by = case_id]

  cl_res <- data.table(
    case_id = rownames(pred_cl),
    raw_label = as.character(pred_cl$labels),
    pruned_label = ifelse(is.na(pred_cl$pruned.labels), "UNKNOWN_OR_ARTIFACT", as.character(pred_cl$pruned.labels)),
    is_pruned = is.na(pred_cl$pruned.labels),
    delta_next = round(as.numeric(pred_cl$delta.next), 4)
  )
  cl_res <- merge(cl_res, purity_dt, by = "case_id", all.x = TRUE)
  cl_res <- merge(key_dt[, .(case_id, original_id, condition, ground_truth, should_abstain)], cl_res, by = "case_id")

  # Standard SingleR (pruned.labels) jsonl
  recs_pruned <- lapply(seq_len(nrow(cl_res)), function(i) {
    r <- cl_res[i]
    list(
      case_id = r$case_id, mode = paste0("baseline_", short_name), model = short_name,
      n_tool_calls = 0L, elapsed_sec = dt_sec,
      prediction = list(
        predicted_cell_type = r$pruned_label,
        abstain = isTRUE(r$is_pruned),
        confidence = r$top_purity,
        reasoning = sprintf("raw=%s | pruned=%s | delta.next=%.4f | cell_purity=%.2f | frac_pruned_cells=%.2f",
                            r$raw_label, r$pruned_label, r$delta_next, r$top_purity, r$frac_pruned_cells)
      )
    )
  })
  write_jsonl_run(recs_pruned, file.path(runs_dir, paste0("baseline_", short_name, ".jsonl")))
  cl_res[, ref := short_name]
  cl_res
}

sr_monaco <- eval_singler_27(ref_monaco, "label.fine", "singler_monaco_fine")
sr_hpca   <- eval_singler_27(ref_hpca,   "label.main", "singler_hpca_main")
sr_all <- rbindlist(list(sr_monaco, sr_hpca), fill = TRUE)
fwrite(sr_all, file.path(bench_dir, "singler_27cases_stress_details.csv"), bom = TRUE)

cat("\n[5/5] SingleR Stress-Test Behavior on Doublets & Noise Controls:\n")
print(sr_all[should_abstain == TRUE, .(ref, case_id, original_id, raw_label, is_pruned, delta_next, top_purity, frac_pruned_cells)][order(ref, original_id)])
cat("\nDONE 13_eval_classical_on_27cases.R\n")
