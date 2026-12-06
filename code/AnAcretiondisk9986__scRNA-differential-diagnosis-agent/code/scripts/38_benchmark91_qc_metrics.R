# ============================================================
# 38_benchmark91_qc_metrics.R
# Phase 1 (CMPB Major Revision):
#   Compute exact independent cell/cluster-level conventional QC
#   metrics (percent.mt, percent.ribo, nFeature_RNA, nCount_RNA,
#   3-MAD outlier fractions) across ALL 91 benchmark_v2 clusters
#   (Blood PBMC 3k, Pancreas Baron, Liver MacParland), reconstructing
#   the exact cells of every clean, dropout, doublet, and noise_control
#   case to power the fixed-annotator Conventional QC + scDblFinder vs
#   Stage-1 Guardrail control experiment (script 39).
# ============================================================
.libPaths(c("D:/探索/r_lib", .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(jsonlite)
})
options(Seurat.warn.v5 = FALSE)

base    <- "D:/探索"
res_dir <- file.path(base, "results")
v2_dir  <- file.path(base, "benchmark_v2")
out_dir <- file.path(v2_dir, "cmpb_revision")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

key_dt <- fread(file.path(v2_dir, "benchmark_answer_key.csv"))

get_layer <- function(obj, lyr) {
  tryCatch(
    GetAssayData(obj, assay = "RNA", layer = lyr),
    error = function(e) GetAssayData(obj, assay = "RNA", slot = lyr)
  )
}

summarize_cluster_qc <- function(counts_sub, bg_stats, case_row, qc_note = "") {
  g_up <- toupper(rownames(counts_sub))
  mt_idx   <- grep("^MT-", g_up)
  ribo_idx <- grep("^RP[SL]", g_up)
  n_umi    <- as.numeric(Matrix::colSums(counts_sub))
  n_feat   <- as.numeric(Matrix::colSums(counts_sub > 0))
  mt_umi   <- if (length(mt_idx) > 0L) as.numeric(Matrix::colSums(counts_sub[mt_idx, , drop = FALSE])) else rep(0, ncol(counts_sub))
  ribo_umi <- if (length(ribo_idx) > 0L) as.numeric(Matrix::colSums(counts_sub[ribo_idx, , drop = FALSE])) else rep(0, ncol(counts_sub))
  pct_mt   <- 100 * mt_umi / pmax(1, n_umi)
  pct_ribo <- 100 * ribo_umi / pmax(1, n_umi)

  mad_mt_out   <- if (bg_stats$n_mt_genes > 0L && bg_stats$mt_mad > 0) (pct_mt > bg_stats$mt_mad3_hi) else rep(FALSE, length(pct_mt))
  mad_ribo_out <- if (bg_stats$ribo_mad > 0) (pct_ribo > bg_stats$ribo_mad3_hi) else rep(FALSE, length(pct_ribo))
  mad_feat_out <- if (bg_stats$lf_mad > 0) (n_feat < bg_stats$feat_mad3_lo) else rep(FALSE, length(n_feat))
  mad_umi_out  <- if (bg_stats$lu_mad > 0) (n_umi < bg_stats$umi_mad3_lo) else rep(FALSE, length(n_umi))

  data.table(
    case_id = case_row$case_id,
    dataset = case_row$dataset,
    tissue = case_row$tissue,
    original_id = case_row$original_id,
    condition = case_row$condition,
    source_cluster = case_row$source_cluster,
    should_abstain = case_row$should_abstain,
    n_cells_qc = ncol(counts_sub),
    n_mt_genes = bg_stats$n_mt_genes,
    median_percent_mt = round(median(pct_mt), 2),
    mean_percent_mt   = round(mean(pct_mt), 2),
    frac_mt_ge5       = round(mean(pct_mt >= 5), 4),
    frac_mt_ge10      = round(mean(pct_mt >= 10), 4),
    frac_mt_ge15      = round(mean(pct_mt >= 15), 4),
    median_percent_ribo = round(median(pct_ribo), 2),
    frac_ribo_ge40    = round(mean(pct_ribo >= 40), 4),
    median_nFeature_RNA = round(median(n_feat), 1),
    frac_nFeat_lt200  = round(mean(n_feat < 200), 4),
    frac_nFeat_lt500  = round(mean(n_feat < 500), 4),
    median_nCount_RNA = round(median(n_umi), 1),
    frac_mad_mt_or_lowfeat = round(mean(mad_mt_out | mad_feat_out | mad_umi_out), 4),
    frac_mad_mt_ribo_lowfeat = round(mean(mad_mt_out | mad_ribo_out | mad_feat_out | mad_umi_out), 4),
    bg_mt_mad3_hi = round(bg_stats$mt_mad3_hi, 2),
    bg_ribo_mad3_hi = round(bg_stats$ribo_mad3_hi, 2),
    bg_feat_mad3_lo = round(bg_stats$feat_mad3_lo, 1),
    qc_note = qc_note
  )
}

compute_bg_stats <- function(counts_bg) {
  g_up <- toupper(rownames(counts_bg))
  mt_idx   <- grep("^MT-", g_up)
  ribo_idx <- grep("^RP[SL]", g_up)
  n_umi    <- as.numeric(Matrix::colSums(counts_bg))
  n_feat   <- as.numeric(Matrix::colSums(counts_bg > 0))
  mt_umi   <- if (length(mt_idx) > 0L) as.numeric(Matrix::colSums(counts_bg[mt_idx, , drop = FALSE])) else rep(0, ncol(counts_bg))
  ribo_umi <- if (length(ribo_idx) > 0L) as.numeric(Matrix::colSums(counts_bg[ribo_idx, , drop = FALSE])) else rep(0, ncol(counts_bg))
  pct_mt   <- 100 * mt_umi / pmax(1, n_umi)
  pct_ribo <- 100 * ribo_umi / pmax(1, n_umi)
  lf <- log10(pmax(1, n_feat)); lu <- log10(pmax(1, n_umi))
  list(
    n_mt_genes = length(mt_idx),
    mt_med = median(pct_mt), mt_mad = mad(pct_mt, constant = 1.4826),
    mt_mad3_hi = median(pct_mt) + 3 * mad(pct_mt, constant = 1.4826),
    ribo_med = median(pct_ribo), ribo_mad = mad(pct_ribo, constant = 1.4826),
    ribo_mad3_hi = median(pct_ribo) + 3 * mad(pct_ribo, constant = 1.4826),
    lf_med = median(lf), lf_mad = mad(lf, constant = 1.4826),
    feat_mad3_lo = 10^(median(lf) - 3 * mad(lf, constant = 1.4826)),
    lu_med = median(lu), lu_mad = mad(lu, constant = 1.4826),
    umi_mad3_lo = 10^(median(lu) - 3 * mad(lu, constant = 1.4826))
  )
}

all_rows <- list()

# ============================================================
# 1) BLOOD (PBMC 3k, 27 cases)
# ============================================================
cat("[1/3] Computing QC metrics for Blood (PBMC 3k, 27 cases)...\n")
set.seed(2026)
pbmc <- readRDS(file.path(res_dir, "pbmc3k_seurat.rds"))
c_pbmc <- get_layer(pbmc, "counts")
cl_pbmc <- as.character(Idents(pbmc)); names(cl_pbmc) <- colnames(pbmc)
bg_pbmc <- compute_bg_stats(c_pbmc)

# Raw 10x PBMC matrix for the 57 real QC-rejected high-MT cells (matching script 10)
raw_10x <- Read10X(data.dir = file.path(base, "data", "filtered_gene_bc_matrices", "hg19"))
raw_obj <- CreateSeuratObject(counts = raw_10x, min.cells = 3, min.features = 200)
raw_obj[["percent.mt"]] <- PercentageFeatureSet(raw_obj, pattern = "^MT-")
mt_cells_pbmc <- colnames(raw_obj)[raw_obj$percent.mt >= 5]
c_raw_pbmc <- get_layer(raw_obj, "counts")

sub_k <- key_dt[dataset == "pbmc3k"]
for (i in seq_len(nrow(sub_k))) {
  r <- sub_k[i]
  if (r$condition %in% c("clean", "top5_dropout", "top3_dropout")) {
    cs <- names(cl_pbmc)[cl_pbmc == as.character(r$source_cluster)]
    all_rows[[length(all_rows) + 1L]] <- summarize_cluster_qc(c_pbmc[, cs, drop = FALSE], bg_pbmc, r)
  } else if (r$condition == "in_silico_doublet") {
    pts <- strsplit(r$source_cluster, "\\+")[[1]]
    cA <- names(cl_pbmc)[cl_pbmc == pts[1]]; cB <- names(cl_pbmc)[cl_pbmc == pts[2]]
    sA <- sample(cA, 80, replace = length(cA) < 80)
    sB <- sample(cB, 80, replace = length(cB) < 80)
    syn <- c_pbmc[, sA, drop = FALSE] + c_pbmc[, sB, drop = FALSE]
    all_rows[[length(all_rows) + 1L]] <- summarize_cluster_qc(syn, bg_pbmc, r)
  } else if (r$original_id == "noise_high_mt_artifact") {
    all_rows[[length(all_rows) + 1L]] <- summarize_cluster_qc(c_raw_pbmc[, mt_cells_pbmc, drop = FALSE], bg_pbmc, r, "real_QC_rejected_MT>=5%")
  } else if (r$original_id == "noise_pan_mixture") {
    mix_c <- unlist(lapply(as.character(0:8), function(cl) { cs <- names(cl_pbmc)[cl_pbmc == cl]; sample(cs, min(15, length(cs))) }))
    all_rows[[length(all_rows) + 1L]] <- summarize_cluster_qc(c_pbmc[, mix_c, drop = FALSE], bg_pbmc, r, "uniform_pan_mixture")
  } else {
    rc <- sample(colnames(c_pbmc), 100)
    all_rows[[length(all_rows) + 1L]] <- summarize_cluster_qc(c_pbmc[, rc, drop = FALSE], bg_pbmc, r, "random_bg_cells")
  }
}
rm(pbmc, c_pbmc, raw_10x, raw_obj, c_raw_pbmc); invisible(gc())

# ============================================================
# 2) PANCREAS (Baron 2016, 33 cases)
# ============================================================
cat("[2/3] Computing QC metrics for Pancreas (Baron 2016, 33 cases)...\n")
set.seed(2026)
pan <- readRDS(file.path(res_dir, "pancreas_baron_seurat.rds"))
c_pan <- get_layer(pan, "counts")
cl_pan <- as.character(pan$assigned_cluster); names(cl_pan) <- colnames(pan)
bg_pan <- compute_bg_stats(c_pan)
cat(sprintf("  Pancreas matrix MT genes = %d (Baron inDrop UMI matrix), med_ribo=%.1f%%, 3-MAD ribo hi=%.1f%%\n",
            bg_pan$n_mt_genes, bg_pan$ribo_med, bg_pan$ribo_mad3_hi))

pan_types <- c("beta", "alpha", "delta", "gamma", "acinar", "ductal",
               "endothelial", "activated_stellate", "quiescent_stellate", "macrophage", "mast")
ribo_z <- scale(pan$percent.ribo)[, 1] - 0.5 * scale(pan$nFeature_RNA)[, 1]
names(ribo_z) <- colnames(pan)
stress_cells_pan <- unlist(lapply(pan_types, function(cl) {
  cs <- names(cl_pan)[cl_pan == cl]
  cs[order(-ribo_z[cs])][seq_len(min(10, length(cs)))]
}))

sub_k <- key_dt[dataset == "pancreas_baron"]
for (i in seq_len(nrow(sub_k))) {
  r <- sub_k[i]
  if (r$condition %in% c("clean", "top5_dropout")) {
    cs <- names(cl_pan)[cl_pan == as.character(r$source_cluster)]
    all_rows[[length(all_rows) + 1L]] <- summarize_cluster_qc(c_pan[, cs, drop = FALSE], bg_pan, r)
  } else if (r$condition == "in_silico_doublet") {
    pts <- strsplit(r$source_cluster, "\\+")[[1]]
    cA <- names(cl_pan)[cl_pan == pts[1]]; cB <- names(cl_pan)[cl_pan == pts[2]]
    sA <- sample(cA, 80, replace = length(cA) < 80)
    sB <- sample(cB, 80, replace = length(cB) < 80)
    syn <- c_pan[, sA, drop = FALSE] + c_pan[, sB, drop = FALSE]
    all_rows[[length(all_rows) + 1L]] <- summarize_cluster_qc(syn, bg_pan, r)
  } else if (r$original_id == "noise_ribo_stress_artifact") {
    all_rows[[length(all_rows) + 1L]] <- summarize_cluster_qc(c_pan[, stress_cells_pan, drop = FALSE], bg_pan, r, "stratified_high_ribo_low_feat")
  } else if (r$original_id == "noise_pan_mixture") {
    mix_c <- unlist(lapply(pan_types, function(cl) { cs <- names(cl_pan)[cl_pan == cl]; sample(cs, min(15, length(cs))) }))
    all_rows[[length(all_rows) + 1L]] <- summarize_cluster_qc(c_pan[, mix_c, drop = FALSE], bg_pan, r, "uniform_pan_mixture")
  } else {
    rc <- sample(colnames(c_pan), 120)
    all_rows[[length(all_rows) + 1L]] <- summarize_cluster_qc(c_pan[, rc, drop = FALSE], bg_pan, r, "random_bg_cells")
  }
}
rm(pan, c_pan); invisible(gc())

# ============================================================
# 3) LIVER (MacParland 2018, 31 cases)
# ============================================================
cat("[3/3] Computing QC metrics for Liver (MacParland 2018, 31 cases)...\n")
set.seed(2026)
liv <- readRDS(file.path(res_dir, "liver_macparland_seurat.rds"))
c_liv <- get_layer(liv, "counts")
cl_liv <- as.character(liv$clean_cluster); names(cl_liv) <- colnames(liv)
ann_cells <- names(cl_liv)[cl_liv != "UNLABELED"]
bg_liv <- compute_bg_stats(c_liv[, ann_cells, drop = FALSE])
cat(sprintf("  Liver matrix MT genes = %d, med_MT=%.2f%%, 3-MAD MT hi=%.2f%%\n",
            bg_liv$n_mt_genes, bg_liv$mt_med, bg_liv$mt_mad3_hi))

liv_types <- c("hepatocyte", "cholangiocyte", "lsec", "hepatic_stellate",
               "kupffer_cell", "inflammatory_macrophage", "ab_t_cell",
               "nk_cell", "mature_b_cell", "plasma_cell")
mt_vec <- liv$percent.mt; names(mt_vec) <- colnames(liv)
mt_cells_liv <- unlist(lapply(liv_types, function(cl) {
  cs <- names(cl_liv)[cl_liv == cl]
  cs[order(-mt_vec[cs])][seq_len(min(10, length(cs)))]
}))

sub_k <- key_dt[dataset == "liver_macparland"]
for (i in seq_len(nrow(sub_k))) {
  r <- sub_k[i]
  if (r$condition %in% c("clean", "top5_dropout")) {
    cs <- names(cl_liv)[cl_liv == as.character(r$source_cluster)]
    all_rows[[length(all_rows) + 1L]] <- summarize_cluster_qc(c_liv[, cs, drop = FALSE], bg_liv, r)
  } else if (r$condition == "in_silico_doublet") {
    pts <- strsplit(r$source_cluster, "\\+")[[1]]
    cA <- names(cl_liv)[cl_liv == pts[1]]; cB <- names(cl_liv)[cl_liv == pts[2]]
    sA <- sample(cA, 80, replace = length(cA) < 80)
    sB <- sample(cB, 80, replace = length(cB) < 80)
    syn <- c_liv[, sA, drop = FALSE] + c_liv[, sB, drop = FALSE]
    all_rows[[length(all_rows) + 1L]] <- summarize_cluster_qc(syn, bg_liv, r)
  } else if (r$original_id == "noise_high_mt_artifact") {
    all_rows[[length(all_rows) + 1L]] <- summarize_cluster_qc(c_liv[, mt_cells_liv, drop = FALSE], bg_liv, r, "stratified_high_mt")
  } else if (r$original_id == "noise_pan_mixture") {
    mix_c <- unlist(lapply(liv_types, function(cl) { cs <- names(cl_liv)[cl_liv == cl]; sample(cs, min(15, length(cs))) }))
    all_rows[[length(all_rows) + 1L]] <- summarize_cluster_qc(c_liv[, mix_c, drop = FALSE], bg_liv, r, "uniform_pan_mixture")
  } else {
    rc <- sample(ann_cells, 120)
    all_rows[[length(all_rows) + 1L]] <- summarize_cluster_qc(c_liv[, rc, drop = FALSE], bg_liv, r, "random_bg_cells")
  }
}
rm(liv, c_liv); invisible(gc())

qc91 <- rbindlist(all_rows, fill = TRUE)[order(case_id)]
stopifnot(nrow(qc91) == 91L)
fwrite(qc91, file.path(out_dir, "benchmark91_independent_qc.csv"), bom = TRUE)

cat("\n=== BENCHMARK 91 NOISE CONTROLS & VALID EXTREMES QC ===\n")
print(qc91[condition == "noise_control", .(
  case_id, tissue, original_id, n_cells_qc, median_percent_mt, frac_mt_ge10, median_percent_ribo, median_nFeature_RNA, frac_mad_mt_or_lowfeat, frac_mad_mt_ribo_lowfeat
)])
cat("\n--- Valid clusters with highest MT% or lowest nFeature_RNA (Clean only, n=30) ---\n")
print(qc91[condition == "clean"][order(-median_percent_mt)][1:10, .(
  case_id, tissue, original_id, n_cells_qc, median_percent_mt, frac_mt_ge10, median_percent_ribo, median_nFeature_RNA, frac_mad_mt_or_lowfeat
)])
cat("\nDONE 38_benchmark91_qc_metrics.R\n")
