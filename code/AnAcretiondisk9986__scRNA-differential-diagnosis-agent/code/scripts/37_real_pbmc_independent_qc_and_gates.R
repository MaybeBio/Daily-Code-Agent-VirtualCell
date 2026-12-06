# ============================================================
# 37_real_pbmc_independent_qc_and_gates.R
# Phase 1 (CMPB Major Revision):
#   1) Compute independent cell/cluster-level QC metrics (percent.mt,
#      percent.ribo, nFeature_RNA, nCount_RNA, plus GSE108313 human_frac
#      and hto_total) across ALL 30 unsupervised Seurat res = 0.80 real
#      PBMC clusters (GSE96583 Demuxlet n = 17 + GSE108313 Cell Hashing
#      n = 13), reproducing the exact clustering of script 31 with 100%
#      cluster-size parity verification.
#   2) Evaluate conventional cluster-level QC gates (strict / moderate /
#      lenient / MAD-outlier) alone and combined with scDblFinder (0.50 /
#      0.30) vs Stage-1 Guardrail on all 30 real PBMC clusters, quantifying
#      detection gains and manual-review burden stratum by stratum.
# ============================================================
.libPaths(c("D:/探索/r_lib", .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(jsonlite)
})
options(Seurat.warn.v5 = FALSE)
set.seed(20261127)

base     <- "D:/探索"
raw_dir  <- file.path(base, "data", "Real_Doublets_GEO")
v2_dir   <- file.path(base, "benchmark_v2")
wb_dir   <- file.path(v2_dir, "waveB_real_doublets")
out_dir  <- file.path(v2_dir, "cmpb_revision")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ref_evalA <- fread(file.path(wb_dir, "real_evalA_unsupervised_clusters.csv"))
ref_08    <- ref_evalA[eval_group == "EvalA_std_res0.80"]
stopifnot(nrow(ref_08) == 30L)

compute_cohort_qc <- function(cohort_name, counts_mat, extra_qc = NULL) {
  cat(sprintf("\n[%s] Replicating exact Seurat res=0.80 clustering (%d genes x %d cells)...\n",
              cohort_name, nrow(counts_mat), ncol(counts_mat)))
  rownames(counts_mat) <- make.unique(toupper(rownames(counts_mat)))
  if (!inherits(counts_mat, "dgCMatrix")) counts_mat <- as(counts_mat, "CsparseMatrix")

  seu <- CreateSeuratObject(counts = counts_mat, min.cells = 0, min.features = 0)
  seu <- NormalizeData(seu, verbose = FALSE)
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
  seu <- RunPCA(seu, features = VariableFeatures(seu), npcs = 20, verbose = FALSE)
  seu <- FindNeighbors(seu, dims = 1:15, verbose = FALSE)

  for (rv in c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.15, 0.50, 0.80)) {
    seu <- FindClusters(seu, resolution = rv, verbose = FALSE)
  }
  cl_08 <- as.character(Idents(seu))
  names(cl_08) <- colnames(seu)

  # Independent QC metrics directly from raw counts
  mt_idx   <- grep("^MT-", rownames(counts_mat))
  ribo_idx <- grep("^RP[SL]", rownames(counts_mat))
  n_umi    <- as.numeric(Matrix::colSums(counts_mat))
  n_feat   <- as.numeric(Matrix::colSums(counts_mat > 0))
  mt_umi   <- if (length(mt_idx) > 0L) as.numeric(Matrix::colSums(counts_mat[mt_idx, , drop = FALSE])) else rep(0, ncol(counts_mat))
  ribo_umi <- if (length(ribo_idx) > 0L) as.numeric(Matrix::colSums(counts_mat[ribo_idx, , drop = FALSE])) else rep(0, ncol(counts_mat))
  pct_mt   <- 100 * mt_umi / pmax(1, n_umi)
  pct_ribo <- 100 * ribo_umi / pmax(1, n_umi)

  # Cohort-level MAD thresholds (scater/Bioconductor style: 3 MADs)
  mt_med   <- median(pct_mt); mt_mad <- mad(pct_mt, constant = 1.4826)
  lf_vec   <- log10(pmax(1, n_feat))
  lf_med   <- median(lf_vec); lf_mad <- mad(lf_vec, constant = 1.4826)
  lu_vec   <- log10(pmax(1, n_umi))
  lu_med   <- median(lu_vec); lu_mad <- mad(lu_vec, constant = 1.4826)

  mt_mad_thr   <- mt_med + 3 * mt_mad
  feat_mad_thr <- 10^(lf_med - 3 * lf_mad)
  umi_mad_thr  <- 10^(lu_med - 3 * lu_mad)
  cat(sprintf("  Cohort QC baseline: n_MT_genes=%d | med_MT=%.2f%% (3-MAD thr=%.2f%%) | med_nFeat=%.0f (3-MAD lo=%.0f) | med_nUMI=%.0f (3-MAD lo=%.0f)\n",
              length(mt_idx), mt_med, mt_mad_thr, median(n_feat), feat_mad_thr, median(n_umi), umi_mad_thr))

  cell_dt <- data.table(
    barcode = colnames(counts_mat),
    cl_08 = cl_08,
    nCount_RNA = n_umi,
    nFeature_RNA = n_feat,
    percent_mt = pct_mt,
    percent_ribo = pct_ribo,
    mad_mt_out = pct_mt > mt_mad_thr,
    mad_feat_out = n_feat < feat_mad_thr,
    mad_umi_out = n_umi < umi_mad_thr
  )
  if (!is.null(extra_qc)) {
    cell_dt <- merge(cell_dt, extra_qc, by = "barcode", all.x = TRUE, sort = FALSE)
  }

  rows <- list()
  for (cid in sort(unique(cl_08))) {
    sub <- cell_dt[cl_08 == cid]
    if (nrow(sub) < 20L) next
    cl_label <- sprintf("res0.80_C%s", cid)
    rows[[length(rows) + 1L]] <- data.table(
      cohort = cohort_name,
      cluster_id = cl_label,
      n_cells_qc_check = nrow(sub),
      n_mt_genes_in_matrix = length(mt_idx),
      median_percent_mt = round(median(sub$percent_mt), 2),
      mean_percent_mt   = round(mean(sub$percent_mt), 2),
      q25_percent_mt    = round(as.numeric(quantile(sub$percent_mt, 0.25)), 2),
      q75_percent_mt    = round(as.numeric(quantile(sub$percent_mt, 0.75)), 2),
      frac_mt_ge5       = round(mean(sub$percent_mt >= 5), 4),
      frac_mt_ge10      = round(mean(sub$percent_mt >= 10), 4),
      frac_mt_ge15      = round(mean(sub$percent_mt >= 15), 4),
      frac_mt_ge20      = round(mean(sub$percent_mt >= 20), 4),
      median_nFeature_RNA = round(median(sub$nFeature_RNA), 1),
      q25_nFeature_RNA    = round(as.numeric(quantile(sub$nFeature_RNA, 0.25)), 1),
      q75_nFeature_RNA    = round(as.numeric(quantile(sub$nFeature_RNA, 0.75)), 1),
      frac_nFeat_lt200    = round(mean(sub$nFeature_RNA < 200), 4),
      frac_nFeat_lt300    = round(mean(sub$nFeature_RNA < 300), 4),
      frac_nFeat_lt500    = round(mean(sub$nFeature_RNA < 500), 4),
      median_nCount_RNA   = round(median(sub$nCount_RNA), 1),
      q25_nCount_RNA      = round(as.numeric(quantile(sub$nCount_RNA, 0.25)), 1),
      q75_nCount_RNA      = round(as.numeric(quantile(sub$nCount_RNA, 0.75)), 1),
      median_percent_ribo = round(median(sub$percent_ribo), 2),
      frac_mad_outlier    = round(mean(sub$mad_mt_out | sub$mad_feat_out | sub$mad_umi_out), 4),
      cohort_mt_mad3_thr  = round(mt_mad_thr, 2),
      cohort_feat_mad3_lo = round(feat_mad_thr, 1),
      median_human_frac   = if ("human_frac" %in% names(sub)) round(median(sub$human_frac, na.rm = TRUE), 4) else NA_real_,
      median_hto_total    = if ("hto_total" %in% names(sub)) round(median(sub$hto_total, na.rm = TRUE), 1) else NA_real_
    )
  }
  rm(seu, cell_dt); invisible(gc())
  rbindlist(rows, fill = TRUE)
}

# --- 1) GSE96583 (Demuxlet PBMC) ---
mtx1 <- as(readMM(gzfile(file.path(raw_dir, "GSM2560248_2.1.mtx.gz"))), "CsparseMatrix")
genes1 <- fread(file.path(raw_dir, "GSE96583_batch2.genes.tsv.gz"), header = FALSE)
bcs1   <- readLines(gzfile(file.path(raw_dir, "GSM2560248_barcodes.tsv.gz")))
rownames(mtx1) <- make.unique(toupper(as.character(genes1[[2]])))
colnames(mtx1) <- bcs1
qc1 <- compute_cohort_qc("GSE96583_Demuxlet_PBMC", mtx1)
rm(mtx1); invisible(gc())

# --- 2) GSE108313 (Cell Hashing PBMC) ---
sp_dir <- file.path(raw_dir, "GSE108313_human_sparse")
mtx2 <- as(readMM(file.path(sp_dir, "matrix.mtx")), "CsparseMatrix")
genes2 <- readLines(file.path(sp_dir, "genes.tsv"))
bcs2   <- readLines(file.path(sp_dir, "barcodes.tsv"))
rownames(mtx2) <- make.unique(toupper(genes2))
colnames(mtx2) <- bcs2
extra2 <- fread(file.path(sp_dir, "cell_qc.csv"))[, .(barcode, human_frac, hto_total)]
qc2 <- compute_cohort_qc("GSE108313_CellHashing_PBMC", mtx2, extra_qc = extra2)
rm(mtx2); invisible(gc())

qc_all <- rbindlist(list(qc1, qc2), fill = TRUE)

# Merge with exact ref_08 and verify 100% cluster-size parity!
merged <- merge(ref_08, qc_all, by = c("cohort", "cluster_id"), all.x = TRUE, sort = FALSE)
stopifnot(nrow(merged) == 30L)
stopifnot(all(!is.na(merged$n_cells_qc_check)))
stopifnot(all(merged$n_cells == merged$n_cells_qc_check))
cat("\n[VERIFIED] 30/30 real PBMC res=0.80 clusters matched exact cell counts 100%!\n")

# Compute conventional cluster-level QC gate alerts across standard thresholds
merged[, amb_frac := round(n_ambiguous / n_cells, 4)]
merged[, qc_strict_mt5_feat300 := (median_percent_mt >= 5) | (median_nFeature_RNA < 300)]
merged[, qc_mod_mt10_feat500   := (median_percent_mt >= 10) | (median_nFeature_RNA < 500)]
merged[, qc_mod_mt10_feat300   := (median_percent_mt >= 10) | (median_nFeature_RNA < 300)]
merged[, qc_mt15_feat300       := (median_percent_mt >= 15) | (median_nFeature_RNA < 300)]
merged[, qc_mad3_ge50pct       := frac_mad_outlier >= 0.50]

merged[, al_scdbl50 := scdbl_clust_frac >= 0.50]
merged[, al_scdbl30 := scdbl_clust_frac >= 0.30]
merged[, al_stage1  := as.logical(guard_any_alert)]

fwrite(merged, file.path(out_dir, "real_pbmc_30clusters_independent_qc.csv"), bom = TRUE)

# Print detailed QC table for all 30 clusters sorted by cohort & gt_class
cat("\n=== INDEPENDENT QC METRICS ACROSS ALL 30 REAL PBMC CLUSTERS (res=0.80) ===\n")
print(merged[order(cohort, gt_class, cluster_id), .(
  cohort = sub("_.*", "", cohort),
  cl = cluster_id,
  gt_class,
  n = n_cells,
  dbl_f = round(real_dbl_frac_called, 3),
  amb_f = amb_frac,
  med_mt = median_percent_mt,
  q75_mt = q75_percent_mt,
  med_feat = median_nFeature_RNA,
  med_umi = median_nCount_RNA,
  mad_f = frac_mad_outlier,
  s1_mt = guard_mt_alert,
  s1_any = al_stage1,
  s30 = al_scdbl30
)])

# Stratum-by-stratum comparison of conventional QC + scDblFinder vs Stage-1 Guardrail
gate_defs <- list(
  list(name = "1. Conv. QC only (MT>=10% or nFeat<300)",               fn = function(d) d$qc_mod_mt10_feat300),
  list(name = "2. Conv. QC only (MT>=10% or nFeat<500)",               fn = function(d) d$qc_mod_mt10_feat500),
  list(name = "3. Conv. QC only (MT>=5% or nFeat<300)",                fn = function(d) d$qc_strict_mt5_feat300),
  list(name = "4. Conv. QC only (3-MAD outlier >=50% cells)",          fn = function(d) d$qc_mad3_ge50pct),
  list(name = "5. scDblFinder(C, 0.50) only",                          fn = function(d) d$al_scdbl50),
  list(name = "6. scDblFinder(C, 0.30) only",                          fn = function(d) d$al_scdbl30),
  list(name = "7. Conv. QC(MT10/F500) + scDblFinder(C, 0.50)",         fn = function(d) d$qc_mod_mt10_feat500 | d$al_scdbl50),
  list(name = "8. Conv. QC(MT10/F500) + scDblFinder(C, 0.30)",         fn = function(d) d$qc_mod_mt10_feat500 | d$al_scdbl30),
  list(name = "9. Conv. QC(MT5/F300) + scDblFinder(C, 0.30)",          fn = function(d) d$qc_strict_mt5_feat300 | d$al_scdbl30),
  list(name = "10. Conv. QC(3-MAD) + scDblFinder(C, 0.30)",            fn = function(d) d$qc_mad3_ge50pct | d$al_scdbl30),
  list(name = "11. Stage-1 Guardrail only (v2.2 Frozen)",              fn = function(d) d$al_stage1),
  list(name = "12. Conv. QC(MT10/F500) + scDblFinder(0.30) + Stage-1", fn = function(d) d$qc_mod_mt10_feat500 | d$al_scdbl30 | d$al_stage1),
  list(name = "13. Conv. QC(3-MAD) + scDblFinder(0.30) + Stage-1",     fn = function(d) d$qc_mad3_ge50pct | d$al_scdbl30 | d$al_stage1)
)

strata_order <- c(
  "real_doublet_enriched_ge50",
  "real_doublet_enriched_25_50",
  "real_negative_lowqual_artifact",
  "real_mixed_cluster_stdres",
  "other_cluster",
  "pure_real_singlet"
)

gate_rows <- list()
for (g in gate_defs) {
  al <- as.logical(g$fn(merged))
  row_dt <- data.table(
    gate_strategy = g$name,
    dbl_ge50_of3  = sum(al & merged$gt_class == "real_doublet_enriched_ge50"),
    dbl_25_50_of4 = sum(al & merged$gt_class == "real_doublet_enriched_25_50"),
    hto_neg_of2   = sum(al & merged$gt_class == "real_negative_lowqual_artifact"),
    mixed_of4     = sum(al & merged$gt_class == "real_mixed_cluster_stdres"),
    interm_of6    = sum(al & merged$gt_class == "other_cluster"),
    singlet_fp_of11 = sum(al & merged$gt_class == "pure_real_singlet"),
    total_review_of30 = sum(al),
    review_burden_pct = round(100 * mean(al), 1),
    singlet_spec_pct  = round(100 * mean(!al[merged$gt_class == "pure_real_singlet"]), 1),
    flagged_ids = paste(sprintf("%s:%s", sub("_.*", "", merged$cohort[al]), merged$cluster_id[al]), collapse = "; ")
  )
  gate_rows[[length(gate_rows) + 1L]] <- row_dt
}
gate_summary <- rbindlist(gate_rows)
fwrite(gate_summary, file.path(out_dir, "real_pbmc_30clusters_qc_gate_comparison.csv"), bom = TRUE)

cat("\n=== REAL PBMC 30-CLUSTER GATE & REVIEW BURDEN COMPARISON ===\n")
print(gate_summary[, .(gate_strategy, dbl_ge50_of3, dbl_25_50_of4, hto_neg_of2, mixed_of4, interm_of6, singlet_fp_of11, total_review_of30, review_burden_pct, singlet_spec_pct)])
cat("\nDONE 37_real_pbmc_independent_qc_and_gates.R\n")
