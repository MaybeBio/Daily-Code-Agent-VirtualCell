# ============================================================
# 31c_eval_real_tool5_comprehensive.R
# Fast (<25s) comprehensive 100% REAL-vs-REAL Tool #5 evaluation:
#   Evaluates EXACT Frozen Tool #5 (amb_cond_max, cutoff = 0.40,
#   using exact frozen_v22_panels.json Blood anchors) separating:
#     (+) 100% Real Experimental Heterotypic Doublet clusters from
#         GSE96583 (Demuxlet SNP) & GSE108313 (Cell Hashing)
#     (-) 100% Real Algorithmic Low-Resolution Under-Clustered Singlet
#         Mixtures (Seurat Louvain res=0.0005..0.15 & PCA k-means k=2,3)
#         from GSE96583 & GSE108313 real singlets (ZERO synthetic mixing!)
#   Computes Sensitivity, Specificity, Accuracy, Clopper-Pearson 95% CIs,
#   and exact Mann-Whitney / DeLong AUROC + 95% CI.
# ============================================================
.libPaths(c("D:/探索/r_lib", .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(pROC)
  library(data.table)
  library(jsonlite)
})
options(Seurat.warn.v5 = FALSE)
set.seed(20261127)

base     <- "D:/探索"
raw_dir  <- file.path(base, "data", "Real_Doublets_GEO")
v2_dir   <- file.path(base, "benchmark_v2")
out_dir  <- file.path(v2_dir, "waveB_real_doublets")

blood_panel <- fromJSON(file.path(v2_dir, "sensitivity", "frozen_v22_panels.json"), simplifyVector = TRUE)[["Blood"]]
CANON_PBMC_MODS <- list(
  T_lineage        = c("CD3D", "CD3E", "CD3G", "IL7R", "CD2", "LTB", "CD8A", "TRAC"),
  B_lineage        = c("MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "VPREB3", "TCL1A", "IGHD"),
  NK_lineage       = c("GNLY", "NKG7", "KLRD1", "KLRF1", "PRF1", "FGFBP2", "GZMB", "SPON2"),
  Myeloid_lineage  = c("LYZ", "S100A8", "S100A9", "CD14", "FCN1", "CST3", "VCAN", "MS4A7", "FCGR3A", "AIF1"),
  Platelet_lineage = c("PPBP", "PF4", "GNG11", "SDPR", "TUBB1", "GP9", "NRGN")
)

cp_ci <- function(k, n) {
  if (is.na(n) || n <= 0L) return(c(NA_real_, NA_real_))
  round(as.numeric(binom.test(as.integer(k), as.integer(n), conf.level = 0.95)$conf.int), 4)
}

auroc_delong <- function(y_bin, scores) {
  ok <- !is.na(y_bin) & !is.na(scores) & is.finite(scores)
  y <- as.integer(y_bin[ok]); s <- as.numeric(scores[ok])
  if (length(unique(y)) < 2L) return(list(auc = NA_real_, lo = NA_real_, hi = NA_real_))
  rc <- suppressMessages(roc(y, s, levels = c(0, 1), direction = "<", quiet = TRUE))
  ci <- tryCatch(as.numeric(ci.auc(rc, method = "delong")), error = function(e) c(NA_real_, as.numeric(auc(rc)), NA_real_))
  list(auc = round(as.numeric(auc(rc)), 4), lo = round(ci[1], 4), hi = round(ci[3], 4))
}

compute_tool5 <- function(norm_sub, genesA, genesB) {
  genesA <- intersect(genesA, rownames(norm_sub))
  genesB <- intersect(genesB, rownames(norm_sub))
  if (length(genesA) == 0L || length(genesB) == 0L) {
    return(list(amb_cond_max = NA_real_, amb_coexpr_pct = NA_real_, mod_spearman_r = NA_real_))
  }
  top3A <- head(genesA, 3L); top3B <- head(genesB, 3L)
  scoreA <- as.numeric(Matrix::colMeans(norm_sub[top3A, , drop = FALSE]))
  scoreB <- as.numeric(Matrix::colMeans(norm_sub[top3B, , drop = FALSE]))
  sp_r <- suppressWarnings(cor(scoreA, scoreB, method = "spearman"))
  if (is.na(sp_r)) sp_r <- 0.0
  posA <- scoreA[scoreA > 0]; posB <- scoreB[scoreB > 0]
  thrA <- if (length(posA) > 0L) max(0.8, 0.5 * median(posA)) else 0.8
  thrB <- if (length(posB) > 0L) max(0.8, 0.5 * median(posB)) else 0.8
  hiA <- scoreA >= thrA; hiB <- scoreB >= thrB
  apA <- mean(hiA); apB <- mean(hiB); apAB <- mean(hiA & hiB)
  a_cmax <- max(if (apA > 0) apAB / apA else 0.0, if (apB > 0) apAB / apB else 0.0)
  list(amb_cond_max = round(a_cmax, 4), amb_coexpr_pct = round(apAB, 4), mod_spearman_r = round(sp_r, 4))
}

# Select top-3 expressed Frozen v2.2 Blood panel anchors for any two mutually exclusive compartments inside cluster `norm_sub`
rank_panel_anchors <- function(norm_sub, bg_pct, comp_name) {
  gl <- intersect(toupper(blood_panel[[comp_name]]), rownames(norm_sub))
  if (length(gl) == 0L) return(character(0))
  pin <- as.numeric(Matrix::rowMeans(norm_sub[gl, , drop = FALSE] > 0))
  dp  <- pin - bg_pct[gl]
  gl[order(-dp, -pin)]
}

extract_coarse_uc_tool5 <- function(cohort_name, counts_mat, sng_cells, sng_comp_map) {
  rownames(counts_mat) <- make.unique(toupper(rownames(counts_mat)))
  seu_s <- CreateSeuratObject(counts = counts_mat[, sng_cells, drop = FALSE], min.cells = 0, min.features = 0)
  seu_s <- NormalizeData(seu_s, verbose = FALSE)
  seu_s <- FindVariableFeatures(seu_s, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  seu_s <- ScaleData(seu_s, features = VariableFeatures(seu_s), verbose = FALSE)
  seu_s <- RunPCA(seu_s, features = VariableFeatures(seu_s), npcs = 20, verbose = FALSE)
  seu_s <- FindNeighbors(seu_s, dims = 1:15, verbose = FALSE)

  nm <- GetAssayData(seu_s, assay = "RNA", layer = "data")
  p_genes <- intersect(unique(toupper(unlist(blood_panel))), rownames(nm))
  nm_p <- nm[p_genes, , drop = FALSE]

  rows <- list()
  seen <- character(0)

  eval_cl <- function(cl_vec, alg_tag) {
    for (cid in sort(unique(cl_vec))) {
      cells_c <- names(cl_vec)[cl_vec == cid]
      out_c <- setdiff(sng_cells, cells_c)
      if (length(cells_c) < 30L || length(out_c) < 30L) next
      sig <- paste0(length(cells_c), ":", paste(head(sort(cells_c), 4), collapse=","), ":", paste(tail(sort(cells_c), 4), collapse=","))
      if (sig %in% seen) next
      seen <<- c(seen, sig)

      ctab <- sort(table(sng_comp_map[cells_c]) / length(cells_c), decreasing = TRUE)
      dom_f <- as.numeric(ctab[1])
      major_c <- names(ctab)[ctab >= 0.10]
      excl_m <- if ("T_lineage" %in% major_c && "NK_lineage" %in% major_c) setdiff(major_c, "NK_lineage") else major_c
      if (dom_f < 0.85 && length(excl_m) >= 2L) {
        c1 <- excl_m[1]; c2 <- excl_m[2]
        bg_pct <- as.numeric(Matrix::rowMeans(nm_p[, out_c, drop = FALSE] > 0))
        names(bg_pct) <- p_genes
        nsub <- nm_p[, cells_c, drop = FALSE]
        g1 <- rank_panel_anchors(nsub, bg_pct, c1)
        g2 <- rank_panel_anchors(nsub, bg_pct, c2)
        t5 <- compute_tool5(nsub, g1, g2)
        rows[[length(rows) + 1L]] <<- data.table(
          cohort = cohort_name,
          eval_group = "Real_Singlet_Coarse_UnderCluster",
          cluster_id = sprintf("%s_C%s", alg_tag, cid),
          t5_gt = "REAL_UNDERCLUSTERED_SINGLET_MIXTURE",
          n_cells = length(cells_c),
          real_dbl_frac_called = 0.0,
          comp_pair = paste(c1, c2, sep = ";"),
          singlet_comp_str = paste(sprintf("%s=%.1f%%", names(ctab), 100*as.numeric(ctab)), collapse="; "),
          tool5_amb_cond_max = t5$amb_cond_max,
          tool5_amb_coexpr_pct = t5$amb_coexpr_pct,
          tool5_spearman_r = t5$mod_spearman_r,
          tool5_pred = if (!is.na(t5$amb_cond_max) && t5$amb_cond_max >= 0.40) "PHYSICAL_DOUBLET" else "UNDER_CLUSTERED_MIXTURE"
        )
      }
    }
  }

  for (rv in c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.15)) {
    seu_s <- FindClusters(seu_s, resolution = rv, verbose = FALSE)
    v <- as.character(Idents(seu_s)); names(v) <- colnames(seu_s)
    eval_cl(v, sprintf("louv_res%.3f", rv))
  }
  pca_e <- Embeddings(seu_s, "pca")[, 1:15, drop = FALSE]
  for (kk in c(2L, 3L, 4L)) {
    set.seed(20261127L + kk)
    km <- kmeans(pca_e, centers = kk, nstart = 10, iter.max = 50)
    v <- as.character(km$cluster); names(v) <- rownames(pca_e)
    eval_cl(v, sprintf("kmeans_k%d", kk))
  }
  rm(seu_s, nm, nm_p); invisible(gc())
  rbindlist(rows, fill = TRUE)
}

# 1) GSE96583 singlets
cat("Extracting real singlet coarse under-clustered mixtures for GSE96583...\n")
mtx1 <- as(readMM(gzfile(file.path(raw_dir, "GSM2560248_2.1.mtx.gz"))), "CsparseMatrix")
genes1 <- fread(file.path(raw_dir, "GSE96583_batch2.genes.tsv.gz"), header = FALSE)
bcs1 <- readLines(gzfile(file.path(raw_dir, "GSM2560248_barcodes.tsv.gz")))
rownames(mtx1) <- make.unique(toupper(as.character(genes1[[2]])))
colnames(mtx1) <- bcs1
meta1 <- fread(file.path(raw_dir, "GSE96583_batch2.total.tsne.df.tsv.gz"))[stim == "ctrl"]
meta1 <- meta1[match(bcs1, meta1[[1]])]
c2c <- c("CD4 T cells"="T_lineage","CD8 T cells"="T_lineage","B cells"="B_lineage","NK cells"="NK_lineage",
         "CD14+ Monocytes"="Myeloid_lineage","FCGR3A+ Monocytes"="Myeloid_lineage",
         "Dendritic cells"="Myeloid_lineage","Megakaryocytes"="Platelet_lineage")
gt_comp1 <- unname(c2c[as.character(meta1$cell)]); names(gt_comp1) <- bcs1
sng1 <- bcs1[meta1$multiplets == "singlet" & !is.na(gt_comp1)]
uc1 <- extract_coarse_uc_tool5("GSE96583_Demuxlet_PBMC", mtx1, sng1, gt_comp1)
rm(mtx1); invisible(gc())

# 2) GSE108313 singlets
cat("Extracting real singlet coarse under-clustered mixtures for GSE108313...\n")
sp_dir <- file.path(raw_dir, "GSE108313_human_sparse")
mtx2 <- as(readMM(file.path(sp_dir, "matrix.mtx")), "CsparseMatrix")
rownames(mtx2) <- make.unique(toupper(readLines(file.path(sp_dir, "genes.tsv"))))
bcs2 <- readLines(file.path(sp_dir, "barcodes.tsv"))
colnames(mtx2) <- bcs2
hto_df <- fread(file.path(sp_dir, "hto_8batches.csv"))
hm <- as.matrix(hto_df[, -1, with = FALSE]); rownames(hm) <- hto_df[[1]]; hm <- hm[, bcs2, drop = FALSE]
sh <- CreateSeuratObject(counts = hm, assay = "HTO")
sh <- NormalizeData(sh, assay = "HTO", normalization.method = "CLR", margin = 2, verbose = FALSE)
sh <- HTODemux(sh, assay = "HTO", positive.quantile = 0.99, verbose = FALSE)
sng2 <- bcs2[sh$HTO_classification.global == "Singlet"]
rm(sh, hm, hto_df); invisible(gc())

# Assign singlet compartments on GSE108313 using clean CANON_PBMC_MODS
seu2_tmp <- NormalizeData(CreateSeuratObject(counts = mtx2[, sng2, drop = FALSE]), verbose = FALSE)
nm2 <- GetAssayData(seu2_tmp, assay = "RNA", layer = "data")
sm2 <- sapply(names(CANON_PBMC_MODS), function(cp) {
  gl <- intersect(CANON_PBMC_MODS[[cp]], rownames(nm2))
  as.numeric(Matrix::colMeans(nm2[gl, , drop = FALSE]))
})
q99 <- apply(sm2, 2, function(x) max(as.numeric(quantile(x, 0.99)), 0.1))
comp2 <- colnames(sm2)[max.col(sweep(sm2, 2, q99, "/"), ties.method = "first")]
names(comp2) <- sng2
rm(seu2_tmp, nm2); invisible(gc())

uc2 <- extract_coarse_uc_tool5("GSE108313_CellHashing_PBMC", mtx2, sng2, comp2)
rm(mtx2); invisible(gc())

uc_all <- rbindlist(list(uc1, uc2), fill = TRUE)

# Load all real experimental heterotypic doublet clusters from Eval B + Eval A (res0.80 >=50% real doublets)
evB <- fread(file.path(out_dir, "real_evalB_singlet_vs_heterotypic_detail.csv"))
evA <- fread(file.path(out_dir, "real_evalA_unsupervised_clusters.csv"))

pos_pair <- evB[gt_class == "real_het_doublet" & !is.na(tool5_amb_cond_max), .(
  cohort, eval_group, cluster_id, t5_gt = "REAL_HET_DOUBLET_PAIR",
  n_cells, real_dbl_frac_called, comp_pair = guard_active_excl, singlet_comp_str = NA_character_,
  tool5_amb_cond_max, tool5_amb_coexpr_pct, tool5_spearman_r, tool5_pred
)]
pos_eva <- evA[eval_group == "EvalA_std_res0.80" & gt_class == "real_doublet_enriched_ge50" & !is.na(tool5_amb_cond_max), .(
  cohort, eval_group, cluster_id, t5_gt = "REAL_UNSUP_DOUBLET_CLUSTER",
  n_cells, real_dbl_frac_called, comp_pair = guard_active_excl, singlet_comp_str,
  tool5_amb_cond_max, tool5_amb_coexpr_pct, tool5_spearman_r, tool5_pred
)]
pos_louv <- evB[gt_class == "real_het_doublet_louvain" & !is.na(tool5_amb_cond_max), .(
  cohort, eval_group, cluster_id, t5_gt = "REAL_HET_DOUBLET_LOUVAIN",
  n_cells, real_dbl_frac_called, comp_pair = guard_active_excl, singlet_comp_str = NA_character_,
  tool5_amb_cond_max, tool5_amb_coexpr_pct, tool5_spearman_r, tool5_pred
)]

t5_comp_dt <- rbindlist(list(pos_pair, pos_eva, pos_louv, uc_all), fill = TRUE)
fwrite(t5_comp_dt, file.path(out_dir, "real_tool5_comprehensive_detail.csv"), bom = TRUE)

# Compute exact summary stats
summ <- function(pos_d, neg_d, lbl) {
  tp <- sum(pos_d$tool5_amb_cond_max >= 0.40); pn <- nrow(pos_d); sci <- cp_ci(tp, pn)
  tn <- sum(neg_d$tool5_amb_cond_max <  0.40); nn <- nrow(neg_d); pci <- cp_ci(tn, nn)
  ak <- tp + tn; an <- pn + nn; aci <- cp_ci(ak, an)
  auc_r <- auroc_delong(c(rep(1L, pn), rep(0L, nn)), c(pos_d$tool5_amb_cond_max, neg_d$tool5_amb_cond_max))
  list(
    comparison = lbl,
    pos_ok = tp, pos_n = pn, sensitivity = round(tp/pn, 4), sens_ci = sci,
    pos_med_cmax = round(median(pos_d$tool5_amb_cond_max), 4),
    pos_med_spearman = round(median(pos_d$tool5_spearman_r), 4),
    neg_ok = tn, neg_n = nn, specificity = round(tn/nn, 4), spec_ci = pci,
    neg_med_cmax = round(median(neg_d$tool5_amb_cond_max), 4),
    neg_med_spearman = round(median(neg_d$tool5_spearman_r), 4),
    acc_ok = ak, acc_n = an, accuracy = round(ak/an, 4), acc_ci = aci,
    auroc = auc_r$auc, auroc_ci = c(auc_r$lo, auc_r$hi)
  )
}

pos_all <- rbindlist(list(pos_pair, pos_eva, pos_louv), fill = TRUE)
# Exclude platelet-adherent T-cell edge cluster separately as well to inspect biology transparently
uc_no_plt <- uc_all[!grepl("Platelet_lineage", comp_pair)]

out_json <- list(
  real_het_pairs_vs_all_real_uc = summ(pos_pair, uc_all, "Real_HetPair_Doublets_vs_All_Real_Coarse_Singlet_UC"),
  all_real_doublets_vs_all_real_uc = summ(pos_all, uc_all, "All_Real_Doublet_Clusters_vs_All_Real_Coarse_Singlet_UC"),
  all_real_doublets_vs_nonplatelet_uc = summ(pos_all, uc_no_plt, "All_Real_Doublet_Clusters_vs_NonPlatelet_Real_Coarse_Singlet_UC"),
  gse96583_real_dbl_vs_real_uc = summ(pos_all[cohort == "GSE96583_Demuxlet_PBMC"], uc_all[cohort == "GSE96583_Demuxlet_PBMC"], "GSE96583_Only"),
  gse108313_real_dbl_vs_real_uc = summ(pos_all[cohort == "GSE108313_CellHashing_PBMC"], uc_all[cohort == "GSE108313_CellHashing_PBMC"], "GSE108313_Only")
)
write_json(out_json, file.path(out_dir, "real_tool5_comprehensive_summary.json"), auto_unbox = TRUE, pretty = TRUE)

cat("\n=== REAL COARSE SINGLET UNDER-CLUSTERED MIXTURES (TOOL #5) ===\n")
print(uc_all[, .(cohort, cluster_id, n_cells, comp_pair, tool5_amb_cond_max, tool5_spearman_r, tool5_pred)])

cat("\n=== COMPREHENSIVE REAL-VS-REAL TOOL #5 SUMMARY ===\n")
for (k in names(out_json)) {
  x <- out_json[[k]]
  cat(sprintf("  %-36s | Sens=%2d/%2d (%.1f%% [%.1f-%.1f]) | Spec=%2d/%2d (%.1f%% [%.1f-%.1f]) | Acc=%.1f%% | AUROC=%.4f [%.4f-%.4f] | med+=%.4f vs med-=%.4f\n",
              k, x$pos_ok, x$pos_n, 100*x$sensitivity, 100*x$sens_ci[1], 100*x$sens_ci[2],
              x$neg_ok, x$neg_n, 100*x$specificity, 100*x$spec_ci[1], 100*x$spec_ci[2],
              100*x$accuracy, x$auroc, x$auroc_ci[1], x$auroc_ci[2], x$pos_med_cmax, x$neg_med_cmax))
}
