# ============================================================
# 31_eval_real_experimental_doublets.R
# Wave B - Task 2:
#   External Validation on TWO Orthogonal Real Experimental Ground-Truth
#   Human PBMC Doublet Cohorts (ZERO synthetic doublets, ZERO retuning):
#     1) GSE96583 (Kang et al. 2018, Nature Biotechnology):
#        Genetic SNP Demultiplexing (Demuxlet, 8 human donors, GSM2560248 ctrl PBMC)
#     2) GSE108313 (Stoeckius et al. 2018, Genome Biology):
#        Antibody-Oligo Cell Hashing (HTODemux, 8 PBMC batches, GSM2895282 + GSM2895283)
#
#   Evaluates EXACT Frozen bio_tools.py v2.2 Guardrail + Frozen Tool #5 (0.40 cutoff)
#   alongside scDblFinder (Unsup & Cluster-Aware), Scrublet (v0.2.3), and scds (hybrid/bcds/cxds):
#     - Cell-level AUROC (95% DeLong CI) against real experimental doublet vs singlet ground truth
#     - Evaluation A: 100% Unmanipulated Seurat clustering (res 0.5, 0.8 + coarse res 0.001..0.15)
#     - Evaluation B: Real Singlet Clusters vs Real Heterotypic Doublet Subpopulations
#       (clean canonical compartment pairs [no HLA-II/HBB] + pure Louvain doublet sub-clusters)
#     - Real-vs-Real Tool #5 separating 100% real experimental heterotypic doublets from
#       100% real low-resolution Louvain under-clustered singlet mixtures (AUROC + Clopper-Pearson CIs)
# ============================================================
.libPaths(c("D:/探索/r_lib", .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(scds)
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
tmp_dir  <- file.path(out_dir, "tmp_real_scrub")
dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)

panels_all  <- fromJSON(file.path(v2_dir, "sensitivity", "frozen_v22_panels.json"), simplifyVector = TRUE)
blood_panel <- panels_all[["Blood"]]
mt_stress_genes <- c("MT-CO1", "MT-CO2", "MT-CO3", "MT-ND1", "MT-ND2", "MT-ND4", "MT-ATP6", "MT-CYB")
frozen_blood_gene_union <- unique(toupper(c(unlist(blood_panel), mt_stress_genes)))

# Clean canonical PBMC compartment module anchors for objective single-cell lineage phenotyping
# of real experimental droplets (strictly excludes shared MHC-II HLA-*/CD74 and RBC HBB/HBA*)
CANON_PBMC_MODS <- list(
  T_lineage        = c("CD3D", "CD3E", "CD3G", "IL7R", "CD2", "LTB", "CD8A", "TRAC"),
  B_lineage        = c("MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "VPREB3", "TCL1A", "IGHD"),
  NK_lineage       = c("GNLY", "NKG7", "KLRD1", "KLRF1", "PRF1", "FGFBP2", "GZMB", "SPON2"),
  Myeloid_lineage  = c("LYZ", "S100A8", "S100A9", "CD14", "FCN1", "CST3", "VCAN", "MS4A7", "FCGR3A", "AIF1"),
  Platelet_lineage = c("PPBP", "PF4", "GNG11", "SDPR", "TUBB1", "GP9", "NRGN")
)

# --- Statistical Helpers ---
cp_ci <- function(k, n) {
  if (is.na(n) || n <= 0L) return(c(NA_real_, NA_real_))
  bt <- binom.test(as.integer(k), as.integer(n), conf.level = 0.95)
  round(as.numeric(bt$conf.int), 4)
}

auroc_delong <- function(y_bin, scores) {
  ok <- !is.na(y_bin) & !is.na(scores) & is.finite(scores)
  y <- as.integer(y_bin[ok])
  s <- as.numeric(scores[ok])
  if (length(unique(y)) < 2L) return(list(auc = NA_real_, lo = NA_real_, hi = NA_real_))
  rc <- suppressMessages(roc(y, s, levels = c(0, 1), direction = "<", quiet = TRUE))
  ci <- tryCatch(as.numeric(ci.auc(rc, method = "delong")), error = function(e) c(NA_real_, as.numeric(auc(rc)), NA_real_))
  list(auc = round(as.numeric(auc(rc)), 4), lo = round(ci[1], 4), hi = round(ci[3], 4))
}

get_layer <- function(obj, lyr) {
  tryCatch(
    GetAssayData(obj, assay = "RNA", layer = lyr),
    error = function(e) GetAssayData(obj, assay = "RNA", slot = lyr)
  )
}

# --- EXACT Frozen bio_tools.py v2.2 Decision Logic ---
classify_expr <- function(pin, pout, diff, avg_e) {
  ifelse(pin < 0.05 & avg_e < 0.08, "ABSENT",
  ifelse(pin >= 0.40 & diff >= 0.25, "HIGH_SPECIFIC",
  ifelse(pin >= 0.20 & diff >= 0.12, "MODERATE_SPECIFIC",
  ifelse(pin >= 0.40 & diff < 0.10, "EXPRESSED_NONSPECIFIC", "LOW_OR_WEAK"))))
}

run_frozen_screen <- function(norm_sub, bg_pct, bg_avg, panel_list, tissue_key = "Blood") {
  genes_up <- rownames(norm_sub)
  pin   <- round(as.numeric(Matrix::rowMeans(norm_sub > 0)), 4)
  avg_e <- round(as.numeric(Matrix::rowMeans(norm_sub)), 4)
  names(pin)   <- genes_up
  names(avg_e) <- genes_up

  full_panel <- panel_list
  full_panel[["MT_Stress_Artifact"]] <- mt_stress_genes

  strong_lineages <- character(0)
  comp_score <- numeric(0)
  comp_pos_genes <- list()
  mt_pos_n <- 0L

  for (lin in names(full_panel)) {
    gl <- intersect(toupper(full_panel[[lin]]), genes_up)
    if (length(gl) == 0L) next
    p_in  <- pin[gl]
    p_out <- bg_pct[gl]
    d_pct <- round(p_in - p_out, 4)
    a_exp <- avg_e[gl]
    calls <- classify_expr(p_in, p_out, d_pct, a_exp)
    pos_idx <- which(calls %in% c("HIGH_SPECIFIC", "MODERATE_SPECIFIC"))
    if (lin == "MT_Stress_Artifact") {
      mt_pos_n <- length(pos_idx)
      next
    }
    max_diff <- if (length(d_pct) > 0L) max(d_pct) else 0.0
    ultra <- any(p_in[pos_idx] >= 0.70 & d_pct[pos_idx] >= 0.55)
    if ((length(pos_idx) >= 2L && max_diff >= 0.25) || ultra) {
      strong_lineages <- c(strong_lineages, lin)
      ord <- pos_idx[order(-d_pct[pos_idx], -p_in[pos_idx])]
      comp_pos_genes[[lin]] <- gl[ord]
      comp_score[lin] <- max_diff + 0.05 * length(pos_idx)
    }
  }

  active_excl <- strong_lineages
  if (tissue_key == "Blood" && "T_lineage" %in% active_excl && "NK_lineage" %in% active_excl) {
    active_excl <- setdiff(active_excl, "NK_lineage")
  }
  top2 <- if (length(active_excl) >= 2L) names(sort(comp_score[active_excl], decreasing = TRUE))[1:2] else character(0)

  dbl_al <- length(active_excl) >= 2L
  nol_al <- length(strong_lineages) == 0L
  mt_al  <- (mt_pos_n >= 3L) && nol_al

  detail_str <- paste(vapply(active_excl, function(ln) {
    paste0(ln, "[", paste(head(comp_pos_genes[[ln]], 3L), collapse=","), "]")
  }, character(1)), collapse = "; ")

  list(
    doublet_alert = dbl_al,
    no_lineage_alert = nol_al,
    mt_alert = mt_al,
    any_alert = dbl_al || nol_al || mt_al,
    n_active_exclusive = length(active_excl),
    active_exclusive = paste(active_excl, collapse = ";"),
    active_detail = detail_str,
    strong_lineages = paste(strong_lineages, collapse = ";"),
    top2_comps = top2,
    comp_pos_genes = comp_pos_genes
  )
}

# --- EXACT Frozen Tool #5 (amb_cond_max, cutoff = 0.40) ---
compute_tool5 <- function(norm_sub, genesA, genesB) {
  genesA <- intersect(genesA, rownames(norm_sub))
  genesB <- intersect(genesB, rownames(norm_sub))
  if (length(genesA) == 0L || length(genesB) == 0L) {
    return(list(amb_cond_max = NA_real_, amb_coexpr_pct = NA_real_, mod_spearman_r = NA_real_))
  }
  top3A <- head(genesA, 3L)
  top3B <- head(genesB, 3L)
  scoreA <- as.numeric(Matrix::colMeans(norm_sub[top3A, , drop = FALSE]))
  scoreB <- as.numeric(Matrix::colMeans(norm_sub[top3B, , drop = FALSE]))
  sp_r <- suppressWarnings(cor(scoreA, scoreB, method = "spearman"))
  if (is.na(sp_r)) sp_r <- 0.0

  posA <- scoreA[scoreA > 0]
  posB <- scoreB[scoreB > 0]
  thrA <- if (length(posA) > 0L) max(0.8, 0.5 * median(posA)) else 0.8
  thrB <- if (length(posB) > 0L) max(0.8, 0.5 * median(posB)) else 0.8
  hiA <- scoreA >= thrA
  hiB <- scoreB >= thrB
  apA <- mean(hiA); apB <- mean(hiB); apAB <- mean(hiA & hiB)
  a_cmax <- max(if (apA > 0) apAB / apA else 0.0, if (apB > 0) apAB / apB else 0.0)
  list(
    amb_cond_max = round(a_cmax, 4),
    amb_coexpr_pct = round(apAB, 4),
    mod_spearman_r = round(sp_r, 4)
  )
}

# --- Run Scrublet via Python helper ---
run_scrublet_cohort <- function(counts_mat, cohort_tag, emp_dbr = 0.10) {
  mtx_f <- file.path(tmp_dir, paste0(cohort_tag, ".mtx"))
  bc_f  <- file.path(tmp_dir, paste0(cohort_tag, "_barcodes.txt"))
  csv_f <- file.path(tmp_dir, paste0(cohort_tag, "_scrublet.csv"))
  writeMM(counts_mat, mtx_f)
  writeLines(colnames(counts_mat), bc_f)
  cmd_args <- c(
    file.path(base, "scripts", "31b_run_scrublet_real_cohorts.py"),
    "--mtx", mtx_f,
    "--barcodes", bc_f,
    "--out-csv", csv_f,
    "--expected-dbr", "0.06",
    "--emp-dbr", sprintf("%.4f", emp_dbr),
    "--n-pcs", "20",
    "--seed", "20261127"
  )
  rc <- system2("python", args = cmd_args, stdout = "", stderr = "")
  if (rc != 0L) stop("Scrublet helper failed for ", cohort_tag)
  dt <- fread(csv_f)
  unlink(c(mtx_f, bc_f, csv_f))
  dt
}

# Score cells against clean canonical PBMC modules & calibrate strictly on real singlets
score_and_classify_pbmc <- function(norm_mat, mod_list, singlet_mask, singlet_gt_comp = NULL) {
  comps <- names(mod_list)
  score_mat <- matrix(0.0, nrow = ncol(norm_mat), ncol = length(comps),
                      dimnames = list(colnames(norm_mat), comps))
  for (cp in comps) {
    gl <- intersect(mod_list[[cp]], rownames(norm_mat))
    if (length(gl) > 0L) {
      score_mat[, cp] <- as.numeric(Matrix::colMeans(norm_mat[gl, , drop = FALSE]))
    }
  }

  s_idx <- which(singlet_mask)
  if (is.null(singlet_gt_comp)) {
    # Normalize each compartment by its 99th percentile among singlets for unbiased top-1 singlet call
    q99 <- apply(score_mat[s_idx, , drop = FALSE], 2, function(x) max(as.numeric(quantile(x, 0.99)), 0.1))
    scaled <- sweep(score_mat, 2, q99, "/")
    best_c <- comps[max.col(scaled, ties.method = "first")]
    names(best_c) <- colnames(norm_mat)
    singlet_gt_comp <- best_c[s_idx]
  }

  # Calibrate per-compartment positivity threshold strictly on real singlets.
  # Note: In 8-donor multiplexed cohorts, ~1/8 (12.5%) of physical doublets are intra-donor
  # and therefore labeled "singlet" by Demuxlet/HTO (~1.5-2.5% contamination of singlets).
  # Using q95 (well below the intra-donor doublet tail) capped at 0.55 * in-lineage median
  # (and excluding T/NK mutual cytotoxic overlap) prevents intra-donor doublets from inflating tau.
  taus <- numeric(length(comps)); names(taus) <- comps
  s_scores <- score_mat[s_idx, , drop = FALSE]
  for (cp in comps) {
    excl_others <- if (cp == "T_lineage") c("T_lineage", "NK_lineage") else if (cp == "NK_lineage") c("NK_lineage", "T_lineage") else cp
    out_v <- s_scores[!(singlet_gt_comp %in% excl_others), cp]
    in_v  <- s_scores[singlet_gt_comp == cp, cp]
    t95   <- as.numeric(quantile(out_v, 0.95, na.rm = TRUE))
    med_in <- as.numeric(median(in_v, na.rm = TRUE))
    tau_val <- max(0.35, min(max(t95, 0.35), max(0.35, 0.55 * med_in)))
    taus[cp] <- round(tau_val, 4)
    cat(sprintf("    %-18s | non-lin q95=%.3f | in-lin med=%.3f -> tau=%.3f | in-lin TPR=%.1f%% | non-lin FPR=%.1f%%\n",
                cp, t95, med_in, taus[cp],
                100 * mean(in_v >= taus[cp], na.rm = TRUE),
                100 * mean(out_v >= taus[cp], na.rm = TRUE)))
  }

  active_mat <- sweep(score_mat, 2, taus, ">=")
  norm_s <- sweep(score_mat, 2, pmax(taus, 0.05), "/")
  pred_top1 <- comps[max.col(norm_s, ties.method = "first")]
  names(pred_top1) <- colnames(norm_mat)
  singlet_acc <- mean(pred_top1[s_idx] == singlet_gt_comp)

  pair_label <- rep("low_signal_homotypic", ncol(norm_mat))
  is_het <- rep(FALSE, ncol(norm_mat))
  for (i in seq_len(ncol(norm_mat))) {
    act <- comps[active_mat[i, ]]
    if ("T_lineage" %in% act && "NK_lineage" %in% act) {
      act <- if (norm_s[i, "T_lineage"] >= norm_s[i, "NK_lineage"]) setdiff(act, "NK_lineage") else setdiff(act, "T_lineage")
    }
    if (length(act) >= 2L) {
      ord <- act[order(-norm_s[i, act])]
      pair_label[i] <- paste(sort(ord[1:2]), collapse = "+")
      is_het[i] <- TRUE
    } else if (length(act) == 1L) {
      pair_label[i] <- paste0("homotypic_", act[1])
    }
  }
  names(pair_label) <- colnames(norm_mat)
  names(is_het) <- colnames(norm_mat)

  list(
    taus = taus,
    singlet_acc = round(singlet_acc, 4),
    pred_top1 = pred_top1,
    pair_label = pair_label,
    is_het = is_het
  )
}

# Aggregate all detectors + Frozen v2.2 Guardrail + Tool #5 on any cell subset `cells_c`
eval_cluster_all_methods <- function(cells_c, all_cells, norm_p, det_dt, cluster_label,
                                     cohort_name, eval_group, gt_class) {
  out_c <- setdiff(all_cells, cells_c)
  out_m <- norm_p[, out_c, drop = FALSE]
  bg_pct <- round(as.numeric(Matrix::rowMeans(out_m > 0)), 4)
  bg_avg <- round(as.numeric(Matrix::rowMeans(out_m)), 4)
  names(bg_pct) <- rownames(norm_p)
  names(bg_avg) <- rownames(norm_p)

  norm_sub <- norm_p[, cells_c, drop = FALSE]
  scr <- run_frozen_screen(norm_sub, bg_pct, bg_avg, blood_panel, tissue_key = "Blood")

  t5_cmax <- NA_real_; t5_co <- NA_real_; t5_sp <- NA_real_; t5_pred <- "NO_STAGE1_CONFLICT"
  if (isTRUE(scr$doublet_alert) && length(scr$top2_comps) == 2L) {
    c1 <- scr$top2_comps[1]; c2 <- scr$top2_comps[2]
    t5 <- compute_tool5(norm_sub, scr$comp_pos_genes[[c1]], scr$comp_pos_genes[[c2]])
    t5_cmax <- t5$amb_cond_max
    t5_co   <- t5$amb_coexpr_pct
    t5_sp   <- t5$mod_spearman_r
    t5_pred <- if (!is.na(t5_cmax) && t5_cmax >= 0.40) "PHYSICAL_DOUBLET" else "UNDER_CLUSTERED_MIXTURE"
  }

  sub_d <- det_dt[barcode %in% cells_c]
  n_sng <- sum(sub_d$gt_multiplet == "singlet")
  n_dbl <- sum(sub_d$gt_multiplet == "doublet")
  n_amb <- sum(sub_d$gt_multiplet == "ambiguous")
  dbl_frac_all    <- round(n_dbl / nrow(sub_d), 4)
  dbl_frac_called <- if ((n_sng + n_dbl) > 0L) round(n_dbl / (n_sng + n_dbl), 4) else NA_real_

  data.table(
    cohort = cohort_name,
    eval_group = eval_group,
    cluster_id = cluster_label,
    gt_class = gt_class,
    n_cells = nrow(sub_d),
    n_singlet = n_sng,
    n_doublet = n_dbl,
    n_ambiguous = n_amb,
    real_dbl_frac_all = dbl_frac_all,
    real_dbl_frac_called = dbl_frac_called,
    real_het_frac_among_dbl = if (n_dbl > 0L) round(mean(sub_d[gt_multiplet == "doublet"]$is_het), 4) else NA_real_,
    # Frozen v2.2 Guardrail
    guard_doublet_alert = scr$doublet_alert,
    guard_no_lineage_alert = scr$no_lineage_alert,
    guard_mt_alert = scr$mt_alert,
    guard_any_alert = scr$any_alert,
    guard_active_excl = scr$active_exclusive,
    guard_active_detail = scr$active_detail,
    # Tool #5
    tool5_amb_cond_max = t5_cmax,
    tool5_amb_coexpr_pct = t5_co,
    tool5_spearman_r = t5_sp,
    tool5_pred = t5_pred,
    # Classical droplet detectors
    scdbl_unsuper_score = round(mean(sub_d$scdbl_u_score), 4),
    scdbl_unsuper_frac  = round(mean(sub_d$scdbl_u_call), 4),
    scdbl_clust_score   = round(mean(sub_d$scdbl_c_score), 4),
    scdbl_clust_frac    = round(mean(sub_d$scdbl_c_call), 4),
    scrub_mean_score    = round(mean(sub_d$scrub_score), 4),
    scrub_frac_auto     = round(mean(sub_d$scrub_pred_auto), 4),
    scrub_frac_q06      = round(mean(sub_d$scrub_pred_q06), 4),
    scrub_frac_qemp     = round(mean(sub_d$scrub_pred_qemp), 4),
    scds_hybrid_score   = round(mean(sub_d$scds_hybrid_score), 4),
    scds_hybrid_frac_est  = round(mean(sub_d$scds_hybrid_call_est), 4),
    scds_hybrid_frac_qemp = round(mean(sub_d$scds_hybrid_call_qemp), 4),
    scds_bcds_frac_est    = round(mean(sub_d$scds_bcds_call_est), 4),
    scds_cxds_frac_est    = round(mean(sub_d$scds_cxds_call_est), 4)
  )
}

# ============================================================
# MAIN COHORT EVALUATION RUNNER
# ============================================================
run_real_cohort_eval <- function(cohort_name, counts_mat, gt_multiplet, gt_donor,
                                 gt_cell_author = NULL, gt_comp_author = NULL) {
  cat(sprintf("\n==========================================================\n"))
  cat(sprintf("COHORT: %s | %d genes x %d cells\n", cohort_name, nrow(counts_mat), ncol(counts_mat)))
  cat(sprintf("==========================================================\n"))

  rownames(counts_mat) <- make.unique(toupper(rownames(counts_mat)))
  if (!inherits(counts_mat, "dgCMatrix")) counts_mat <- as(counts_mat, "CsparseMatrix")
  all_cells <- colnames(counts_mat)

  n_tot <- length(all_cells)
  n_sng <- sum(gt_multiplet == "singlet")
  n_dbl <- sum(gt_multiplet == "doublet")
  n_amb <- sum(gt_multiplet == "ambiguous")
  emp_dbr <- n_dbl / max(1L, n_sng + n_dbl)
  cat(sprintf("Ground truth: Total=%d | Singlet=%d (%.1f%%) | Doublet=%d (%.1f%% of called) | Ambig=%d | Donors/Tags=%d\n",
              n_tot, n_sng, 100*n_sng/n_tot, n_dbl, 100*emp_dbr, n_amb, length(unique(na.omit(gt_donor)))))

  # 1) Standard Unmanipulated Seurat Pipeline (ALL cells)
  cat("[1/5] Running standard Seurat preprocessing + PCA(20) + Louvain clustering...\n")
  seu <- CreateSeuratObject(counts = counts_mat, min.cells = 0, min.features = 0)
  seu <- NormalizeData(seu, verbose = FALSE)
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
  seu <- RunPCA(seu, features = VariableFeatures(seu), npcs = 20, verbose = FALSE)
  seu <- FindNeighbors(seu, dims = 1:15, verbose = FALSE)

  cl_by_res <- list()
  for (rv in c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.15, 0.50, 0.80)) {
    seu <- FindClusters(seu, resolution = rv, verbose = FALSE)
    v <- as.character(Idents(seu)); names(v) <- colnames(seu)
    cl_by_res[[sprintf("res_%.3f", rv)]] <- v
  }
  cl_08 <- cl_by_res[["res_0.800"]]

  norm_mat <- get_layer(seu, "data")
  rownames(norm_mat) <- rownames(counts_mat)
  panel_genes <- intersect(frozen_blood_gene_union, rownames(norm_mat))
  norm_p <- norm_mat[panel_genes, , drop = FALSE]

  # 2) Run All 3 Classical Droplet Detectors on Full Unmanipulated Cohort
  cat("[2/5] Running scDblFinder (Unsup + Cluster-Aware), scds (hybrid), and Scrublet...\n")
  keep_g <- Matrix::rowSums(counts_mat > 0) >= 3
  sce_base <- SingleCellExperiment(assays = list(counts = counts_mat[keep_g, , drop = FALSE]))

  set.seed(20261127)
  sce_u <- suppressMessages(suppressWarnings(scDblFinder(sce_base, verbose = FALSE)))
  set.seed(20261127)
  sce_c <- suppressMessages(suppressWarnings(scDblFinder(sce_base, clusters = factor(cl_08), verbose = FALSE)))

  set.seed(20261127)
  nt <- min(500L, nrow(sce_base))
  sce_scds <- suppressMessages(suppressWarnings(
    cxds_bcds_hybrid(sce_base, cxdsArgs = list(ntop = nt), bcdsArgs = list(ntop = nt),
                     estNdbl = TRUE, verb = FALSE)
  ))
  cd_scds <- as.data.frame(colData(sce_scds))

  scrub_dt <- run_scrublet_cohort(counts_mat, cohort_name, emp_dbr = emp_dbr)
  scrub_dt <- scrub_dt[match(all_cells, barcode)]

  hy_s <- as.numeric(cd_scds$hybrid_score)
  hy_qemp <- hy_s >= as.numeric(quantile(hy_s, 1.0 - emp_dbr, na.rm = TRUE))

  det_dt <- data.table(
    barcode = all_cells,
    gt_multiplet = as.character(gt_multiplet),
    gt_donor = as.character(gt_donor),
    gt_cell_author = if (!is.null(gt_cell_author)) as.character(gt_cell_author) else NA_character_,
    gt_comp_author = if (!is.null(gt_comp_author)) as.character(gt_comp_author) else NA_character_,
    cl_05 = cl_by_res[["res_0.500"]][all_cells],
    cl_08 = cl_08[all_cells],
    scdbl_u_score = as.numeric(sce_u$scDblFinder.score),
    scdbl_u_call  = as.character(sce_u$scDblFinder.class) == "doublet",
    scdbl_c_score = as.numeric(sce_c$scDblFinder.score),
    scdbl_c_call  = as.character(sce_c$scDblFinder.class) == "doublet",
    scrub_score     = as.numeric(scrub_dt$scrub_score),
    scrub_pred_auto = as.logical(scrub_dt$scrub_pred_auto),
    scrub_pred_q06  = as.logical(scrub_dt$scrub_pred_q06),
    scrub_pred_qemp = as.logical(scrub_dt$scrub_pred_qemp),
    scds_cxds_score   = as.numeric(cd_scds$cxds_score),
    scds_bcds_score   = as.numeric(cd_scds$bcds_score),
    scds_hybrid_score = hy_s,
    scds_cxds_call_est    = as.logical(cd_scds$cxds_call),
    scds_bcds_call_est    = as.logical(cd_scds$bcds_call),
    scds_hybrid_call_est  = as.logical(cd_scds$hybrid_call),
    scds_hybrid_call_qemp = as.logical(hy_qemp)
  )

  # Cell-Level Ground-Truth Verification
  called <- det_dt[gt_multiplet %in% c("singlet", "doublet")]
  y_bin <- as.integer(called$gt_multiplet == "doublet")
  cell_metrics <- rbindlist(lapply(list(
    list(det = "scDblFinder_Unsupervised",  sc = called$scdbl_u_score,     pr = called$scdbl_u_call),
    list(det = "scDblFinder_ClusterAware",  sc = called$scdbl_c_score,     pr = called$scdbl_c_call),
    list(det = "Scrublet_AutoThr",          sc = called$scrub_score,       pr = called$scrub_pred_auto),
    list(det = "Scrublet_RateQ06",          sc = called$scrub_score,       pr = called$scrub_pred_q06),
    list(det = "Scrublet_RateQemp",         sc = called$scrub_score,       pr = called$scrub_pred_qemp),
    list(det = "scds_hybrid_estNdbl",       sc = called$scds_hybrid_score, pr = called$scds_hybrid_call_est),
    list(det = "scds_hybrid_RateQemp",      sc = called$scds_hybrid_score, pr = called$scds_hybrid_call_qemp),
    list(det = "scds_bcds_estNdbl",         sc = called$scds_bcds_score,   pr = called$scds_bcds_call_est),
    list(det = "scds_cxds_estNdbl",         sc = called$scds_cxds_score,   pr = called$scds_cxds_call_est)
  ), function(item) {
    a <- auroc_delong(y_bin, item$sc)
    tp <- sum(item$pr & y_bin == 1L); fn <- sum(!item$pr & y_bin == 1L)
    tn <- sum(!item$pr & y_bin == 0L); fp <- sum(item$pr & y_bin == 0L)
    data.table(
      cohort = cohort_name, n_total = n_tot, n_singlet = n_sng, n_doublet = n_dbl,
      n_ambiguous = n_amb, emp_dbl_rate = round(emp_dbr, 4),
      n_donors_or_tags = length(unique(na.omit(gt_donor))),
      detector = item$det,
      cell_auroc = a$auc, cell_auroc_ci_lo = a$lo, cell_auroc_ci_hi = a$hi,
      cell_sensitivity = round(tp / max(1L, tp + fn), 4),
      cell_specificity = round(tn / max(1L, tn + fp), 4),
      cell_precision   = round(tp / max(1L, tp + fp), 4),
      pred_dbl_rate    = round(mean(item$pr), 4)
    )
  }))

  # 3) Clean Canonical PBMC Compartment Scoring (calibrated strictly on real singlets)
  cat("[3/5] Phenotyping real wet-lab doublets with clean canonical PBMC modules (no HLA-II/HBB)...\n")
  sng_mask <- (gt_multiplet == "singlet")
  cal_mask <- if (!is.null(gt_comp_author)) (sng_mask & !is.na(gt_comp_author)) else sng_mask
  cal_gt   <- if (!is.null(gt_comp_author)) gt_comp_author[cal_mask] else NULL
  cls_res  <- score_and_classify_pbmc(norm_mat, CANON_PBMC_MODS, cal_mask, cal_gt)
  cat(sprintf("  Singlet compartment accuracy (vs %s): %.2f%%\n",
              if (!is.null(gt_comp_author)) "author labels" else "self-calibrated",
              100 * cls_res$singlet_acc))

  det_dt[, canon_comp := cls_res$pred_top1[barcode]]
  det_dt[, comp_use := ifelse(!is.na(gt_comp_author), gt_comp_author, canon_comp)]
  det_dt[, is_het := cls_res$is_het[barcode]]
  det_dt[, pair_label := cls_res$pair_label[barcode]]

  dbl_tab <- sort(table(det_dt[gt_multiplet == "doublet"]$pair_label), decreasing = TRUE)
  cat("Real experimental doublet breakdown:\n")
  print(dbl_tab)

  # 4) Evaluation A: 100% Unmanipulated Seurat Unsupervised Clusters (res 0.5, 0.8 + coarse low-res)
  cat("[4/5] Evaluation A: Unmanipulated Seurat unsupervised clusters & real low-res under-clustering...\n")
  evalA_rows <- list()

  for (rv in c(0.50, 0.80)) {
    cl_v <- cl_by_res[[sprintf("res_%.3f", rv)]]
    for (cid in sort(unique(cl_v))) {
      cells_c <- names(cl_v)[cl_v == cid]
      if (length(cells_c) < 20L) next
      sub_d <- det_dt[barcode %in% cells_c]
      n_s <- sum(sub_d$gt_multiplet == "singlet")
      n_d <- sum(sub_d$gt_multiplet == "doublet")
      d_frac <- if ((n_s + n_d) > 0L) n_d / (n_s + n_d) else 0
      s_comps <- sub_d[gt_multiplet == "singlet"]$comp_use
      ctab <- if (length(s_comps) > 0L) sort(table(s_comps) / length(s_comps), decreasing = TRUE) else c(Unknown = 1)
      dom_f <- as.numeric(ctab[1]); dom_name <- names(ctab)[1]
      major_c <- names(ctab)[ctab >= 0.10]
      excl_m <- if ("T_lineage" %in% major_c && "NK_lineage" %in% major_c) setdiff(major_c, "NK_lineage") else major_c
      amb_f <- mean(sub_d$gt_multiplet == "ambiguous")

      gtc <- if (d_frac >= 0.50) {
        "real_doublet_enriched_ge50"
      } else if (amb_f >= 0.50) {
        "real_negative_lowqual_artifact"
      } else if (d_frac >= 0.25) {
        "real_doublet_enriched_25_50"
      } else if (d_frac < 0.15 && dom_f >= 0.85) {
        "pure_real_singlet"
      } else if (d_frac < 0.20 && dom_f < 0.85 && length(excl_m) >= 2L) {
        "real_mixed_cluster_stdres"
      } else {
        "other_cluster"
      }
      row <- eval_cluster_all_methods(cells_c, all_cells, norm_p, det_dt,
                                      sprintf("res%.2f_C%s", rv, cid),
                                      cohort_name, sprintf("EvalA_std_res%.2f", rv), gtc)
      row[, resolution := rv]
      row[, dom_singlet_comp := dom_name]
      row[, dom_singlet_frac := round(dom_f, 4)]
      row[, singlet_comp_str := paste(sprintf("%s=%.1f%%", names(ctab), 100*as.numeric(ctab)), collapse="; ")]
      evalA_rows[[length(evalA_rows) + 1L]] <- row
    }
  }

  # Coarse low-resolution Louvain clustering on:
  #   (a) Full unmanipulated cohort (res = 0.001..0.15)
  #   (b) Real experimental singlet cohort (res = 0.001..0.15) — pure real singlets merged by low-res Louvain!
  seen_sigs <- character(0)
  for (rv in c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.15)) {
    cl_v <- cl_by_res[[sprintf("res_%.3f", rv)]]
    for (cid in sort(unique(cl_v))) {
      cells_c <- names(cl_v)[cl_v == cid]
      if (length(cells_c) < 30L || length(setdiff(all_cells, cells_c)) < 30L) next
      sig <- paste0("FULL:", length(cells_c), ":", paste(head(sort(cells_c), 5), collapse=","), ":", paste(tail(sort(cells_c), 5), collapse=","))
      if (sig %in% seen_sigs) next
      seen_sigs <- c(seen_sigs, sig)

      sub_d <- det_dt[barcode %in% cells_c]
      n_s <- sum(sub_d$gt_multiplet == "singlet")
      n_d <- sum(sub_d$gt_multiplet == "doublet")
      d_frac <- if ((n_s + n_d) > 0L) n_d / (n_s + n_d) else 0
      amb_f <- mean(sub_d$gt_multiplet == "ambiguous")
      s_comps <- sub_d[gt_multiplet == "singlet"]$comp_use
      ctab <- sort(table(s_comps) / length(s_comps), decreasing = TRUE)
      dom_f <- as.numeric(ctab[1])
      major_c <- names(ctab)[ctab >= 0.10]
      excl_m <- if ("T_lineage" %in% major_c && "NK_lineage" %in% major_c) setdiff(major_c, "NK_lineage") else major_c

      if (d_frac < 0.25 && amb_f < 0.40 && dom_f < 0.85 && length(excl_m) >= 2L) {
        row <- eval_cluster_all_methods(cells_c, all_cells, norm_p, det_dt,
                                        sprintf("coarse_full_res%.3f_C%s", rv, cid),
                                        cohort_name, "EvalA_coarse_full_undercluster",
                                        "real_lowres_underclustered_mixture")
        row[, resolution := rv]
        row[, dom_singlet_comp := names(ctab)[1]]
        row[, dom_singlet_frac := round(dom_f, 4)]
        row[, singlet_comp_str := paste(sprintf("%s=%.1f%%", names(ctab), 100*as.numeric(ctab)), collapse="; ")]
        evalA_rows[[length(evalA_rows) + 1L]] <- row
      }
    }
  }

  # Also run Seurat clustering purely on the real experimental SINGLET droplets
  # (used both for GSE108313 pure singlet clusters at res=0.5 AND real singlet low-res Louvain under-clustering!)
  sng_cells_all <- det_dt[gt_multiplet == "singlet"]$barcode
  cat(sprintf("Clustering %d real experimental singlets (for clean singlet lineages & pure singlet coarse Louvain)...\n", length(sng_cells_all)))
  seu_sng <- subset(seu, cells = sng_cells_all)
  seu_sng <- FindVariableFeatures(seu_sng, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  seu_sng <- ScaleData(seu_sng, features = VariableFeatures(seu_sng), verbose = FALSE)
  seu_sng <- RunPCA(seu_sng, features = VariableFeatures(seu_sng), npcs = 20, verbose = FALSE)
  seu_sng <- FindNeighbors(seu_sng, dims = 1:15, verbose = FALSE)

  seen_sng_sigs <- character(0)
  add_coarse_sng_cl <- function(cl_vec, tag_prefix, rv_val) {
    for (cid in sort(unique(cl_vec))) {
      cells_c <- names(cl_vec)[cl_vec == cid]
      if (length(cells_c) < 30L || length(setdiff(sng_cells_all, cells_c)) < 30L) next
      sig <- paste0("SNG:", length(cells_c), ":", paste(head(sort(cells_c), 5), collapse=","), ":", paste(tail(sort(cells_c), 5), collapse=","))
      if (sig %in% seen_sng_sigs) next
      seen_sng_sigs <<- c(seen_sng_sigs, sig)

      s_comps <- det_dt[barcode %in% cells_c]$comp_use
      ctab <- sort(table(s_comps) / length(s_comps), decreasing = TRUE)
      dom_f <- as.numeric(ctab[1])
      major_c <- names(ctab)[ctab >= 0.10]
      excl_m <- if ("T_lineage" %in% major_c && "NK_lineage" %in% major_c) setdiff(major_c, "NK_lineage") else major_c
      if (dom_f < 0.85 && length(excl_m) >= 2L) {
        row <- eval_cluster_all_methods(cells_c, sng_cells_all, norm_p, det_dt,
                                        sprintf("%s_C%s", tag_prefix, cid),
                                        cohort_name, "EvalA_coarse_singlet_undercluster",
                                        "real_singlet_lowres_underclustered_mixture")
        row[, resolution := rv_val]
        row[, dom_singlet_comp := names(ctab)[1]]
        row[, dom_singlet_frac := round(dom_f, 4)]
        row[, singlet_comp_str := paste(sprintf("%s=%.1f%%", names(ctab), 100*as.numeric(ctab)), collapse="; ")]
        evalA_rows[[length(evalA_rows) + 1L]] <<- row
      }
    }
  }

  # 1) Real low-resolution Louvain under-clustering (k=20, res = 0.0005..0.15)
  for (rv in c(0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.15)) {
    seu_sng <- FindClusters(seu_sng, resolution = rv, verbose = FALSE)
    cl_s <- as.character(Idents(seu_sng)); names(cl_s) <- colnames(seu_sng)
    add_coarse_sng_cl(cl_s, sprintf("coarse_sng_louv_res%.4f", rv), rv)
  }
  # 2) Real coarse PCA k-means under-clustering (k = 2, 3) on real singlets (100% algorithmic, zero synthetic mixing!)
  pca_emb <- Embeddings(seu_sng, "pca")[, 1:15, drop = FALSE]
  for (kk in c(2L, 3L)) {
    set.seed(20261127L + kk)
    km <- kmeans(pca_emb, centers = kk, nstart = 10, iter.max = 50)
    cl_k <- as.character(km$cluster); names(cl_k) <- rownames(pca_emb)
    add_coarse_sng_cl(cl_k, sprintf("coarse_sng_kmeans_k%d", kk), as.numeric(kk))
  }
  evalA_dt <- rbindlist(evalA_rows, fill = TRUE)

  # 5) Evaluation B: Real Singlet Clusters vs Real Experimental Heterotypic Doublet Subpopulations
  cat("[5/5] Evaluation B: Real singlet clusters vs real experimental heterotypic doublet subpopulations...\n")
  evalB_rows <- list()

  # B0: Real Singlet Clusters
  if (!is.null(gt_cell_author)) {
    for (ct in sort(unique(na.omit(gt_cell_author)))) {
      cells_c <- det_dt[gt_multiplet == "singlet" & gt_cell_author == ct]$barcode
      if (length(cells_c) < 20L) next
      evalB_rows[[length(evalB_rows) + 1L]] <- eval_cluster_all_methods(
        cells_c, all_cells, norm_p, det_dt, paste0("Singlet_", ct),
        cohort_name, "EvalB_real_singlet_author", "real_singlet"
      )
    }
  } else {
    # Cluster the real HTO-Singlets in GSE108313 at standard res=0.50; keep clean lineage-dominant singlet clusters
    # (note: T+NK cytotoxic cluster treated as single lymphoid lineage per Blood biology)
    seu_sng <- FindClusters(seu_sng, resolution = 0.50, verbose = FALSE)
    cl_s05 <- as.character(Idents(seu_sng)); names(cl_s05) <- colnames(seu_sng)
    for (cid in sort(unique(cl_s05))) {
      cells_c <- names(cl_s05)[cl_s05 == cid]
      if (length(cells_c) < 30L) next
      s_comps <- det_dt[barcode %in% cells_c]$comp_use
      ctab <- sort(table(s_comps) / length(s_comps), decreasing = TRUE)
      dom_f <- as.numeric(ctab[1]); dom_name <- names(ctab)[1]
      tnk_f <- sum(ctab[intersect(names(ctab), c("T_lineage", "NK_lineage"))])
      eff_dom_f <- if (dom_name %in% c("T_lineage", "NK_lineage")) max(dom_f, tnk_f) else dom_f
      mt_g <- intersect(grep("^MT-", rownames(counts_mat), value = TRUE), rownames(counts_mat))
      med_mt <- median(Matrix::colSums(counts_mat[mt_g, cells_c, drop=FALSE]) / pmax(1, Matrix::colSums(counts_mat[, cells_c, drop=FALSE])))
      cat(sprintf("  GSE108313 HTO-Singlet res0.5_C%s: n=%d | dom=%s (%.1f%%, eff=%.1f%%) | med_MT=%.1f%%\n",
                  cid, length(cells_c), dom_name, 100*dom_f, 100*eff_dom_f, 100*med_mt))
      if (eff_dom_f >= 0.80 && med_mt < 0.15) {
        evalB_rows[[length(evalB_rows) + 1L]] <- eval_cluster_all_methods(
          cells_c, sng_cells_all, norm_p, det_dt,
          sprintf("Singlet_HTO_res05_C%s_%s", cid, dom_name),
          cohort_name, "EvalB_real_singlet_hto_res05", "real_singlet"
        )
      }
    }
  }

  # B1: Real Experimental Heterotypic Doublet Compartment-Pair Subpopulations (n >= 20, ZERO synthetic summing!)
  het_dbl_dt <- det_dt[gt_multiplet == "doublet" & is_het == TRUE]
  pair_counts <- sort(table(het_dbl_dt$pair_label), decreasing = TRUE)
  for (p_name in names(pair_counts)) {
    if (pair_counts[[p_name]] < 20L) next
    cells_c <- het_dbl_dt[pair_label == p_name]$barcode
    evalB_rows[[length(evalB_rows) + 1L]] <- eval_cluster_all_methods(
      cells_c, all_cells, norm_p, det_dt, paste0("RealHetDbl_", p_name),
      cohort_name, "EvalB_real_het_doublet_pair", "real_het_doublet"
    )
  }

  # B2: Pure Unsupervised Louvain Sub-Clustering of ALL Real Experimental Doublet Droplets (n >= 20)
  dbl_cells_all <- det_dt[gt_multiplet == "doublet"]$barcode
  cat(sprintf("Running pure unsupervised Louvain sub-clustering on %d real experimental doublet droplets...\n", length(dbl_cells_all)))
  seu_dbl <- subset(seu, cells = dbl_cells_all)
  seu_dbl <- FindVariableFeatures(seu_dbl, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  seu_dbl <- ScaleData(seu_dbl, features = VariableFeatures(seu_dbl), verbose = FALSE)
  seu_dbl <- RunPCA(seu_dbl, features = VariableFeatures(seu_dbl), npcs = 20, verbose = FALSE)
  seu_dbl <- FindNeighbors(seu_dbl, dims = 1:15, verbose = FALSE)
  seu_dbl <- FindClusters(seu_dbl, resolution = 0.8, verbose = FALSE)
  dbl_cl <- as.character(Idents(seu_dbl)); names(dbl_cl) <- colnames(seu_dbl)

  for (cid in sort(unique(dbl_cl))) {
    cells_c <- names(dbl_cl)[dbl_cl == cid]
    if (length(cells_c) < 20L) next
    hf <- mean(det_dt[barcode %in% cells_c]$is_het)
    gtc <- if (hf >= 0.50) "real_het_doublet_louvain" else "real_homotypic_doublet_louvain"
    evalB_rows[[length(evalB_rows) + 1L]] <- eval_cluster_all_methods(
      cells_c, all_cells, norm_p, det_dt, sprintf("RealDblLouvain_C%s", cid),
      cohort_name, "EvalB_real_doublet_louvain", gtc
    )
  }

  evalB_dt <- rbindlist(evalB_rows, fill = TRUE)

  rm(seu, seu_sng, seu_dbl, sce_base, sce_u, sce_c, sce_scds, norm_mat, norm_p); invisible(gc())
  list(
    cell_metrics = cell_metrics,
    evalA = evalA_dt,
    evalB = evalB_dt,
    singlet_classifier_acc = cls_res$singlet_acc
  )
}

# ============================================================
# COHORT 1: GSE96583 (Kang et al. 2018, Demuxlet SNP PBMC)
# ============================================================
cat("Loading GSE96583 (GSM2560248 ctrl PBMC + Demuxlet metadata)...\n")
mtx1 <- as(readMM(gzfile(file.path(raw_dir, "GSM2560248_2.1.mtx.gz"))), "CsparseMatrix")
genes1 <- fread(file.path(raw_dir, "GSE96583_batch2.genes.tsv.gz"), header = FALSE)
bcs1   <- readLines(gzfile(file.path(raw_dir, "GSM2560248_barcodes.tsv.gz")))
stopifnot(nrow(mtx1) == nrow(genes1), ncol(mtx1) == length(bcs1))
rownames(mtx1) <- make.unique(toupper(as.character(genes1[[2]])))
colnames(mtx1) <- bcs1

meta1 <- fread(file.path(raw_dir, "GSE96583_batch2.total.tsne.df.tsv.gz"))
bc_col <- names(meta1)[1]
meta1_ctrl <- meta1[stim == "ctrl"]
m_idx <- match(bcs1, meta1_ctrl[[bc_col]])
stopifnot(!any(is.na(m_idx)))
meta1_ctrl <- meta1_ctrl[m_idx]

gt_mult1 <- ifelse(meta1_ctrl$multiplets == "singlet", "singlet",
            ifelse(meta1_ctrl$multiplets == "doublet", "doublet", "ambiguous"))
gt_cell1 <- as.character(meta1_ctrl$cell)
gt_cell1[!nzchar(gt_cell1) | gt_cell1 == "NA"] <- NA_character_
cell_to_comp <- c(
  "CD4 T cells" = "T_lineage", "CD8 T cells" = "T_lineage",
  "B cells" = "B_lineage", "NK cells" = "NK_lineage",
  "CD14+ Monocytes" = "Myeloid_lineage", "FCGR3A+ Monocytes" = "Myeloid_lineage",
  "Dendritic cells" = "Myeloid_lineage", "Megakaryocytes" = "Platelet_lineage"
)
gt_comp1 <- unname(cell_to_comp[gt_cell1])

res1 <- run_real_cohort_eval(
  cohort_name = "GSE96583_Demuxlet_PBMC",
  counts_mat = mtx1,
  gt_multiplet = gt_mult1,
  gt_donor = as.character(meta1_ctrl$ind),
  gt_cell_author = gt_cell1,
  gt_comp_author = gt_comp1
)
rm(mtx1); invisible(gc())

# ============================================================
# COHORT 2: GSE108313 (Stoeckius et al. 2018, Cell Hashing PBMC)
# ============================================================
sp_dir <- file.path(raw_dir, "GSE108313_human_sparse")
cat("\nLoading GSE108313 (Cell Hashing 8-batch Human PBMC)...\n")
mtx2 <- as(readMM(file.path(sp_dir, "matrix.mtx")), "CsparseMatrix")
genes2 <- readLines(file.path(sp_dir, "genes.tsv"))
bcs2   <- readLines(file.path(sp_dir, "barcodes.tsv"))
stopifnot(nrow(mtx2) == length(genes2), ncol(mtx2) == length(bcs2))
rownames(mtx2) <- make.unique(toupper(genes2))
colnames(mtx2) <- bcs2

hto_df <- fread(file.path(sp_dir, "hto_8batches.csv"))
hto_names <- hto_df[[1]]
hto_mat <- as.matrix(hto_df[, -1, with = FALSE])
rownames(hto_mat) <- hto_names
hto_mat <- hto_mat[, bcs2, drop = FALSE]

seu_hto <- CreateSeuratObject(counts = hto_mat, assay = "HTO")
seu_hto <- NormalizeData(seu_hto, assay = "HTO", normalization.method = "CLR", margin = 2, verbose = FALSE)
seu_hto <- HTODemux(seu_hto, assay = "HTO", positive.quantile = 0.99, verbose = FALSE)
cat("GSE108313 HTODemux classification table:\n")
print(table(seu_hto$HTO_classification.global))

gt_mult2 <- ifelse(seu_hto$HTO_classification.global == "Singlet", "singlet",
            ifelse(seu_hto$HTO_classification.global == "Doublet", "doublet", "ambiguous"))
gt_tag2 <- as.character(seu_hto$HTO_maxID)
rm(seu_hto, hto_mat, hto_df); invisible(gc())

res2 <- run_real_cohort_eval(
  cohort_name = "GSE108313_CellHashing_PBMC",
  counts_mat = mtx2,
  gt_multiplet = gt_mult2,
  gt_donor = gt_tag2,
  gt_cell_author = NULL,
  gt_comp_author = NULL
)
rm(mtx2); invisible(gc())

# ============================================================
# COMBINE & SUMMARIZE ALL RESULTS + EXACT CLOPPER-PEARSON 95% CIs
# ============================================================
cell_all  <- rbindlist(list(res1$cell_metrics, res2$cell_metrics), fill = TRUE)
evalA_all <- rbindlist(list(res1$evalA, res2$evalA), fill = TRUE)
evalB_all <- rbindlist(list(res1$evalB, res2$evalB), fill = TRUE)

fwrite(cell_all,  file.path(out_dir, "real_cohorts_cell_level_verification.csv"), bom = TRUE)
fwrite(evalA_all, file.path(out_dir, "real_evalA_unsupervised_clusters.csv"), bom = TRUE)
fwrite(evalB_all, file.path(out_dir, "real_evalB_singlet_vs_heterotypic_detail.csv"), bom = TRUE)

det_specs <- list(
  list(name = "scDblFinder (Unsupervised, thr=0.50)",  fn = function(d) d$scdbl_unsuper_frac >= 0.50),
  list(name = "scDblFinder (Cluster-Aware, thr=0.50)", fn = function(d) d$scdbl_clust_frac >= 0.50),
  list(name = "scDblFinder (Cluster-Aware, thr=0.30)", fn = function(d) d$scdbl_clust_frac >= 0.30),
  list(name = "Scrublet (Auto-thr, frac>=0.50)",       fn = function(d) d$scrub_frac_auto >= 0.50),
  list(name = "Scrublet (Rate-q06, frac>=0.50)",       fn = function(d) d$scrub_frac_q06 >= 0.50),
  list(name = "Scrublet (Rate-qemp, frac>=0.50)",      fn = function(d) d$scrub_frac_qemp >= 0.50),
  list(name = "Scrublet (Rate-qemp, frac>=0.30)",      fn = function(d) d$scrub_frac_qemp >= 0.30),
  list(name = "scds-hybrid (estNdbl, frac>=0.50)",     fn = function(d) d$scds_hybrid_frac_est >= 0.50),
  list(name = "scds-hybrid (Rate-qemp, frac>=0.50)",   fn = function(d) d$scds_hybrid_frac_qemp >= 0.50),
  list(name = "scds-hybrid (Rate-qemp, frac>=0.30)",   fn = function(d) d$scds_hybrid_frac_qemp >= 0.30),
  list(name = "Neuro-Symbolic Guardrail (v2.2 Frozen)",fn = function(d) as.logical(d$guard_any_alert))
)

sumB_rows <- list()
cohort_scopes <- list(
  list(lbl = "GSE96583_Demuxlet_PBMC",    subB = evalB_all[cohort == "GSE96583_Demuxlet_PBMC"],    subA = evalA_all[cohort == "GSE96583_Demuxlet_PBMC"]),
  list(lbl = "GSE108313_CellHashing_PBMC",subB = evalB_all[cohort == "GSE108313_CellHashing_PBMC"],subA = evalA_all[cohort == "GSE108313_CellHashing_PBMC"]),
  list(lbl = "Pooled_Real_Cohorts",       subB = evalB_all,                                        subA = evalA_all)
)

for (sc in cohort_scopes) {
  sng_b   <- sc$subB[gt_class == "real_singlet"]
  het_p   <- sc$subB[gt_class == "real_het_doublet"]
  het_l   <- sc$subB[gt_class == "real_het_doublet_louvain"]
  pure_a8 <- sc$subA[eval_group == "EvalA_std_res0.80" & gt_class == "pure_real_singlet"]
  dbl_a8  <- sc$subA[eval_group == "EvalA_std_res0.80" & gt_class == "real_doublet_enriched_ge50"]
  neg_a8  <- sc$subA[eval_group == "EvalA_std_res0.80" & gt_class == "real_negative_lowqual_artifact"]

  for (ds in det_specs) {
    sng_ok <- sum(!ds$fn(sng_b)); sng_n <- nrow(sng_b); sng_ci <- cp_ci(sng_ok, sng_n)
    hp_ok  <- sum(ds$fn(het_p));  hp_n  <- nrow(het_p); hp_ci  <- cp_ci(hp_ok, hp_n)
    hl_ok  <- sum(ds$fn(het_l));  hl_n  <- nrow(het_l); hl_ci  <- cp_ci(hl_ok, hl_n)
    pa_ok  <- sum(!ds$fn(pure_a8)); pa_n <- nrow(pure_a8); pa_ci <- cp_ci(pa_ok, pa_n)
    da_ok  <- sum(ds$fn(dbl_a8));   da_n <- nrow(dbl_a8);  da_ci <- cp_ci(da_ok, da_n)
    na_ok  <- sum(ds$fn(neg_a8));   na_n <- nrow(neg_a8)

    sumB_rows[[length(sumB_rows) + 1L]] <- data.table(
      scope = sc$lbl,
      method = ds$name,
      real_singlet_ok = sng_ok, real_singlet_n = sng_n,
      real_singlet_spec = if (sng_n > 0) round(sng_ok / sng_n, 4) else NA_real_,
      real_singlet_ci_lo = sng_ci[1], real_singlet_ci_hi = sng_ci[2],
      real_het_pair_ok = hp_ok, real_het_pair_n = hp_n,
      real_het_pair_recall = if (hp_n > 0) round(hp_ok / hp_n, 4) else NA_real_,
      real_het_pair_ci_lo = hp_ci[1], real_het_pair_ci_hi = hp_ci[2],
      real_het_louvain_ok = hl_ok, real_het_louvain_n = hl_n,
      real_het_louvain_recall = if (hl_n > 0) round(hl_ok / hl_n, 4) else NA_real_,
      real_het_louvain_ci_lo = hl_ci[1], real_het_louvain_ci_hi = hl_ci[2],
      evalA_res08_pure_sng_ok = pa_ok, evalA_res08_pure_sng_n = pa_n,
      evalA_res08_pure_sng_spec = if (pa_n > 0) round(pa_ok / pa_n, 4) else NA_real_,
      evalA_res08_pure_sng_ci_lo = pa_ci[1], evalA_res08_pure_sng_ci_hi = pa_ci[2],
      evalA_res08_dbl50_ok = da_ok, evalA_res08_dbl50_n = da_n,
      evalA_res08_dbl50_recall = if (da_n > 0) round(da_ok / da_n, 4) else NA_real_,
      evalA_res08_neg_art_ok = na_ok, evalA_res08_neg_art_n = na_n
    )
  }
}
sumB_dt <- rbindlist(sumB_rows, fill = TRUE)
fwrite(sumB_dt, file.path(out_dir, "real_evalB_detector_summary.csv"), bom = TRUE)

# ============================================================
# TOOL #5 REAL-VS-REAL EVALUATION (100% REAL EXPERIMENTAL DATA!)
# ============================================================
t5_pos_pair <- evalB_all[gt_class == "real_het_doublet" & guard_doublet_alert == TRUE & !is.na(tool5_amb_cond_max)]
t5_pos_louv <- evalB_all[gt_class == "real_het_doublet_louvain" & guard_doublet_alert == TRUE & !is.na(tool5_amb_cond_max)]
t5_pos_eva  <- evalA_all[eval_group == "EvalA_std_res0.80" & gt_class == "real_doublet_enriched_ge50" & guard_doublet_alert == TRUE & !is.na(tool5_amb_cond_max)]
t5_neg_full <- evalA_all[gt_class == "real_lowres_underclustered_mixture" & guard_doublet_alert == TRUE & !is.na(tool5_amb_cond_max)]
t5_neg_sng  <- evalA_all[gt_class == "real_singlet_lowres_underclustered_mixture" & guard_doublet_alert == TRUE & !is.na(tool5_amb_cond_max)]

t5_pos_pair[, t5_gt := "REAL_HET_DOUBLET_PAIR"]
t5_pos_louv[, t5_gt := "REAL_HET_DOUBLET_LOUVAIN"]
t5_pos_eva[,  t5_gt := "REAL_UNSUP_DOUBLET_CLUSTER"]
t5_neg_full[, t5_gt := "REAL_LOWRES_UC_FULL"]
t5_neg_sng[,  t5_gt := "REAL_LOWRES_UC_SINGLET"]

cols_t5 <- c("cohort","eval_group","cluster_id","t5_gt","n_cells","real_dbl_frac_called","guard_active_excl","tool5_amb_cond_max","tool5_amb_coexpr_pct","tool5_spearman_r","tool5_pred")
t5_detail <- rbindlist(list(
  t5_pos_pair[, ..cols_t5], t5_pos_louv[, ..cols_t5], t5_pos_eva[, ..cols_t5],
  t5_neg_full[, ..cols_t5], t5_neg_sng[, ..cols_t5]
), fill = TRUE)
fwrite(t5_detail, file.path(out_dir, "real_tool5_doublet_vs_undercluster_detail.csv"), bom = TRUE)

summarize_t5 <- function(pos_dt, neg_dt, label) {
  tp <- sum(pos_dt$tool5_amb_cond_max >= 0.40); pn <- nrow(pos_dt); s_ci <- cp_ci(tp, pn)
  tn <- sum(neg_dt$tool5_amb_cond_max <  0.40); nn <- nrow(neg_dt); p_ci <- cp_ci(tn, nn)
  acc_k <- tp + tn; acc_n <- pn + nn; a_ci <- cp_ci(acc_k, acc_n)
  auc_res <- auroc_delong(c(rep(1L, pn), rep(0L, nn)), c(pos_dt$tool5_amb_cond_max, neg_dt$tool5_amb_cond_max))
  list(
    comparison = label,
    n_pos_real_doublet = pn, pos_correct = tp,
    sensitivity = if (pn > 0) round(tp / pn, 4) else NA_real_, sens_ci = s_ci,
    pos_median_amb_cond_max = if (pn > 0) round(median(pos_dt$tool5_amb_cond_max), 4) else NA_real_,
    pos_median_spearman_r   = if (pn > 0) round(median(pos_dt$tool5_spearman_r), 4) else NA_real_,
    n_neg_real_undercluster = nn, neg_correct = tn,
    specificity = if (nn > 0) round(tn / nn, 4) else NA_real_, spec_ci = p_ci,
    neg_median_amb_cond_max = if (nn > 0) round(median(neg_dt$tool5_amb_cond_max), 4) else NA_real_,
    neg_median_spearman_r   = if (nn > 0) round(median(neg_dt$tool5_spearman_r), 4) else NA_real_,
    accuracy = if (acc_n > 0) round(acc_k / acc_n, 4) else NA_real_, acc_ci = a_ci,
    auroc = auc_res$auc, auroc_ci = c(auc_res$lo, auc_res$hi)
  )
}

# Also combine real PBMC under-clusters with Wave A 3-organ real Louvain under-clusters for pan-organ real-vs-real check
waveA_uc <- fread(file.path(v2_dir, "waveA_audit", "real_underclustering_tool5_detail.csv"))
waveA_uc_flagged <- waveA_uc[stage1_doublet_alert == TRUE & !is.na(tool5_amb_cond_max)]

t5_pos_all_real <- rbindlist(list(t5_pos_pair, t5_pos_louv, t5_pos_eva), fill = TRUE)
t5_neg_all_geo  <- rbindlist(list(t5_neg_sng, t5_neg_full), fill = TRUE)
t5_neg_geo_plus_waveA <- rbindlist(list(
  t5_neg_sng[, .(tool5_amb_cond_max, tool5_spearman_r)],
  waveA_uc_flagged[, .(tool5_amb_cond_max, tool5_spearman_r)]
), fill = TRUE)

t5_summary <- list(
  geo_pair_vs_singlet_uc = summarize_t5(t5_pos_pair, t5_neg_sng, "Real_HetPair_Doublets_vs_Real_Singlet_Coarse_UC_GEO"),
  geo_louvain_and_unsup_vs_singlet_uc = summarize_t5(rbindlist(list(t5_pos_louv, t5_pos_eva), fill = TRUE), t5_neg_sng, "Real_Louvain_Unsup_Doublets_vs_Real_Singlet_Coarse_UC_GEO"),
  geo_all_real_dbl_vs_singlet_uc = summarize_t5(t5_pos_all_real, t5_neg_sng, "All_Real_Het_Doublets_vs_Real_Singlet_Coarse_UC_GEO"),
  geo_all_real_dbl_vs_all_geo_uc = summarize_t5(t5_pos_all_real, t5_neg_all_geo, "All_Real_Het_Doublets_vs_All_Real_Coarse_UC_GEO"),
  geo_pair_vs_geo_plus_waveA_uc  = summarize_t5(t5_pos_pair, t5_neg_geo_plus_waveA, "Real_HetPair_Doublets_vs_Real_Coarse_UC_GEO_plus_3Organs"),
  singlet_classifier_acc_gse96583 = res1$singlet_classifier_acc
)
write_json(t5_summary, file.path(out_dir, "real_tool5_summary.json"), auto_unbox = TRUE, pretty = TRUE)

cat("\n================ SUMMARY: EVAL B (PER COHORT & POOLED) ================\n")
print(sumB_dt[, .(
  scope, method,
  sng = sprintf("%d/%d (%.1f%%)", real_singlet_ok, real_singlet_n, 100*real_singlet_spec),
  het_pair = sprintf("%d/%d (%.1f%%)", real_het_pair_ok, real_het_pair_n, 100*real_het_pair_recall),
  het_louv = sprintf("%d/%d (%.1f%%)", real_het_louvain_ok, real_het_louvain_n, 100*real_het_louvain_recall),
  evA_dbl50 = sprintf("%d/%d", evalA_res08_dbl50_ok, evalA_res08_dbl50_n),
  evA_neg   = sprintf("%d/%d", evalA_res08_neg_art_ok, evalA_res08_neg_art_n)
)])

cat("\n================ SUMMARY: REAL-VS-REAL TOOL #5 ================\n")
for (k in c("geo_pair_vs_singlet_uc", "geo_louvain_and_unsup_vs_singlet_uc",
            "geo_all_real_dbl_vs_singlet_uc", "geo_all_real_dbl_vs_all_geo_uc",
            "geo_pair_vs_geo_plus_waveA_uc")) {
  x <- t5_summary[[k]]
  cat(sprintf("  %-38s | Sens=%d/%d (%.1f%%) | Spec=%d/%d (%.1f%%) | Acc=%.1f%% | AUROC=%.4f [%.4f-%.4f] | med_pos=%.4f vs med_neg=%.4f\n",
              k, x$pos_correct, x$n_pos_real_doublet, 100*x$sensitivity,
              x$neg_correct, x$n_neg_real_undercluster, 100*x$specificity,
              100*x$accuracy, x$auroc, x$auroc_ci[1], x$auroc_ci[2],
              x$pos_median_amb_cond_max, x$neg_median_amb_cond_max))
}

unlink(tmp_dir, recursive = TRUE)
cat("\nDONE! All Wave B Task 2 outputs saved to:", out_dir, "\n")
