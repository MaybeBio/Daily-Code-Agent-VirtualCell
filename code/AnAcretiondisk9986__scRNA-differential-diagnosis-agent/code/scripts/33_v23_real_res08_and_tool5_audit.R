# ============================================================
# 33_v23_real_res08_and_tool5_audit.R
# v2.3.0 Revision Audit on Real Experimental PBMC Cohorts
# (GSE96583 Demuxlet SNP & GSE108313 Cell Hashing):
#
#   Part 1: Unified unsupervised res = 0.80 multi-detector summary
#           across ALL cluster strata (pure singlets n=11, >=50%
#           doublets n=3, 25-50% doublets n=4, MT/HTO-neg n=2,
#           std-res mixed n=4, other n=6; 30 clusters total).
#
#   Part 2: Strictly symmetric, zero-label-peeking frozen-pipeline
#           exploratory audit of Tool #5 separating:
#             (A) Exact frozen Stage-1 gating coverage & conditional
#                 triage (identical run_frozen_screen on BOTH classes)
#             (B) Strictly blind symmetric unconditional score
#                 (identical blind top-2 compartment & top-3 anchor
#                 selection on BOTH classes, zero label peeking)
#                 with Jaccard < 0.50 cell-overlap deduplication so
#                 multi-resolution shared-cell clusters are not
#                 double-counted.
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

base    <- "D:/探索"
raw_dir <- file.path(base, "data", "Real_Doublets_GEO")
v2_dir  <- file.path(base, "benchmark_v2")
out_dir <- file.path(v2_dir, "waveB_real_doublets")

blood_panel <- fromJSON(file.path(v2_dir, "sensitivity", "frozen_v22_panels.json"), simplifyVector = TRUE)[["Blood"]]
mt_stress_genes <- c("MT-CO1", "MT-CO2", "MT-CO3", "MT-ND1", "MT-ND2", "MT-ND4", "MT-ATP6", "MT-CYB")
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

emp_auroc <- function(y_bin, scores) {
  ok <- !is.na(y_bin) & !is.na(scores) & is.finite(scores)
  y <- as.integer(y_bin[ok]); s <- as.numeric(scores[ok])
  if (length(unique(y)) < 2L) return(NA_real_)
  rc <- suppressMessages(roc(y, s, levels = c(0, 1), direction = "<", quiet = TRUE))
  round(as.numeric(auc(rc)), 4)
}

# ============================================================
# PART 1: UNIFIED UNSUPERVISED res = 0.80 MULTI-DETECTOR TABLE
# ============================================================
cat("=== PART 1: Unsupervised res = 0.80 Multi-Detector Summary ===\n")
evA <- fread(file.path(out_dir, "real_evalA_unsupervised_clusters.csv"))
r08 <- evA[eval_group == "EvalA_std_res0.80"]

det_specs <- list(
  list(name = "scDblFinder (Unsupervised, thr=0.50)",   flag = function(d) d$scdbl_unsuper_frac >= 0.50),
  list(name = "scDblFinder (Cluster-Aware, thr=0.50)",  flag = function(d) d$scdbl_clust_frac >= 0.50),
  list(name = "scDblFinder (Cluster-Aware, thr=0.30)",  flag = function(d) d$scdbl_clust_frac >= 0.30),
  list(name = "Scrublet (Auto-thr, frac>=0.50)",        flag = function(d) d$scrub_frac_auto >= 0.50),
  list(name = "Scrublet (Rate-q06, frac>=0.50)",        flag = function(d) d$scrub_frac_q06 >= 0.50),
  list(name = "Scrublet (Rate-qemp, frac>=0.50)",       flag = function(d) d$scrub_frac_qemp >= 0.50),
  list(name = "scds-hybrid (estNdbl, frac>=0.50)",      flag = function(d) d$scds_hybrid_frac_est >= 0.50),
  list(name = "scds-hybrid (Rate-qemp, frac>=0.50)",    flag = function(d) d$scds_hybrid_frac_qemp >= 0.50),
  list(name = "Neuro-Symbolic Guardrail (v2.2 Frozen)", flag = function(d) as.logical(d$guard_any_alert))
)

scopes <- list(
  GSE96583_Demuxlet_PBMC    = r08[cohort == "GSE96583_Demuxlet_PBMC"],
  GSE108313_CellHashing_PBMC = r08[cohort == "GSE108313_CellHashing_PBMC"],
  Pooled_Real_Cohorts       = r08
)

res08_rows <- list()
for (sc_nm in names(scopes)) {
  sub <- scopes[[sc_nm]]
  for (sp in det_specs) {
    fl <- sp$flag(sub)
    # Strata
    idx_sng  <- sub$gt_class == "pure_real_singlet"
    idx_d50  <- sub$gt_class == "real_doublet_enriched_ge50"
    idx_d25  <- sub$gt_class == "real_doublet_enriched_25_50"
    idx_art  <- sub$gt_class == "real_negative_lowqual_artifact"
    idx_mix  <- sub$gt_class == "real_mixed_cluster_stdres"
    idx_oth  <- sub$gt_class == "other_cluster"

    sng_ok <- sum(!fl[idx_sng]); sng_n <- sum(idx_sng); sng_ci <- cp_ci(sng_ok, sng_n)
    d50_ok <- sum( fl[idx_d50]); d50_n <- sum(idx_d50); d50_ci <- cp_ci(d50_ok, d50_n)
    d25_ok <- sum( fl[idx_d25]); d25_n <- sum(idx_d25); d25_ci <- cp_ci(d25_ok, d25_n)
    art_ok <- sum( fl[idx_art]); art_n <- sum(idx_art); art_ci <- cp_ci(art_ok, art_n)
    mix_ok <- sum( fl[idx_mix]); mix_n <- sum(idx_mix)
    oth_ok <- sum( fl[idx_oth]); oth_n <- sum(idx_oth)

    res08_rows[[length(res08_rows) + 1L]] <- data.table(
      scope = sc_nm,
      method = sp$name,
      n_total_clusters = nrow(sub),
      pure_sng_pass = sng_ok, pure_sng_n = sng_n,
      pure_sng_spec = if (sng_n > 0) round(sng_ok / sng_n, 4) else NA_real_,
      pure_sng_ci_lo = sng_ci[1], pure_sng_ci_hi = sng_ci[2],
      dbl_ge50_det = d50_ok, dbl_ge50_n = d50_n,
      dbl_ge50_recall = if (d50_n > 0) round(d50_ok / d50_n, 4) else NA_real_,
      dbl_ge50_ci_lo = d50_ci[1], dbl_ge50_ci_hi = d50_ci[2],
      dbl_25_50_det = d25_ok, dbl_25_50_n = d25_n,
      dbl_25_50_recall = if (d25_n > 0) round(d25_ok / d25_n, 4) else NA_real_,
      dbl_25_50_ci_lo = d25_ci[1], dbl_25_50_ci_hi = d25_ci[2],
      mt_neg_art_det = art_ok, mt_neg_art_n = art_n,
      mt_neg_art_recall = if (art_n > 0) round(art_ok / art_n, 4) else NA_real_,
      std_mixed_alert = mix_ok, std_mixed_n = mix_n,
      other_alert = oth_ok, other_n = oth_n
    )
  }
}
res08_dt <- rbindlist(res08_rows)
fwrite(res08_dt, file.path(out_dir, "real_evalA_res08_summary.csv"), bom = TRUE)
print(res08_dt[scope == "Pooled_Real_Cohorts", .(
  method,
  pure_sng = sprintf("%d/%d (%.1f%%)", pure_sng_pass, pure_sng_n, 100 * pure_sng_spec),
  dbl_ge50 = sprintf("%d/%d (%.1f%%)", dbl_ge50_det, dbl_ge50_n, 100 * dbl_ge50_recall),
  dbl_25_50 = sprintf("%d/%d (%.1f%%)", dbl_25_50_det, dbl_25_50_n, 100 * dbl_25_50_recall),
  mt_art = sprintf("%d/%d (%.1f%%)", mt_neg_art_det, mt_neg_art_n, 100 * mt_neg_art_recall),
  std_mix = sprintf("%d/%d", std_mixed_alert, std_mixed_n),
  other = sprintf("%d/%d", other_alert, other_n)
)])

# ============================================================
# PART 2: STRICTLY SYMMETRIC FROZEN-PIPELINE TOOL #5 AUDIT
# ============================================================
cat("\n=== PART 2: Symmetric Frozen-Pipeline Exploratory Tool #5 Audit ===\n")

classify_expr <- function(pin, pout, diff, avg_e) {
  ifelse(pin < 0.05 & avg_e < 0.08, "ABSENT",
  ifelse(pin >= 0.40 & diff >= 0.25, "HIGH_SPECIFIC",
  ifelse(pin >= 0.20 & diff >= 0.12, "MODERATE_SPECIFIC",
  ifelse(pin >= 0.40 & diff < 0.10, "EXPRESSED_NONSPECIFIC", "LOW_OR_WEAK"))))
}

# EXACT frozen Stage-1 screen + blind symmetric fallback (ZERO label peeking!)
run_symmetric_screen_and_tool5 <- function(norm_sub, bg_pct, panel_list, tissue_key = "Blood") {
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

  # For strictly blind unconditional fallback (identical for all clusters, zero label peeking):
  blind_comp_score <- numeric(0)
  blind_top3_genes <- list()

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
    # Stage-1 frozen rule
    max_diff <- if (length(d_pct) > 0L) max(d_pct) else 0.0
    ultra <- any(p_in[pos_idx] >= 0.70 & d_pct[pos_idx] >= 0.55)
    if ((length(pos_idx) >= 2L && max_diff >= 0.25) || ultra) {
      strong_lineages <- c(strong_lineages, lin)
      ord <- pos_idx[order(-d_pct[pos_idx], -p_in[pos_idx])]
      comp_pos_genes[[lin]] <- gl[ord]
      comp_score[lin] <- max_diff + 0.05 * length(pos_idx)
    }
    # Blind unconditional ranking of each compartment using ONLY frozen panel expression vs bg:
    ord_all <- order(-d_pct, -p_in)
    top3_g  <- head(gl[ord_all], 3L)
    blind_top3_genes[[lin]] <- top3_g
    blind_comp_score[lin] <- mean(pmax(d_pct[top3_g], 0.0)) + 0.05 * length(pos_idx)
  }

  active_excl <- strong_lineages
  if (tissue_key == "Blood" && "T_lineage" %in% active_excl && "NK_lineage" %in% active_excl) {
    active_excl <- setdiff(active_excl, "NK_lineage")
  }
  dbl_al <- length(active_excl) >= 2L
  nol_al <- length(strong_lineages) == 0L
  mt_al  <- (mt_pos_n >= 3L) && nol_al

  # Compute Tool #5 helper
  calc_t5 <- function(genesA, genesB) {
    genesA <- head(intersect(genesA, genes_up), 3L)
    genesB <- head(intersect(genesB, genes_up), 3L)
    if (length(genesA) == 0L || length(genesB) == 0L) {
      return(list(amb_cond_max = NA_real_, amb_coexpr_pct = NA_real_, mod_spearman_r = NA_real_))
    }
    scoreA <- as.numeric(Matrix::colMeans(norm_sub[genesA, , drop = FALSE]))
    scoreB <- as.numeric(Matrix::colMeans(norm_sub[genesB, , drop = FALSE]))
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

  # Mode A: Strict Stage-1-gated Tool #5
  s1_pair <- ""
  s1_cmax <- NA_real_; s1_coex <- NA_real_; s1_sp <- NA_real_; s1_pred <- "NO_STAGE1_CONFLICT"
  if (dbl_al) {
    top2_s1 <- names(sort(comp_score[active_excl], decreasing = TRUE))[1:2]
    s1_pair <- paste(top2_s1, collapse = ";")
    t5a <- calc_t5(comp_pos_genes[[top2_s1[1]]], comp_pos_genes[[top2_s1[2]]])
    s1_cmax <- t5a$amb_cond_max; s1_coex <- t5a$amb_coexpr_pct; s1_sp <- t5a$mod_spearman_r
    s1_pred <- if (!is.na(s1_cmax) && s1_cmax >= 0.40) "FLAG_PHYSICAL_DOUBLET" else "FLAG_UNDERCLUSTER_MIXTURE"
  }

  # Mode B: Strictly Blind Symmetric Unconditional Tool #5 (identical rule for ALL clusters)
  ord_b <- names(sort(blind_comp_score, decreasing = TRUE))
  if (tissue_key == "Blood" && length(ord_b) >= 2L) {
    if (all(c("T_lineage", "NK_lineage") %in% ord_b[1:2])) {
      # Exclude the lower-scoring of T/NK to mirror the Blood T+NK physiological overlap rule
      drop_lin <- if (blind_comp_score["T_lineage"] >= blind_comp_score["NK_lineage"]) "NK_lineage" else "T_lineage"
      ord_b <- setdiff(ord_b, drop_lin)
    }
  }
  top2_b <- head(ord_b, 2L)
  b_pair <- paste(top2_b, collapse = ";")
  t5b <- calc_t5(blind_top3_genes[[top2_b[1]]], blind_top3_genes[[top2_b[2]]])
  b_pred <- if (!is.na(t5b$amb_cond_max) && t5b$amb_cond_max >= 0.40) "FLAG_PHYSICAL_DOUBLET" else "FLAG_UNDERCLUSTER_MIXTURE"

  list(
    stage1_doublet_alert = dbl_al,
    stage1_no_lineage_alert = nol_al,
    stage1_mt_alert = mt_al,
    stage1_any_alert = dbl_al || nol_al || mt_al,
    stage1_active_excl = paste(active_excl, collapse = ";"),
    stage1_pair = s1_pair,
    stage1_t5_cmax = s1_cmax,
    stage1_t5_coexpr = s1_coex,
    stage1_t5_spearman = s1_sp,
    stage1_t5_pred = s1_pred,
    blind_pair = b_pair,
    blind_t5_cmax = t5b$amb_cond_max,
    blind_t5_coexpr = t5b$amb_coexpr_pct,
    blind_t5_spearman = t5b$mod_spearman_r,
    blind_t5_pred = b_pred
  )
}

# Helper to score & classify real heterotypic doublet barcodes identically to 31_eval_real_experimental_doublets.R
score_doublet_pairs <- function(norm_mat, sng_cells, sng_comp, dbl_cells) {
  comps <- names(CANON_PBMC_MODS)
  sm <- matrix(0.0, nrow = ncol(norm_mat), ncol = length(comps),
               dimnames = list(colnames(norm_mat), comps))
  for (cp in comps) {
    gl <- intersect(CANON_PBMC_MODS[[cp]], rownames(norm_mat))
    if (length(gl) > 0L) sm[, cp] <- as.numeric(Matrix::colMeans(norm_mat[gl, , drop = FALSE]))
  }
  s_scores <- sm[sng_cells, , drop = FALSE]
  taus <- numeric(length(comps)); names(taus) <- comps
  for (cp in comps) {
    excl_others <- if (cp == "T_lineage") c("T_lineage", "NK_lineage") else if (cp == "NK_lineage") c("NK_lineage", "T_lineage") else cp
    out_v  <- s_scores[!(sng_comp %in% excl_others), cp]
    in_v   <- s_scores[sng_comp == cp, cp]
    t95    <- as.numeric(quantile(out_v, 0.95, na.rm = TRUE))
    med_in <- as.numeric(median(in_v, na.rm = TRUE))
    taus[cp] <- round(max(0.35, min(max(t95, 0.35), max(0.35, 0.55 * med_in))), 4)
  }
  act_m <- sweep(sm[dbl_cells, , drop = FALSE], 2, taus, ">=")
  norm_s <- sweep(sm[dbl_cells, , drop = FALSE], 2, pmax(taus, 0.05), "/")
  plab <- rep("homotypic", length(dbl_cells)); names(plab) <- dbl_cells
  for (i in seq_along(dbl_cells)) {
    act <- comps[act_m[i, ]]
    if ("T_lineage" %in% act && "NK_lineage" %in% act) {
      act <- setdiff(act, if (norm_s[i, "T_lineage"] >= norm_s[i, "NK_lineage"]) "NK_lineage" else "T_lineage")
    }
    if (length(act) >= 2L) {
      top2 <- act[order(-norm_s[i, act])][1:2]
      plab[i] <- paste(sort(top2), collapse = "+")
    }
  }
  plab
}

# Deduplicate overlapping coarse clusters (greedy Jaccard < 0.50)
dedup_by_jaccard <- function(cell_sets, thr = 0.50) {
  keep <- logical(length(cell_sets))
  kept_sets <- list()
  for (i in seq_along(cell_sets)) {
    cs <- cell_sets[[i]]
    dup <- FALSE
    for (ks in kept_sets) {
      inter <- length(intersect(cs, ks))
      uni   <- length(union(cs, ks))
      if (uni > 0 && (inter / uni) >= thr) {
        dup <- TRUE; break
      }
    }
    if (!dup) {
      keep[i] <- TRUE
      kept_sets[[length(kept_sets) + 1L]] <- cs
    }
  }
  keep
}

audit_cohort <- function(cohort_name, counts_mat, sng_cells, sng_comp, dbl_cells) {
  rownames(counts_mat) <- make.unique(toupper(rownames(counts_mat)))
  all_cells <- colnames(counts_mat)
  p_genes <- intersect(unique(c(toupper(unlist(blood_panel)), mt_stress_genes)), rownames(counts_mat))

  # Full-cohort normalization (for real heterotypic doublet pairs & unsupervised res=0.80 >=50% doublets)
  seu_full <- CreateSeuratObject(counts = counts_mat, min.cells = 0, min.features = 0)
  seu_full <- NormalizeData(seu_full, verbose = FALSE)
  nm_full <- GetAssayData(seu_full, assay = "RNA", layer = "data")
  nm_full_p <- nm_full[p_genes, , drop = FALSE]

  # 1) Real heterotypic doublet-pair clusters (non-overlapping partitions of doublet barcodes, >=20 cells)
  dbl_pairs <- score_doublet_pairs(nm_full, sng_cells, sng_comp, dbl_cells)
  pair_tab <- table(dbl_pairs)
  pair_names <- names(pair_tab)[names(pair_tab) != "homotypic" & pair_tab >= 20L]

  out_rows <- list()
  for (pn in sort(pair_names)) {
    cells_c <- names(dbl_pairs)[dbl_pairs == pn]
    out_c   <- setdiff(all_cells, cells_c)
    bg_pct  <- as.numeric(Matrix::rowMeans(nm_full_p[, out_c, drop = FALSE] > 0)); names(bg_pct) <- p_genes
    res <- run_symmetric_screen_and_tool5(nm_full_p[, cells_c, drop = FALSE], bg_pct, blood_panel, "Blood")
    out_rows[[length(out_rows) + 1L]] <- data.table(
      cohort = cohort_name, cluster_group = "Real_HetDoublet_Pair",
      t5_class = "POSITIVE_REAL_DOUBLET",
      cluster_id = paste0("RealHetDbl_", pn),
      partition_tag = "EvalB_HetPairs",
      n_cells = length(cells_c),
      dedup_keep = TRUE,
      gt_comp_str = pn,
      stage1_doublet_alert = res$stage1_doublet_alert,
      stage1_no_lineage_alert = res$stage1_no_lineage_alert,
      stage1_active_excl = res$stage1_active_excl,
      stage1_pair = res$stage1_pair,
      stage1_t5_cmax = res$stage1_t5_cmax,
      stage1_t5_spearman = res$stage1_t5_spearman,
      stage1_t5_pred = res$stage1_t5_pred,
      blind_pair = res$blind_pair,
      blind_t5_cmax = res$blind_t5_cmax,
      blind_t5_spearman = res$blind_t5_spearman,
      blind_t5_pred = res$blind_t5_pred
    )
  }

  # 2) Unsupervised res=0.80 high-doublet clusters (>=50% real doublets) from same full-cohort graph
  seu_full <- FindVariableFeatures(seu_full, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  seu_full <- ScaleData(seu_full, features = VariableFeatures(seu_full), verbose = FALSE)
  seu_full <- RunPCA(seu_full, features = VariableFeatures(seu_full), npcs = 20, verbose = FALSE)
  seu_full <- FindNeighbors(seu_full, dims = 1:15, verbose = FALSE)
  seu_full <- FindClusters(seu_full, resolution = 0.80, verbose = FALSE)
  cl08 <- as.character(Idents(seu_full)); names(cl08) <- colnames(seu_full)
  for (cid in sort(unique(cl08))) {
    cells_c <- names(cl08)[cl08 == cid]
    n_d <- sum(cells_c %in% dbl_cells); n_s <- sum(cells_c %in% sng_cells)
    dbl_frac <- if ((n_d + n_s) > 0) n_d / (n_d + n_s) else 0.0
    if (length(cells_c) >= 30L && dbl_frac >= 0.50) {
      out_c <- setdiff(all_cells, cells_c)
      bg_pct <- as.numeric(Matrix::rowMeans(nm_full_p[, out_c, drop = FALSE] > 0)); names(bg_pct) <- p_genes
      res <- run_symmetric_screen_and_tool5(nm_full_p[, cells_c, drop = FALSE], bg_pct, blood_panel, "Blood")
      out_rows[[length(out_rows) + 1L]] <- data.table(
        cohort = cohort_name, cluster_group = "Real_Unsup_res080_Dbl50",
        t5_class = "POSITIVE_REAL_DOUBLET",
        cluster_id = paste0("res0.80_C", cid),
        partition_tag = "EvalA_res080",
        n_cells = length(cells_c),
        dedup_keep = TRUE,
        gt_comp_str = sprintf("dbl_frac=%.3f", dbl_frac),
        stage1_doublet_alert = res$stage1_doublet_alert,
        stage1_no_lineage_alert = res$stage1_no_lineage_alert,
        stage1_active_excl = res$stage1_active_excl,
        stage1_pair = res$stage1_pair,
        stage1_t5_cmax = res$stage1_t5_cmax,
        stage1_t5_spearman = res$stage1_t5_spearman,
        stage1_t5_pred = res$stage1_t5_pred,
        blind_pair = res$blind_pair,
        blind_t5_cmax = res$blind_t5_cmax,
        blind_t5_spearman = res$blind_t5_spearman,
        blind_t5_pred = res$blind_t5_pred
      )
    }
  }
  rm(seu_full, nm_full, nm_full_p); invisible(gc())

  # 3) Real algorithmic coarse under-clustered singlet mixtures (strictly verified singlets)
  seu_s <- CreateSeuratObject(counts = counts_mat[, sng_cells, drop = FALSE], min.cells = 0, min.features = 0)
  seu_s <- NormalizeData(seu_s, verbose = FALSE)
  seu_s <- FindVariableFeatures(seu_s, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  seu_s <- ScaleData(seu_s, features = VariableFeatures(seu_s), verbose = FALSE)
  seu_s <- RunPCA(seu_s, features = VariableFeatures(seu_s), npcs = 20, verbose = FALSE)
  seu_s <- FindNeighbors(seu_s, dims = 1:15, verbose = FALSE)
  nm_s <- GetAssayData(seu_s, assay = "RNA", layer = "data")
  nm_s_p <- nm_s[p_genes, , drop = FALSE]

  uc_rows <- list()
  uc_cell_sets <- list()
  seen_exact <- character(0)

  eval_uc <- function(cl_vec, alg_tag) {
    for (cid in sort(unique(cl_vec))) {
      cells_c <- names(cl_vec)[cl_vec == cid]
      out_c <- setdiff(sng_cells, cells_c)
      if (length(cells_c) < 30L || length(out_c) < 30L) next
      sig <- paste0(length(cells_c), ":", paste(head(sort(cells_c), 4), collapse=","), ":", paste(tail(sort(cells_c), 4), collapse=","))
      if (sig %in% seen_exact) next
      seen_exact <<- c(seen_exact, sig)

      ctab <- sort(table(sng_comp[cells_c]) / length(cells_c), decreasing = TRUE)
      dom_f <- as.numeric(ctab[1])
      major_c <- names(ctab)[ctab >= 0.10]
      excl_m <- if ("T_lineage" %in% major_c && "NK_lineage" %in% major_c) setdiff(major_c, "NK_lineage") else major_c
      if (dom_f < 0.85 && length(excl_m) >= 2L) {
        bg_pct <- as.numeric(Matrix::rowMeans(nm_s_p[, out_c, drop = FALSE] > 0)); names(bg_pct) <- p_genes
        res <- run_symmetric_screen_and_tool5(nm_s_p[, cells_c, drop = FALSE], bg_pct, blood_panel, "Blood")
        uc_cell_sets[[length(uc_cell_sets) + 1L]] <<- cells_c
        uc_rows[[length(uc_rows) + 1L]] <<- data.table(
          cohort = cohort_name, cluster_group = "Real_Singlet_Coarse_UnderCluster",
          t5_class = "NEGATIVE_REAL_UNDERCLUSTER",
          cluster_id = sprintf("%s_C%s", alg_tag, cid),
          partition_tag = alg_tag,
          n_cells = length(cells_c),
          dedup_keep = NA,
          gt_comp_str = paste(sprintf("%s=%.1f%%", names(ctab), 100 * as.numeric(ctab)), collapse = "; "),
          stage1_doublet_alert = res$stage1_doublet_alert,
          stage1_no_lineage_alert = res$stage1_no_lineage_alert,
          stage1_active_excl = res$stage1_active_excl,
          stage1_pair = res$stage1_pair,
          stage1_t5_cmax = res$stage1_t5_cmax,
          stage1_t5_spearman = res$stage1_t5_spearman,
          stage1_t5_pred = res$stage1_t5_pred,
          blind_pair = res$blind_pair,
          blind_t5_cmax = res$blind_t5_cmax,
          blind_t5_spearman = res$blind_t5_spearman,
          blind_t5_pred = res$blind_t5_pred
        )
      }
    }
  }

  for (rv in c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.15)) {
    seu_s <- FindClusters(seu_s, resolution = rv, verbose = FALSE)
    v <- as.character(Idents(seu_s)); names(v) <- colnames(seu_s)
    eval_uc(v, sprintf("louv_res%.3f", rv))
  }
  pca_e <- Embeddings(seu_s, "pca")[, 1:15, drop = FALSE]
  for (kk in c(2L, 3L, 4L)) {
    set.seed(20261127L + kk)
    km <- kmeans(pca_e, centers = kk, nstart = 10, iter.max = 50)
    v <- as.character(km$cluster); names(v) <- rownames(pca_e)
    eval_uc(v, sprintf("kmeans_k%d", kk))
  }
  rm(seu_s, nm_s, nm_s_p); invisible(gc())

  uc_dt <- rbindlist(uc_rows)
  if (nrow(uc_dt) > 0L) {
    uc_dt[, dedup_keep := dedup_by_jaccard(uc_cell_sets, thr = 0.50)]
  }
  rbindlist(list(rbindlist(out_rows), uc_dt), fill = TRUE)
}

# Load Cohort 1: GSE96583 Demuxlet
cat("Running symmetric audit on GSE96583 Demuxlet...\n")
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
dbl1 <- bcs1[meta1$multiplets == "doublet"]
res1 <- audit_cohort("GSE96583_Demuxlet_PBMC", mtx1, sng1, gt_comp1[sng1], dbl1)
rm(mtx1); invisible(gc())

# Load Cohort 2: GSE108313 Cell Hashing
cat("Running symmetric audit on GSE108313 Cell Hashing...\n")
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
dbl2 <- bcs2[sh$HTO_classification.global == "Doublet"]
rm(sh, hm, hto_df); invisible(gc())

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

res2 <- audit_cohort("GSE108313_CellHashing_PBMC", mtx2, sng2, comp2, dbl2)
rm(mtx2); invisible(gc())

sym_dt <- rbindlist(list(res1, res2), fill = TRUE)
fwrite(sym_dt, file.path(out_dir, "real_tool5_v23_symmetric_detail.csv"), bom = TRUE)

# Summarize strictly separated Gate Coverage & Triage Accuracy
summ_pair <- function(pos_d, neg_d, col_score, lbl) {
  ps <- pos_d[[col_score]]; ns <- neg_d[[col_score]]
  ok_p <- !is.na(ps); ok_n <- !is.na(ns)
  ps <- ps[ok_p]; ns <- ns[ok_n]
  tp <- sum(ps >= 0.40); pn <- length(ps); sci <- cp_ci(tp, pn)
  tn <- sum(ns <  0.40); nn <- length(ns); pci <- cp_ci(tn, nn)
  ak <- tp + tn; an <- pn + nn; aci <- cp_ci(ak, an)
  list(
    label = lbl,
    pos_evaluated = pn, pos_flag_dbl = tp,
    sensitivity = if (pn > 0) round(tp / pn, 4) else NA_real_, sens_ci = sci,
    pos_med_cmax = if (pn > 0) round(median(ps), 4) else NA_real_,
    neg_evaluated = nn, neg_flag_uc = tn,
    specificity = if (nn > 0) round(tn / nn, 4) else NA_real_, spec_ci = pci,
    neg_med_cmax = if (nn > 0) round(median(ns), 4) else NA_real_,
    acc_ok = ak, acc_n = an,
    accuracy = if (an > 0) round(ak / an, 4) else NA_real_, acc_ci = aci,
    empirical_auroc = emp_auroc(c(rep(1L, pn), rep(0L, nn)), c(ps, ns))
  )
}

pos_pairs <- sym_dt[cluster_group == "Real_HetDoublet_Pair"]
pos_res08 <- sym_dt[cluster_group == "Real_Unsup_res080_Dbl50"]
pos_all   <- sym_dt[t5_class == "POSITIVE_REAL_DOUBLET"]
neg_all   <- sym_dt[t5_class == "NEGATIVE_REAL_UNDERCLUSTER"]
neg_dedup <- sym_dt[t5_class == "NEGATIVE_REAL_UNDERCLUSTER" & dedup_keep == TRUE]

# Also non-overlapping single-clustering partitions for negative class (kmeans_k3 and kmeans_k4)
neg_km3 <- neg_all[partition_tag == "kmeans_k3"]
neg_km4 <- neg_all[partition_tag == "kmeans_k4"]

sym_summary <- list(
  stage1_gate_coverage = list(
    real_het_pairs_total = nrow(pos_pairs),
    real_het_pairs_s1_dbl_alert = sum(pos_pairs$stage1_doublet_alert),
    real_het_pairs_coverage = round(mean(pos_pairs$stage1_doublet_alert), 4),
    real_res08_dbl50_total = nrow(pos_res08),
    real_res08_dbl50_s1_dbl_alert = sum(pos_res08$stage1_doublet_alert),
    real_res08_dbl50_coverage = round(mean(pos_res08$stage1_doublet_alert), 4),
    real_uc_all_total = nrow(neg_all),
    real_uc_all_s1_dbl_alert = sum(neg_all$stage1_doublet_alert),
    real_uc_all_s1_nolin_alert = sum(neg_all$stage1_no_lineage_alert),
    real_uc_all_s1_any_alert = sum(neg_all$stage1_doublet_alert | neg_all$stage1_no_lineage_alert),
    real_uc_dedup_total = nrow(neg_dedup),
    real_uc_dedup_s1_dbl_alert = sum(neg_dedup$stage1_doublet_alert),
    real_uc_dedup_s1_nolin_alert = sum(neg_dedup$stage1_no_lineage_alert),
    real_uc_dedup_s1_any_alert = sum(neg_dedup$stage1_doublet_alert | neg_dedup$stage1_no_lineage_alert)
  ),
  end_to_end_stage1_flagged_triage = summ_pair(
    pos_all[stage1_doublet_alert == TRUE],
    neg_all[stage1_doublet_alert == TRUE],
    "stage1_t5_cmax",
    "Strict_EndToEnd_Stage1_Flagged_Only"
  ),
  symmetric_blind_all_pairs_vs_all_uc = summ_pair(
    pos_pairs, neg_all, "blind_t5_cmax",
    "Symmetric_Blind_HetPairs_vs_All_Coarse_UC"
  ),
  symmetric_blind_all_pairs_vs_dedup_uc = summ_pair(
    pos_pairs, neg_dedup, "blind_t5_cmax",
    "Symmetric_Blind_HetPairs_vs_JaccardDedup_UC"
  ),
  symmetric_blind_all_dbl_vs_dedup_uc = summ_pair(
    pos_all, neg_dedup, "blind_t5_cmax",
    "Symmetric_Blind_AllRealDbl_vs_JaccardDedup_UC"
  ),
  symmetric_blind_pairs_vs_kmeans_k3 = summ_pair(
    pos_pairs, neg_km3, "blind_t5_cmax",
    "Symmetric_Blind_HetPairs_vs_NonOverlap_kmeans_k3"
  ),
  symmetric_blind_pairs_vs_kmeans_k4 = summ_pair(
    pos_pairs, neg_km4, "blind_t5_cmax",
    "Symmetric_Blind_HetPairs_vs_NonOverlap_kmeans_k4"
  )
)

write_json(sym_summary, file.path(out_dir, "real_tool5_v23_symmetric_summary.json"), auto_unbox = TRUE, pretty = TRUE)

cat("\n=== SYMMETRIC DETAIL TABLE ===\n")
print(sym_dt[, .(cohort, cluster_group, cluster_id, n_cells, dedup_keep,
                 s1_dbl = stage1_doublet_alert, s1_nolin = stage1_no_lineage_alert,
                 s1_cmax = stage1_t5_cmax, blind_pair, blind_cmax = blind_t5_cmax, blind_pred = blind_t5_pred)])

cat("\n=== SYMMETRIC SUMMARY JSON ===\n")
cat(toJSON(sym_summary, auto_unbox = TRUE, pretty = TRUE), "\n")
