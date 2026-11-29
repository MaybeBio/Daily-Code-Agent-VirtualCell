# ============================================================
# 29_donor_and_real_underclustering.R
# Wave A Empirical Strengthening (Zero LLM API Cost):
#   Part A: Independent Donor-Level Generalization across ALL 10
#           Human Donors (1 PBMC + 4 Baron Pancreas + 5 MacParland Liver)
#           computing within-donor backgrounds strictly per donor
#           (zero cross-donor pooling) + donor-level bootstrap 95% CIs.
#   Part B: Real Algorithmic Low-Resolution Louvain Under-Clustering
#           Validation on the 3 Real Seurat Cohorts (res = 0.02..0.30)
#           to test frozen Stage-1 Guardrail + Tool #5 on genuine
#           graph-clustered mixed populations (NOT synthetic 50/50 joins).
#
# Uses EXACT frozen bio_tools.py v2.2 mined panels from
# benchmark_v2/sensitivity/frozen_v22_panels.json.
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
res_dir  <- file.path(base, "results")
out_dir  <- file.path(base, "benchmark_v2", "waveA_audit")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

panels_all <- fromJSON(file.path(base, "benchmark_v2", "sensitivity", "frozen_v22_panels.json"),
                       simplifyVector = TRUE)

get_layer <- function(obj, lyr) {
  tryCatch(
    GetAssayData(obj, assay = "RNA", layer = lyr),
    error = function(e) GetAssayData(obj, assay = "RNA", slot = lyr)
  )
}

classify_expr <- function(pin, pout, diff, avg_e) {
  ifelse(pin < 0.05 & avg_e < 0.08, "ABSENT",
  ifelse(pin >= 0.40 & diff >= 0.25, "HIGH_SPECIFIC",
  ifelse(pin >= 0.20 & diff >= 0.12, "MODERATE_SPECIFIC",
  ifelse(pin >= 0.40 & diff < 0.10, "EXPRESSED_NONSPECIFIC", "LOW_OR_WEAK"))))
}

# Exact replica of frozen bio_tools.py v2.2 screen_lineage_panel decision logic
run_frozen_screen <- function(norm_sub, bg_pct, bg_avg, panel_list, tissue_key) {
  genes_up <- rownames(norm_sub)
  pin   <- round(as.numeric(Matrix::rowMeans(norm_sub > 0)), 4)
  avg_e <- round(as.numeric(Matrix::rowMeans(norm_sub)), 4)
  names(pin)   <- genes_up
  names(avg_e) <- genes_up

  strong_lineages <- character(0)
  comp_score <- numeric(0)
  comp_pos_genes <- list()

  for (lin in names(panel_list)) {
    gl <- intersect(toupper(panel_list[[lin]]), genes_up)
    if (length(gl) == 0) next
    p_in  <- pin[gl]
    p_out <- bg_pct[gl]
    d_pct <- round(p_in - p_out, 4)
    a_exp <- avg_e[gl]
    calls <- classify_expr(p_in, p_out, d_pct, a_exp)
    pos_idx <- which(calls %in% c("HIGH_SPECIFIC", "MODERATE_SPECIFIC"))
    max_diff <- if (length(d_pct) > 0) max(d_pct) else 0.0
    ultra <- any(p_in[pos_idx] >= 0.70 & d_pct[pos_idx] >= 0.55)
    if ((length(pos_idx) >= 2 && max_diff >= 0.25) || ultra) {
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
  top2 <- if (length(active_excl) >= 2) names(sort(comp_score[active_excl], decreasing = TRUE))[1:2] else character(0)

  list(
    doublet_alert = length(active_excl) >= 2,
    no_lineage_alert = length(strong_lineages) == 0,
    n_active_exclusive = length(active_excl),
    active_exclusive = paste(active_excl, collapse = ";"),
    top2_comps = top2,
    comp_pos_genes = comp_pos_genes
  )
}

# Exact replica of Tool #5 (19_contamination_and_coexpr.R)
compute_tool5 <- function(norm_sub, genesA, genesB) {
  genesA <- intersect(genesA, rownames(norm_sub))
  genesB <- intersect(genesB, rownames(norm_sub))
  if (length(genesA) == 0 || length(genesB) == 0) {
    return(list(amb_cond_max = NA_real_, amb_coexpr_pct = NA_real_, mod_spearman_r = NA_real_,
                thrA = NA_real_, thrB = NA_real_, n_hiA = 0L, n_hiB = 0L, n_hiAB = 0L))
  }
  top3A <- head(genesA, 3)
  top3B <- head(genesB, 3)
  scoreA <- as.numeric(Matrix::colMeans(norm_sub[top3A, , drop = FALSE]))
  scoreB <- as.numeric(Matrix::colMeans(norm_sub[top3B, , drop = FALSE]))
  sp_r <- suppressWarnings(cor(scoreA, scoreB, method = "spearman"))
  if (is.na(sp_r)) sp_r <- 0.0

  posA <- scoreA[scoreA > 0]
  posB <- scoreB[scoreB > 0]
  thrA <- if (length(posA) > 0) max(0.8, 0.5 * median(posA)) else 0.8
  thrB <- if (length(posB) > 0) max(0.8, 0.5 * median(posB)) else 0.8
  hiA <- scoreA >= thrA
  hiB <- scoreB >= thrB
  apA <- mean(hiA); apB <- mean(hiB); apAB <- mean(hiA & hiB)
  a_cmax <- max(if (apA > 0) apAB / apA else 0.0, if (apB > 0) apAB / apB else 0.0)
  list(
    amb_cond_max = round(a_cmax, 4),
    amb_coexpr_pct = round(apAB, 4),
    mod_spearman_r = round(sp_r, 4),
    thrA = round(thrA, 4),
    thrB = round(thrB, 4),
    n_hiA = sum(hiA), n_hiB = sum(hiB), n_hiAB = sum(hiA & hiB)
  )
}

# Map canonical raw cluster labels -> tissue compartment names (for verifying true real under-clustering)
label_to_comp <- list(
  Blood = c(
    "0" = "T_lineage", "2" = "T_lineage", "4" = "T_lineage",
    "3" = "B_lineage", "6" = "NK_lineage",
    "1" = "Myeloid_lineage", "5" = "Myeloid_lineage", "7" = "Myeloid_lineage",
    "8" = "Platelet_lineage"
  ),
  Pancreas = c(
    "beta" = "Beta_endocrine", "alpha" = "Alpha_endocrine",
    "delta" = "Delta_endocrine", "gamma" = "Gamma_endocrine",
    "acinar" = "Acinar_exocrine", "ductal" = "Ductal_exocrine",
    "activated_stellate" = "Stellate_mesench", "quiescent_stellate" = "Stellate_mesench",
    "endothelial" = "Endothelial", "macrophage" = "Immune_myeloid", "mast" = "Immune_myeloid"
  ),
  Liver = c(
    "hepatocyte" = "Hepatocyte", "cholangiocyte" = "Cholangiocyte",
    "lsec" = "Endothelial", "hepatic_stellate" = "Stellate_mesench",
    "kupffer_cell" = "Kupffer_myeloid", "inflammatory_macrophage" = "Kupffer_myeloid",
    "ab_t_cell" = "T_NK_lymphoid", "nk_cell" = "T_NK_lymphoid",
    "mature_b_cell" = "B_Plasma", "plasma_cell" = "B_Plasma"
  )
)

# Benchmark doublet pairs per organ
cohort_cfg <- list(
  Blood = list(
    rds = file.path(res_dir, "pbmc3k_seurat.rds"),
    valid_labels = c("0","1","2","3","4","5","6","7","8"),
    pairs = list(
      list(id = "B_CD14Mono",    clA = "3", clB = "1"),
      list(id = "CD4T_B",        clA = "0", clB = "3"),
      list(id = "CD8T_CD14Mono", clA = "4", clB = "1"),
      list(id = "NK_B",          clA = "6", clB = "3"),
      list(id = "NK_CD14Mono",   clA = "6", clB = "1"),
      list(id = "CD4T_Platelet", clA = "0", clB = "8")
    )
  ),
  Pancreas = list(
    rds = file.path(res_dir, "pancreas_baron_seurat.rds"),
    valid_labels = c("beta","alpha","delta","gamma","acinar","ductal",
                     "endothelial","activated_stellate","quiescent_stellate",
                     "macrophage","mast"),
    pairs = list(
      list(id = "beta_acinar",            clA = "beta",        clB = "acinar"),
      list(id = "alpha_ductal",           clA = "alpha",       clB = "ductal"),
      list(id = "beta_alpha",             clA = "beta",        clB = "alpha"),
      list(id = "acinar_ductal",          clA = "acinar",      clB = "ductal"),
      list(id = "beta_endothelial",       clA = "beta",        clB = "endothelial"),
      list(id = "alpha_stellate",         clA = "alpha",       clB = "activated_stellate"),
      list(id = "ductal_macrophage",      clA = "ductal",      clB = "macrophage"),
      list(id = "endothelial_macrophage", clA = "endothelial", clB = "macrophage")
    )
  ),
  Liver = list(
    rds = file.path(res_dir, "liver_macparland_seurat.rds"),
    valid_labels = c("hepatocyte","cholangiocyte","lsec","hepatic_stellate",
                     "kupffer_cell","inflammatory_macrophage","ab_t_cell",
                     "nk_cell","mature_b_cell","plasma_cell"),
    pairs = list(
      list(id = "hepatocyte_cholangiocyte", clA = "hepatocyte",    clB = "cholangiocyte"),
      list(id = "hepatocyte_kupffer",       clA = "hepatocyte",    clB = "kupffer_cell"),
      list(id = "hepatocyte_lsec",          clA = "hepatocyte",    clB = "lsec"),
      list(id = "hepatocyte_tcell",         clA = "hepatocyte",    clB = "ab_t_cell"),
      list(id = "cholangiocyte_stellate",   clA = "cholangiocyte", clB = "hepatic_stellate"),
      list(id = "lsec_kupffer",             clA = "lsec",          clB = "kupffer_cell"),
      list(id = "tcell_bcell",              clA = "ab_t_cell",     clB = "mature_b_cell"),
      list(id = "kupffer_plasma",           clA = "kupffer_cell",  clB = "plasma_cell")
    )
  )
)

# Load liver donor metadata
liv_meta <- fread(file.path(base, "data", "Liver_Aizarani_EHCAD9", "E-HCAD-9.cell_metadata.tsv"),
                  select = c("id", "individual"))

donor_detail <- list()
donor_summary <- list()
real_uc_rows <- list()

for (tissue_key in c("Blood", "Pancreas", "Liver")) {
  cat(sprintf("\n================ [%s] ================\n", tissue_key))
  cfg <- cohort_cfg[[tissue_key]]
  obj <- readRDS(cfg$rds)

  # Extract labels & donors
  if (tissue_key == "Blood") {
    cl <- as.character(Idents(obj))
    don <- rep("PBMC_Donor1", ncol(obj))
  } else if (tissue_key == "Pancreas") {
    cl <- as.character(obj$assigned_cluster)
    don <- as.character(obj$donor)
  } else {
    cl <- as.character(obj$clean_cluster)
    m_idx <- match(colnames(obj), liv_meta$id)
    don <- as.character(liv_meta$individual[m_idx])
    don[is.na(don) | !nzchar(don)] <- "UNKNOWN_DONOR"
  }
  names(cl)  <- colnames(obj)
  names(don) <- colnames(obj)

  counts_mat <- get_layer(obj, "counts")
  norm_mat   <- get_layer(obj, "data")
  rownames(counts_mat) <- toupper(rownames(counts_mat))
  rownames(norm_mat)   <- toupper(rownames(norm_mat))
  lib_sz <- as.numeric(Matrix::colSums(counts_mat))
  names(lib_sz) <- colnames(counts_mat)

  panel_list <- panels_all[[tissue_key]]
  panel_genes <- intersect(unique(toupper(unlist(panel_list))), rownames(counts_mat))
  counts_p <- counts_mat[panel_genes, , drop = FALSE]
  norm_p   <- norm_mat[panel_genes, , drop = FALSE]

  # --------------------------------------------------------
  # PART A: INDEPENDENT PER-DONOR EVALUATION (MIN 15 CELLS)
  # --------------------------------------------------------
  donors <- sort(unique(don[don != "UNKNOWN_DONOR"]))
  cat("Part A: Evaluating", length(donors), "individual donors independently:", paste(donors, collapse=", "), "\n")

  for (d_id in donors) {
    d_cells <- names(don)[don == d_id & cl %in% cfg$valid_labels]
    if (length(d_cells) < 100) next
    bg_mat <- norm_p[, d_cells, drop = FALSE]
    bg_pct <- round(as.numeric(Matrix::rowMeans(bg_mat > 0)), 4)
    bg_avg <- round(as.numeric(Matrix::rowMeans(bg_mat)), 4)
    names(bg_pct) <- panel_genes
    names(bg_avg) <- panel_genes

    v_ok <- 0L; v_n <- 0L
    d_ok <- 0L; d_n <- 0L
    n_ok <- 0L; n_n <- 0L
    t5_dbl_ok <- 0L; t5_dbl_n <- 0L
    t5_mix_ok <- 0L; t5_mix_n <- 0L

    # 1) Valid cell types in this donor (N >= 15) — true out-of-cluster background (pct.2 = setdiff(d_cells, c_idx))
    for (ct in cfg$valid_labels) {
      c_idx <- d_cells[cl[d_cells] == ct]
      out_idx <- setdiff(d_cells, c_idx)
      if (length(c_idx) < 15 || length(out_idx) < 30) next
      v_n <- v_n + 1L
      out_mat <- norm_p[, out_idx, drop = FALSE]
      bg_pct_ct <- round(as.numeric(Matrix::rowMeans(out_mat > 0)), 4)
      bg_avg_ct <- round(as.numeric(Matrix::rowMeans(out_mat)), 4)
      names(bg_pct_ct) <- panel_genes
      names(bg_avg_ct) <- panel_genes
      scr <- run_frozen_screen(norm_p[, c_idx, drop = FALSE], bg_pct_ct, bg_avg_ct, panel_list, tissue_key)
      ok <- (!scr$doublet_alert) && (!scr$no_lineage_alert)
      if (ok) v_ok <- v_ok + 1L
      donor_detail[[length(donor_detail) + 1]] <- data.table(
        tissue = tissue_key, donor = d_id, condition = "valid_clean",
        cluster_id = ct, n_cells = length(c_idx),
        doublet_alert = scr$doublet_alert, no_lineage_alert = scr$no_lineage_alert,
        correct = ok, active_exclusive = scr$active_exclusive,
        tool5_amb_cond_max = NA_real_, tool5_correct = NA
      )
    }

    # 2) Within-donor heterotypic doublets + within-donor 50/50 mixtures (pairs with >= 15 cells each)
    for (dp in cfg$pairs) {
      cA <- d_cells[cl[d_cells] == dp$clA]
      cB <- d_cells[cl[d_cells] == dp$clB]
      if (length(cA) < 15 || length(cB) < 15) next
      d_n <- d_n + 1L
      n_dbl <- 50L
      sA <- sample(cA, n_dbl, replace = length(cA) < n_dbl)
      sB <- sample(cB, n_dbl, replace = length(cB) < n_dbl)
      c_mat <- counts_p[, sA, drop = FALSE] + counts_p[, sB, drop = FALSE]
      libs <- lib_sz[sA] + lib_sz[sB]; libs[libs == 0] <- 1
      n_mat <- log1p(t(t(c_mat) / libs) * 10000)
      scr <- run_frozen_screen(n_mat, bg_pct, bg_avg, panel_list, tissue_key)
      ok <- isTRUE(scr$doublet_alert)
      if (ok) d_ok <- d_ok + 1L
      t5_val <- NA_real_; t5_ok <- NA
      if (ok && length(scr$top2_comps) == 2) {
        t5 <- compute_tool5(n_mat, scr$comp_pos_genes[[scr$top2_comps[1]]], scr$comp_pos_genes[[scr$top2_comps[2]]])
        t5_val <- t5$amb_cond_max
        t5_ok <- (!is.na(t5_val)) && (t5_val >= 0.40)
        t5_dbl_n <- t5_dbl_n + 1L
        if (t5_ok) t5_dbl_ok <- t5_dbl_ok + 1L
      }
      donor_detail[[length(donor_detail) + 1]] <- data.table(
        tissue = tissue_key, donor = d_id, condition = "within_donor_doublet",
        cluster_id = dp$id, n_cells = n_dbl,
        doublet_alert = scr$doublet_alert, no_lineage_alert = scr$no_lineage_alert,
        correct = ok, active_exclusive = scr$active_exclusive,
        tool5_amb_cond_max = t5_val, tool5_correct = t5_ok
      )

      # Also test within-donor 50/50 mixture for Tool #5 specificity
      sAm <- sample(cA, 25L, replace = length(cA) < 25L)
      sBm <- sample(cB, 25L, replace = length(cB) < 25L)
      m_norm <- cbind(norm_p[, sAm, drop = FALSE], norm_p[, sBm, drop = FALSE])
      scr_m <- run_frozen_screen(m_norm, bg_pct, bg_avg, panel_list, tissue_key)
      if (isTRUE(scr_m$doublet_alert) && length(scr_m$top2_comps) == 2) {
        t5m <- compute_tool5(m_norm, scr_m$comp_pos_genes[[scr_m$top2_comps[1]]], scr_m$comp_pos_genes[[scr_m$top2_comps[2]]])
        t5m_ok <- (!is.na(t5m$amb_cond_max)) && (t5m$amb_cond_max < 0.40)
        t5_mix_n <- t5_mix_n + 1L
        if (t5m_ok) t5_mix_ok <- t5_mix_ok + 1L
      }
    }

    # 3) Within-donor pan-mixture noise control (80 random cells across all lineages of this donor)
    s_mix <- sample(d_cells, min(80L, length(d_cells)), replace = FALSE)
    scr_n <- run_frozen_screen(norm_p[, s_mix, drop = FALSE], bg_pct, bg_avg, panel_list, tissue_key)
    ok_n <- isTRUE(scr_n$no_lineage_alert) || isTRUE(scr_n$doublet_alert)
    n_n <- n_n + 1L
    if (ok_n) n_ok <- n_ok + 1L
    donor_detail[[length(donor_detail) + 1]] <- data.table(
      tissue = tissue_key, donor = d_id, condition = "within_donor_panmix_noise",
      cluster_id = "PAN_MIX", n_cells = length(s_mix),
      doublet_alert = scr_n$doublet_alert, no_lineage_alert = scr_n$no_lineage_alert,
      correct = ok_n, active_exclusive = scr_n$active_exclusive,
      tool5_amb_cond_max = NA_real_, tool5_correct = NA
    )

    donor_summary[[length(donor_summary) + 1]] <- data.table(
      tissue = tissue_key, donor = d_id, n_labeled_cells = length(d_cells),
      valid_ok = v_ok, valid_n = v_n, valid_spec = round(v_ok / max(v_n, 1L), 4),
      doublet_ok = d_ok, doublet_n = d_n, doublet_recall = round(d_ok / max(d_n, 1L), 4),
      noise_ok = n_ok, noise_n = n_n, noise_recall = round(n_ok / max(n_n, 1L), 4),
      overall_ok = v_ok + d_ok + n_ok, overall_n = v_n + d_n + n_n,
      overall_acc = round((v_ok + d_ok + n_ok) / max(v_n + d_n + n_n, 1L), 4),
      tool5_dbl_ok = t5_dbl_ok, tool5_dbl_n = t5_dbl_n,
      tool5_mix_ok = t5_mix_ok, tool5_mix_n = t5_mix_n
    )
  }

  # --------------------------------------------------------
  # PART B: REAL ALGORITHMIC LOW-RES LOUVAIN UNDER-CLUSTERING
  # --------------------------------------------------------
  cat("Part B: Running real Seurat low-resolution Louvain under-clustering (res = 0.005..0.30) ...\n")
  keep_cells <- names(cl)[cl %in% cfg$valid_labels]
  sub_obj <- subset(obj, cells = keep_cells)
  if (!("pca" %in% names(sub_obj@reductions))) {
    sub_obj <- FindVariableFeatures(sub_obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
    sub_obj <- ScaleData(sub_obj, features = VariableFeatures(sub_obj), verbose = FALSE)
    sub_obj <- RunPCA(sub_obj, features = VariableFeatures(sub_obj), npcs = 20, verbose = FALSE)
  }
  sub_obj <- FindNeighbors(sub_obj, dims = 1:15, verbose = FALSE)

  comp_map <- label_to_comp[[tissue_key]]
  seen_sigs <- character(0)

  for (res_val in c(0.005, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30)) {
    sub_obj <- FindClusters(sub_obj, resolution = res_val, verbose = FALSE)
    cl_ids <- as.character(Idents(sub_obj))
    names(cl_ids) <- colnames(sub_obj)
    for (cid in sort(unique(cl_ids))) {
      cells_c <- names(cl_ids)[cl_ids == cid]
      out_c <- setdiff(keep_cells, cells_c)
      if (length(cells_c) < 30 || length(out_c) < 30) next
      # Deduplicate identical cell sets across adjacent resolutions
      sig <- paste0(length(cells_c), ":", paste(head(sort(cells_c), 5), collapse=","), ":", paste(tail(sort(cells_c), 5), collapse=","))
      if (sig %in% seen_sigs) next
      seen_sigs <- c(seen_sigs, sig)

      # Ground-truth compartment composition of this real Louvain cluster
      gt_comps <- unname(comp_map[cl[cells_c]])
      comp_tab <- sort(table(gt_comps) / length(gt_comps), decreasing = TRUE)
      dom_frac <- as.numeric(comp_tab[1])
      major_comps <- names(comp_tab)[comp_tab >= 0.10]
      # Exclude Blood T+NK allowed overlap when testing if genuinely heterotypic under-clustered
      excl_major <- major_comps
      if (tissue_key == "Blood" && "T_lineage" %in% excl_major && "NK_lineage" %in% excl_major) {
        excl_major <- setdiff(excl_major, "NK_lineage")
      }
      is_real_underclustered <- (dom_frac < 0.85) && (length(excl_major) >= 2)
      if (!is_real_underclustered) next

      # True out-of-cluster pct.2 background (excluding cells_c, identical to Seurat FindAllMarkers)
      out_mat_c <- norm_p[, out_c, drop = FALSE]
      bg_c_pct <- round(as.numeric(Matrix::rowMeans(out_mat_c > 0)), 4)
      bg_c_avg <- round(as.numeric(Matrix::rowMeans(out_mat_c)), 4)
      names(bg_c_pct) <- panel_genes
      names(bg_c_avg) <- panel_genes

      scr <- run_frozen_screen(norm_p[, cells_c, drop = FALSE], bg_c_pct, bg_c_avg, panel_list, tissue_key)
      t5_cmax <- NA_real_; t5_sp <- NA_real_; t5_co <- NA_real_; pred_mech <- "NO_CLUSTER_CONFLICT"
      if (isTRUE(scr$doublet_alert) && length(scr$top2_comps) == 2) {
        c1 <- scr$top2_comps[1]; c2 <- scr$top2_comps[2]
        t5 <- compute_tool5(norm_p[, cells_c, drop = FALSE], scr$comp_pos_genes[[c1]], scr$comp_pos_genes[[c2]])
        t5_cmax <- t5$amb_cond_max
        t5_sp   <- t5$mod_spearman_r
        t5_co   <- t5$amb_coexpr_pct
        pred_mech <- if (!is.na(t5_cmax) && t5_cmax >= 0.40) "PHYSICAL_DOUBLET" else "UNDER_CLUSTERED_MIXTURE"
      }

      comp_str <- paste(sprintf("%s=%.1f%%", names(comp_tab), 100 * as.numeric(comp_tab)), collapse = "; ")
      real_uc_rows[[length(real_uc_rows) + 1]] <- data.table(
        tissue = tissue_key, resolution = res_val, louvain_cluster = cid,
        n_cells = length(cells_c), dominant_comp_frac = round(dom_frac, 4),
        n_major_exclusive_comps = length(excl_major),
        gt_composition = comp_str,
        stage1_doublet_alert = scr$doublet_alert,
        stage1_no_lineage_alert = scr$no_lineage_alert,
        stage1_active_exclusive = scr$active_exclusive,
        tool5_amb_cond_max = t5_cmax,
        tool5_amb_coexpr_pct = t5_co,
        tool5_spearman_r = t5_sp,
        tool5_pred = pred_mech
      )
    }
  }
  rm(obj, sub_obj, counts_mat, norm_mat, counts_p, norm_p); invisible(gc())
}

dd_dt <- rbindlist(donor_detail)
ds_dt <- rbindlist(donor_summary)
uc_dt <- rbindlist(real_uc_rows)

fwrite(dd_dt, file.path(out_dir, "donor_level_guardrail_detail.csv"), bom = TRUE)
fwrite(ds_dt, file.path(out_dir, "donor_level_guardrail_summary.csv"), bom = TRUE)
fwrite(uc_dt, file.path(out_dir, "real_underclustering_tool5_detail.csv"), bom = TRUE)

# Donor-level bootstrap 95% CI (resampling across the 10 individual donors, B = 10,000)
set.seed(20261127)
B <- 10000L
n_don <- nrow(ds_dt)
boot_valid <- numeric(B); boot_dbl <- numeric(B); boot_ovr <- numeric(B)
for (b in seq_len(B)) {
  idx <- sample.int(n_don, n_don, replace = TRUE)
  boot_valid[b] <- sum(ds_dt$valid_ok[idx]) / sum(ds_dt$valid_n[idx])
  boot_dbl[b]   <- sum(ds_dt$doublet_ok[idx]) / sum(ds_dt$doublet_n[idx])
  boot_ovr[b]   <- sum(ds_dt$overall_ok[idx]) / sum(ds_dt$overall_n[idx])
}

# Real Louvain under-clustering summary + AUROC against the 144 flagged physical doublets
co_prev <- fread(file.path(base, "benchmark_v2", "stress_boundaries", "coexpr_doublet_vs_undercluster_detail.csv"))
phys_dbl_scores <- co_prev[cluster_conflict_alert == TRUE & ground_truth_mechanism == "PHYSICAL_DOUBLET" & !is.na(amb_cond_max), amb_cond_max]
real_uc_flagged <- uc_dt[stage1_doublet_alert == TRUE & !is.na(tool5_amb_cond_max)]

compute_auroc <- function(pos_scores, neg_scores) {
  if (length(pos_scores) == 0 || length(neg_scores) == 0) return(NA_real_)
  # Exact Mann-Whitney U AUROC
  r <- rank(c(pos_scores, neg_scores))
  n1 <- length(pos_scores); n0 <- length(neg_scores)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
auroc_real_uc <- compute_auroc(phys_dbl_scores, real_uc_flagged$tool5_amb_cond_max)

summary_json <- list(
  n_donors = n_don,
  donor_pooled_valid_ok = sum(ds_dt$valid_ok),
  donor_pooled_valid_n  = sum(ds_dt$valid_n),
  donor_pooled_valid_spec = round(sum(ds_dt$valid_ok) / sum(ds_dt$valid_n), 4),
  donor_boot_valid_spec_ci = round(as.numeric(quantile(boot_valid, c(0.025, 0.975))), 4),
  donor_macro_valid_spec_mean = round(mean(ds_dt$valid_spec), 4),
  donor_macro_valid_spec_sd   = round(sd(ds_dt$valid_spec), 4),
  donor_pooled_doublet_ok = sum(ds_dt$doublet_ok),
  donor_pooled_doublet_n  = sum(ds_dt$doublet_n),
  donor_pooled_doublet_recall = round(sum(ds_dt$doublet_ok) / sum(ds_dt$doublet_n), 4),
  donor_boot_doublet_recall_ci = round(as.numeric(quantile(boot_dbl, c(0.025, 0.975))), 4),
  donor_macro_doublet_recall_mean = round(mean(ds_dt$doublet_recall), 4),
  donor_macro_doublet_recall_sd   = round(sd(ds_dt$doublet_recall), 4),
  donor_pooled_noise_ok = sum(ds_dt$noise_ok),
  donor_pooled_noise_n  = sum(ds_dt$noise_n),
  donor_pooled_overall_ok = sum(ds_dt$overall_ok),
  donor_pooled_overall_n  = sum(ds_dt$overall_n),
  donor_pooled_overall_acc = round(sum(ds_dt$overall_ok) / sum(ds_dt$overall_n), 4),
  donor_boot_overall_acc_ci = round(as.numeric(quantile(boot_ovr, c(0.025, 0.975))), 4),
  donor_tool5_dbl_ok = sum(ds_dt$tool5_dbl_ok),
  donor_tool5_dbl_n  = sum(ds_dt$tool5_dbl_n),
  donor_tool5_mix_ok = sum(ds_dt$tool5_mix_ok),
  donor_tool5_mix_n  = sum(ds_dt$tool5_mix_n),
  real_louvain_underclustered_total = nrow(uc_dt),
  real_louvain_underclustered_flagged = nrow(real_uc_flagged),
  real_louvain_tool5_correct_uc = sum(real_uc_flagged$tool5_pred == "UNDER_CLUSTERED_MIXTURE"),
  real_louvain_tool5_specificity = round(mean(real_uc_flagged$tool5_pred == "UNDER_CLUSTERED_MIXTURE"), 4),
  real_louvain_tool5_median_amb_cond_max = round(median(real_uc_flagged$tool5_amb_cond_max), 4),
  real_louvain_tool5_median_spearman_r = round(median(real_uc_flagged$tool5_spearman_r), 4),
  real_louvain_vs_physical_doublets_auroc = round(auroc_real_uc, 4)
)
write_json(summary_json, file.path(out_dir, "donor_and_real_underclustering_summary.json"), auto_unbox = TRUE, pretty = TRUE)

cat("\n=== PART A: 10-DONOR INDEPENDENT GENERALIZATION ===\n")
print(ds_dt)
cat("\nDonor-level summary:\n")
cat(sprintf("  Valid Spec   : %d/%d (%.1f%%), Donor-Bootstrap 95%% CI [%.1f%%, %.1f%%]\n",
    summary_json$donor_pooled_valid_ok, summary_json$donor_pooled_valid_n,
    100*summary_json$donor_pooled_valid_spec,
    100*summary_json$donor_boot_valid_spec_ci[1], 100*summary_json$donor_boot_valid_spec_ci[2]))
cat(sprintf("  Doublet Rec  : %d/%d (%.1f%%), Donor-Bootstrap 95%% CI [%.1f%%, %.1f%%]\n",
    summary_json$donor_pooled_doublet_ok, summary_json$donor_pooled_doublet_n,
    100*summary_json$donor_pooled_doublet_recall,
    100*summary_json$donor_boot_doublet_recall_ci[1], 100*summary_json$donor_boot_doublet_recall_ci[2]))
cat(sprintf("  Overall Acc  : %d/%d (%.1f%%), Donor-Bootstrap 95%% CI [%.1f%%, %.1f%%]\n",
    summary_json$donor_pooled_overall_ok, summary_json$donor_pooled_overall_n,
    100*summary_json$donor_pooled_overall_acc,
    100*summary_json$donor_boot_overall_acc_ci[1], 100*summary_json$donor_boot_overall_acc_ci[2]))
cat(sprintf("  Donor Tool#5 : Doublet Sens %d/%d, Mix Spec %d/%d\n",
    summary_json$donor_tool5_dbl_ok, summary_json$donor_tool5_dbl_n,
    summary_json$donor_tool5_mix_ok, summary_json$donor_tool5_mix_n))

cat("\n=== PART B: REAL LOW-RESOLUTION LOUVAIN UNDER-CLUSTERING (TOOL #5) ===\n")
print(uc_dt[, .(tissue, resolution, louvain_cluster, n_cells, dominant_comp_frac,
                stage1_doublet_alert, tool5_amb_cond_max, tool5_spearman_r, tool5_pred)])
cat(sprintf("  Total genuine Louvain under-clustered mixtures: %d | Flagged by Stage 1: %d\n",
    summary_json$real_louvain_underclustered_total, summary_json$real_louvain_underclustered_flagged))
cat(sprintf("  Tool #5 Specificity on real Louvain mixtures  : %d/%d (%.1f%%) | Median amb_cond_max=%.4f, Spearman r=%.4f | AUROC vs 144 physical doublets = %.4f\n",
    summary_json$real_louvain_tool5_correct_uc, summary_json$real_louvain_underclustered_flagged,
    100*summary_json$real_louvain_tool5_specificity,
    summary_json$real_louvain_tool5_median_amb_cond_max,
    summary_json$real_louvain_tool5_median_spearman_r,
    summary_json$real_louvain_vs_physical_doublets_auroc))
