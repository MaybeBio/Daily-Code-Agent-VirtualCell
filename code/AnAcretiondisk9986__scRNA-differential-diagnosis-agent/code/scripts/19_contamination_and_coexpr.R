# ============================================================
# 19_contamination_and_coexpr.R
# P1-6a: Doublet Contamination Gradient (0% .. 100%) across ALL 22
#        lineage pairs x 2 host directions x 3 organs (Blood, Pancreas, Liver)
# P1-5 : Single-Cell Intracellular Co-Expression Diagnostic (Tool #5)
#        distinguishing Physical Heterotypic Doublets (100% / 50% / 30%)
#        from Low-Resolution Under-Clustered Mixtures (50/50 & 70/30)
#
# Uses EXACT frozen bio_tools.py v2.2 mined lineage panels exported to
# benchmark_v2/sensitivity/frozen_v22_panels.json (ZERO hand-coded genes).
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

base    <- "D:/探索"
res_dir <- file.path(base, "results")
out_dir <- file.path(base, "benchmark_v2", "stress_boundaries")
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
  pin  <- round(as.numeric(Matrix::rowMeans(norm_sub > 0)), 4)
  avg_e <- round(as.numeric(Matrix::rowMeans(norm_sub)), 4)
  names(pin) <- genes_up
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
      # Rank positive genes of this compartment by diff_pct descending
      ord <- pos_idx[order(-d_pct[pos_idx], -p_in[pos_idx])]
      comp_pos_genes[[lin]] <- gl[ord]
      comp_score[lin] <- max_diff + 0.05 * length(pos_idx)
    }
  }

  active_excl <- strong_lineages
  if (tissue_key == "Blood" && "T_lineage" %in% active_excl && "NK_lineage" %in% active_excl) {
    active_excl <- setdiff(active_excl, "NK_lineage")
  }

  # Also retain top-2 compartments by max_diff even if only 1 flagged (for diagnostics)
  if (length(active_excl) >= 2) {
    top2 <- names(sort(comp_score[active_excl], decreasing = TRUE))[1:2]
  } else {
    top2 <- character(0)
  }

  list(
    doublet_alert = length(active_excl) >= 2,
    no_lineage_alert = length(strong_lineages) == 0,
    n_active_exclusive = length(active_excl),
    active_exclusive = paste(active_excl, collapse = ";"),
    top2_comps = top2,
    comp_pos_genes = comp_pos_genes
  )
}

# Single-cell intracellular co-expression metric (Tool #5: co_expr_pct)
# Computes BOTH raw UMI (>0) and ambient-robust log-normalized (norm >= 1.0 + Spearman r)
# metrics to handle solid-organ ambient RNA soup (e.g., hepatocyte ALB / acinar PRSS1).
compute_coexpr_metrics <- function(counts_sub, norm_sub, genesA, genesB) {
  n_cells <- ncol(counts_sub)
  genesA <- intersect(genesA, rownames(counts_sub))
  genesB <- intersect(genesB, rownames(counts_sub))
  if (length(genesA) == 0 || length(genesB) == 0) {
    return(list(
      top_geneA = NA_character_, top_geneB = NA_character_,
      gene_pA = NA_real_, gene_pB = NA_real_, gene_coexpr_pct = NA_real_,
      gene_jaccard = NA_real_, gene_cond_max = NA_real_, gene_cer = NA_real_,
      mod_pA = NA_real_, mod_pB = NA_real_, mod_coexpr_pct = NA_real_,
      mod_jaccard = NA_real_, mod_cond_min = NA_real_, mod_cond_max = NA_real_,
      mod_cer = NA_real_, mod_fisher_or = NA_real_, mod_fisher_p = NA_real_,
      amb_coexpr_pct = NA_real_, amb_cond_max = NA_real_,
      amb_fisher_or = NA_real_, amb_fisher_p = NA_real_, mod_spearman_r = NA_real_
    ))
  }

  # 1) Single top-anchor gene pair (raw > 0)
  gA <- genesA[1]; gB <- genesB[1]
  posA_g <- as.numeric(counts_sub[gA, ]) > 0
  posB_g <- as.numeric(counts_sub[gB, ]) > 0
  gpA <- mean(posA_g); gpB <- mean(posB_g)
  gpAB <- mean(posA_g & posB_g)
  gpUnion <- mean(posA_g | posB_g)
  g_jacc <- if (gpUnion > 0) gpAB / gpUnion else 0.0
  g_cmax <- max(if (gpA > 0) gpAB / gpA else 0.0, if (gpB > 0) gpAB / gpB else 0.0)
  g_cer  <- if (gpA * gpB > 0) gpAB / (gpA * gpB) else 0.0

  # 2) Top-3 positive-anchor compartment module (raw > 0)
  top3A <- head(genesA, 3)
  top3B <- head(genesB, 3)
  posA_m <- as.numeric(Matrix::colSums(counts_sub[top3A, , drop = FALSE])) > 0
  posB_m <- as.numeric(Matrix::colSums(counts_sub[top3B, , drop = FALSE])) > 0
  n11 <- sum(posA_m & posB_m); n10 <- sum(posA_m & !posB_m)
  n01 <- sum(!posA_m & posB_m); n00 <- sum(!posA_m & !posB_m)

  mpA <- mean(posA_m); mpB <- mean(posB_m)
  mpAB <- mean(posA_m & posB_m)
  mpUnion <- mean(posA_m | posB_m)
  m_jacc <- if (mpUnion > 0) mpAB / mpUnion else 0.0
  c_AgB <- if (mpB > 0) mpAB / mpB else 0.0
  c_BgA <- if (mpA > 0) mpAB / mpA else 0.0
  m_cmin <- min(c_AgB, c_BgA)
  m_cmax <- max(c_AgB, c_BgA)
  m_cer  <- if (mpA * mpB > 0) mpAB / (mpA * mpB) else 0.0
  ft <- fisher.test(matrix(c(n11, n10, n01, n00), nrow = 2))
  or_smooth <- ((n11 + 0.5) * (n00 + 0.5)) / ((n10 + 0.5) * (n01 + 0.5))

  # 3) Ambient-robust continuous module scores (mean log-normalized expression across top-3 anchors)
  # Eliminates 1-UMI ambient RNA soup (e.g., hepatocyte ALB or acinar PRSS1) in solid organs
  scoreA <- as.numeric(Matrix::colMeans(norm_sub[top3A, , drop = FALSE]))
  scoreB <- as.numeric(Matrix::colMeans(norm_sub[top3B, , drop = FALSE]))
  sp_r <- suppressWarnings(cor(scoreA, scoreB, method = "spearman"))
  if (is.na(sp_r)) sp_r <- 0.0

  # Adaptive per-compartment high-expression call (max(0.8, 0.5 * median positive score))
  thrA <- max(0.8, 0.5 * median(scoreA[scoreA > 0], na.rm = TRUE))
  thrB <- max(0.8, 0.5 * median(scoreB[scoreB > 0], na.rm = TRUE))
  if (is.na(thrA)) thrA <- 0.8
  if (is.na(thrB)) thrB <- 0.8
  hiA <- scoreA >= thrA
  hiB <- scoreB >= thrB
  a11 <- sum(hiA & hiB); a10 <- sum(hiA & !hiB)
  a01 <- sum(!hiA & hiB); a00 <- sum(!hiA & !hiB)
  apA <- mean(hiA); apB <- mean(hiB); apAB <- mean(hiA & hiB)
  a_cmax <- max(if (apA > 0) apAB / apA else 0.0, if (apB > 0) apAB / apB else 0.0)
  a_ft <- fisher.test(matrix(c(a11, a10, a01, a00), nrow = 2))
  a_or <- ((a11 + 0.5) * (a00 + 0.5)) / ((a10 + 0.5) * (a01 + 0.5))

  list(
    top_geneA = gA, top_geneB = gB,
    gene_pA = round(gpA, 4), gene_pB = round(gpB, 4), gene_coexpr_pct = round(gpAB, 4),
    gene_jaccard = round(g_jacc, 4), gene_cond_max = round(g_cmax, 4), gene_cer = round(g_cer, 4),
    mod_pA = round(mpA, 4), mod_pB = round(mpB, 4), mod_coexpr_pct = round(mpAB, 4),
    mod_jaccard = round(m_jacc, 4), mod_cond_min = round(m_cmin, 4), mod_cond_max = round(m_cmax, 4),
    mod_cer = round(m_cer, 4), mod_fisher_or = round(or_smooth, 4), mod_fisher_p = signif(ft$p.value, 4),
    amb_coexpr_pct = round(apAB, 4), amb_cond_max = round(a_cmax, 4),
    amb_fisher_or = round(a_or, 4), amb_fisher_p = signif(a_ft$p.value, 4),
    mod_spearman_r = round(sp_r, 4)
  )
}

# Build normalized panel matrix for any cell subset or doublet matrix (100% exact full-UMI norm)
make_cluster_panel_mats <- function(counts_p, lib_sz, cellsA, cellsB, n_cells, scenario, frac_dbl = 0.0) {
  if (scenario == "contamination") {
    n_dbl <- round(n_cells * frac_dbl)
    n_host <- n_cells - n_dbl
    mats <- list(); libs <- numeric(0)
    if (n_host > 0) {
      sh <- sample(cellsA, n_host, replace = length(cellsA) < n_host)
      mats[[length(mats) + 1]] <- counts_p[, sh, drop = FALSE]
      libs <- c(libs, lib_sz[sh])
    }
    if (n_dbl > 0) {
      sA <- sample(cellsA, n_dbl, replace = length(cellsA) < n_dbl)
      sB <- sample(cellsB, n_dbl, replace = length(cellsB) < n_dbl)
      mats[[length(mats) + 1]] <- counts_p[, sA, drop = FALSE] + counts_p[, sB, drop = FALSE]
      libs <- c(libs, lib_sz[sA] + lib_sz[sB])
    }
    c_mat <- do.call(cbind, mats)
  } else if (scenario == "underclustered_50_50") {
    nA <- floor(n_cells / 2); nB <- n_cells - nA
    sA <- sample(cellsA, nA, replace = length(cellsA) < nA)
    sB <- sample(cellsB, nB, replace = length(cellsB) < nB)
    c_mat <- cbind(counts_p[, sA, drop = FALSE], counts_p[, sB, drop = FALSE])
    libs  <- c(lib_sz[sA], lib_sz[sB])
  } else if (scenario == "underclustered_70_30") {
    nA <- round(n_cells * 0.70); nB <- n_cells - nA
    sA <- sample(cellsA, nA, replace = length(cellsA) < nA)
    sB <- sample(cellsB, nB, replace = length(cellsB) < nB)
    c_mat <- cbind(counts_p[, sA, drop = FALSE], counts_p[, sB, drop = FALSE])
    libs  <- c(lib_sz[sA], lib_sz[sB])
  } else {
    stop("Unknown scenario: ", scenario)
  }
  libs[libs == 0] <- 1
  # Sparse exact log1p(counts / lib * 10000)
  norm_mat <- log1p(t(t(c_mat) / libs) * 10000)
  list(counts = c_mat, norm = norm_mat)
}

cohorts <- list(
  Blood = list(
    rds = file.path(res_dir, "pbmc3k_seurat.rds"),
    get_labels = function(obj) { cl <- as.character(Idents(obj)); names(cl) <- colnames(obj); cl },
    bg_filter = function(cl) names(cl),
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
    get_labels = function(obj) { cl <- as.character(obj$assigned_cluster); names(cl) <- colnames(obj); cl },
    bg_filter = function(cl) names(cl),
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
    get_labels = function(obj) { cl <- as.character(obj$clean_cluster); names(cl) <- colnames(obj); cl },
    bg_filter = function(cl) names(cl)[cl != "UNLABELED"],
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

fracs <- c(0.00, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.80, 1.00)
n_reps <- 3L
n_cells_cl <- 100L

grad_rows <- list()
coexpr_rows <- list()

for (tissue_key in names(cohorts)) {
  cat(sprintf("\n[%s] Loading Seurat object...\n", tissue_key))
  cfg <- cohorts[[tissue_key]]
  obj <- readRDS(cfg$rds)
  counts_mat <- get_layer(obj, "counts")
  norm_mat   <- get_layer(obj, "data")
  rownames(counts_mat) <- toupper(rownames(counts_mat))
  rownames(norm_mat)   <- toupper(rownames(norm_mat))

  cell_cl <- cfg$get_labels(obj)
  bg_cells <- cfg$bg_filter(cell_cl)
  lib_sz <- as.numeric(Matrix::colSums(counts_mat))
  names(lib_sz) <- colnames(counts_mat)

  panel_list <- panels_all[[tissue_key]]
  panel_genes <- unique(toupper(unlist(panel_list)))
  panel_genes <- intersect(panel_genes, rownames(counts_mat))

  counts_p <- counts_mat[panel_genes, , drop = FALSE]
  bg_norm_p <- norm_mat[panel_genes, bg_cells, drop = FALSE]
  bg_pct <- round(as.numeric(Matrix::rowMeans(bg_norm_p > 0)), 4)
  bg_avg <- round(as.numeric(Matrix::rowMeans(bg_norm_p)), 4)
  names(bg_pct) <- panel_genes
  names(bg_avg) <- panel_genes

  rm(obj, counts_mat, norm_mat, bg_norm_p); invisible(gc())

  # --- Experiment A: Contamination Gradient (both host directions x 3 replicates) ---
  for (dp in cfg$pairs) {
    cellsA <- names(cell_cl)[cell_cl == dp$clA]
    cellsB <- names(cell_cl)[cell_cl == dp$clB]

    for (dir_tag in c("HostA", "HostB")) {
      h_cells <- if (dir_tag == "HostA") cellsA else cellsB
      c_cells <- if (dir_tag == "HostA") cellsB else cellsA
      for (f in fracs) {
        for (rep_i in seq_len(n_reps)) {
          mats <- make_cluster_panel_mats(counts_p, lib_sz, h_cells, c_cells, n_cells_cl, "contamination", f)
          scr  <- run_frozen_screen(mats$norm, bg_pct, bg_avg, panel_list, tissue_key)
          grad_rows[[length(grad_rows) + 1]] <- data.table(
            tissue = tissue_key, pair_id = dp$id, host_dir = dir_tag,
            contamination_frac = f, replicate = rep_i,
            doublet_alert = scr$doublet_alert,
            no_lineage_alert = scr$no_lineage_alert,
            n_active_exclusive = scr$n_active_exclusive,
            active_exclusive = scr$active_exclusive
          )
        }
      }
    }

    # --- Experiment B: Single-Cell Co-Expression Diagnostic (Physical Doublets vs Under-Clustered Mixtures) ---
    scenarios <- list(
      list(name = "physical_doublet_100",     truth = "PHYSICAL_DOUBLET",       mode = "contamination",        frac = 1.00),
      list(name = "physical_doublet_50",      truth = "PHYSICAL_DOUBLET",       mode = "contamination",        frac = 0.50),
      list(name = "physical_doublet_30",      truth = "PHYSICAL_DOUBLET",       mode = "contamination",        frac = 0.30),
      list(name = "underclustered_mix_50_50", truth = "UNDER_CLUSTERED_MIXTURE", mode = "underclustered_50_50", frac = 0.00),
      list(name = "underclustered_mix_70_30", truth = "UNDER_CLUSTERED_MIXTURE", mode = "underclustered_70_30", frac = 0.00)
    )
    for (sc in scenarios) {
      for (rep_i in seq_len(n_reps)) {
        mats <- make_cluster_panel_mats(counts_p, lib_sz, cellsA, cellsB, n_cells_cl, sc$mode, sc$frac)
        scr  <- run_frozen_screen(mats$norm, bg_pct, bg_avg, panel_list, tissue_key)
        if (length(scr$top2_comps) == 2) {
          c1 <- scr$top2_comps[1]; c2 <- scr$top2_comps[2]
          co <- compute_coexpr_metrics(mats$counts, mats$norm, scr$comp_pos_genes[[c1]], scr$comp_pos_genes[[c2]])
          comp_pair <- paste0(c1, "+", c2)
        } else {
          co <- compute_coexpr_metrics(mats$counts, mats$norm, character(0), character(0))
          comp_pair <- scr$active_exclusive
        }
        # Zero-tuning ambient-robust Tool #5 decision rule:
        # Conditional intracellular co-expression rate among ambient-filtered high-expressers:
        # max(P(HiA | HiB), P(HiB | HiA)) >= 0.40 => PHYSICAL_DOUBLET (same-droplet co-expression);
        # < 0.40 => UNDER_CLUSTERED_MIXTURE (intracellular mutual exclusion across separate cells).
        pred_mech <- if (!scr$doublet_alert || is.na(co$amb_cond_max)) {
          "NO_CLUSTER_CONFLICT"
        } else if (co$amb_cond_max >= 0.40) {
          "PHYSICAL_DOUBLET"
        } else {
          "UNDER_CLUSTERED_MIXTURE"
        }

        coexpr_rows[[length(coexpr_rows) + 1]] <- data.table(
          tissue = tissue_key, pair_id = dp$id, scenario = sc$name,
          ground_truth_mechanism = sc$truth, replicate = rep_i,
          cluster_conflict_alert = scr$doublet_alert,
          flagged_compartments = comp_pair,
          pred_mechanism = pred_mech,
          top_geneA = co$top_geneA, top_geneB = co$top_geneB,
          gene_pA = co$gene_pA, gene_pB = co$gene_pB,
          gene_coexpr_pct = co$gene_coexpr_pct, gene_jaccard = co$gene_jaccard,
          gene_cond_max = co$gene_cond_max, gene_cer = co$gene_cer,
          mod_pA = co$mod_pA, mod_pB = co$mod_pB,
          mod_coexpr_pct = co$mod_coexpr_pct, mod_jaccard = co$mod_jaccard,
          mod_cond_min = co$mod_cond_min, mod_cond_max = co$mod_cond_max,
          mod_cer = co$mod_cer, mod_fisher_or = co$mod_fisher_or,
          mod_fisher_p = co$mod_fisher_p,
          amb_coexpr_pct = co$amb_coexpr_pct, amb_cond_max = co$amb_cond_max,
          amb_fisher_or = co$amb_fisher_or, amb_fisher_p = co$amb_fisher_p,
          mod_spearman_r = co$mod_spearman_r
        )
      }
    }
  }
}

grad_dt   <- rbindlist(grad_rows)
coexpr_dt <- rbindlist(coexpr_rows)

fwrite(grad_dt,   file.path(out_dir, "doublet_contamination_gradient_detail.csv"), bom = TRUE)
fwrite(coexpr_dt, file.path(out_dir, "coexpr_doublet_vs_undercluster_detail.csv"), bom = TRUE)

# Summary 1: Contamination gradient by tissue & overall
grad_sum <- grad_dt[, .(
  n_clusters = .N,
  alert_rate = round(mean(doublet_alert), 4),
  no_lineage_rate = round(mean(no_lineage_alert), 4)
), by = .(tissue, contamination_frac)][order(tissue, contamination_frac)]

grad_all <- grad_dt[, .(
  tissue = "ALL_3_ORGANS",
  n_clusters = .N,
  alert_rate = round(mean(doublet_alert), 4),
  no_lineage_rate = round(mean(no_lineage_alert), 4)
), by = .(contamination_frac)][order(contamination_frac)]

grad_out <- rbindlist(list(grad_sum, grad_all), use.names = TRUE)
fwrite(grad_out, file.path(out_dir, "doublet_contamination_gradient_summary.csv"), bom = TRUE)

cat("\n=== P1-6a: Frozen v2.2 Guardrail Detection Rate across Doublet Contamination Fractions ===\n")
print(dcast(grad_out, contamination_frac ~ tissue, value.var = "alert_rate"))

# Summary 2: Co-expression diagnostic separating Physical Doublets vs Under-Clustered Mixtures
co_sum <- coexpr_dt[, .(
  n_clusters = .N,
  n_flagged = sum(cluster_conflict_alert),
  cluster_alert_rate = round(mean(cluster_conflict_alert), 4),
  median_amb_coexpr = round(median(amb_coexpr_pct[cluster_conflict_alert], na.rm = TRUE), 3),
  median_amb_cond_max = round(median(amb_cond_max[cluster_conflict_alert], na.rm = TRUE), 3),
  median_amb_or = round(median(amb_fisher_or[cluster_conflict_alert], na.rm = TRUE), 4),
  median_spearman_r = round(median(mod_spearman_r[cluster_conflict_alert], na.rm = TRUE), 3),
  mech_acc_given_alert = round(mean(pred_mechanism[cluster_conflict_alert & !is.na(amb_cond_max)] ==
                                    ground_truth_mechanism[cluster_conflict_alert & !is.na(amb_cond_max)]), 4)
), by = .(scenario, ground_truth_mechanism)]
fwrite(co_sum, file.path(out_dir, "coexpr_diagnostic_summary.csv"), bom = TRUE)

cat("\n=== P1-5: Single-Cell Co-Expression Diagnostic (Tool #5, Ambient-Robust) ===\n")
print(co_sum)

# Compute exact Mann-Whitney / AUROC across flagged dual-lineage clusters
flagged <- coexpr_dt[cluster_conflict_alert == TRUE & !is.na(amb_cond_max)]
calc_auroc <- function(scores, is_pos) {
  pos <- scores[is_pos]; neg <- scores[!is_pos]
  if (length(pos) == 0 || length(neg) == 0) return(NA_real_)
  r <- rank(c(pos, neg))
  (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg))
}

is_dbl <- flagged$ground_truth_mechanism == "PHYSICAL_DOUBLET"
cat(sprintf("\nFlagged dual-lineage clusters analyzed: N = %d (Physical Doublets = %d, Under-Clustered Mixtures = %d)\n",
            nrow(flagged), sum(is_dbl), sum(!is_dbl)))
cat(sprintf("  AUROC (ambient-robust Spearman r)         : %.4f\n", calc_auroc(flagged$mod_spearman_r, is_dbl)))
cat(sprintf("  AUROC (ambient-robust amb_fisher_or)      : %.4f\n", calc_auroc(flagged$amb_fisher_or, is_dbl)))
cat(sprintf("  AUROC (ambient-robust amb_cond_max)       : %.4f\n", calc_auroc(flagged$amb_cond_max, is_dbl)))
cat(sprintf("  AUROC (raw UMI mod_fisher_or)             : %.4f\n", calc_auroc(flagged$mod_fisher_or, is_dbl)))
cat(sprintf("  AUROC (raw UMI mod_cond_max)              : %.4f\n", calc_auroc(flagged$mod_cond_max, is_dbl)))
cat(sprintf("  Zero-tuning Ambient-Robust Rule Accuracy  : %.4f (%d/%d)\n",
            mean(flagged$pred_mechanism == flagged$ground_truth_mechanism),
            sum(flagged$pred_mechanism == flagged$ground_truth_mechanism), nrow(flagged)))

by_org_co <- flagged[, .(
  n_flagged = .N,
  auroc_spearman = round(calc_auroc(mod_spearman_r, ground_truth_mechanism == "PHYSICAL_DOUBLET"), 4),
  auroc_amb_or = round(calc_auroc(amb_fisher_or, ground_truth_mechanism == "PHYSICAL_DOUBLET"), 4),
  auroc_amb_cond = round(calc_auroc(amb_cond_max, ground_truth_mechanism == "PHYSICAL_DOUBLET"), 4),
  rule_acc = round(mean(pred_mechanism == ground_truth_mechanism), 4)
), by = tissue]
fwrite(by_org_co, file.path(out_dir, "coexpr_diagnostic_by_organ.csv"), bom = TRUE)
cat("\n=== Tool #5 Performance by Organ (Ambient-Robust) ===\n")
print(by_org_co)
