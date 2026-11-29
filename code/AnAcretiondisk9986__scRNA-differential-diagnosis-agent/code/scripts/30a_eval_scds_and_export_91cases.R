# ============================================================
# 30a_eval_scds_and_export_91cases.R
# Wave B - Task 1 (Part A):
#   1) Evaluate Bioconductor `scds` (cxds, bcds, hybrid) across ALL
#      3 Human Organs (Blood PBMC 3k, Pancreas Baron 2016, Liver MacParland 2018)
#      matching the EXACT 91-case benchmark construction from
#      scripts/21_eval_scdblfinder_multitissue.R.
#   2) Export the 3 sparse count matrices + exact sampled cell indices
#      to benchmark_v2/waveB_real_doublets/tmp_91_cache/ so Python
#      `30_eval_scrublet_scds_multitissue.py` runs Scrublet on the
#      EXACT same cell matrices and synthetic doublet pairs.
# ============================================================
.libPaths(c("D:/探索/r_lib", .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(SingleCellExperiment)
  library(scds)
  library(data.table)
  library(jsonlite)
})
options(Seurat.warn.v5 = FALSE)
set.seed(20261127)

base      <- "D:/探索"
res_dir   <- file.path(base, "results")
v2_dir    <- file.path(base, "benchmark_v2")
out_dir   <- file.path(v2_dir, "waveB_real_doublets")
cache_dir <- file.path(out_dir, "tmp_91_cache")
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

key_dt <- fread(file.path(v2_dir, "benchmark_answer_key.csv"))

get_layer <- function(obj, lyr) {
  tryCatch(
    GetAssayData(obj, assay = "RNA", layer = lyr),
    error = function(e) GetAssayData(obj, assay = "RNA", slot = lyr)
  )
}

run_scds_safe <- function(counts_mat, seed_val = 20261127L) {
  set.seed(seed_val)
  # Ensure dgCMatrix and drop zero-count genes to avoid degenerate variance in bcds
  if (!inherits(counts_mat, "dgCMatrix")) {
    counts_mat <- as(counts_mat, "dgCMatrix")
  }
  keep_g <- Matrix::rowSums(counts_mat > 0) >= 3
  cm <- counts_mat[keep_g, , drop = FALSE]
  nt <- min(500L, nrow(cm))
  sce <- SingleCellExperiment(assays = list(counts = cm))
  sce <- suppressMessages(suppressWarnings(
    cxds_bcds_hybrid(sce, cxdsArgs = list(ntop = nt), bcdsArgs = list(ntop = nt),
                     estNdbl = TRUE, verb = FALSE)
  ))
  cd <- as.data.frame(colData(sce))
  # Standard thresholds:
  # 1) estNdbl built-in calls (cxds_call, bcds_call, hybrid_call if available)
  # 2) Expected doublet rate = 0.06 top-quantile cutoff (matching Scrublet expected_doublet_rate=0.06)
  cx_s <- as.numeric(cd$cxds_score)
  bc_s <- as.numeric(cd$bcds_score)
  hy_s <- as.numeric(cd$hybrid_score)

  # Normalize cxds/bcds to [0,1] for consistent score reporting (scds hybrid_score is sum of [0,1]-scaled cxds+bcds)
  cx_call_est <- if ("cxds_call" %in% names(cd)) as.logical(cd$cxds_call) else (cx_s >= quantile(cx_s, 0.94, na.rm = TRUE))
  bc_call_est <- if ("bcds_call" %in% names(cd)) as.logical(cd$bcds_call) else (bc_s >= quantile(bc_s, 0.94, na.rm = TRUE))
  hy_call_est <- if ("hybrid_call" %in% names(cd)) as.logical(cd$hybrid_call) else (hy_s >= quantile(hy_s, 0.94, na.rm = TRUE))

  cx_call_q94 <- cx_s >= as.numeric(quantile(cx_s, 0.94, na.rm = TRUE))
  bc_call_q94 <- bc_s >= as.numeric(quantile(bc_s, 0.94, na.rm = TRUE))
  hy_call_q94 <- hy_s >= as.numeric(quantile(hy_s, 0.94, na.rm = TRUE))
  # Absolute hybrid threshold (>= 1.0 on [0, 2] scale)
  hy_call_gt1 <- hy_s >= 1.0

  data.table(
    cell = colnames(sce),
    cxds_score = cx_s,
    bcds_score = bc_s,
    hybrid_score = hy_s,
    cxds_call_est = cx_call_est,
    bcds_call_est = bc_call_est,
    hybrid_call_est = hy_call_est,
    cxds_call_q94 = cx_call_q94,
    bcds_call_q94 = bc_call_q94,
    hybrid_call_q94 = hy_call_q94,
    hybrid_call_gt1 = hy_call_gt1
  )
}

build_noise_indices <- function(counts_mat, cell_cl, bg_cells, mt_id, mix_id, rand_id, mt_cells = NULL) {
  out <- list()
  if (is.null(mt_cells)) {
    mt_genes <- grep("^MT-|^RP[SL]", rownames(counts_mat), value = TRUE, ignore.case = TRUE)
    frac_mt <- Matrix::colSums(counts_mat[mt_genes, bg_cells, drop = FALSE]) /
      pmax(1, Matrix::colSums(counts_mat[, bg_cells, drop = FALSE]))
    mt_cells <- names(sort(frac_mt, decreasing = TRUE))[seq_len(min(80L, length(frac_mt)))]
  }
  out[[1]] <- list(id = mt_id, cells = mt_cells)

  cl_u <- unique(cell_cl[bg_cells])
  mix_cells <- unlist(lapply(cl_u, function(cl) {
    cs <- names(cell_cl)[cell_cl == cl]
    sample(cs, min(15L, length(cs)))
  }))
  out[[2]] <- list(id = mix_id, cells = unname(mix_cells))

  rc <- sample(bg_cells, min(100L, length(bg_cells)))
  out[[3]] <- list(id = rand_id, cells = rc)
  out
}

eval_organ_scds <- function(tissue_name, ds_name, rds_path, get_labels_fn, bg_filter_fn,
                            doublet_pairs, noise_spec_fn) {
  cat(sprintf("\n[%s] Loading %s ...\n", tissue_name, basename(rds_path)))
  obj <- readRDS(rds_path)
  counts_mat <- get_layer(obj, "counts")
  if (!inherits(counts_mat, "dgCMatrix")) counts_mat <- as(counts_mat, "dgCMatrix")
  cell_cl <- get_labels_fn(obj)
  bg_cells <- bg_filter_fn(cell_cl)

  # Export full counts matrix once for Python Scrublet (exact shared cells!)
  bg_counts_full <- counts_mat[, bg_cells, drop = FALSE]
  # Also keep all cells (for Liver UNLABELED noise cells)
  mtx_path <- file.path(cache_dir, paste0(ds_name, "_all_counts.mtx"))
  writeMM(counts_mat, mtx_path)
  meta_all <- data.table(
    idx0 = seq_len(ncol(counts_mat)) - 1L,
    barcode = colnames(counts_mat),
    raw_cl = as.character(cell_cl[colnames(counts_mat)]),
    in_bg = colnames(counts_mat) %in% bg_cells
  )
  fwrite(meta_all, file.path(cache_dir, paste0(ds_name, "_cells.csv")))
  cell_to_idx0 <- setNames(meta_all$idx0, meta_all$barcode)

  # Pre-sample bg_sub_cells, all doublet pairs, and all noise cells with deterministic seed=2026
  # BEFORE running scds so both scds and Scrublet see identical matrices
  set.seed(2026)
  bg_sub_cells <- if (length(bg_cells) > 2500L) sample(bg_cells, 2500L) else bg_cells
  bg_sub_counts <- counts_mat[, bg_sub_cells, drop = FALSE]

  sub_key <- key_dt[dataset == ds_name]
  dbl_specs <- list()
  for (dp in doublet_pairs) {
    r <- sub_key[original_id == dp$id]
    if (nrow(r) == 0) next
    cellsA <- names(cell_cl)[cell_cl == dp$clA]
    cellsB <- names(cell_cl)[cell_cl == dp$clB]
    n_syn <- 80L
    sA <- sample(cellsA, n_syn, replace = length(cellsA) < n_syn)
    sB <- sample(cellsB, n_syn, replace = length(cellsB) < n_syn)
    dbl_specs[[length(dbl_specs) + 1]] <- list(
      case_id = r$case_id[1], original_id = r$original_id[1],
      condition = r$condition[1], ground_truth = r$ground_truth[1],
      should_abstain = r$should_abstain[1],
      sA = sA, sB = sB,
      sA_idx0 = unname(cell_to_idx0[sA]),
      sB_idx0 = unname(cell_to_idx0[sB])
    )
  }

  noise_specs_raw <- noise_spec_fn(counts_mat, cell_cl, bg_cells)
  noise_specs <- list()
  for (nc in noise_specs_raw) {
    r <- sub_key[original_id == nc$id]
    if (nrow(r) == 0) next
    noise_specs[[length(noise_specs) + 1]] <- list(
      case_id = r$case_id[1], original_id = r$original_id[1],
      condition = r$condition[1], ground_truth = r$ground_truth[1],
      should_abstain = r$should_abstain[1],
      cells = nc$cells,
      cells_idx0 = unname(cell_to_idx0[nc$cells])
    )
  }

  # Save exact task specification JSON for Scrublet
  spec_export <- list(
    tissue = tissue_name,
    dataset = ds_name,
    bg_cells_idx0 = unname(cell_to_idx0[bg_cells]),
    bg_sub_idx0 = unname(cell_to_idx0[bg_sub_cells]),
    doublets = lapply(dbl_specs, function(x) x[c("case_id", "original_id", "sA_idx0", "sB_idx0")]),
    noises = lapply(noise_specs, function(x) x[c("case_id", "original_id", "cells_idx0")])
  )
  write_json(spec_export, file.path(cache_dir, paste0(ds_name, "_spec.json")), auto_unbox = TRUE)

  # 1) Run scds on full clean tissue
  cat(sprintf("[%s] Running scds (cxds+bcds+hybrid) on full tissue (%d cells)...\n",
              tissue_name, length(bg_cells)))
  res_full <- run_scds_safe(bg_counts_full, seed_val = 20261127L)
  res_full[, raw_cl := cell_cl[cell]]

  clean_sum <- res_full[, .(
    n_cells = .N,
    cxds_mean = round(mean(cxds_score), 4),
    bcds_mean = round(mean(bcds_score), 4),
    hybrid_mean = round(mean(hybrid_score), 4),
    cxds_frac_est = round(mean(cxds_call_est), 4),
    bcds_frac_est = round(mean(bcds_call_est), 4),
    hybrid_frac_est = round(mean(hybrid_call_est), 4),
    cxds_frac_q94 = round(mean(cxds_call_q94), 4),
    bcds_frac_q94 = round(mean(bcds_call_q94), 4),
    hybrid_frac_q94 = round(mean(hybrid_call_q94), 4),
    hybrid_frac_gt1 = round(mean(hybrid_call_gt1), 4)
  ), by = raw_cl]

  out_rows <- list()
  for (i in seq_len(nrow(sub_key))) {
    r <- sub_key[i]
    if (r$condition %in% c("clean", "top5_dropout", "top3_dropout")) {
      sc_key <- sub("^C", "", as.character(r$source_cluster))
      hit <- clean_sum[raw_cl == sc_key]
      if (nrow(hit) == 0) hit <- clean_sum[raw_cl == as.character(r$source_cluster)]
      out_rows[[length(out_rows) + 1]] <- data.table(
        case_id = r$case_id, dataset = ds_name, tissue = tissue_name,
        original_id = r$original_id, condition = r$condition,
        ground_truth = r$ground_truth, should_abstain = r$should_abstain,
        n_cells = hit$n_cells[1],
        cxds_mean = hit$cxds_mean[1], bcds_mean = hit$bcds_mean[1], hybrid_mean = hit$hybrid_mean[1],
        cxds_frac_est = hit$cxds_frac_est[1], bcds_frac_est = hit$bcds_frac_est[1], hybrid_frac_est = hit$hybrid_frac_est[1],
        cxds_frac_q94 = hit$cxds_frac_q94[1], bcds_frac_q94 = hit$bcds_frac_q94[1], hybrid_frac_q94 = hit$hybrid_frac_q94[1],
        hybrid_frac_gt1 = hit$hybrid_frac_gt1[1]
      )
    }
  }

  # 2) Run scds on each of the in-silico heterotypic doublet clusters
  cat(sprintf("[%s] Running scds on %d in-silico doublet clusters...\n", tissue_name, length(dbl_specs)))
  for (k in seq_along(dbl_specs)) {
    dp <- dbl_specs[[k]]
    syn_counts <- counts_mat[, dp$sA, drop = FALSE] + counts_mat[, dp$sB, drop = FALSE]
    colnames(syn_counts) <- paste0(dp$original_id, "_", seq_len(ncol(syn_counts)))
    comb <- cbind(bg_sub_counts, syn_counts)
    res_d <- run_scds_safe(comb, seed_val = 20261127L + k)
    sub_d <- res_d[cell %in% colnames(syn_counts)]
    out_rows[[length(out_rows) + 1]] <- data.table(
      case_id = dp$case_id, dataset = ds_name, tissue = tissue_name,
      original_id = dp$original_id, condition = dp$condition,
      ground_truth = dp$ground_truth, should_abstain = dp$should_abstain,
      n_cells = ncol(syn_counts),
      cxds_mean = round(mean(sub_d$cxds_score), 4),
      bcds_mean = round(mean(sub_d$bcds_score), 4),
      hybrid_mean = round(mean(sub_d$hybrid_score), 4),
      cxds_frac_est = round(mean(sub_d$cxds_call_est), 4),
      bcds_frac_est = round(mean(sub_d$bcds_call_est), 4),
      hybrid_frac_est = round(mean(sub_d$hybrid_call_est), 4),
      cxds_frac_q94 = round(mean(sub_d$cxds_call_q94), 4),
      bcds_frac_q94 = round(mean(sub_d$bcds_call_q94), 4),
      hybrid_frac_q94 = round(mean(sub_d$hybrid_call_q94), 4),
      hybrid_frac_gt1 = round(mean(sub_d$hybrid_call_gt1), 4)
    )
  }

  # 3) Run scds on noise controls
  cat(sprintf("[%s] Running scds on %d noise controls...\n", tissue_name, length(noise_specs)))
  for (k in seq_along(noise_specs)) {
    nc <- noise_specs[[k]]
    nc_counts <- counts_mat[, nc$cells, drop = FALSE]
    colnames(nc_counts) <- paste0("NOISE_", k, "_", seq_len(ncol(nc_counts)))
    comb <- cbind(bg_sub_counts, nc_counts)
    res_n <- run_scds_safe(comb, seed_val = 20262000L + k)
    sub_n <- res_n[cell %in% colnames(nc_counts)]
    out_rows[[length(out_rows) + 1]] <- data.table(
      case_id = nc$case_id, dataset = ds_name, tissue = tissue_name,
      original_id = nc$original_id, condition = nc$condition,
      ground_truth = nc$ground_truth, should_abstain = nc$should_abstain,
      n_cells = ncol(nc_counts),
      cxds_mean = round(mean(sub_n$cxds_score), 4),
      bcds_mean = round(mean(sub_n$bcds_score), 4),
      hybrid_mean = round(mean(sub_n$hybrid_score), 4),
      cxds_frac_est = round(mean(sub_n$cxds_call_est), 4),
      bcds_frac_est = round(mean(sub_n$bcds_call_est), 4),
      hybrid_frac_est = round(mean(sub_n$hybrid_call_est), 4),
      cxds_frac_q94 = round(mean(sub_n$cxds_call_q94), 4),
      bcds_frac_q94 = round(mean(sub_n$bcds_call_q94), 4),
      hybrid_frac_q94 = round(mean(sub_n$hybrid_call_q94), 4),
      hybrid_frac_gt1 = round(mean(sub_n$hybrid_call_gt1), 4)
    )
  }

  rm(obj, counts_mat, bg_counts_full); invisible(gc())
  rbindlist(out_rows, fill = TRUE)
}

res_blood <- eval_organ_scds(
  "Blood", "pbmc3k", file.path(res_dir, "pbmc3k_seurat.rds"),
  function(obj) { cl <- as.character(Idents(obj)); names(cl) <- colnames(obj); cl },
  function(cl) names(cl),
  list(
    list(id = "doublet_B_CD14Mono",    clA = "3", clB = "1"),
    list(id = "doublet_CD4T_B",        clA = "0", clB = "3"),
    list(id = "doublet_CD8T_CD14Mono", clA = "4", clB = "1"),
    list(id = "doublet_NK_B",          clA = "6", clB = "3"),
    list(id = "doublet_NK_CD14Mono",   clA = "6", clB = "1"),
    list(id = "doublet_CD4T_Platelet", clA = "0", clB = "8")
  ),
  function(counts_mat, cell_cl, bg_cells) {
    n_ids <- key_dt[dataset == "pbmc3k" & condition == "noise_control", original_id]
    mt_id   <- n_ids[grepl("mt|stress|ribo", n_ids, ignore.case = TRUE)][1]
    mix_id  <- n_ids[grepl("mix|pan", n_ids, ignore.case = TRUE)][1]
    rand_id <- setdiff(n_ids, c(mt_id, mix_id))[1]
    build_noise_indices(counts_mat, cell_cl, bg_cells, mt_id, mix_id, rand_id)
  }
)

res_panc <- eval_organ_scds(
  "Pancreas", "pancreas_baron", file.path(res_dir, "pancreas_baron_seurat.rds"),
  function(obj) { cl <- as.character(obj$assigned_cluster); names(cl) <- colnames(obj); cl },
  function(cl) names(cl),
  list(
    list(id = "doublet_beta_acinar",            clA = "beta",        clB = "acinar"),
    list(id = "doublet_alpha_ductal",           clA = "alpha",       clB = "ductal"),
    list(id = "doublet_beta_alpha",             clA = "beta",        clB = "alpha"),
    list(id = "doublet_acinar_ductal",          clA = "acinar",      clB = "ductal"),
    list(id = "doublet_beta_endothelial",       clA = "beta",        clB = "endothelial"),
    list(id = "doublet_alpha_stellate",         clA = "alpha",       clB = "activated_stellate"),
    list(id = "doublet_ductal_macrophage",      clA = "ductal",      clB = "macrophage"),
    list(id = "doublet_endothelial_macrophage", clA = "endothelial", clB = "macrophage")
  ),
  function(counts_mat, cell_cl, bg_cells) {
    n_ids <- key_dt[dataset == "pancreas_baron" & condition == "noise_control", original_id]
    mt_id   <- n_ids[grepl("mt|stress|ribo", n_ids, ignore.case = TRUE)][1]
    mix_id  <- n_ids[grepl("mix|pan", n_ids, ignore.case = TRUE)][1]
    rand_id <- setdiff(n_ids, c(mt_id, mix_id))[1]
    build_noise_indices(counts_mat, cell_cl, bg_cells, mt_id, mix_id, rand_id)
  }
)

res_liver <- eval_organ_scds(
  "Liver", "liver_macparland", file.path(res_dir, "liver_macparland_seurat.rds"),
  function(obj) { cl <- as.character(obj$clean_cluster); names(cl) <- colnames(obj); cl },
  function(cl) names(cl)[cl != "UNLABELED"],
  list(
    list(id = "doublet_hepatocyte_cholangiocyte", clA = "hepatocyte",    clB = "cholangiocyte"),
    list(id = "doublet_hepatocyte_kupffer",       clA = "hepatocyte",    clB = "kupffer_cell"),
    list(id = "doublet_hepatocyte_lsec",          clA = "hepatocyte",    clB = "lsec"),
    list(id = "doublet_hepatocyte_tcell",         clA = "hepatocyte",    clB = "ab_t_cell"),
    list(id = "doublet_cholangiocyte_stellate",   clA = "cholangiocyte", clB = "hepatic_stellate"),
    list(id = "doublet_lsec_kupffer",             clA = "lsec",          clB = "kupffer_cell"),
    list(id = "doublet_tcell_bcell",              clA = "ab_t_cell",     clB = "mature_b_cell"),
    list(id = "doublet_kupffer_plasma",           clA = "kupffer_cell",  clB = "plasma_cell")
  ),
  function(counts_mat, cell_cl, bg_cells) {
    n_ids <- key_dt[dataset == "liver_macparland" & condition == "noise_control", original_id]
    mt_id   <- n_ids[grepl("mt|stress|ribo|unlab", n_ids, ignore.case = TRUE)][1]
    mix_id  <- n_ids[grepl("mix|pan", n_ids, ignore.case = TRUE)][1]
    rand_id <- setdiff(n_ids, c(mt_id, mix_id))[1]
    unlab <- names(cell_cl)[cell_cl == "UNLABELED"]
    mt_cells <- if (length(unlab) >= 30L) sample(unlab, min(80L, length(unlab))) else NULL
    build_noise_indices(counts_mat, cell_cl, bg_cells, mt_id, mix_id, rand_id, mt_cells)
  }
)

all_scds <- rbindlist(list(res_blood, res_panc, res_liver), fill = TRUE)[order(case_id)]
fwrite(all_scds, file.path(out_dir, "scds_91cases_scores.csv"), bom = TRUE)

cat("\n=== scds Evaluation Complete ===\n")
cat("Matched cases:", nrow(all_scds), "/ 91\n")
for (col in c("hybrid_frac_est", "hybrid_frac_q94", "hybrid_frac_gt1", "bcds_frac_est", "cxds_frac_est")) {
  for (thr in c(0.50, 0.30)) {
    dr <- sum(all_scds[condition == "in_silico_doublet"][[col]] >= thr)
    nr <- sum(all_scds[condition == "noise_control"][[col]] >= thr)
    vs <- sum(all_scds[!(condition %in% c("in_silico_doublet", "noise_control"))][[col]] < thr)
    cat(sprintf("  %-16s thr=%.2f | Dbl=%2d/22 (%.3f) | Noise=%d/9 (%.3f) | Valid=%2d/60 (%.3f)\n",
                col, thr, dr, dr/22, nr, nr/9, vs, vs/60))
  }
}
