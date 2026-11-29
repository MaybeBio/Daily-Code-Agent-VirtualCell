# ============================================================
# 16_eval_classical_multitissue.R
# Evaluates classical bioinformatics baselines on ALL blinded cases
# across ALL organs in D:/探索/benchmark_v2/:
#   1) CellMarker 2.0 (Normal + Tissue-Matched + FDR < 0.05)
#   2) PanglaoDB (Organ-Matched + FDR < 0.05)
#   3) SingleR (HumanPrimaryCellAtlasData main, pruned) — pan-organ reference
#   4) SingleR (BlueprintEncodeData main, pruned)       — pan-organ stromal/immune ref
#
# Outputs standardized .jsonl files into D:/探索/benchmark_v2/runs/
# for joint apples-to-apples scoring alongside LLM/Agent arms.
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

base    <- "D:/探索"
v2_dir  <- file.path(base, "benchmark_v2")
runs_v2 <- file.path(v2_dir, "runs")
dir.create(runs_v2, showWarnings = FALSE, recursive = TRUE)

cat("[1/4] Loading multi-tissue answer key, blinded JSON, and marker DBs...\n")
key_dt <- fread(file.path(v2_dir, "benchmark_answer_key.csv"))
blinded <- fromJSON(file.path(v2_dir, "benchmark_cases_blinded.json"), simplifyVector = FALSE)
case_by_id <- setNames(blinded, sapply(blinded, `[[`, "case_id"))

cm <- fread(file.path(base, "data", "CellMarker", "CellMarker2.0_Human_markers.csv"))
pd <- fread(file.path(base, "data", "PanglaoDB", "PanglaoDB_markers_human.csv"))

write_jsonl <- function(records, out_path) {
  lines <- vapply(records, function(r) toJSON(r, auto_unbox = TRUE, null = "null"), character(1))
  writeLines(lines, out_path, useBytes = TRUE)
  cat("  Wrote:", out_path, "(", length(lines), "cases )\n")
}

# ============================================================
# Part A: Tissue-Matched CellMarker 2.0 (FDR) & PanglaoDB (FDR)
# ============================================================
cat("[2/4] Running Tissue-Matched CellMarker 2.0 & PanglaoDB enrichment across all", nrow(key_dt), "cases...\n")

# Load measured gene universe per dataset
ds_bg <- list()
for (ds in unique(key_dt$dataset)) {
  gf <- file.path(v2_dir, "cohorts", ds, "dataset_genes.txt")
  ds_bg[[ds]] <- if (file.exists(gf)) unique(toupper(readLines(gf, warn = FALSE))) else character(0)
}

run_enrich_one <- function(genes_q, db_dt, bg_genes, fdr_cutoff = 0.05) {
  N_bg <- max(length(bg_genes), 13000L)
  q <- unique(toupper(unlist(genes_q)))
  if (length(bg_genes) > 0) q <- intersect(q, bg_genes)
  n <- length(q)
  if (n == 0) return(list(label = "UNKNOWN_OR_ARTIFACT", abstain = TRUE, fdr = 1.0, detail = "0 query genes"))
  sub_db <- if (length(bg_genes) > 0) db_dt[gene %in% bg_genes] else db_dt
  ct <- sub_db[, .(K = uniqueN(gene), n_hit = length(intersect(gene, q))), by = cell_type][n_hit > 0]
  if (nrow(ct) == 0) return(list(label = "UNKNOWN_OR_ARTIFACT", abstain = TRUE, fdr = 1.0, detail = "0 DB hits"))
  ct[, p := phyper(n_hit - 1, K, pmax(N_bg - K, 1), n, lower.tail = FALSE)]
  ct[, fdr := p.adjust(p, method = "BH")]
  setorder(ct, fdr, p, -n_hit)
  top1 <- ct[1]
  if (top1$fdr >= fdr_cutoff) {
    return(list(label = "UNKNOWN_OR_ARTIFACT", abstain = TRUE, fdr = top1$fdr,
                detail = sprintf("Non-sig %s (FDR=%.3g)", top1$cell_type, top1$fdr)))
  }
  list(label = top1$cell_type, abstain = FALSE, fdr = top1$fdr,
       detail = sprintf("%s (K=%d, hit=%d, FDR=%.2e)", top1$cell_type, top1$K, top1$n_hit, top1$fdr))
}

cm_by_tissue <- list(
  Blood    = unique(cm[sample_class == "Normal cell" & tissue_class == "Blood", .(gene = toupper(gene), cell_type = cell_name)]),
  Pancreas = unique(cm[sample_class == "Normal cell" & tissue_class == "Pancreas", .(gene = toupper(gene), cell_type = cell_name)]),
  Liver    = unique(cm[sample_class == "Normal cell" & tissue_class == "Liver", .(gene = toupper(gene), cell_type = cell_name)]),
  Lung     = unique(cm[sample_class == "Normal cell" & tissue_class == "Lung", .(gene = toupper(gene), cell_type = cell_name)])
)
pd_by_tissue <- list(
  Blood    = unique(pd[organ %in% c("Immune system", "Blood"), .(gene = toupper(gene), cell_type = cell_type)]),
  Pancreas = unique(pd[organ %in% c("Pancreas", "Immune system", "Vasculature", "Connective tissue"), .(gene = toupper(gene), cell_type = cell_type)]),
  Liver    = unique(pd[organ %in% c("Liver", "Immune system", "Vasculature", "Connective tissue"), .(gene = toupper(gene), cell_type = cell_type)]),
  Lung     = unique(pd[organ %in% c("Lungs", "Immune system", "Vasculature", "Connective tissue"), .(gene = toupper(gene), cell_type = cell_type)])
)

cm_recs <- list()
pd_recs <- list()
for (i in seq_len(nrow(key_dt))) {
  cid <- key_dt$case_id[i]
  tis <- key_dt$tissue[i]
  ds  <- key_dt$dataset[i]
  gq  <- case_by_id[[cid]]$markers_top20_by_log2fc
  bg  <- ds_bg[[ds]]

  rcm <- run_enrich_one(gq, cm_by_tissue[[tis]], bg)
  cm_recs[[i]] <- list(
    case_id = cid, dataset = ds, tissue = tis, mode = "baseline_cellmarker",
    model = "CellMarker2.0_Normal_Tissue_FDR", n_tool_calls = 0L, elapsed_sec = 0.01,
    prediction = list(predicted_cell_type = rcm$label, abstain = rcm$abstain,
                      confidence = round(1 - min(1, rcm$fdr), 4), reasoning = rcm$detail)
  )
  rpd <- run_enrich_one(gq, pd_by_tissue[[tis]], bg)
  pd_recs[[i]] <- list(
    case_id = cid, dataset = ds, tissue = tis, mode = "baseline_panglaodb",
    model = "PanglaoDB_Organ_FDR", n_tool_calls = 0L, elapsed_sec = 0.01,
    prediction = list(predicted_cell_type = rpd$label, abstain = rpd$abstain,
                      confidence = round(1 - min(1, rpd$fdr), 4), reasoning = rpd$detail)
  )
}
write_jsonl(cm_recs, file.path(runs_v2, "baseline_cellmarker_fdr.jsonl"))
write_jsonl(pd_recs, file.path(runs_v2, "baseline_panglaodb_fdr.jsonl"))

# ============================================================
# Part B: SingleR (HPCA main + BlueprintEncode main, pruned)
# Uses cluster-pseudobulk expression vectors directly from SQLite/CSV
# (exact cluster-level Spearman correlation matching SingleR cluster mode!)
# ============================================================
cat("[3/4] Running SingleR (HPCA main & BlueprintEncode main, pruned) on multi-tissue pseudobulks...\n")
ref_hpca <- celldex::HumanPrimaryCellAtlasData()
ref_blue <- celldex::BlueprintEncodeData()

# Build clean gene x case_id normalized mean expression matrix per cohort from cluster_gene_stats_raw.csv
# (matches SingleR cluster-level aggregation exactly AND faithfully preserves top5_dropout masking!)
eval_singler_cohort <- function(ds_name, ref_obj, label_col, ref_short) {
  sub_key <- key_dt[dataset == ds_name]
  expr_dt <- fread(file.path(v2_dir, "cohorts", ds_name, "cluster_gene_stats_raw.csv"))
  # Map original_id -> blinded case_id
  id_map <- setNames(sub_key$case_id, sub_key$original_id)
  expr_dt[, blind_id := id_map[case_id]]
  expr_dt <- expr_dt[!is.na(blind_id)]

  wide <- dcast(expr_dt, gene ~ blind_id, value.var = "avg_log_exp", fill = 0)
  mat <- as.matrix(wide[, -1, with = FALSE])
  rownames(mat) <- wide$gene

  t0 <- proc.time()[["elapsed"]]
  pred <- SingleR(test = mat, ref = ref_obj, labels = ref_obj[[label_col]])
  dt_sec <- round((proc.time()[["elapsed"]] - t0) / ncol(mat), 3)

  out <- lapply(seq_len(nrow(pred)), function(k) {
    cid <- rownames(pred)[k]
    r_k <- sub_key[case_id == cid]
    raw_l <- as.character(pred$labels[k])
    is_pr <- is.na(pred$pruned.labels[k])
    pr_l  <- if (is_pr) "UNKNOWN_OR_ARTIFACT" else as.character(pred$pruned.labels[k])
    list(
      case_id = cid, dataset = ds_name, tissue = r_k$tissue[1],
      mode = paste0("baseline_", ref_short), model = ref_short,
      n_tool_calls = 0L, elapsed_sec = dt_sec,
      prediction = list(
        predicted_cell_type = pr_l, abstain = is_pr,
        confidence = round(as.numeric(pred$delta.next[k]), 4),
        reasoning = sprintf("raw=%s | pruned=%s | delta.next=%.4f", raw_l, pr_l, as.numeric(pred$delta.next[k]))
      )
    )
  })
  out
}

hpca_all <- list()
blue_all <- list()
for (ds in unique(key_dt$dataset)) {
  cat("  SingleR on cohort:", ds, "...\n")
  hpca_all <- c(hpca_all, eval_singler_cohort(ds, ref_hpca, "label.main", "singler_hpca_main"))
  blue_all <- c(blue_all, eval_singler_cohort(ds, ref_blue, "label.main", "singler_blueprint_main"))
}
write_jsonl(hpca_all, file.path(runs_v2, "baseline_singler_hpca_main.jsonl"))
write_jsonl(blue_all, file.path(runs_v2, "baseline_singler_blueprint_main.jsonl"))

cat("[4/4] DONE 16_eval_classical_multitissue.R\n")
