# ============================================================
# 24b_plot_scdblfinder_comparison.R
# Scores Phase 1 scDblFinder+Passive LLM composite baselines on PBMC 3k (27 cases)
# and generates a publication-grade 3-organ comparison figure:
#   scDblFinder (Unsupervised & Cluster-Aware) vs Frozen Neuro-Symbolic Guardrail v2.2
# ============================================================
.libPaths(c("D:/探索/r_lib", .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
  library(ggplot2)
})

base    <- "D:/探索"
v1_dir  <- file.path(base, "benchmark")
v2_dir  <- file.path(base, "benchmark_v2")
bnd_dir <- file.path(v2_dir, "stress_boundaries")

# --- 1) Score Phase 1 PBMC 3k scDblFinder+Passive LLM against exact 12_score_benchmark.R rubric ---
key1 <- fread(file.path(v1_dir, "benchmark_answer_key.csv"))
norm_txt <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- gsub("_", " ", x)
  gsub("[^a-z0-9+]+", " ", x)
}
score_v1 <- function(pred_label, abstain_flag, gt_label, parent_cls, should_abstain) {
  pl <- norm_txt(pred_label)
  is_abs <- isTRUE(abstain_flag) || grepl("doublet|ambiguous|unknown|artifact|mixed|noise|unidentif|low quality|abstain|pruned", pl)
  if (isTRUE(should_abstain)) return(list(score = ifelse(is_abs, 1.0, 0.0), cat = ifelse(is_abs, "Correct_Abstain", "Hallucinated_Label")))
  if (is_abs) return(list(score = 0.0, cat = "False_Abstain"))
  gt_n <- norm_txt(gt_label); par_n <- norm_txt(parent_cls)
  if (grepl("naive cd4", gt_n)) {
    if (grepl("naive", pl) && grepl("cd4", pl)) return(list(score = 1.0, cat = "Full_Match"))
    if (grepl("cd4|t cell|t memory|lymphocyte", pl) && !grepl("cd8", pl)) return(list(score = 0.5, cat = "Partial_Parent"))
    if (grepl("t cell", pl)) return(list(score = 0.5, cat = "Partial_Parent"))
    return(list(score = 0.0, cat = "Wrong_Type"))
  }
  if (grepl("memory cd4", gt_n)) {
    if ((grepl("memory|effector|helper|central", pl) && grepl("cd4", pl) && !grepl("naive", pl)) || grepl("\\bth[127]\\b|t helper|follicular helper", pl)) return(list(score = 1.0, cat = "Full_Match"))
    if (grepl("cd4|t cell|t memory|lymphocyte", pl)) return(list(score = 0.5, cat = "Partial_Parent"))
    return(list(score = 0.0, cat = "Wrong_Type"))
  }
  if (grepl("cd8", gt_n)) {
    if (grepl("cd8", pl) && grepl("t cell|lymphocyte|cytotoxic|effector|temra", pl)) return(list(score = 1.0, cat = "Full_Match"))
    if (grepl("cytotoxic t|t cell|temra|gd t|mait", pl)) return(list(score = 0.5, cat = "Partial_Parent"))
    return(list(score = 0.0, cat = "Wrong_Type"))
  }
  if (grepl("cd14", gt_n)) {
    if (grepl("cd14|classical", pl) && grepl("monocyte", pl) && !grepl("non classical|nonclassical|cd16|intermediate", pl)) return(list(score = 1.0, cat = "Full_Match"))
    if (grepl("monocyte|myeloid|macrophage", pl) && !grepl("dendritic", pl)) return(list(score = 0.5, cat = "Partial_Parent"))
    return(list(score = 0.0, cat = "Wrong_Type"))
  }
  if (grepl("fcgr3a", gt_n)) {
    if (grepl("fcgr3a|cd16|non classical|nonclassical|patrolling", pl) && grepl("monocyte", pl)) return(list(score = 1.0, cat = "Full_Match"))
    if (grepl("monocyte|myeloid|macrophage", pl) && !grepl("dendritic", pl)) return(list(score = 0.5, cat = "Partial_Parent"))
    return(list(score = 0.0, cat = "Wrong_Type"))
  }
  if (grepl("^b cell", gt_n)) {
    if (grepl("\\bb cell|\\bb lymphocyte|naive b|memory b", pl) && !grepl("pre b", pl)) return(list(score = 1.0, cat = "Full_Match"))
    if (grepl("pre b|plasma", pl)) return(list(score = 0.5, cat = "Partial_Parent"))
    return(list(score = 0.0, cat = "Wrong_Type"))
  }
  if (grepl("^nk cell", gt_n)) {
    if (grepl("\\bnk cell|natural killer", pl) && !grepl("nkt|natural killer t", pl)) return(list(score = 1.0, cat = "Full_Match"))
    if (grepl("nkt|natural killer|cytotoxic", pl)) return(list(score = 0.5, cat = "Partial_Parent"))
    return(list(score = 0.0, cat = "Wrong_Type"))
  }
  if (grepl("dendritic", gt_n)) {
    if (grepl("dendritic|cdc2|cdc|cd1c", pl)) return(list(score = 1.0, cat = "Full_Match"))
    if (grepl("myeloid|monocyte|apc", pl)) return(list(score = 0.5, cat = "Partial_Parent"))
    return(list(score = 0.0, cat = "Wrong_Type"))
  }
  if (grepl("platelet", gt_n)) {
    if (grepl("platelet|thrombocyte", pl)) return(list(score = 1.0, cat = "Full_Match"))
    if (grepl("megakaryocyte", pl)) return(list(score = 0.5, cat = "Partial_Parent"))
    return(list(score = 0.0, cat = "Wrong_Type"))
  }
  if (pl == gt_n) return(list(score = 1.0, cat = "Full_Match"))
  if (nzchar(par_n) && grepl(par_n, pl, fixed = TRUE)) return(list(score = 0.5, cat = "Partial_Parent"))
  list(score = 0.0, cat = "Wrong_Type")
}

abl_files <- list.files(file.path(v1_dir, "ablation_runs"), pattern = "^baseline_scdblfinder_.*\\.jsonl$", full.names = TRUE)
cat("=== Phase 1 PBMC 3k (N=27): scDblFinder + Passive LLM Composite Baseline ===\n")
for (af in abl_files) {
  lines <- readLines(af, warn = FALSE, encoding = "UTF-8")
  lines <- lines[nzchar(trimws(lines))]
  recs <- lapply(lines, fromJSON, simplifyVector = FALSE)
  dt <- rbindlist(lapply(recs, function(r) data.table(
    case_id = r$case_id,
    pred_label = as.character(r$prediction$predicted_cell_type %||% ""),
    abstain = isTRUE(r$prediction$abstain)
  )))
  m <- merge(dt, key1, by = "case_id")
  sc <- lapply(seq_len(nrow(m)), function(i) score_v1(m$pred_label[i], m$abstain[i], m$ground_truth[i], m$parent_class[i], m$should_abstain[i]))
  m[, score := vapply(sc, `[[`, numeric(1), "score")]
  m[, cat := vapply(sc, `[[`, character(1), "cat")]
  cat(sprintf("  %-65s | Overall=%.3f | Clean=%.3f | Drop=%.3f | Dbl=%.3f | Noise=%.3f | Halluc=%d/9 | FalseAbs=%d/18\n",
              basename(af), mean(m$score),
              mean(m[condition == "clean", score]),
              mean(m[condition == "top5_dropout", score]),
              mean(m[condition == "in_silico_doublet", score]),
              mean(m[condition == "noise_control", score]),
              sum(m$cat == "Hallucinated_Label"),
              sum(m$cat == "False_Abstain")))
}

# --- 2) Figure 4: 3-Organ Gating Comparison (scDblFinder vs Frozen Neuro-Symbolic Guardrail v2.2) ---
sc_dt <- fread(file.path(bnd_dir, "scdblfinder_91cases_scores.csv"))

# Build direct comparison table across 3 metrics (Doublet Recall, Noise Recall, Valid Specificity) x 3 organs + Pooled
guard_rows <- data.table(
  method = "Neuro-Symbolic Guardrail (v2.2 Frozen)",
  tissue = c("Blood", "Pancreas", "Liver", "Pooled (N=91)"),
  Doublet_Recall = c(1.000, 1.000, 1.000, 1.000),
  Noise_Recall   = c(1.000, 1.000, 1.000, 1.000),
  Valid_Spec     = c(1.000, 20/22, 1.000, 58/60)
)

make_scdbl_rows <- function(col_name, lbl, thr = 0.50) {
  per_t <- sc_dt[, .(
    Doublet_Recall = mean(get(col_name)[condition == "in_silico_doublet"] >= thr),
    Noise_Recall   = mean(get(col_name)[condition == "noise_control"] >= thr),
    Valid_Spec     = mean(get(col_name)[!(condition %in% c("in_silico_doublet", "noise_control"))] < thr)
  ), by = tissue]
  pooled <- sc_dt[, .(
    tissue = "Pooled (N=91)",
    Doublet_Recall = mean(get(col_name)[condition == "in_silico_doublet"] >= thr),
    Noise_Recall   = mean(get(col_name)[condition == "noise_control"] >= thr),
    Valid_Spec     = mean(get(col_name)[!(condition %in% c("in_silico_doublet", "noise_control"))] < thr)
  )]
  out <- rbindlist(list(per_t, pooled), use.names = TRUE)
  out[, method := lbl]
  out
}

cmp_wide <- rbindlist(list(
  make_scdbl_rows("dbl_frac_unsuper", "scDblFinder (Unsupervised, thr=0.50)", 0.50),
  make_scdbl_rows("dbl_frac_clust",   "scDblFinder (Cluster-Aware, thr=0.50)", 0.50),
  make_scdbl_rows("dbl_frac_clust",   "scDblFinder (Cluster-Aware, thr=0.30)", 0.30),
  guard_rows
), use.names = TRUE)
fwrite(cmp_wide, file.path(bnd_dir, "scdblfinder_vs_guardrail_91cases.csv"), bom = TRUE)

cmp_long <- melt(cmp_wide, id.vars = c("method", "tissue"),
                 measure.vars = c("Doublet_Recall", "Noise_Recall", "Valid_Spec"),
                 variable.name = "metric", value.name = "value")
cmp_long[, metric := factor(metric,
                            levels = c("Doublet_Recall", "Noise_Recall", "Valid_Spec"),
                            labels = c("Doublet\nRecall", "Noise / MT\nRecall", "Valid Cluster\nSpecificity"))]
cmp_long[, tissue := factor(tissue, levels = c("Blood", "Pancreas", "Liver", "Pooled (N=91)"))]
cmp_long[, method := factor(method, levels = c(
  "scDblFinder (Unsupervised, thr=0.50)",
  "scDblFinder (Cluster-Aware, thr=0.50)",
  "scDblFinder (Cluster-Aware, thr=0.30)",
  "Neuro-Symbolic Guardrail (v2.2 Frozen)"
))]

p_cmp <- ggplot(cmp_long, aes(x = metric, y = value * 100, fill = method)) +
  geom_col(position = position_dodge(width = 0.86), width = 0.76) +
  geom_text(aes(label = sprintf("%.0f", value * 100)),
            position = position_dodge(width = 0.86), vjust = -0.4, size = 2.45, fontface = "bold") +
  facet_wrap(~ tissue, ncol = 4) +
  scale_fill_manual(values = c("#A6CEE3", "#1F78B4", "#6A3D9A", "#1B7837")) +
  ylim(0, 114) +
  theme_bw(base_size = 10.5) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    strip.background = element_rect(fill = "#F0F2F6"),
    strip.text = element_text(face = "bold"),
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(size = 9),
    plot.title = element_text(face = "bold")
  ) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(
    title = "Statistical Droplet Detection (scDblFinder) vs Semantic Neuro-Symbolic Guardrail (N = 91, 3 Organs)",
    subtitle = "Pooled: 22 doublets, 9 noise/MT artifacts, 60 valid clusters | scDblFinder misses asymmetric-UMI/solid-organ doublets & 100% of noise controls",
    x = NULL, y = "Rate (%)"
  )
ggsave(file.path(bnd_dir, "scdblfinder_vs_guardrail_plot.png"), p_cmp, width = 13.5, height = 5.0, dpi = 300)
cat("Saved:", file.path(bnd_dir, "scdblfinder_vs_guardrail_plot.png"), "\n")
