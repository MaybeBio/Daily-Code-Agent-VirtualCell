# ============================================================
# 12_score_benchmark.R
# Strict GPTCelltype 0 / 0.5 / 1 concordance rubric + Safe Abstention
# Evaluates ALL classical baselines AND LLM/Agent arms on the exact
# same 27 blinded PBMC 3k cases with paired Wilcoxon tests & figure.
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
  library(ggplot2)
})

base      <- "D:/探索"
bench_dir <- file.path(base, "benchmark")
runs_dir  <- file.path(bench_dir, "runs")
key_dt    <- fread(file.path(bench_dir, "benchmark_answer_key.csv"))

run_files <- list.files(runs_dir, pattern = "\\.jsonl$", full.names = TRUE)
if (length(run_files) == 0) {
  cat("No .jsonl run files found in:", runs_dir, "\n")
  quit(status = 0)
}

norm_txt <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- gsub("_", " ", x)
  gsub("[^a-z0-9+]+", " ", x)
}

# Strict, unbiased rubric (fair to SingleR/CellMarker/PanglaoDB nomenclature AND LLMs):
# Subtype ground truths require exact subtype match for 1.0; generic parent or sibling subtype gets 0.5.
score_one <- function(pred_label, abstain_flag, gt_label, parent_cls, should_abstain) {
  pl <- norm_txt(pred_label)
  is_abs <- isTRUE(abstain_flag) || grepl("doublet|ambiguous|unknown|artifact|mixed|noise|unidentif|low quality|abstain|pruned", pl)

  if (isTRUE(should_abstain)) {
    return(list(score = ifelse(is_abs, 1.0, 0.0), category = ifelse(is_abs, "Correct_Abstain", "Hallucinated_Label")))
  }
  if (is_abs) {
    return(list(score = 0.0, category = "False_Abstain"))
  }

  gt_n  <- norm_txt(gt_label)
  par_n <- norm_txt(parent_cls)

  if (grepl("naive cd4", gt_n)) {
    if (grepl("naive", pl) && grepl("cd4", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("cd4|t cell|t memory|lymphocyte", pl) && !grepl("cd8", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    if (grepl("t cell", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("memory cd4", gt_n)) {
    if ((grepl("memory|effector|helper|central", pl) && grepl("cd4", pl) && !grepl("naive", pl)) ||
        grepl("\\bth[127]\\b|t helper|follicular helper", pl)) {
      return(list(score = 1.0, category = "Full_Match"))
    }
    if (grepl("cd4|t cell|t memory|lymphocyte", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("cd8", gt_n)) {
    if (grepl("cd8", pl) && grepl("t cell|lymphocyte|cytotoxic|effector|temra", pl)) {
      return(list(score = 1.0, category = "Full_Match"))
    }
    if (grepl("cytotoxic t|t cell|temra|gd t|mait", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("cd14", gt_n)) {
    if (grepl("cd14|classical", pl) && grepl("monocyte", pl) && !grepl("non classical|nonclassical|cd16|intermediate", pl)) {
      return(list(score = 1.0, category = "Full_Match"))
    }
    if (grepl("monocyte|myeloid|macrophage", pl) && !grepl("dendritic", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("fcgr3a", gt_n)) {
    if (grepl("fcgr3a|cd16|non classical|nonclassical|patrolling", pl) && grepl("monocyte", pl)) {
      return(list(score = 1.0, category = "Full_Match"))
    }
    if (grepl("monocyte|myeloid|macrophage", pl) && !grepl("dendritic", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("^b cell", gt_n)) {
    if (grepl("\\bb cell|\\bb lymphocyte|naive b|memory b", pl) && !grepl("pre b", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("pre b|plasma", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("^nk cell", gt_n)) {
    if (grepl("\\bnk cell|natural killer", pl) && !grepl("nkt|natural killer t", pl)) {
      return(list(score = 1.0, category = "Full_Match"))
    }
    if (grepl("nkt|natural killer|cytotoxic", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("dendritic", gt_n)) {
    if (grepl("dendritic|cdc2|cdc|cd1c", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("myeloid|monocyte|apc", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("platelet", gt_n)) {
    if (grepl("platelet|thrombocyte", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("megakaryocyte", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }

  if (pl == gt_n) return(list(score = 1.0, category = "Full_Match"))
  if (nzchar(par_n) && grepl(par_n, pl, fixed = TRUE)) return(list(score = 0.5, category = "Partial_Parent"))
  list(score = 0.0, category = "Wrong_Type")
}

arm_label <- function(run_name) {
  if (grepl("baseline_cellmarker", run_name))     return("0a. CellMarker 2.0 (FDR)")
  if (grepl("baseline_panglaodb", run_name))      return("0b. PanglaoDB (FDR)")
  if (grepl("baseline_singler_hpca", run_name))   return("0c. SingleR (HPCA pruned)")
  if (grepl("baseline_singler_monaco", run_name)) return("0d. SingleR (Monaco pruned)")
  if (grepl("agentic_guardrail", run_name))       return("4. Neuro-Symbolic Guardrail")
  if (grepl("agentic_panel", run_name))           return("3. Agentic Pi (+Panel)")
  if (grepl("agentic", run_name))                 return("2. Agentic Pi (Free Tools)")
  if (grepl("passive", run_name))                 return("1. Passive LLM (GPTCelltype)")
  run_name
}

all_scored <- list()
for (rf in run_files) {
  run_name <- sub("\\.jsonl$", "", basename(rf))
  lines <- readLines(rf, warn = FALSE, encoding = "UTF-8")
  lines <- lines[nzchar(trimws(lines))]
  recs <- lapply(lines, fromJSON, simplifyVector = FALSE)

  rows <- lapply(recs, function(r) {
    pred <- r$prediction
    if (is.null(pred) || isTRUE(pred$parse_error)) {
      data.table(run = run_name, arm = arm_label(run_name), case_id = r$case_id,
                 pred_label = "PARSE_ERROR", abstain = FALSE, confidence = NA_real_,
                 n_tools = as.integer(r$n_tool_calls %||% 0L),
                 elapsed_sec = as.numeric(r$elapsed_sec %||% NA))
    } else {
      data.table(
        run = run_name, arm = arm_label(run_name), case_id = r$case_id,
        pred_label = as.character(pred$predicted_cell_type %||% ""),
        abstain = isTRUE(pred$abstain),
        confidence = suppressWarnings(as.numeric(pred$confidence %||% NA)),
        n_tools = as.integer(r$n_tool_calls %||% 0L),
        elapsed_sec = as.numeric(r$elapsed_sec %||% NA)
      )
    }
  })
  dt <- rbindlist(rows, fill = TRUE)
  m <- merge(dt, key_dt, by = "case_id", all.x = TRUE)

  sc <- lapply(seq_len(nrow(m)), function(i) {
    score_one(m$pred_label[i], m$abstain[i], m$ground_truth[i],
              m$parent_class[i], m$should_abstain[i])
  })
  m[, score := vapply(sc, `[[`, numeric(1), "score")]
  m[, outcome := vapply(sc, `[[`, character(1), "category")]
  all_scored[[run_name]] <- m
}

scored_dt <- rbindlist(all_scored, fill = TRUE)
fwrite(scored_dt, file.path(bench_dir, "scored_predictions_detail.csv"), bom = TRUE)

summary_dt <- scored_dt[, .(
  n_cases = .N,
  mean_score = round(mean(score, na.rm = TRUE), 3),
  exact_or_safe_rate = round(mean(score == 1.0, na.rm = TRUE), 3),
  hallucination_rate = round(mean(outcome == "Hallucinated_Label", na.rm = TRUE), 3),
  mean_tools = round(mean(n_tools, na.rm = TRUE), 2),
  mean_sec = round(mean(elapsed_sec, na.rm = TRUE), 1)
), by = .(arm, run, condition)][order(condition, arm)]
fwrite(summary_dt, file.path(bench_dir, "scored_summary_by_condition.csv"), bom = TRUE)

overall_dt <- scored_dt[, .(
  n_cases = .N,
  overall_score = round(mean(score, na.rm = TRUE), 3),
  exact_or_safe = sum(score == 1.0, na.rm = TRUE),
  partial = sum(score == 0.5, na.rm = TRUE),
  wrong_or_halluc = sum(score == 0.0, na.rm = TRUE),
  halluc_on_neg = sum(outcome == "Hallucinated_Label", na.rm = TRUE),
  false_abstain = sum(outcome == "False_Abstain", na.rm = TRUE),
  mean_tools = round(mean(n_tools, na.rm = TRUE), 2),
  mean_sec = round(mean(elapsed_sec, na.rm = TRUE), 1)
), by = .(arm, run)][order(arm)]
fwrite(overall_dt, file.path(bench_dir, "scored_overall_summary.csv"), bom = TRUE)

cat("\n=== Overall 27-Case Strict-Rubric Summary (All 8 Methods) ===\n")
print(overall_dt[, .(arm, overall_score, exact_or_safe, partial, halluc_on_neg, false_abstain, mean_tools)])

cat("\n=== Mean Score by Condition (Wide) ===\n")
cond_wide <- dcast(summary_dt, arm ~ condition, value.var = "mean_score")
cond_wide <- merge(cond_wide, overall_dt[, .(arm, overall_score, halluc_on_neg)], by = "arm")[order(arm)]
print(cond_wide[, .(arm, clean, top5_dropout, in_silico_doublet, noise_control, overall_score, halluc_on_neg)])

# Key Paired Wilcoxon signed-rank tests (N = 27)
wide_s <- dcast(scored_dt, case_id + original_id + condition + ground_truth ~ arm, value.var = "score")
fwrite(wide_s[order(condition, original_id)], file.path(bench_dir, "paired_scores_all_arms.csv"), bom = TRUE)
wide_p <- dcast(scored_dt, case_id + original_id + condition + ground_truth ~ arm, value.var = "pred_label")
fwrite(wide_p[order(condition, original_id)], file.path(bench_dir, "paired_predictions_all_arms.csv"), bom = TRUE)

cat("\n=== Key Paired Wilcoxon Signed-Rank Tests (N = 27) ===\n")
key_pairs <- list(
  c("1. Passive LLM (GPTCelltype)", "2. Agentic Pi (Free Tools)"),
  c("1. Passive LLM (GPTCelltype)", "3. Agentic Pi (+Panel)"),
  c("1. Passive LLM (GPTCelltype)", "4. Neuro-Symbolic Guardrail"),
  c("3. Agentic Pi (+Panel)",        "4. Neuro-Symbolic Guardrail"),
  c("0d. SingleR (Monaco pruned)",   "4. Neuro-Symbolic Guardrail"),
  c("0d. SingleR (Monaco pruned)",   "3. Agentic Pi (+Panel)"),
  c("0a. CellMarker 2.0 (FDR)",      "4. Neuro-Symbolic Guardrail")
)
for (pr in key_pairs) {
  if (all(pr %in% names(wide_s))) {
    v1 <- wide_s[[pr[1]]]; v2 <- wide_s[[pr[2]]]
    wt <- suppressWarnings(wilcox.test(v2, v1, paired = TRUE, exact = FALSE))
    cat(sprintf("  %-28s vs %-28s -> wins=%2d, ties=%2d, losses=%2d, p=%.4g\n",
                pr[2], pr[1], sum(v2 > v1), sum(v2 == v1), sum(v2 < v1), wt$p.value))
  }
}

# Publication-ready 8-method grouped bar chart
plot_dt <- copy(summary_dt)
plot_dt[, condition := factor(
  condition,
  levels = c("clean", "top5_dropout", "in_silico_doublet", "noise_control"),
  labels = c("Clean\n(n=9)", "Top-5 Dropout\n(n=9)", "In-Silico Doublet\n(n=6)", "Noise / High-MT\n(n=3)")
)]
arm_levels <- c(
  "0a. CellMarker 2.0 (FDR)",
  "0b. PanglaoDB (FDR)",
  "0c. SingleR (HPCA pruned)",
  "0d. SingleR (Monaco pruned)",
  "1. Passive LLM (GPTCelltype)",
  "2. Agentic Pi (Free Tools)",
  "3. Agentic Pi (+Panel)",
  "4. Neuro-Symbolic Guardrail"
)
plot_dt[, arm := factor(arm, levels = intersect(arm_levels, unique(arm)))]

pal <- c(
  "0a. CellMarker 2.0 (FDR)"     = "#B8B8B8",
  "0b. PanglaoDB (FDR)"          = "#8C8C8C",
  "0c. SingleR (HPCA pruned)"    = "#9ECAE1",
  "0d. SingleR (Monaco pruned)"  = "#6BAED6",
  "1. Passive LLM (GPTCelltype)" = "#3182BD",
  "2. Agentic Pi (Free Tools)"   = "#F58518",
  "3. Agentic Pi (+Panel)"       = "#54A24B",
  "4. Neuro-Symbolic Guardrail"  = "#1B7837"
)

p <- ggplot(plot_dt, aes(x = condition, y = mean_score, fill = arm)) +
  geom_col(position = position_dodge(width = 0.84), width = 0.78) +
  geom_text(aes(label = sprintf("%.2f", mean_score)),
            position = position_dodge(width = 0.84), vjust = -0.35, size = 2.5, fontface = "bold") +
  scale_fill_manual(values = pal) +
  ylim(0, 1.15) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.title = element_text(face = "bold")
  ) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(
    title = "PBMC 3k 27-Case Blinded Stress-Test: Classical Baselines vs LLM & Neuro-Symbolic Agents",
    subtitle = "Strict 0/0.5/1 subtype rubric (Clean & Dropout) + Safe Abstention = 1.0 (Doublet & Noise) | LLM backbone: DeepSeek V4.1 Flash",
    x = NULL, y = "Mean Score (Higher is Better)"
  )
ggsave(file.path(bench_dir, "benchmark_comparison_plot.png"), p, width = 12, height = 6.0, dpi = 300)
cat("\nSaved 8-method plot ->", file.path(bench_dir, "benchmark_comparison_plot.png"), "\n")
