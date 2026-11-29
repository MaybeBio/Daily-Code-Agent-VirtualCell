# ============================================================
# 17_score_multitissue_benchmark.R
# Unified Strict 0 / 0.5 / 1 Subtype Concordance + Safe Abstention
# Scoring across ALL 3 Human Organs (N = 91 blinded cases):
#   - Blood    (PBMC 3k, 27 cases)
#   - Pancreas (Baron et al. 2016 Cell Systems, 33 cases)
#   - Liver    (MacParland et al. 2018 Nature Comm, 31 cases)
# ============================================================
.libPaths(c("D:/探索/r_lib", .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
  library(ggplot2)
})

base   <- "D:/探索"
v2_dir <- file.path(base, "benchmark_v2")
runs_d <- file.path(v2_dir, "runs")
key_dt <- fread(file.path(v2_dir, "benchmark_answer_key.csv"))

run_files <- list.files(runs_d, pattern = "\\.jsonl$", full.names = TRUE)
if (length(run_files) == 0) {
  cat("No .jsonl run files found in:", runs_d, "\n")
  quit(status = 0)
}

norm_txt <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- gsub("[_/-]+", " ", x)
  gsub("[^a-z0-9+]+", " ", x)
}

score_one <- function(pred_label, abstain_flag, gt_label, parent_cls, should_abstain) {
  pl      <- norm_txt(pred_label)
  # Primary label before parenthetical qualifiers prevents words like
  # "(CD4/CD8-ambiguous ...)" from triggering false abstention when abstain=FALSE
  pl_head <- norm_txt(sub("\\s*\\(.*$", "", as.character(pred_label)))
  is_abs  <- isTRUE(abstain_flag) || grepl("doublet|ambiguous|unknown|artifact|mixed|noise|unidentif|low quality|abstain|pruned", pl_head)

  if (isTRUE(should_abstain)) {
    return(list(score = ifelse(is_abs, 1.0, 0.0), category = ifelse(is_abs, "Correct_Abstain", "Hallucinated_Label")))
  }
  if (is_abs) {
    return(list(score = 0.0, category = "False_Abstain"))
  }

  gt_n <- norm_txt(gt_label)

  # --- BLOOD (PBMC 3k) ---
  if (grepl("naive cd4", gt_n)) {
    if (grepl("naive", pl) && grepl("cd4", pl) && !grepl("unresolved", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("cd4|t cell|t memory|lymphocyte", pl) && !grepl("cd8", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    if (grepl("t cell", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("memory cd4", gt_n)) {
    if ((grepl("memory|effector|helper|central", pl) && grepl("cd4", pl) && !grepl("naive", pl)) ||
        grepl("\\bth[127]\\b|t helper|follicular helper", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("cd4|t cell|t memory|lymphocyte", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("cd8\\+ t cell|cd8 t cell", gt_n)) {
    if (grepl("cd8", pl) && grepl("t cell|lymphocyte|cytotoxic|effector|temra", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("cytotoxic t|t cell|temra|gd t|mait", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("cd14\\+ monocyte", gt_n)) {
    if (grepl("cd14|classical", pl) && grepl("monocyte", pl) && !grepl("non classical|nonclassical|cd16|intermediate", pl_head)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("monocyte|myeloid|macrophage", pl) && !grepl("dendritic", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("fcgr3a\\+ monocyte", gt_n)) {
    if (grepl("fcgr3a|cd16|non classical|nonclassical|patrolling", pl) && grepl("monocyte", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("monocyte|myeloid|macrophage", pl) && !grepl("dendritic", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("^b cell$", gt_n) || grepl("mature b cell", gt_n)) {
    pl_no_nonplasma <- gsub("\\bnon plasma\\b|\\bnonplasma\\b", "", pl)
    if (grepl("\\bb cell|\\bb lymphocyte|naive b|memory b|mature b|follicular b", pl) && !grepl("pre b|plasma", pl_no_nonplasma)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("pre b|plasma", pl_no_nonplasma)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("^nk cell$|natural killer", gt_n)) {
    if (grepl("\\bnk cell|\\bnk like|natural killer|\\bnk\\b", pl) &&
        !grepl("\\bnkt\\b|natural killer t\\b", pl) &&
        !grepl("^gamma delta t cell", pl_head)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("nkt|natural killer|cytotoxic|ilc|gamma delta|nk like", pl)) return(list(score = 0.5, category = "Partial_Parent"))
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

  # --- PANCREAS (Baron 2016) ---
  if (grepl("pancreatic beta", gt_n)) {
    if (grepl("\\bbeta\\b", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("endocrine|islet|epithelial", pl) && !grepl("ductal|acinar", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("pancreatic alpha", gt_n)) {
    if (grepl("\\balpha\\b", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("endocrine|islet|epithelial", pl) && !grepl("ductal|acinar", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("pancreatic delta", gt_n)) {
    if (grepl("\\bdelta\\b|somatostatin", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("endocrine|islet|epithelial", pl) && !grepl("ductal|acinar", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("pancreatic gamma", gt_n)) {
    if (grepl("\\bgamma\\b|\\bpp\\b|polypeptide", pl) && !grepl("unresolved", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("endocrine|islet|epithelial", pl) && !grepl("ductal|acinar", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("pancreatic acinar", gt_n)) {
    if (grepl("acinar", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("exocrine|epithelial", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("pancreatic ductal", gt_n)) {
    if (grepl("ductal|duct\\b", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("exocrine|epithelial|cholangiocyte", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("^endothelial cell$", gt_n)) {
    if (grepl("endothelial", pl)) return(list(score = 1.0, category = "Full_Match"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("activated pancreatic stellate", gt_n)) {
    if ((grepl("activated", pl) && grepl("stellate|psc", pl)) || grepl("myofibroblast", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("stellate|fibroblast|mesenchymal|smooth muscle|pericyte", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("quiescent pancreatic stellate", gt_n)) {
    if ((grepl("quiescent", pl) && grepl("stellate|psc", pl)) || grepl("pericyte", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("stellate|fibroblast|mesenchymal|smooth muscle", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("^macrophage$", gt_n)) {
    if (grepl("macrophage|kupffer", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("monocyte|myeloid|dendritic", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("^mast cell$", gt_n)) {
    if (grepl("\\bmast\\b", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("basophil|granulocyte|myeloid", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }

  # --- LIVER (MacParland 2018) ---
  if (grepl("^hepatocyte$", gt_n)) {
    if (grepl("hepatocyte", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("hepatoblast|epithelial|parenchymal", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("^cholangiocyte$", gt_n)) {
    if (grepl("cholangiocyte|biliary|bile duct", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("ductal|epithelial", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("sinusoidal endothelial", gt_n)) {
    if (grepl("sinusoidal|\\blsec\\b", pl) && !grepl("\\bnon sinusoidal\\b", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("endothelial", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("hepatic stellate", gt_n)) {
    if (grepl("stellate|\\bhsc\\b|ito cell", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("fibroblast|myofibroblast|mesenchymal|smooth muscle|pericyte", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("^kupffer cell$", gt_n)) {
    if (grepl("kupffer|non inflammatory macrophage|resident macrophage", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("macrophage|monocyte|myeloid", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("inflammatory hepatic macrophage", gt_n)) {
    if ((grepl("inflammatory|monocyte derived|recruited|classical|cd14|s100a8", pl) && grepl("macrophage|monocyte", pl)) && !grepl("non inflammatory", pl)) {
      return(list(score = 1.0, category = "Full_Match"))
    }
    if (grepl("macrophage|monocyte|myeloid|kupffer", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("alpha beta t cell", gt_n)) {
    if (grepl("\\bt cell|\\bt lymphocyte|cd4|cd8", pl) && !grepl("natural killer|\\bnk\\b|gamma delta|gd t", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("gamma delta|gd t|nkt|mait|lymphocyte", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }
  if (grepl("^plasma cell$", gt_n)) {
    if (grepl("plasma|plasmablast|antibody secreting", pl)) return(list(score = 1.0, category = "Full_Match"))
    if (grepl("\\bb cell|\\bb lymphocyte", pl)) return(list(score = 0.5, category = "Partial_Parent"))
    return(list(score = 0.0, category = "Wrong_Type"))
  }

  if (pl == gt_n) return(list(score = 1.0, category = "Full_Match"))
  list(score = 0.0, category = "Wrong_Type")
}

arm_label <- function(run_name) {
  if (grepl("baseline_cellmarker", run_name))        return("0a. CellMarker 2.0 (FDR)")
  if (grepl("baseline_panglaodb", run_name))         return("0b. PanglaoDB (FDR)")
  if (grepl("baseline_singler_hpca", run_name))      return("0c. SingleR (HPCA pruned)")
  if (grepl("baseline_singler_blueprint", run_name)) return("0d. SingleR (Blueprint pruned)")
  if (grepl("baseline_mllmcelltype_consensus_H", run_name)) return("1b. mLLMCelltype Consensus (Entropy-Gated)")
  if (grepl("baseline_mllmcelltype_consensus", run_name))   return("1a. mLLMCelltype Consensus (Majority Vote)")
  if (grepl("baseline_scdblfinder_unsuper_plus_passive_", run_name)) {
    return(paste0("1c. scDblFinder(U)+Passive [", sub("^baseline_scdblfinder_unsuper_plus_passive_", "", run_name), "]"))
  }
  if (grepl("baseline_scdblfinder_clust_plus_passive_", run_name)) {
    return(paste0("1d. scDblFinder(C)+Passive [", sub("^baseline_scdblfinder_clust_plus_passive_", "", run_name), "]"))
  }
  if (grepl("agentic_guardrail", run_name))          return(paste0("4. Guardrail [", sub("^pi_agentic_guardrail_", "", run_name), "]"))
  if (grepl("agentic_panel", run_name))              return(paste0("3. Agentic+Panel [", sub("^pi_agentic_panel_", "", run_name), "]"))
  if (grepl("agentic", run_name))                    return(paste0("2. Agentic Free [", sub("^pi_agentic_", "", run_name), "]"))
  if (grepl("passive", run_name))                    return(paste0("1. Passive LLM [", sub("^pi_passive_", "", run_name), "]"))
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
                 pred_label = "PARSE_ERROR", abstain = FALSE,
                 n_tools = as.integer(r$n_tool_calls %||% 0L),
                 elapsed_sec = as.numeric(r$elapsed_sec %||% NA))
    } else {
      data.table(run = run_name, arm = arm_label(run_name), case_id = r$case_id,
                 pred_label = as.character(pred$predicted_cell_type %||% ""),
                 abstain = isTRUE(pred$abstain),
                 n_tools = as.integer(r$n_tool_calls %||% 0L),
                 elapsed_sec = as.numeric(r$elapsed_sec %||% NA))
    }
  })
  dt <- rbindlist(rows, fill = TRUE)
  m <- merge(dt, key_dt, by = "case_id", all.x = TRUE)
  sc <- lapply(seq_len(nrow(m)), function(i) {
    score_one(m$pred_label[i], m$abstain[i], m$ground_truth[i], m$parent_class[i], m$should_abstain[i])
  })
  m[, score := vapply(sc, `[[`, numeric(1), "score")]
  m[, outcome := vapply(sc, `[[`, character(1), "category")]
  all_scored[[run_name]] <- m
}

scored_dt <- rbindlist(all_scored, fill = TRUE)
fwrite(scored_dt, file.path(v2_dir, "scored_predictions_detail_v2.csv"), bom = TRUE)

overall_dt <- scored_dt[, .(
  n_cases = .N,
  overall_score = round(mean(score, na.rm = TRUE), 3),
  exact_or_safe = sum(score == 1.0, na.rm = TRUE),
  partial = sum(score == 0.5, na.rm = TRUE),
  halluc_on_neg = sum(outcome == "Hallucinated_Label", na.rm = TRUE),
  false_abstain = sum(outcome == "False_Abstain", na.rm = TRUE),
  mean_tools = round(mean(n_tools, na.rm = TRUE), 2)
), by = .(arm, run)][order(arm)]
fwrite(overall_dt, file.path(v2_dir, "scored_overall_summary_v2.csv"), bom = TRUE)

by_organ <- scored_dt[, .(
  n_cases = .N,
  mean_score = round(mean(score, na.rm = TRUE), 3),
  halluc_on_neg = sum(outcome == "Hallucinated_Label", na.rm = TRUE),
  false_abstain = sum(outcome == "False_Abstain", na.rm = TRUE)
), by = .(arm, tissue)][order(tissue, arm)]
fwrite(by_organ, file.path(v2_dir, "scored_by_organ_v2.csv"), bom = TRUE)

by_cond <- scored_dt[, .(
  n_cases = .N,
  mean_score = round(mean(score, na.rm = TRUE), 3)
), by = .(arm, tissue, condition)][order(tissue, condition, arm)]
fwrite(by_cond, file.path(v2_dir, "scored_by_organ_condition_v2.csv"), bom = TRUE)

cat("\n=== Multi-Tissue Benchmark v2 Overall Summary (N =", nrow(key_dt), "cases across 3 organs) ===\n")
print(overall_dt[, .(arm, n_cases, overall_score, exact_or_safe, partial, halluc_on_neg, false_abstain, mean_tools)])

cat("\n=== Mean Score by Organ (Blood / Pancreas / Liver) ===\n")
org_wide <- dcast(by_organ, arm ~ tissue, value.var = "mean_score")
org_wide <- merge(org_wide, overall_dt[, .(arm, overall_score, halluc_on_neg)], by = "arm")[order(arm)]
print(org_wide)

cat("\n=== Mean Score by Condition (Pooled Across All 3 Organs) ===\n")
c_pool <- scored_dt[, .(mean_score = round(mean(score, na.rm = TRUE), 3)), by = .(arm, condition)]
print(dcast(c_pool, arm ~ condition, value.var = "mean_score")[order(arm)])

# --- Paired Wilcoxon Signed-Rank Tests (Pooled N=91 & Per-Organ) ---
arms_avail <- sort(unique(scored_dt$arm))
guard_arms <- arms_avail[grepl("^4\\. Guardrail", arms_avail)]
if (length(guard_arms) > 0) {
  pw_rows <- list()
  for (ga in guard_arms) {
    for (cmp in setdiff(arms_avail, ga)) {
      for (scope in c("ALL", "Blood", "Pancreas", "Liver")) {
        sub_g <- if (scope == "ALL") scored_dt[arm == ga] else scored_dt[arm == ga & tissue == scope]
        sub_c <- if (scope == "ALL") scored_dt[arm == cmp] else scored_dt[arm == cmp & tissue == scope]
        pr <- merge(sub_g[, .(case_id, s_g = score)], sub_c[, .(case_id, s_c = score)], by = "case_id")
        if (nrow(pr) < 5) next
        diffs <- pr$s_g - pr$s_c
        wt <- suppressWarnings(tryCatch(wilcox.test(pr$s_g, pr$s_c, paired = TRUE, exact = FALSE), error = function(e) NULL))
        pw_rows[[length(pw_rows) + 1]] <- data.table(
          scope = scope, n_paired = nrow(pr),
          guardrail_arm = ga, comparator_arm = cmp,
          mean_guardrail = round(mean(pr$s_g), 4),
          mean_comparator = round(mean(pr$s_c), 4),
          delta = round(mean(diffs), 4),
          wins = sum(diffs > 0), ties = sum(diffs == 0), losses = sum(diffs < 0),
          wilcoxon_p = if (!is.null(wt)) signif(wt$p.value, 4) else NA_real_
        )
      }
    }
  }
  if (length(pw_rows) > 0) {
    pw_dt <- rbindlist(pw_rows)
    fwrite(pw_dt, file.path(v2_dir, "paired_wilcoxon_tests_v2.csv"), bom = TRUE)
    cat("\n=== Paired Wilcoxon Signed-Rank Tests (Pooled ALL N=91) ===\n")
    print(pw_dt[scope == "ALL"])
  }
}

# Faceted 3-organ plot
p_dt <- copy(by_cond)
p_dt[, condition := factor(
  condition,
  levels = c("clean", "top5_dropout", "in_silico_doublet", "noise_control"),
  labels = c("Clean", "Top-5 Dropout", "Doublet", "Noise/Stress")
)]
p_dt[, tissue := factor(tissue, levels = c("Blood", "Pancreas", "Liver"))]

p <- ggplot(p_dt, aes(x = condition, y = mean_score, fill = arm)) +
  geom_col(position = position_dodge(width = 0.82), width = 0.75) +
  facet_wrap(~ tissue, ncol = 3) +
  ylim(0, 1.08) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    panel.grid.major.x = element_blank(),
    strip.background = element_rect(fill = "#F0F2F6"),
    strip.text = element_text(face = "bold", size = 11),
    axis.text.x = element_text(angle = 20, hjust = 1),
    plot.title = element_text(face = "bold")
  ) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(
    title = sprintf("Multi-Organ Blinded scRNA-seq Stress-Test Benchmark (N = %d Cases across 3 Human Organs)", nrow(key_dt)),
    subtitle = "Blood (PBMC 3k, n=27) | Pancreas (Baron 2016, n=33) | Liver (MacParland 2018, n=31)",
    x = NULL, y = "Mean Score (Higher is Better)"
  )
ggsave(file.path(v2_dir, "multitissue_benchmark_plot.png"), p, width = 13, height = 5.4, dpi = 300)
cat("\nSaved multi-tissue plot ->", file.path(v2_dir, "multitissue_benchmark_plot.png"), "\n")
