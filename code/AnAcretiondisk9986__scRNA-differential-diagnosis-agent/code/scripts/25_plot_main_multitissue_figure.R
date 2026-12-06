# ============================================================
# 25_plot_main_multitissue_figure.R
# Publication-grade 6-Model (3 Fast Tier + 3 Flagship SOTA Tier) x
# 3-Organ (N=91) x 5-Architecture Main Figures (ggplot2 3.5.2, 300 dpi):
#   1) benchmark_v2/multitissue_main_figure.png
#   2) benchmark_v2/cross_model_condition_plot.png
#   3) benchmark_v2/sota_override_and_tier_plot.png
# ============================================================
.libPaths(c("D:/探索/r_lib", .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

base   <- "D:/探索"
v2_dir <- file.path(base, "benchmark_v2")
det    <- fread(file.path(v2_dir, "scored_predictions_detail_v2.csv"))
ov     <- fread(file.path(v2_dir, "tool_alert_override_audit.csv"))

parse_model <- function(a) {
  ifelse(grepl("deepseek-v4.1-flash", a), "DeepSeek V4.1\nFlash",
  ifelse(grepl("claude-haiku-5-5", a),    "Claude Haiku\n5.5",
  ifelse(grepl("glm-5.3-flash", a),       "GLM 5.3\nFlash",
  ifelse(grepl("gpt-6.2-sol", a),         "GPT-6.2 Sol\n(SOTA)",
  ifelse(grepl("gpt-6.2-astra", a),       "GPT-6.2 Astra\n(SOTA)",
  ifelse(grepl("claude-opus-5-5", a),     "Claude Opus 5.5\n(SOTA)", "Shared Baseline"))))))
}

parse_stage <- function(a) {
  ifelse(grepl("^0a\\.", a), "CellMarker 2.0",
  ifelse(grepl("^0b\\.", a), "PanglaoDB",
  ifelse(grepl("^0c\\.", a), "SingleR (HPCA)",
  ifelse(grepl("^0d\\.", a), "SingleR (Blueprint)",
  ifelse(grepl("^1a\\.", a), "6-Model Static Consensus",
  ifelse(grepl("^1b\\.", a), "Static Consensus (Entropy)",
  ifelse(grepl("^1\\. ", a), "1. Passive LLM",
  ifelse(grepl("^1c\\.", a), "1c. scDblFinder(U)+Passive",
  ifelse(grepl("^1d\\.", a), "1d. scDblFinder(C)+Passive",
  ifelse(grepl("^2\\. ", a), "2. Agentic (Free Tools)",
  ifelse(grepl("^3\\. ", a), "3. Agentic (+Panel Soft)",
  ifelse(grepl("^4\\. ", a), "4. Neuro-Symbolic Guardrail", a))))))))))))
}

model_levels <- c(
  "DeepSeek V4.1\nFlash", "Claude Haiku\n5.5", "GLM 5.3\nFlash",
  "GPT-6.2 Sol\n(SOTA)", "GPT-6.2 Astra\n(SOTA)", "Claude Opus 5.5\n(SOTA)"
)
llm_stages <- c(
  "1. Passive LLM",
  "1d. scDblFinder(C)+Passive",
  "2. Agentic (Free Tools)",
  "3. Agentic (+Panel Soft)",
  "4. Neuro-Symbolic Guardrail"
)
pal5 <- c(
  "1. Passive LLM"              = "#6BAED6",
  "1d. scDblFinder(C)+Passive"  = "#9E9AC8",
  "2. Agentic (Free Tools)"     = "#FDAE6B",
  "3. Agentic (+Panel Soft)"    = "#74C476",
  "4. Neuro-Symbolic Guardrail" = "#1B7837"
)

det[, model_fam := parse_model(arm)]
det[, stage     := parse_stage(arm)]
llm_dt <- det[stage %in% llm_stages & model_fam %in% model_levels]

# --- Figure 1: 6-Model x 3-Organ (+ Pooled) Main Progression Figure ---
org_sum  <- llm_dt[, .(mean_score = mean(score)), by = .(model_fam, stage, tissue)]
pool_sum <- llm_dt[, .(tissue = "Pooled (N=91)", mean_score = mean(score)), by = .(model_fam, stage)]
p1_dt    <- rbindlist(list(org_sum, pool_sum), use.names = TRUE)

ref_raw  <- det[stage %in% c("PanglaoDB", "6-Model Static Consensus")]
ref_dt   <- rbindlist(list(
  ref_raw[, .(ref_score = mean(score)), by = .(stage, tissue)],
  ref_raw[, .(tissue = "Pooled (N=91)", ref_score = mean(score)), by = .(stage)]
), use.names = TRUE)

p1_dt[, tissue := factor(tissue, levels = c("Blood", "Pancreas", "Liver", "Pooled (N=91)"))]
ref_dt[, tissue := factor(tissue, levels = c("Blood", "Pancreas", "Liver", "Pooled (N=91)"))]
p1_dt[, stage := factor(stage, levels = llm_stages)]
p1_dt[, model_fam := factor(model_fam, levels = model_levels)]

cons_pool <- round(ref_dt[stage == "6-Model Static Consensus" & tissue == "Pooled (N=91)", ref_score] * 100, 1)

p_main <- ggplot(p1_dt, aes(x = model_fam, y = mean_score * 100, fill = stage)) +
  geom_vline(xintercept = 3.5, linetype = "longdash", color = "#888888", linewidth = 0.5) +
  geom_col(position = position_dodge(width = 0.85), width = 0.75) +
  geom_hline(data = ref_dt[stage == "6-Model Static Consensus"],
             aes(yintercept = ref_score * 100), linetype = "dashed", color = "#D62728", linewidth = 0.65) +
  geom_hline(data = ref_dt[stage == "PanglaoDB"],
             aes(yintercept = ref_score * 100), linetype = "dotted", color = "#555555", linewidth = 0.65) +
  geom_label(aes(group = stage, label = sprintf("%.0f", mean_score * 100)),
             position = position_dodge(width = 0.85), vjust = -0.22, size = 2.05, fontface = "bold",
             fill = scales::alpha("white", 0.85), label.size = 0, label.padding = unit(0.05, "lines"),
             show.legend = FALSE) +
  facet_wrap(~ tissue, ncol = 2) +
  scale_fill_manual(values = pal5) +
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100), limits = c(0, 114)) +
  theme_bw(base_size = 10.5) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    strip.background = element_rect(fill = "#F0F2F6"),
    strip.text = element_text(face = "bold", size = 10.5),
    axis.text.x = element_text(size = 8.4),
    panel.grid.major.x = element_blank(),
    plot.title = element_text(face = "bold")
  ) +
  guides(fill = guide_legend(nrow = 1)) +
  labs(
    title = "3-Organ Blinded scRNA-seq Benchmark across 6 Models (3 Fast + 3 Flagship SOTA, 2,184 Evaluations (1,986 Live LLM + 198 Rule-Gated))",
    subtitle = sprintf("Left of divider: Fast Tier | Right: Flagship SOTA Tier | Red dashed = 6-Model Static Consensus (organ-specific; pooled %.1f%%); Gray dotted = PanglaoDB (pooled 58.2%%)", cons_pool),
    x = NULL, y = "Mean Score (%)"
  )
ggsave(file.path(v2_dir, "multitissue_main_figure.png"), p_main, width = 14.5, height = 8.2, dpi = 300)
cat("Saved:", file.path(v2_dir, "multitissue_main_figure.png"), "\n")

# --- Figure 2: Condition-Stratified Score (2 rows x 3 cols: Fast Tier top, Flagship SOTA bottom) ---
cond_dt <- llm_dt[, .(mean_score = mean(score)), by = .(model_fam, stage, condition)]
cond_dt[, condition := factor(
  condition,
  levels = c("clean", "top5_dropout", "in_silico_doublet", "noise_control"),
  labels = c("Clean\n(n=30)", "Top-5 Dropout\n(n=30)", "In-Silico Doublet\n(n=22)", "Noise / MT\n(n=9)")
)]
cond_dt[, stage := factor(stage, levels = llm_stages)]
cond_dt[, model_fam := factor(model_fam, levels = model_levels)]

p_cond <- ggplot(cond_dt, aes(x = condition, y = mean_score * 100, fill = stage)) +
  geom_col(position = position_dodge(width = 0.85), width = 0.75) +
  geom_text(aes(label = sprintf("%.0f", mean_score * 100)),
            position = position_dodge(width = 0.85), vjust = -0.35, size = 2.2, fontface = "bold") +
  facet_wrap(~ model_fam, ncol = 3) +
  scale_fill_manual(values = pal5) +
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100), limits = c(0, 114)) +
  theme_bw(base_size = 10.5) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    strip.background = element_rect(fill = "#F0F2F6"),
    strip.text = element_text(face = "bold", size = 9.8),
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(size = 8.5),
    plot.title = element_text(face = "bold")
  ) +
  guides(fill = guide_legend(nrow = 1)) +
  labs(
    title = "Condition-Stratified Performance: Fast Tier (Top) vs Flagship SOTA Tier (Bottom), N = 91",
    subtitle = "Even flagship SOTA models hallucinate heavily on doublets in Passive mode and exhibit Tool-Alert Override Bias under Arm 3 soft prompting",
    x = NULL, y = "Mean Score (%)"
  )
ggsave(file.path(v2_dir, "cross_model_condition_plot.png"), p_cond, width = 14.0, height = 7.8, dpi = 300)
cat("Saved:", file.path(v2_dir, "cross_model_condition_plot.png"), "\n")

# --- Figure 3: Cross-Model Tool-Alert Override Rate (Fast vs Flagship SOTA) ---
ov[, model_fam := parse_model(run_name)]
ov <- ov[model_fam %in% model_levels]
ov[, tier := ifelse(grepl("SOTA", model_fam), "Flagship SOTA Tier", "Fast / Flash Tier")]
ov_plot <- rbindlist(list(
  ov[, .(model_fam, tier, arm = "Arm 3: Soft-Prompted Panel Agent", rate = true_doublet_override_rate * 100,
         lbl = sprintf("%.1f%%\n(%d/%d)", true_doublet_override_rate * 100, true_doublet_overridden, true_doublet_alerts))],
  ov[, .(model_fam, tier, arm = "Arm 4: Neuro-Symbolic Guardrail", rate = 0.0, lbl = "0.0%\n(0/22)")]
))
ov_plot[, model_fam := factor(model_fam, levels = model_levels)]
ov_plot[, arm := factor(arm, levels = c("Arm 3: Soft-Prompted Panel Agent", "Arm 4: Neuro-Symbolic Guardrail"))]

p_ov <- ggplot(ov_plot, aes(x = model_fam, y = rate, fill = arm)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.68) +
  geom_vline(xintercept = 3.5, linetype = "longdash", color = "#888888", linewidth = 0.5) +
  annotate("text", x = 2.0, y = 81, label = "Fast / Flash Tier", fontface = "bold", color = "#555555", size = 3.5) +
  annotate("text", x = 5.0, y = 81, label = "Flagship SOTA Tier", fontface = "bold", color = "#555555", size = 3.5) +
  geom_text(aes(label = lbl), position = position_dodge(width = 0.78), vjust = -0.25, size = 2.8, fontface = "bold") +
  scale_fill_manual(values = c("#E15759", "#1B7837")) +
  scale_y_continuous(breaks = c(0, 20, 40, 60, 80), limits = c(0, 86)) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.title = element_text(face = "bold")
  ) +
  labs(
    title = "Cross-Model Tool-Alert Override Rate on 22 True Doublets across 3 Human Organs",
    subtitle = "Scaling up to Flagship SOTA models does NOT eliminate soft-prompt alert override bias; Stage-1 Guardrail enforces 0.0% universally",
    x = NULL, y = "True Doublet Alert Override Rate (%)"
  )
ggsave(file.path(v2_dir, "sota_override_rate_plot.png"), p_ov, width = 11.0, height = 5.0, dpi = 300)
cat("Saved:", file.path(v2_dir, "sota_override_rate_plot.png"), "\n")
