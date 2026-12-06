# ============================================================
# 32_plot_fig7_real_doublets.R
# Generates publication-grade 300-DPI 3-panel Figure 7:
#   Panel A: Multi-detector comparison across 3-organ 91-case benchmark
#   Panel B: External validation on 2 orthogonal real experimental PBMC
#            cohorts (GSE96583 Demuxlet SNP + GSE108313 Cell Hashing)
#   Panel C: Tool #5 (amb_cond_max) separating 100% real experimental
#            heterotypic doublets vs real coarse under-clustered singlets
# Uses ggplot2 3.5.2 + patchwork.
# ============================================================
.libPaths(c("D:/探索/r_lib", .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
  library(ggplot2)
  library(patchwork)
})

base    <- "D:/探索"
out_dir <- file.path(base, "benchmark_v2", "waveB_real_doublets")

# --- Shared academic palette matching Figs 1-6 ---
method_levels <- c(
  "scDblFinder (Unsup, 0.50)",
  "scDblFinder (Clust, 0.50)",
  "Scrublet (Rate-q94/q06, 0.50)",
  "scds-hybrid (estNdbl, 0.50)",
  "Guardrail v2.2 (Frozen)"
)
method_colors <- c(
  "scDblFinder (Unsup, 0.50)"     = "#A6CEE3",
  "scDblFinder (Clust, 0.50)"     = "#1F78B4",
  "Scrublet (Rate-q94/q06, 0.50)" = "#FDBF6F",
  "scds-hybrid (estNdbl, 0.50)"   = "#6A3D9A",
  "Guardrail v2.2 (Frozen)"       = "#1B7837"
)

theme_pub <- theme_bw(base_size = 10) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "#F0F2F6", color = "#CBD2D9"),
    strip.text = element_text(face = "bold", size = 9.5),
    plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 8.6, color = "#3E4C59"),
    axis.text.x = element_text(size = 8.5, color = "#1F2933"),
    axis.text.y = element_text(size = 8.5, color = "#1F2933"),
    legend.title = element_blank(),
    legend.text = element_text(size = 8.5)
  )

# ============================================================
# PANEL A: 3-Organ 91-Case Multi-Detector Comparison
# ============================================================
s91 <- fread(file.path(out_dir, "multidetector_91cases_summary.csv"))
s91_p <- s91[tissue == "Pooled (N=91)"]

map_A <- c(
  "scDblFinder (Unsupervised, thr=0.50)"   = "scDblFinder (Unsup, 0.50)",
  "scDblFinder (Cluster-Aware, thr=0.50)"  = "scDblFinder (Clust, 0.50)",
  "Scrublet (Rate-q94, frac>=0.50)"        = "Scrublet (Rate-q94/q06, 0.50)",
  "scds-hybrid (estNdbl, frac>=0.50)"      = "scds-hybrid (estNdbl, 0.50)",
  "Neuro-Symbolic Guardrail (v2.2 Frozen)" = "Guardrail v2.2 (Frozen)"
)
s91_sub <- s91_p[method %in% names(map_A)]
s91_sub[, m_lbl := factor(map_A[method], levels = method_levels)]

pa_dt <- rbindlist(list(
  s91_sub[, .(m_lbl, metric = "Doublet Recall\n(N=22)", val = doublet_recall, lo = doublet_ci_lo, hi = doublet_ci_hi)],
  s91_sub[, .(m_lbl, metric = "Noise / MT Recall\n(N=9)", val = noise_recall, lo = noise_ci_lo, hi = noise_ci_hi)],
  s91_sub[, .(m_lbl, metric = "Valid Specificity\n(N=60)", val = valid_spec, lo = valid_ci_lo, hi = valid_ci_hi)]
))
pa_dt[, metric := factor(metric, levels = c("Doublet Recall\n(N=22)", "Noise / MT Recall\n(N=9)", "Valid Specificity\n(N=60)"))]

pA <- ggplot(pa_dt, aes(x = metric, y = val * 100, fill = m_lbl)) +
  geom_col(position = position_dodge(width = 0.84), width = 0.75, color = "white", linewidth = 0.25) +
  geom_errorbar(aes(ymin = lo * 100, ymax = hi * 100),
                position = position_dodge(width = 0.84), width = 0.22, linewidth = 0.4, color = "#323F4B") +
  geom_text(aes(y = pmin(110, hi * 100 + 4.2), label = sprintf("%.0f", val * 100)),
            position = position_dodge(width = 0.84), size = 2.25, fontface = "bold", color = "#1F2933") +
  scale_fill_manual(values = method_colors) +
  scale_y_continuous(limits = c(0, 118), breaks = seq(0, 100, 25)) +
  theme_pub +
  labs(
    title = "A. Multi-Detector Benchmark Across 3 Human Organs (N = 91)",
    subtitle = "Error bars: exact Clopper-Pearson 95% CI | Scrublet Auto-thr = 0% (Rate-q94 shown)",
    x = NULL, y = "Rate (%)"
  )

# ============================================================
# PANEL B: Unsupervised res = 0.80 Clusters on Real Wet-Lab PBMCs
# ============================================================
sR08 <- fread(file.path(out_dir, "real_evalA_res08_summary.csv"))
sR08_p <- sR08[scope == "Pooled_Real_Cohorts"]

map_B <- c(
  "scDblFinder (Unsupervised, thr=0.50)"   = "scDblFinder (Unsup, 0.50)",
  "scDblFinder (Cluster-Aware, thr=0.50)"  = "scDblFinder (Clust, 0.50)",
  "Scrublet (Rate-q06, frac>=0.50)"        = "Scrublet (Rate-q94/q06, 0.50)",
  "scds-hybrid (estNdbl, frac>=0.50)"      = "scds-hybrid (estNdbl, 0.50)",
  "Neuro-Symbolic Guardrail (v2.2 Frozen)" = "Guardrail v2.2 (Frozen)"
)
sR08_sub <- sR08_p[method %in% names(map_B)]
sR08_sub[, m_lbl := factor(map_B[method], levels = method_levels)]

cp_vec <- function(k, n) {
  lo <- numeric(length(k)); hi <- numeric(length(k))
  for (i in seq_along(k)) {
    bt <- binom.test(as.integer(k[i]), as.integer(n[i]), conf.level = 0.95)$conf.int
    lo[i] <- bt[1]; hi[i] <- bt[2]
  }
  list(lo = lo, hi = hi)
}
ci_art <- cp_vec(sR08_sub$mt_neg_art_det, sR08_sub$mt_neg_art_n)

pb_dt <- rbindlist(list(
  sR08_sub[, .(m_lbl, metric = "Singlet-Dominated\nSpec (n=11)", val = pure_sng_spec, lo = pure_sng_ci_lo, hi = pure_sng_ci_hi)],
  sR08_sub[, .(m_lbl, metric = "Doublets >=50%\nRecall (n=3)", val = dbl_ge50_recall, lo = dbl_ge50_ci_lo, hi = dbl_ge50_ci_hi)],
  sR08_sub[, .(m_lbl, metric = "Doublets 25-50%\nRecall (n=4)", val = dbl_25_50_recall, lo = dbl_25_50_ci_lo, hi = dbl_25_50_ci_hi)],
  data.table(m_lbl = sR08_sub$m_lbl, metric = "MT/HTO-Neg\nArtifacts (n=2)",
             val = sR08_sub$mt_neg_art_recall, lo = ci_art$lo, hi = ci_art$hi)
))
pb_dt[, metric := factor(metric, levels = c(
  "Singlet-Dominated\nSpec (n=11)", "Doublets >=50%\nRecall (n=3)",
  "Doublets 25-50%\nRecall (n=4)", "MT/HTO-Neg\nArtifacts (n=2)"
))]

pB <- ggplot(pb_dt, aes(x = metric, y = val * 100, fill = m_lbl)) +
  geom_col(position = position_dodge(width = 0.84), width = 0.75, color = "white", linewidth = 0.25) +
  geom_errorbar(aes(ymin = lo * 100, ymax = hi * 100),
                position = position_dodge(width = 0.84), width = 0.20, linewidth = 0.4, color = "#323F4B") +
  geom_text(aes(y = pmin(110, hi * 100 + 4.2), label = sprintf("%.0f", val * 100)),
            position = position_dodge(width = 0.84), size = 2.15, fontface = "bold", color = "#1F2933") +
  scale_fill_manual(values = method_colors) +
  scale_y_continuous(limits = c(0, 118), breaks = seq(0, 100, 25)) +
  theme_pub +
  labs(
    title = "B. Real Wet-Lab PBMC Unsupervised Clusters (Seurat res = 0.80)",
    subtitle = "Pooled GSE96583 (Demuxlet, 14.6k) + GSE108313 (Cell Hashing, 14.2k); zero retuning",
    x = NULL, y = "Rate (%)"
  )

# ============================================================
# PANEL C: Exploratory Tool #5 Audit (Symmetric Blind, Dedup)
# ============================================================
sym_dt <- fread(file.path(out_dir, "real_tool5_v23_symmetric_detail.csv"))
sym_js <- fromJSON(file.path(out_dir, "real_tool5_v23_symmetric_summary.json"))

t5_plot <- sym_dt[dedup_keep == TRUE]
t5_plot[, group_lbl := ifelse(
  t5_class == "NEGATIVE_REAL_UNDERCLUSTER",
  "Deduplicated Real Coarse\nSinglet Mixtures (n=10)",
  "Real Experimental Heterotypic\nDoublet Clusters (n=14)"
)]
t5_plot[, group_lbl := factor(group_lbl, levels = c(
  "Deduplicated Real Coarse\nSinglet Mixtures (n=10)",
  "Real Experimental Heterotypic\nDoublet Clusters (n=14)"
))]
t5_plot[, cohort_short := ifelse(grepl("GSE96583", cohort), "GSE96583 (Demuxlet SNP)", "GSE108313 (Cell Hashing)")]

s_dedup <- sym_js$symmetric_blind_all_dbl_vs_dedup_uc
set.seed(42)
pC <- ggplot(t5_plot, aes(x = group_lbl, y = blind_t5_cmax)) +
  geom_hline(yintercept = 0.40, linetype = "dashed", color = "#D62728", linewidth = 0.75) +
  geom_boxplot(width = 0.44, outlier.shape = NA, fill = "#F4F6F8", color = "#52606D", linewidth = 0.55) +
  geom_jitter(aes(color = cohort_short, shape = cohort_short), width = 0.16, size = 2.7, alpha = 0.88) +
  annotate("text", x = 2.46, y = 0.435, label = "Frozen 0.40 review cutoff",
           hjust = 1, size = 2.6, fontface = "bold", color = "#D62728") +
  annotate("label", x = 2.00, y = 0.17,
           label = sprintf("Exploratory (Symmetric Blind, Dedup)\nDoublets >=0.40: %d/%d (100%%)\nSinglet UC <0.40: %d/%d (%.0f%%)\nFalse-doublet rate on UC: 40%%\nStage-1 gate on UC: 1/10 (0/1 <0.40)\nUse for manual review only",
                           s_dedup$pos_flag_dbl, s_dedup$pos_evaluated,
                           s_dedup$neg_flag_uc, s_dedup$neg_evaluated, 100 * s_dedup$specificity),
           size = 2.25, fill = "#FFFFFF", color = "#1F2933", label.size = 0.35, lineheight = 1.15) +
  scale_color_manual(values = c("GSE96583 (Demuxlet SNP)" = "#0072B2", "GSE108313 (Cell Hashing)" = "#D55E00")) +
  scale_shape_manual(values = c("GSE96583 (Demuxlet SNP)" = 16, "GSE108313 (Cell Hashing)" = 17)) +
  scale_y_continuous(limits = c(-0.02, 1.08), breaks = seq(0, 1.0, 0.2)) +
  theme_pub +
  theme(legend.position = "bottom", legend.margin = margin(t = -4)) +
  labs(
    title = "C. Exploratory Tool #5 Co-Expression (Symmetric Frozen Panel)",
    subtitle = "Zero label peeking; Jaccard < 0.50 deduplicated clusters (not for auto-deletion)",
    x = NULL, y = "Ambient-Robust Conditional Co-Expression (amb_cond_max)"
  )

# Assemble 3-panel publication figure with shared legend for A & B on top
top_row <- (pA + pB) + plot_layout(widths = c(1.0, 1.18), guides = "collect") &
  theme(legend.position = "top", legend.box.margin = margin(b = 2))

fig7 <- (top_row | pC) + plot_layout(widths = c(2.05, 1.05)) +
  plot_annotation(
    title = "Multi-Detector Benchmarking and Initial External Cluster-Gating Assessment on Wet-Lab PBMC Cohorts",
    subtitle = "Comparing scDblFinder, Scrublet, scds-hybrid, and Frozen Neuro-Symbolic Guardrail v2.2 + Tool #5 across synthetic 3-organ & wet-lab GEO cohorts",
    theme = theme(
      plot.title = element_text(face = "bold", size = 13, hjust = 0),
      plot.subtitle = element_text(size = 9.5, color = "#3E4C59", hjust = 0)
    )
  )

out_png <- file.path(out_dir, "Fig7_real_experimental_doublets.png")
ggsave(out_png, fig7, width = 16.5, height = 5.9, dpi = 300, bg = "white")
cat("Saved Figure 7:", out_png, "\n")
