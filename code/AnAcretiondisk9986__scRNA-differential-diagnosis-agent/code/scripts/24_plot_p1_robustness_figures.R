# ============================================================
# 24_plot_p1_robustness_figures.R
# Generates publication-grade figures (ggplot2 3.5.2, 300 dpi) for:
#   1) P1-6b: 180-config 3D Hyperparameter Sensitivity Grid Heatmap
#   2) P1-6a: Doublet Contamination Gradient (0%..100%) across 3 organs
#   3) P1-5 : Tool #5 Single-Cell Co-Expression Diagnostic (Physical
#             Doublets vs Under-Clustered Mixtures)
# ============================================================
.libPaths(c("D:/探索/r_lib", .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

base <- "D:/探索"
sens_dir <- file.path(base, "benchmark_v2", "sensitivity")
bnd_dir  <- file.path(base, "benchmark_v2", "stress_boundaries")

# --- Figure 1: 180-Config Hyperparameter Sensitivity Heatmap ---
grid_dt <- fread(file.path(sens_dir, "hyperparam_sensitivity_grid.csv"))
grid_dt[, u_glob_f := factor(sprintf("%.2f", u_glob))]
grid_dt[, excl_f   := factor(sprintf("%.1fx", excl_ratio), levels = sprintf("%.1fx", sort(unique(excl_ratio))))]
grid_dt[, diff_lbl := factor(sprintf("diff_pct >= %.2f", diff_thresh),
                             levels = sprintf("diff_pct >= %.2f", sort(unique(diff_thresh))))]
grid_dt[, is_default := (abs(u_glob - 0.10) < 1e-6 & abs(excl_ratio - 3.0) < 1e-6 & abs(diff_thresh - 0.25) < 1e-6)]

p_sens <- ggplot(grid_dt, aes(x = excl_f, y = u_glob_f, fill = overall_acc)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.0f", overall_acc * 100)), size = 2.9, color = "black") +
  geom_tile(data = grid_dt[is_default == TRUE], color = "#D62728", fill = NA, linewidth = 1.2) +
  facet_wrap(~ diff_lbl, ncol = 5) +
  scale_fill_gradient2(low = "#FDE725", mid = "#7AD151", high = "#1F968B",
                       midpoint = 0.93, limits = c(0.85, 1.00), name = "Overall\nAccuracy") +
  theme_bw(base_size = 10.5) +
  theme(
    strip.background = element_rect(fill = "#F0F2F6"),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 35, hjust = 1),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold")
  ) +
  labs(
    title = "Hyperparameter Sensitivity Grid across 180 Configurations (N = 91 Blinded Cases, 3 Human Organs)",
    subtitle = "Median = 95.6% (IQR 92.3%-97.8%); 176/180 (97.8%) >= 90%; Red box = frozen v2.2 default (97.8%, Liver held-out 100%)",
    x = "Cross-Compartment Exclusivity Ratio",
    y = "Pan-Tissue Ubiquitousness Cutoff (u_glob)"
  )
ggsave(file.path(sens_dir, "hyperparam_sensitivity_heatmap.png"), p_sens, width = 13.5, height = 4.4, dpi = 300)
cat("Saved:", file.path(sens_dir, "hyperparam_sensitivity_heatmap.png"), "\n")

# --- Figure 2: Doublet Contamination Gradient Curve ---
grad_dt <- fread(file.path(bnd_dir, "doublet_contamination_gradient_summary.csv"))
grad_dt[, tissue := factor(tissue, levels = c("Blood", "Pancreas", "Liver", "ALL_3_ORGANS"),
                           labels = c("Blood (PBMC 3k)", "Pancreas (Baron 2016)", "Liver (MacParland 2018)", "Pooled (All 3 Organs)"))]

p_grad <- ggplot(grad_dt, aes(x = contamination_frac * 100, y = alert_rate * 100,
                              color = tissue, linetype = tissue, linewidth = tissue)) +
  geom_line() +
  geom_point(size = 2.4) +
  scale_color_manual(values = c("#1F77B4", "#FF7F0E", "#2CA02C", "#111111")) +
  scale_linetype_manual(values = c("solid", "solid", "solid", "dashed")) +
  scale_linewidth_manual(values = c(0.9, 0.9, 0.9, 1.3)) +
  scale_x_continuous(breaks = seq(0, 100, 10)) +
  scale_y_continuous(limits = c(0, 103), breaks = seq(0, 100, 20)) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    plot.title = element_text(face = "bold")
  ) +
  labs(
    title = "Frozen v2.2 Guardrail Sensitivity across Doublet Contamination Gradient (1,188 Clusters)",
    subtitle = "22 heterotypic lineage pairs x 2 host directions x 3 replicates across 3 human organs (100 cells/cluster)",
    x = "Heterotypic Doublet Contamination Fraction in Cluster (%)",
    y = "Guardrail Doublet Conflict Alert Rate (%)"
  )
ggsave(file.path(bnd_dir, "doublet_contamination_gradient_plot.png"), p_grad, width = 8.5, height = 5.0, dpi = 300)
cat("Saved:", file.path(bnd_dir, "doublet_contamination_gradient_plot.png"), "\n")

# --- Figure 3: Tool #5 Single-Cell Intracellular Co-Expression Diagnostic ---
co_dt <- fread(file.path(bnd_dir, "coexpr_doublet_vs_undercluster_detail.csv"))
fl <- co_dt[cluster_conflict_alert == TRUE & !is.na(amb_cond_max)]
fl[, scenario_lbl := factor(
  scenario,
  levels = c("physical_doublet_100", "physical_doublet_50", "physical_doublet_30",
             "underclustered_mix_50_50", "underclustered_mix_70_30"),
  labels = c("Physical Doublet\n(100%)", "Physical Doublet\n(50% + Host)", "Physical Doublet\n(30% + Host)",
             "Under-Clustered\nMixture (50/50)", "Under-Clustered\nMixture (70/30)")
)]
fl[, mech_lbl := ifelse(ground_truth_mechanism == "PHYSICAL_DOUBLET",
                        "Physical Heterotypic Doublet (Exploratory Flag)",
                        "Under-Clustered Mixture (Review / Re-Cluster)")]
fl[, tissue := factor(tissue, levels = c("Blood", "Pancreas", "Liver"))]

p_co <- ggplot(fl, aes(x = scenario_lbl, y = amb_cond_max, fill = mech_lbl)) +
  geom_hline(yintercept = 0.40, linetype = "dashed", color = "#D62728", linewidth = 0.8) +
  geom_boxplot(outlier.shape = NA, alpha = 0.72, width = 0.62) +
  geom_jitter(width = 0.14, size = 1.4, alpha = 0.65, color = "#222222") +
  facet_wrap(~ tissue, ncol = 3) +
  scale_fill_manual(values = c("#E15759", "#4E79A7")) +
  ylim(0, 1.05) +
  theme_bw(base_size = 10.5) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    strip.background = element_rect(fill = "#F0F2F6"),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 25, hjust = 1, size = 8.5),
    plot.title = element_text(face = "bold")
  ) +
  labs(
    title = "Exploratory Tool #5 Single-Cell Co-Expression Review Indicator: Physical Doublets vs Under-Clustered Mixtures",
    subtitle = "Ambient-robust conditional co-expression max P(HiA|HiB), P(HiB|HiA): AUROC = 0.985 | Accuracy = 97.9% (190/194) at 0.40 threshold",
    x = NULL,
    y = "Ambient-Robust Conditional Co-Expression Rate"
  )
ggsave(file.path(bnd_dir, "coexpr_doublet_vs_undercluster_plot.png"), p_co, width = 12.0, height = 5.0, dpi = 300)
cat("Saved:", file.path(bnd_dir, "coexpr_doublet_vs_undercluster_plot.png"), "\n")
