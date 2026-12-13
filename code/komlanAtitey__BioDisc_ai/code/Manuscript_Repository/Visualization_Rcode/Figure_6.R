setwd("/Users/komlanatitey/Documents/CWRU/Biodisc_implementation")
getwd()

library(ggplot2)

## ---- load data -------------------------------------------------------------
ps  <- read.csv("data/hypothesis/panel_scores.csv",   stringsAsFactors = FALSE, check.names = FALSE)
rep <- read.csv("data/hypothesis/reproducibility.csv", stringsAsFactors = FALSE)

dims    <- c("plausibility","novelty","evidence_support",
             "translational_relevance","scientific_confidence")
dim_lab <- c(plausibility = "Plausibility", novelty = "Novelty",
             evidence_support = "Evidence support",
             translational_relevance = "Translational relevance",
             scientific_confidence = "Scientific confidence")
COL <- c("#0072B2","#D55E00","#1A7F37","#8250DF","#57606A")  # colour-blind-safe
names(COL) <- dims

## a shared, clean theme
base_theme <- theme_bw(base_size = 12) +
  theme(plot.title    = element_text(face = "bold", size = 12, hjust = 0),
        plot.subtitle = element_text(size = 9, colour = "#57606A"),
        panel.grid.minor = element_blank(),
        legend.position = "none")

## ============================================================================
## Panel A — indicator distributions (box + jittered points)
## ============================================================================
longA <- do.call(rbind, lapply(dims, function(d)
  data.frame(dimension = d, value = ps[[d]], stringsAsFactors = FALSE)))
longA$dimension <- factor(longA$dimension, levels = dims, labels = dim_lab[dims])

pA <- ggplot(longA, aes(dimension, value, fill = dimension)) +
  geom_boxplot(aes(colour = dimension), alpha = 0.35, outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.12, size = 2, shape = 21, colour = "white", stroke = 0.4) +
  scale_fill_manual(values = unname(COL)) +
  scale_colour_manual(values = unname(COL)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(title = "a  Decision-support indicator distributions",
       subtitle = "n = 10 hypotheses; heuristic, not calibrated",
       x = NULL, y = "indicator value") +
  base_theme +
  theme(axis.text.x = element_text(angle = 20, hjust = 1, size = 9))
pA

pA <- ggplot(longA, aes(dimension, value, fill = dimension)) +
  geom_violin(
    alpha = 0.5,
    trim = FALSE,
    scale = "width"
  ) +
  geom_boxplot(
    width = 0.15,
    outlier.size = 0.5,
    colour = "black"
  ) +
  scale_fill_manual(
    values = unname(COL),
    guide = "none"
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "a  Decision-support indicator distributions",
    subtitle = "n = 10 hypotheses; heuristic, not calibrated",
    x = NULL,
    y = "Indicator Value"
  ) +
  theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(size = 22, face = "bold"),
    plot.subtitle = element_text(size = 16),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    axis.text.x = element_text(size = 16, angle = 15, hjust = 1),
    axis.text.y = element_text(size = 16),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.8),
    legend.position = "none"
  )
pA
## ============================================================================
## Panel B — reproducibility (population SD per dimension over 10 seeds)
## ============================================================================
sdB <- data.frame(
  dimension = dims,
  sd = sapply(dims, function(d) { v <- rep$value[rep$dimension == d]
  sqrt(mean((v - mean(v))^2)) }),
  stringsAsFactors = FALSE)
sdB$dimension <- factor(sdB$dimension, levels = rev(dims), labels = dim_lab[rev(dims)])

pB <- ggplot(sdB, aes(sd, dimension, fill = dimension)) +
  geom_col(alpha = 0.85, width = 0.7) +
  geom_text(aes(label = sprintf("%.3f", sd)), hjust = -0.15, size = 3.2,
            colour = "#57606A") +
  scale_fill_manual(values = rev(unname(COL))) +
  coord_cartesian(xlim = c(0, max(sdB$sd) * 1.35)) +
  labs(title = "b  Score reproducibility",
       subtitle = "lower = more stable across seeds",
       x = "standard deviation over 10 repeated runs", y = NULL) +
  base_theme
pB
pB <- ggplot(sdB, aes(sd, dimension, fill = dimension)) +
  geom_col(alpha = 0.85, width = 0.7) +
  geom_text(
    aes(label = sprintf("%.3f", sd)),
    hjust = -0.15,
    size = 4,
    colour = "#57606A"
  ) +
  scale_fill_manual(
    values = rev(unname(COL)),
    guide = "none"
  ) +
  coord_cartesian(
    xlim = c(0, max(sdB$sd) * 1.35)
  ) +
  labs(
    title = "b  Score reproducibility",
    subtitle = "Lower values indicate greater stability across repeated runs",
    x = "Standard deviation across 10 repeated runs",
    y = NULL
  ) +
  theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(size = 22, face = "bold"),
    plot.subtitle = element_text(size = 16),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 16),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.8),
    legend.position = "none"
  )
pB
## ============================================================================
## Panel C — confidence point + 95% uncertainty interval per hypothesis
## ============================================================================
psC <- ps[order(ps$scientific_confidence), ]
psC$hyp <- factor(substr(psC$hypothesis, 1, 34),
                  levels = substr(psC$hypothesis, 1, 34))   # ascending order

pC <- ggplot(psC, aes(y = hyp)) +
  geom_segment(aes(x = ci_low, xend = ci_high, yend = hyp),
               colour = COL["plausibility"], linewidth = 1.4, alpha = 0.5) +
  geom_point(aes(x = scientific_confidence), shape = 21,
             fill = COL["plausibility"], colour = "white", size = 3, stroke = 0.6) +
  coord_cartesian(xlim = c(0, 1)) +
  labs(title = "c  Uncertainty quantification",
       subtitle = "interval width communicates appraisal uncertainty",
       x = "scientific confidence (point + 95% interval)", y = NULL) +
  base_theme +
  theme(axis.text.y = element_text(size = 7))
pC
pC <- ggplot(psC, aes(y = hyp)) +
  geom_segment(
    aes(x = ci_low, xend = ci_high, yend = hyp),
    colour = COL["plausibility"],
    linewidth = 3.4,
    alpha = 0.5
  ) +
  geom_point(
    aes(x = scientific_confidence),
    shape = 21,
    fill = COL["plausibility"],
    colour = "white",
    size = 8.5,
    stroke = 0.7
  ) +
  coord_cartesian(xlim = c(0, 1)) +
  labs(
    title = "c  Uncertainty quantification",
    subtitle = "Interval width reflects uncertainty in scientific appraisal",
    x = "Scientific confidence (point estimate with 95% interval)",
    y = NULL
  ) +
  theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(size = 22, face = "bold"),
    plot.subtitle = element_text(size = 16),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.8),
    legend.position = "none"
  )
pC

## ============================================================================
## Panel D — retrieved-evidence composition
## ============================================================================
pD <- ggplot(ps, aes(n_supporting, source_quality)) +
  geom_point(shape = 21, fill = COL["evidence_support"], colour = "white",
             size = 4, stroke = 0.6, alpha = 0.8) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(title = "d  Retrieved-evidence composition",
       subtitle = "references + provenance per hypothesis",
       x = "supporting references retrieved", y = "source-quality indicator") +
  base_theme
pD
pD <- ggplot(ps, aes(n_supporting, source_quality)) +
  geom_point(
    shape = 21,
    fill = COL["evidence_support"],
    colour = "white",
    size = 8,
    stroke = 0.6,
    alpha = 0.8
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "d  Retrieved-evidence composition",
    subtitle = "References and provenance supporting each hypothesis",
    x = "Number of supporting references retrieved",
    y = "Source-quality indicator"
  ) +
  theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(size = 22, face = "bold"),
    plot.subtitle = element_text(size = 16),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 16),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.8),
    legend.position = "none"
  )
pD 

## ============================================================================
## Plot them ONE BY ONE (uncomment interactively, or run this whole script)
## ============================================================================
# print(pA); print(pB); print(pC); print(pD)

## save each panel individually
ggsave("fig_panelA_distributions.png",  pA, width = 6.5, height = 5, dpi = 200)
ggsave("fig_panelB_reproducibility.png", pB, width = 6.5, height = 5, dpi = 200)
ggsave("fig_panelC_uncertainty.png",     pC, width = 6.5, height = 5, dpi = 200)
ggsave("fig_panelD_evidence.png",        pD, width = 6.5, height = 5, dpi = 200)

## combined 2x2 figure (uses patchwork if available; else base grid fallback)
combined_ok <- requireNamespace("patchwork", quietly = TRUE)
if (combined_ok) {
  library(patchwork)
  fig <- (pA | pB) / (pC | pD) +
    plot_annotation(
      title = "Evidence-grounded hypothesis appraisal: measurable framework properties",
      caption = paste0("Indicators are interpretable decision-support outputs, not externally ",
                       "calibrated measures of biological truth; external benchmarking is future work."),
      theme = theme(plot.title = element_text(face = "bold", size = 14),
                    plot.caption = element_text(face = "italic", size = 8, colour = "#57606A")))
  ggsave("hypothesis_appraisal_figure.png", fig, width = 13, height = 9, dpi = 200)
  ggsave("hypothesis_appraisal_figure.pdf", fig, width = 13, height = 9)
  cat("Wrote 4 individual panels + combined figure (patchwork).\n")
} else {
  cat("Wrote 4 individual panels. Install 'patchwork' for the combined 2x2 figure:\n",
      "  install.packages('patchwork')\n")
}
