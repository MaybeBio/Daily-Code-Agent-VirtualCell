
setwd("/Users/komlanatitey/Documents/CWRU/Biodisc_implementation")
getwd()


suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(patchwork)
  library(scales); library(forcats)
})
OUT <- "figures_consensus"; dir.create(OUT, showWarnings = FALSE)
TAB <- "tables_consensus";  dir.create(TAB, showWarnings = FALSE)
DEV <- if (capabilities("cairo")) cairo_pdf else pdf
save_pdf <- function(p, g, w, h) ggsave(file.path(OUT, p), g, width = w, height = h, device = DEV)

ACOL <- c(bayes="#4C72B0", topsis="#55A868", elo="#E8853A", bt="#C44E9C", consensus="#111111")
ALAB <- c(bayes="Bayesian", topsis="TOPSIS", elo="Elo", bt="Bradley-Terry", consensus="Consensus")
LV   <- c("bayes","topsis","elo","bt","consensus")
theme_set(theme_minimal(base_size=12) +
            theme(panel.grid.minor=element_blank(), plot.title=element_text(face="bold",size=13),
                  plot.subtitle=element_text(color="grey35",size=10), legend.position="bottom"))
SCOPE <- "Mechanism validation on complementary evidence rankings (not deployed LLM inputs); n=1,791"

curves <- read.csv("data/results/consensus_curves.csv", stringsAsFactors=FALSE)
ev     <- read.csv("data/results/consensus_eval.csv", stringsAsFactors=FALSE)
ev     <- ev[ev$agent != "ERROR" & !is.na(ev$roc_auc), ]


## ===================== Figure 6 — parameter sweeps ====================
sw <- read.csv("data/results/consensus_sweep.csv", stringsAsFactors=FALSE)
cp <- sw[sw$sweep=="contest_pairs", ]
cp_perf <- cp[cp$metric=="mean_roc_auc", ]
cp_stab <- cp[cp$metric=="stability_top10_jaccard", ]

#===============================================================================
# Figure 5a: Performance vs Contest Pairs
#===============================================================================
f6a <- ggplot(cp_perf, aes(as.numeric(setting), value)) +
  geom_line(color = "#4C72B0", linewidth = 1.8) +
  geom_point(size = 4, color = "#4C72B0") +
  geom_text(
    aes(label = sprintf("%.3f", value)),
    vjust = -0.8,
    size = 5
  ) +
  geom_line(
    color = "#4C72B0",
    linewidth = 3.5
  ) +
  scale_x_log10() +
  coord_cartesian(ylim = c(0.9, 1)) +
  labs(
    title = "a  Performance vs Contest Pairs",
    x = "Contest Pairs (log scale)",
    y = "Mean Consensus ROC-AUC"
  ) +
  theme_bw(base_size = 18) +
  theme(
    panel.grid = element_blank(),
    panel.background = element_blank(),
    plot.background = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title = element_text(size = 18, face = "bold"),
    axis.text = element_text(size = 16),
    plot.title = element_text(size = 20, face = "bold"),
    plot.subtitle = element_text(size = 16),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14)
  )
wt <- sw[sw$sweep == "weight_scheme", ]
f6a

#===============================================================================
# Figure 5b: Stability vs contest pairs (top-10 Jaccard)
#===============================================================================
f6b <- ggplot(cp_stab, aes(as.numeric(setting), value)) +
  geom_line(color = "#E8853A", linewidth = 1.5) +
  geom_point(size = 3.5, color = "#E8853A") +
  geom_text(
    aes(label = sprintf("%.2f", value)),
    vjust = -0.8,
    size = 5
  ) +
  geom_line(
    color = "#E8853A",
    linewidth = 3.5
  ) +
  scale_x_log10() +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "b  Stability vs Contest Pairs (Top-10 Jaccard)",
    x = "Contest Pairs (log scale)",
    y = "Jaccard Between Two Contest Samples"
  ) +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(size = 18, face = "bold"),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    panel.background = element_blank(),
    plot.background = element_blank()
  )
wt <- sw[sw$sweep == "weight_scheme", ]
f6b

#===============================================================================
# Figure 5c: Weight scheme
#===============================================================================
f6c <- ggplot(wt, aes(fct_reorder(setting, value), value)) +
  geom_col(width = 0.6, fill = "#55A868") +
  geom_text(
    aes(label = sprintf("%.3f", value)),
    vjust = -0.5,
    size = 5
  ) +
  coord_cartesian(ylim = c(0.9, 1)) +
  labs(
    title = "c  Weight scheme (consensus ROC-AUC)",
    x = NULL,
    y = "Mean consensus ROC-AUC"
  ) +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 16),
    axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 14),
    panel.background = element_blank(),
    plot.background = element_blank(),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.8)
  )
f6c

f6 <- (f6a | f6b) / f6c +
  plot_annotation(title="Figure 6 | Consensus parameter sweeps: performance is stable; shortlist membership varies",
                  subtitle=paste0(SCOPE, "; performance ~flat across settings, top-10 Jaccard ~0.5 (a reported limitation)"))
f6
save_pdf("Figure6_sweeps.pdf", f6, 11, 8)

#===============================================================================
# Figure 5d: paired consensus vs agents
#===============================================================================
w <- ev %>% select(perturbation, agent, roc_auc) %>%
  pivot_wider(names_from=agent, values_from=roc_auc)
paired <- do.call(rbind, lapply(c("bayes","topsis","elo","bt"), function(a){
  x <- w[, c("consensus", a)]; x <- x[complete.cases(x), ]
  d <- x[["consensus"]] - x[[a]]
  p <- tryCatch(wilcox.test(x[["consensus"]], x[[a]], paired=TRUE)$p.value, error=function(e) NA)
  data.frame(agent=a, delta=mean(d), lo=mean(d)-1.96*sd(d)/sqrt(length(d)),
             hi=mean(d)+1.96*sd(d)/sqrt(length(d)), p=p, n=length(d)) }))
paired$q <- p.adjust(paired$p, "BH"); paired$agent <- factor(paired$agent, levels=LV)
write.csv(paired, file.path(TAB,"paired_consensus_vs_agents.csv"), row.names=FALSE)

f7 <- ggplot(paired, aes(delta, agent, color = delta > 0)) +
  geom_vline(xintercept = 0, color = "grey50", linewidth = 0.8) +
  geom_point(size = 4) +
  geom_errorbarh(
    aes(xmin = lo, xmax = hi),
    height = 0.2,
    linewidth = 1.2
  ) +
  geom_text(
    aes(label = sprintf("Δ=%+.3f  q=%.0e", delta, q)),
    vjust = -1,
    size = 4.5
  ) +
  scale_color_manual(
    values = c(`TRUE` = "#55A868", `FALSE` = "#C44E9C"),
    guide = "none"
  ) +
  
  scale_y_discrete(labels = ALAB) +
  labs(
    title = "Figure 7 | Consensus minus each agent (paired ROC-AUC across perturbations)",
    subtitle = paste0(
      SCOPE,
      "; consensus rescues weak agents (+), within noise of strong agents"
    ),
    x = "Mean per-perturbation ROC-AUC difference (consensus - agent)",
    y = NULL
  ) +
  theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(size = 22, face = "bold"),
    plot.subtitle = element_text(size = 18),
    axis.title.x = element_text(size = 18),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 16),
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 0.8)
  )
f7

save_pdf("Figure7_forest.pdf", f7, 9, 5)

#===============================================================================
# Figure 5e-f: consensus confidence calibration
#===============================================================================
cc <- ev[ev$agent=="consensus" & !is.na(ev$consensus_confidence), ]
cc$recovered <- cc$perturbed_rank <= 10
cc$cbin <- cut(cc$consensus_confidence, breaks=seq(0,1,.2), include.lowest=TRUE)
rel <- cc %>% group_by(cbin) %>%
  summarise(conf=mean(consensus_confidence), rec=mean(recovered), n=n(), .groups="drop")
ece <- with(rel, sum(n/sum(n)*abs(conf-rec)))

f8a <- ggplot(rel, aes(conf, rec)) +
  geom_abline(linetype = "dashed", color = "grey70", linewidth = 0.8) +
  geom_line(color = "#111111", linewidth = 1.8) +
  geom_point(aes(size = n), color = "#111111") +
  annotate(
    "text",
    x = 0.25,
    y = 0.95,
    label = sprintf("ECE = %.3f", ece),
    size = 6
  ) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(
    title = "a  Reliability: consensus confidence vs recovery",
    x = "Consensus Confidence",
    y = "P(Perturbed Gene in Top-10)",
    size = "n"
  ) +
  theme_bw(base_size = 18) +
  theme(
    panel.grid = element_blank(),          # blank background
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    ),
    axis.line = element_line(
      color = "black",
      linewidth = 0.8
    ),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 16),
    plot.title = element_text(
      size = 22,
      face = "bold"
    ),
    plot.subtitle = element_text(size = 18),
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 16)
  ) +
  scale_size_continuous(range = c(4, 10))

cont <- cc %>%
  mutate(
    contested = tolower(as.character(consensus_contested)) %in% c("true", "1")
  ) %>%
  group_by(contested) %>%
  summarise(
    rec = mean(recovered),
    n = n(),
    .groups = "drop"
  )
f8a


f8b <- ggplot(cont, aes(contested, rec, fill = contested)) +
  geom_col(width = 0.5) +
  geom_text(
    aes(label = sprintf("%.2f\n(n=%d)", rec, n)),
    vjust = -0.3,
    size = 5
  ) +
  scale_fill_manual(
    values = c(`FALSE` = "#55A868", `TRUE` = "#C44E9C"),
    guide = "none"
  ) +
  scale_x_discrete(
    labels = c(`FALSE` = "not contested", `TRUE` = "contested")
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "b  Recovery by contested flag",
    x = NULL,
    y = "P(recovered)"
  ) +
  theme_bw(base_size = 16) +
  theme(
    panel.grid = element_blank(),      # remove grid lines
    panel.border = element_blank(),    # remove box around plot
    axis.line = element_line(size = 0.8, color = "black"), # keep x/y axes
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 16),
    plot.title = element_text(size = 18, face = "bold"),
    plot.subtitle = element_text(size = 16)
  )
f8b

f8 <- (f8a | f8b) +
  plot_annotation(title="Figure 8 | The consensus confidence is calibrated to recovery",
                  subtitle=paste0(SCOPE, "; higher confidence => higher recovery (the distinctive consensus contribution)"))
f8
save_pdf("Figure8_calibration.pdf", f8, 11, 5)





