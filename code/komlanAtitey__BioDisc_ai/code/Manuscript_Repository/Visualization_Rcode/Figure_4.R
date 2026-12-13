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

## ---------- pooled ROC / PR curve computation from percentiles ----------
roc_points <- function(df) {
  df <- df[order(-df$pct_score), ]
  P <- sum(df$label==1); N <- sum(df$label==0)
  tp <- cumsum(df$label==1); fp <- cumsum(df$label==0)
  data.frame(fpr=fp/N, tpr=tp/P)
}
pr_points <- function(df) {
  df <- df[order(-df$pct_score), ]
  P <- sum(df$label==1); tp <- cumsum(df$label==1); fp <- cumsum(df$label==0)
  data.frame(recall=tp/P, precision=tp/pmax(tp+fp,1))
}
auc_of <- function(x,y){ o<-order(x); x<-x[o]; y<-y[o]; sum(diff(x)*(head(y,-1)+tail(y,-1))/2) }

roc_all <- do.call(rbind, lapply(LV, function(a){
  d <- roc_points(curves[curves$agent==a,]); d$agent<-a; d }))
pr_all <- do.call(rbind, lapply(LV, function(a){
  d <- pr_points(curves[curves$agent==a,]); d$agent<-a; d }))
roc_auc_tab <- sapply(LV, function(a){ d<-roc_all[roc_all$agent==a,]; auc_of(d$fpr,d$tpr) })
pr_auc_tab  <- sapply(LV, function(a){ d<-pr_all[pr_all$agent==a,]; auc_of(d$recall,d$precision) })
roc_all$agent <- factor(roc_all$agent, levels=LV); pr_all$agent <- factor(pr_all$agent, levels=LV)

#===============================================================================
# Figure 4a:  ROC curves
#===============================================================================
lab2 <- paste0(ALAB[LV], "  (AUC ", sprintf("%.3f", roc_auc_tab), ")")
f2 <- ggplot(roc_all, aes(fpr, tpr, color = agent)) +
  geom_abline(linetype = "dashed", color = "grey70", linewidth = 0.8) +
  geom_line(aes(linewidth = agent == "consensus")) +
  scale_color_manual(
    values = ACOL,
    breaks = LV,
    labels = lab2,
    name = NULL
  ) +
  scale_linewidth_manual(
    values = c(`FALSE` = 1.5, `TRUE` = 3),
    guide = "none"
  ) +
  coord_equal() +
  labs(
    title = "Figure 2 | Per-agent and consensus ROC (pooled across perturbations)",
    subtitle = SCOPE,
    x = "False Positive Rate",
    y = "True Positive Rate"
  ) +
  theme_classic(base_size = 16) +
  scale_color_manual(
    values = ACOL,
    breaks = LV,
    labels = lab2,
    name = NULL,
    guide = guide_legend(
      override.aes = list(linewidth = 2)
    )
  )+
  theme(
    plot.title = element_text(size = 20, face = "bold"),
    plot.subtitle = element_text(size = 16),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    legend.text = element_text(size = 15),
    legend.title = element_text(size = 16)
  )
f2
save_pdf("Figure2_roc.pdf", f2, 7.5, 7)

#===============================================================================
# Figure 4a:  PR curves
#===============================================================================
lab3 <- paste0(ALAB[LV], "  (AP ", sprintf("%.3f", pr_auc_tab), ")")
base_rate <- mean(curves$label)

f3 <- ggplot(pr_all, aes(recall, precision, color = agent)) +
  geom_hline(yintercept = base_rate,
             linetype = "dashed",
             color = "grey70",
             linewidth = 0.8) +
  geom_line(aes(linewidth = agent == "consensus")) +
  scale_color_manual(
    values = ACOL,
    breaks = LV,
    labels = lab3,
    name = NULL
  ) +
  scale_linewidth_manual(
    values = c(`FALSE` = 1.5, `TRUE` = 2.8),
    guide = "none"
  ) +
  theme_classic(base_size = 16) +
  scale_color_manual(
    values = ACOL,
    breaks = LV,
    labels = lab2,
    name = NULL,
    guide = guide_legend(
      override.aes = list(linewidth = 2)
    )
  )+
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "Figure 3 | Per-agent and consensus precision-recall",
    subtitle = paste0(
      SCOPE,
      "; dashed = base rate ",
      sprintf("%.3f", base_rate)
    ),
    x = "Recall",
    y = "Precision"
  ) +
  theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(size = 22, face = "bold"),
    plot.subtitle = element_text(size = 18),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 16),
    legend.text = element_text(size = 16),
    legend.title = element_text(size = 18)
  )
f3

save_pdf("Figure3_pr.pdf", f3, 7.5, 7)

#===============================================================================
# Figure 4c:   AUC bars + distributions
#===============================================================================
ev$agent <- factor(ev$agent, levels=LV)
boot_ci <- function(x, B=2000){ x<-x[!is.na(x)]; if(!length(x)) return(c(NA,NA,NA))
m<-mean(x); bs<-replicate(B, mean(sample(x, length(x), TRUE)))
c(m, quantile(bs, .025), quantile(bs, .975)) }
sm <- do.call(rbind, lapply(LV, function(a){
  r<-boot_ci(ev$roc_auc[ev$agent==a]); p<-boot_ci(ev$pr_auc[ev$agent==a])
  data.frame(agent=a, roc=r[1], roc_lo=r[2], roc_hi=r[3], pr=p[1], pr_lo=p[2], pr_hi=p[3]) }))
sm$agent <- factor(sm$agent, levels=LV)
write.csv(sm, file.path(TAB,"auc_summary.csv"), row.names=FALSE)

f4a <- ggplot(sm, aes(agent, roc, fill = agent)) +
  geom_col(width = 0.7) +
  geom_errorbar(
    aes(ymin = roc_lo, ymax = roc_hi),
    width = 0.2,
    linewidth = 1.0
  ) +
  geom_text(
    aes(label = sprintf("%.3f", roc)),
    vjust = -0.5,
    size = 5
  ) +
  scale_fill_manual(values = ACOL, guide = "none") +
  scale_x_discrete(labels = ALAB) +
  coord_cartesian(ylim = c(0, 1.05)) +
  labs(
    title = "a  ROC-AUC (Bootstrap 95% CI)",
    x = NULL,
    y = "ROC-AUC"
  ) +
  theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(size = 20, face = "bold"),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 16),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.8)
  )
f4a

#===============================================================================
# Figure 4d: PR-AUC (Bootstrap 95% CI))
#===============================================================================
f4b <- ggplot(sm, aes(agent, pr, fill = agent)) +
  geom_col(width = 0.7, linewidth = 0.8, color = "black") +
  geom_errorbar(
    aes(ymin = pr_lo, ymax = pr_hi),
    width = 0.2,
    linewidth = 1
  ) +
  geom_text(
    aes(label = sprintf("%.3f", pr)),
    vjust = -0.5,
    size = 5
  ) +
  scale_fill_manual(values = ACOL, guide = "none") +
  scale_x_discrete(labels = ALAB) +
  coord_cartesian(ylim = c(0, 1.05)) +
  labs(
    title = "b  PR-AUC (bootstrap 95% CI)",
    x = NULL,
    y = "PR-AUC"
  ) +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(size = 18, face = "bold"),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.8)
  )
f4b

#===============================================================================
# Figure 4e: Per-perturbation ROC-AUC distribution
#===============================================================================
f4c <- ggplot(ev, aes(agent, roc_auc, fill = agent)) +
  geom_violin(
    alpha = 0.5,
    trim = FALSE,
    linewidth = 0.8
  ) +
  geom_boxplot(
    width = 0.13,
    outlier.size = 1,
    linewidth = 0.8
  ) +
  scale_fill_manual(
    values = ACOL,
    guide = "none"
  ) +
  scale_x_discrete(
    labels = ALAB
  ) +
  labs(
    title = "c  Per-perturbation ROC-AUC distribution",
    x = NULL,
    y = "ROC-AUC"
  ) +
  theme_classic(base_size = 16) +     # blank background, keeps axes
  theme(
    plot.title = element_text(size = 20, face = "bold"),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 16),
    axis.line = element_line(linewidth = 0.8, colour = "black"),
    axis.ticks = element_line(linewidth = 0.8, colour = "black")
  )
f4c

f4 <- (f4a | f4b) / f4c +
  plot_annotation(title="Figure 4 | Agent and consensus AUC: point estimates and consistency",
                  subtitle=SCOPE)
f4

save_pdf("Figure4_auc_summary.pdf", f4, 11, 8)

#===============================================================================
# Figure 4f: AUC by expression regime
#===============================================================================
ev5 <- ev[is.finite(ev$baseline_expression) & ev$baseline_expression>0, ]
qs <- quantile(ev5$baseline_expression, c(0,.25,.5,.75,1), na.rm=TRUE)
ev5$regime <- cut(ev5$baseline_expression, unique(qs), include.lowest=TRUE,
                  labels=c("floor","low","mid","high")[seq_len(length(unique(qs))-1)])
reg <- ev5 %>% group_by(agent, regime) %>%
  summarise(roc=mean(roc_auc, na.rm=TRUE), .groups="drop")
reg$agent <- factor(reg$agent, levels=LV)

f5 <- ggplot(reg, aes(regime, roc, color = agent, group = agent)) +
  geom_line(
    aes(linewidth = agent == "consensus"),
    lineend = "round"
  ) +
  geom_point(size = 3) +
  scale_color_manual(
    values = ACOL,
    breaks = LV,
    labels = ALAB,
    name = NULL
  ) +
  scale_linewidth_manual(
    values = c(`FALSE` = 1.2, `TRUE` = 2.5),
    guide = "none"
  ) +
  coord_cartesian(ylim = c(0.5, 1)) +
  labs(
    title = "Figure 5 | ROC-AUC by baseline-expression regime",
    subtitle = paste0(
      SCOPE,
      "; does the agent ordering hold across strata?"
    ),
    x = "Baseline-expression regime",
    y = "Mean ROC-AUC"
  ) +
  theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(size = 20, face = "bold"),
    plot.subtitle = element_text(size = 16),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 16),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 15),
    panel.background = element_blank(),
    plot.background = element_blank()
  )
f5

save_pdf("Figure5_auc_by_regime.pdf", f5, 8, 5)




















