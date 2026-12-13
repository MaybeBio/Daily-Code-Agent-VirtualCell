setwd("/Users/komlanatitey/Documents/CWRU/Biodisc_implementation")
getwd()

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })

## ---- file paths (matched to your uploaded filenames) ----
f3a_path <- "data/synthetic_data/fig2a_hypothesis_scores.csv"
f3b_path <- "data/synthetic_data/fig2b_hypothesis_auc.csv"

OI <- c(orange="#E69F00", sky="#56B4E9", green="#009E73", yellow="#F0E442",
        blue="#0072B2", vermilion="#D55E00", purple="#CC79A7", grey="#999999")
method_levels <- c("BioDisc","moderated-t","Welch t","fold-change",
                   "network degree","L1-logistic","random forest","random")
method_cols <- c("BioDisc"=unname(OI["vermilion"]), "moderated-t"=unname(OI["blue"]),
                 "Welch t"=unname(OI["sky"]), "fold-change"=unname(OI["green"]),
                 "network degree"=unname(OI["purple"]), "L1-logistic"=unname(OI["orange"]),
                 "random forest"="#4D4D4D", "random"=unname(OI["grey"]))
regime_levels <- c("module_network","uninformative_network","mixed")
regime_labs <- c(module_network="Module network", uninformative_network="Uninformative network", mixed="Mixed")
theme_pub <- function(base=11) theme_classic(base_size=base) +
  theme(plot.title=element_text(face="bold", size=base+1),
        plot.subtitle=element_text(size=base-2),
        legend.title=element_blank(), legend.key.height=grid::unit(9,"pt"),
        legend.text=element_text(size=base-1), strip.background=element_blank(),
        strip.text=element_text(face="bold", size=base))

## ---- data (read from CSV) ----
stopifnot(file.exists(f3a_path), file.exists(f3b_path))
f3a <- read.csv(f3a_path, stringsAsFactors = FALSE, check.names = FALSE)
f3b <- read.csv(f3b_path, stringsAsFactors = FALSE, check.names = FALSE)

## ---- panel a: grounded vs vague plausibility ----
f3a <- f3a |> mutate(group=factor(group, levels=c("vague","grounded"),
                                  labels=c("vague /\nungrounded","grounded /\nspecific")))
## Annotation statistics are computed from the data so they stay correct if the
## data changes. (The original hard-coded AUC=0.931, Cliff's d=0.86, p=1.8e-22.)
g_grounded <- f3a$plausibility[f3a$group=="grounded /\nspecific"]
g_vague    <- f3a$plausibility[f3a$group=="vague /\nungrounded"]
mw <- suppressWarnings(wilcox.test(g_grounded, g_vague))
auc_val <- as.numeric(mw$statistic) / (length(g_grounded) * length(g_vague))   # Mann-Whitney U -> AUC
# Cliff's delta = 2*AUC - 1
cliff <- 2*auc_val - 1
ann <- sprintf("AUC = %.3f   Cliff's d = %.2f\nMann-Whitney p = %.1e", auc_val, cliff, mw$p.value)

p3a <- ggplot(f3a, aes(group, plausibility, fill=group)) +
  geom_violin(trim=FALSE, alpha=0.55, color=NA, width=0.95) +
  geom_jitter(aes(color=group), width=0.08, size=0.9, alpha=0.7, show.legend=FALSE) +
  stat_summary(fun=mean, geom="crossbar", width=0.5, linewidth=0.4, color="grey20") +
  scale_fill_manual(values=c(unname(OI["grey"]),unname(OI["green"])), guide="none") +
  scale_color_manual(values=c("#6b6b6b","#00795a")) +
  annotate("label", x=1.5, y=min(f3a$plausibility), label=ann, size=2.7, label.size=0.2, fill="white", vjust=0) +
  labs(title=expression(bold("a")*"  Construct validity: grounded vs vague"), x=NULL, y="plausibility score") +
  theme_pub()
p3a

## ---- panel b: discrimination AUC ----
f3b <- f3b |> mutate(test=factor(test, levels=c("grounding / specificity","fine pathway coherence")))
p3b <- ggplot(f3b, aes(test, auc, fill=test)) +
  geom_col(width=0.6) + geom_hline(yintercept=0.5, linetype="dotted", color="grey40") +
  geom_text(aes(label=sprintf("%.2f",auc)), vjust=-0.5, fontface="bold", size=3.6) +
  annotate("text", x=0.55, y=0.52, label="chance", hjust=0, size=2.6, color="grey40") +
  scale_fill_manual(values=c(unname(OI["green"]),unname(OI["orange"])), guide="none") +
  scale_x_discrete(labels=c("grounding /\nspecificity","fine pathway\ncoherence")) + ylim(0,1) +
  labs(title=expression(bold("b")*"  What the scorer captures"), x=NULL, y="discrimination AUC") + theme_pub()
p3b

p <- p3a + p3b + plot_layout(widths=c(1.5,1))
print(p)
## To save: ggsave("Figure3_hypothesis_eval.png", p, width=11, height=4.3, dpi=300, bg="white")
