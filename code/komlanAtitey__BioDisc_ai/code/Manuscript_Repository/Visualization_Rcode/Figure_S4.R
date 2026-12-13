setwd("/Users/komlanatitey/Documents/CWRU/Biodisc_implementation")
getwd()

suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })

## ---- file path (matched to your uploaded filename) ----
f5_path <- "data/synthetic_data/fig4_auc_by_regime.csv"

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
stopifnot(file.exists(f5_path))
f5 <- read.csv(f5_path, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(nrow(f5) > 0)

f5 <- f5 |> mutate(method=factor(method, levels=method_levels),
                   regime=factor(regime, levels=regime_levels, labels=regime_labs[regime_levels]))
p <- ggplot(f5, aes(method, auc_mean, fill=method)) +
  geom_col(width=0.72) +
  geom_errorbar(aes(ymin=ci_lo, ymax=ci_hi), width=0.28, linewidth=0.4) +
  geom_hline(yintercept=0.5, linetype="dotted", color="grey45") +
  facet_wrap(~ regime, nrow=1) +
  scale_fill_manual(values=method_cols, guide="none") +
  coord_cartesian(ylim=c(0.4,1.0)) +
  labs(title="Discrimination by method and regime (mean, 95% interval; 20 seeds)", x=NULL, y="ROC-AUC") +
  theme_pub() + theme(axis.text.x=element_text(angle=40, hjust=1, size=8))
print(p)
