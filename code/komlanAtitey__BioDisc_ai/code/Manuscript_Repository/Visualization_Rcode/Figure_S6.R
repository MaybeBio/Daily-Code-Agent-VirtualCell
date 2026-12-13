setwd("/Users/komlanatitey/Documents/CWRU/Biodisc_implementation")
getwd()

suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })

## ---- file path (matched to your uploaded filename) ----
f7_path <- "data/synthetic_data/fig6_forest.csv"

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
stopifnot(file.exists(f7_path))
f7 <- read.csv(f7_path, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(nrow(f7) > 0)

reg_short <- c(module_network="Module", uninformative_network="Uniform.", mixed="Mixed")
f7 <- f7 |> mutate(reg_s=reg_short[regime], row=paste0(baseline,"  \u00b7  ",reg_s),
                   regime=factor(regime, levels=regime_levels))
order_base <- c("moderated-t","Welch t","fold-change","network degree","L1-logistic","random forest","random")
f7 <- f7 |> mutate(baseline=factor(baseline, levels=rev(order_base))) |>
  arrange(baseline, desc(regime)) |> mutate(row=factor(row, levels=unique(row)))
reg_cols <- c(module_network=unname(OI["blue"]), uninformative_network=unname(OI["purple"]), mixed=unname(OI["vermilion"]))
p <- ggplot(f7, aes(median_delta, row, color=regime)) +
  geom_vline(xintercept=0, linetype="dashed", color="grey55") +
  geom_errorbarh(aes(xmin=ci_lo, xmax=ci_hi), height=0, linewidth=0.7) +
  geom_point(size=2) +
  geom_text(aes(x=ci_hi, label=sig), hjust=-0.25, size=2.7, show.legend=FALSE) +
  scale_color_manual(values=reg_cols, labels=c("module","uninformative","mixed")) +
  labs(title="BioDisc vs each baseline (Wilcoxon signed-rank, BH-corrected)",
       x=expression(Delta*" ROC-AUC  (BioDisc - baseline; median & 95% interval)"), y=NULL, color=NULL) +
  theme_pub() + theme(legend.position="top", panel.grid.major.y=element_line(color="grey93"))
print(p)



