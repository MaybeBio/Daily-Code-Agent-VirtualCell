setwd("/Users/komlanatitey/Documents/CWRU/Biodisc_implementation")
getwd()

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })

## ---- file path (matched to your uploaded filename) ----
f6_path <- "data/synthetic_data/fig5_sweeps.csv"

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
stopifnot(file.exists(f6_path))
f6 <- read.csv(f6_path, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(nrow(f6) > 0)

f6 <- f6 |> mutate(method=factor(method, levels=method_levels),
                   sweep=factor(sweep, levels=c("effect size","sample size","network informativeness"),
                                labels=c("a  Statistical power","b  Sample-size scaling","c  Network dependence")))
xlabs <- c("a  Statistical power"="effect size (mean shift)", "b  Sample-size scaling"="samples (n)",
           "c  Network dependence"="network informativeness")
panel6 <- function(sw) { d <- filter(f6, sweep==sw)
ggplot(d, aes(x, auc_mean, color=method)) +
  geom_line(aes(linewidth=method=="BioDisc")) + geom_point(size=1.1) +
  scale_linewidth_manual(values=c(`TRUE`=1.2,`FALSE`=0.55), guide="none") +
  scale_color_manual(values=method_cols, breaks=method_levels) +
  coord_cartesian(ylim=c(0.45,1.0)) + labs(title=sw, x=xlabs[[as.character(sw)]], y="ROC-AUC") + theme_pub() }
lv <- levels(f6$sweep)
p <- (panel6(lv[1]) + panel6(lv[2]) + panel6(lv[3])) + plot_layout(guides="collect") & theme(legend.position="right")
print(p)

