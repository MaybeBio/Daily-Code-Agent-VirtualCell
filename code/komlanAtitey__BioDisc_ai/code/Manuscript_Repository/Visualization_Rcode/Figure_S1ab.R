setwd("/Users/komlanatitey/Documents/CWRU/Biodisc_implementation")
getwd()

suppressPackageStartupMessages({library(ggplot2);
                                library(dplyr);
                                library(patchwork)})

## ---- file paths (matched to your uploaded filenames) ----
f2a_path <- "data/synthetic_data/fig1a_rank_agreement.csv"
f2b_path <- "data/synthetic_data/fig1b_coverage.csv"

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
stopifnot(file.exists(f2a_path), file.exists(f2b_path))
f2a <- read.csv(f2a_path, stringsAsFactors = FALSE, check.names = FALSE)
f2b <- read.csv(f2b_path, stringsAsFactors = FALSE, check.names = FALSE)

## ---- panel a: rank-aggregation agreement heatmap ----
lev <- unique(f2a$method_i)
f2a <- f2a |> mutate(method_i=factor(method_i,levels=lev), method_j=factor(method_j,levels=rev(lev)))
mean_offdiag <- with(f2a, mean(rho[as.character(method_i) != as.character(method_j)]))
p2a <- ggplot(f2a, aes(method_i, method_j, fill=rho)) +
  geom_tile(color="white", linewidth=0.6) +
  geom_text(aes(label=sprintf("%.2f",rho), color=rho>0.6), size=3, show.legend=FALSE) +
  scale_color_manual(values=c(`TRUE`="white",`FALSE`="black")) +
  scale_fill_gradientn(colours=c("#FFFFCC","#A1DAB4","#41B6C4","#225EA8"), limits=c(0,1), name=expression(rho)) +
  coord_equal() +
  labs(title=expression(bold("a")*"  Rank-aggregation agreement"),
       subtitle=sprintf("Spearman rho; mean off-diagonal = %.2f", mean_offdiag), x=NULL, y=NULL) +
  theme_pub() + theme(axis.line=element_blank(), axis.ticks=element_blank(),
                      axis.text.x=element_text(angle=25, hjust=1))

## ---- panel b: output coverage across diseases ----
f2b <- f2b |> mutate(disease=recode(disease,
                                    "Alzheimer's disease"="Alzheimer's","Parkinson's disease"="Parkinson's",
                                    "Amyotrophic lateral sclerosis"="ALS","Multiple sclerosis"="MS","Huntington's disease"="Huntington's"),
                     output_type=factor(output_type,levels=c("mechanisms","biomarkers","candidates","hypotheses")),
                     disease=factor(disease,levels=c("Alzheimer's","Parkinson's","ALS","MS","Huntington's")))
p2b <- ggplot(f2b, aes(disease, count, fill=output_type)) +
  geom_col(position=position_dodge(width=0.8), width=0.72) +
  scale_fill_manual(values=c(mechanisms=unname(OI["sky"]), biomarkers=unname(OI["green"]),
                             candidates=unname(OI["vermilion"]), hypotheses=unname(OI["purple"]))) +
  labs(title=expression(bold("b")*"  Output coverage across diseases"), x=NULL, y="count") +
  theme_pub() + theme(axis.text.x=element_text(angle=15, hjust=1), legend.position="top")

p <- p2a + p2b + plot_layout(widths=c(1,1.15))
print(p)

p2a
p2b



