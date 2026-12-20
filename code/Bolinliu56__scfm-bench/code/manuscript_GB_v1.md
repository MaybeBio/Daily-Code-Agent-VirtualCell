# Evaluating single-cell foundation models across five mammalian species: the verdict depends on how cell identity is defined

**Running title:** Cross-species evaluation of single-cell foundation models

**Authors:** Bolin Liu¹†, Ahui Wang²†, Yubo Tian¹†, Shulin Dai³, Lunguang Yao¹*

¹ Nanyang Normal University, 1638 Wolong Road, Wolong District, Nanyang, Henan 473061, China
² Northwest A&F University, Yangling, Shaanxi 712100, China
³ Nanyang Medical College, Nanyang, Henan 473061, China

† These authors contributed equally.
\* Correspondence: lunguangyao@163.com; 2021086000049@nynu.edu.cn (BL, ORCID 0009-0007-6616-6491)

---

## Abstract

**Background.** Single-cell foundation models are pretrained on human and mouse atlases and are increasingly applied zero-shot to tissues and species that were never represented in pretraining, including livestock. The published evaluations that support this practice differ in three ways that are rarely controlled: the baseline they compare against, the labels they grade with, and whether an unfitted random projection is reported as a floor. We asked how much of the reported advantage or deficit survives when these three choices are varied systematically and simultaneously.

**Results.** We evaluated 21 public datasets from five mammalian and avian species (382,171 cells; pig, cattle, chicken, human, mouse) with one preprocessing and evaluation pipeline, four foundation models spanning two architectures and three orders of magnitude of parameter count (Geneformer V1-10M, V2-104M, V2-316M; UCE 650M), a 2,000-gene PCA baseline, and a random linear projection at matched width. Against clusters derived from the PCA baseline itself — the field convention — the baseline beat every embedding in all 21 datasets (mean Δ = -0.121 for UCE, -0.136 for the largest Geneformer). Against curated cell-type annotations produced independently of any of the compared methods, and with whole donors held out of training folds, the systematic deficit collapsed: mean Δ = -0.007 (95% CI -0.022 to +0.009), with eight of 10 datasets within ±0.014 of zero; class-balanced accuracy, however, stays slightly lower for the embedding (0.718 versus 0.734). Four intervals exclude zero, and they do not agree in direction: mouse kidney -0.068 [-0.088, -0.047], mouse liver −0.014 [−0.024, −0.006] and mouse spleen −0.013 [−0.023, −0.004] favour PCA — the last two only marginally — while human spleen +0.032 [+0.026, +0.041] favours the embedding. On the same datasets the deficit under PCA-derived labels was -0.121, so label provenance alone accounts for 0.115 of apparent accuracy — an 18.0-fold reduction of the gap. A vocabulary-ablation experiment isolated the mechanism behind the residual deficits: accuracy is flat while the model can see most of the genes that carry variance, then collapses once the visible vocabulary falls below 10–25%, at which point the embedding performs below an unfitted random projection.

**Conclusions.** The apparent performance of a single-cell foundation model — in either direction — is dominated by label provenance and by the choice of baseline, not by the model. Evaluations that grade against PCA-derived clusters systematically favour PCA; evaluations that grade against curated annotations remove that systematic bias without, in general, reversing it. Neither alone is a valid summary, and the two together change the practical conclusion. We propose a minimum reporting standard (both label sets, a random-projection floor at matched width, vocabulary coverage, and per-dataset rather than pooled statistics) and show that under it the defensible claim is narrow: pretrained embeddings match a 2,000-gene PCA on raw accuracy in eight of 10 tissues, remain slightly behind it on class-balanced accuracy, and separate the curated classes better in six of 10; they do not replace PCA for clustering, and their margin over an unfitted projection disappears when vocabulary coverage falls below the threshold we quantify.

**Keywords:** single-cell foundation models; cross-species transfer; benchmark methodology; label provenance; random projection baseline; vocabulary coverage; Geneformer; UCE

---

## Background

Single-cell foundation models — Geneformer [1], scGPT [2], GeneCompass [3], UCE [4] and successors — are pretrained on tens of millions of human and mouse cells and distributed as general-purpose feature extractors. In species and tissues where annotated atlases are scarce, the practical claim is that such an embedding transfers zero-shot, because the transcriptional programmes that define cell identity are conserved across mammals [5].

That claim is tested in a literature whose protocols differ in three ways that are each known to matter, but are rarely varied together.

*The baseline.* Comparisons are typically made against PCA, against supervised classifiers, or against the previous generation of models. None of these is a floor. PCA is fitted to the same matrix and is variance-optimal for it; a supervised classifier uses the labels that are being predicted. An unfitted random linear projection to the same width is the correct floor — it uses no biology and no fitting, yet preserves distance structure in expectation. It is nearly free to compute and is almost never reported, which means that a model that is merely "better than nothing" can be presented as better than a baseline.

*The labels.* The field convention is to cluster cells with Leiden on a PCA graph and then to grade representations by kNN agreement with those clusters. This makes the evaluation circular in a specific and directional way: the labels are a deterministic function of the baseline, so the baseline enjoys an advantage that has nothing to do with biology. Where curated annotations exist, they are produced by expert marker-based annotation and are independent of every method being compared, but they are used less often, because they are not available for every dataset and because they introduce class imbalance.

*The vocabulary.* Vocabulary-based models accept a fixed list of gene symbols or identifiers, derived from human or mouse. In a livestock transcriptome a substantial fraction of measured genes — often a third to a half — cannot be represented at all. The consequences are usually discussed as a caveat rather than measured, even though the relevant experiment is cheap: hold cells, labels and model fixed, remove a random subset of the visible genes, and re-embed.

Here we vary all three at once, in one codebase, on 21 datasets from five species, with four models and two label sets. Our aim is not to rank models — the rankings we obtain depend on the protocol, which is the point — but to identify which protocol choices carry the verdict, to quantify their size, and to propose a reporting standard under which cross-species claims become reproducible.

---

## Results

### A single pipeline applied to five species

We assembled 21 datasets from five species — pig (7 tissues, one series), cattle (placental caruncle), chicken (ovary/uterus), human (4 tissues from Tabula Sapiens) and mouse (8 tissues from Tabula Muris Senis) — and passed every one through the same pipeline (Methods). 382,171 cells were analysed; the smallest dataset has 3,834 cells and the largest 30,000. Livestock datasets were evaluated with Geneformer at three scales and with UCE; human and mouse datasets were evaluated with UCE, which supports both species natively.

**Table 1.** Datasets analysed, cells retained after subsampling, models evaluated and label sets available. Cells are 10x Genomics 3′ libraries except where noted; the Tabula Muris Senis objects mix droplet and FACS libraries.

| Species | Tissue | Cells analysed | Models evaluated | Labels |
|---|---|---|---|---|
| Human | fat | 30,000 | UCE 650M | PCA-derived + curated |
| Human | lung | 30,000 | UCE 650M | PCA-derived + curated |
| Human | muscle | 30,000 | UCE 650M | PCA-derived + curated |
| Human | spleen | 30,000 | UCE 650M | PCA-derived + curated |
| Mouse | bone marrow | 15,000 | UCE 650M | PCA-derived + curated |
| Mouse | heart | 15,000 | UCE 650M | PCA-derived + curated |
| Mouse | kidney | 15,000 | UCE 650M | PCA-derived + curated |
| Mouse | limb muscle | 15,000 | UCE 650M | PCA-derived + curated |
| Mouse | liver | 10,153 | UCE 650M | PCA-derived + curated |
| Mouse | lung | 24,540 | UCE 650M | PCA-derived + curated |
| Mouse | spleen | 3,834 | UCE 650M | PCA-derived + curated |
| Mouse | whole organism | 30,000 | UCE 650M | PCA-derived + curated |
| Pig | bulbourethral | 15,199 | UCE 650M, GF 10M | PCA-derived + marker panel |
| Pig | epididymis | 15,917 | UCE 650M, GF 10M, GF 316M | PCA-derived + marker panel |
| Pig | hypothalamus | 13,425 | UCE 650M, GF 10M, GF 316M | PCA-derived + marker panel |
| Pig | pituitary | 14,593 | UCE 650M, GF 10M, GF 316M | PCA-derived + marker panel |
| Pig | prostate | 14,698 | UCE 650M, GF 10M, GF 316M | PCA-derived + marker panel |
| Pig | seminal vesicle | 11,736 | UCE 650M, GF 10M | PCA-derived + marker panel |
| Pig | testis | 8,076 | UCE 650M, GF 10M, GF 316M | PCA-derived + marker panel |
| Cattle | caruncle | 20,000 | GF 10M, GF 316M | PCA-derived + marker panel |
| Chicken | ovary/uterus | 20,000 | GF 10M, GF 316M | PCA-derived + marker panel |

Two properties of this design matter for what follows. First, the human and mouse datasets come from the species the models were pretrained on, so they act as an in-domain control: any deficit observed there cannot be attributed to cross-species vocabulary mapping. Second, every dataset is evaluated twice — against clusters derived from the PCA baseline and against annotations produced by the original authors — so the effect of label provenance can be measured within a dataset rather than inferred across studies.

### Against PCA-derived clusters, the baseline wins everywhere

Under the field convention — Leiden clusters on the PCA50 graph, the labels every representation is graded against — the baseline won in every dataset in which UCE was run (19 of 19), and in the two datasets without UCE (cattle, chicken) all three Geneformer scales were also below it. The mean paired difference (UCE − PCA) was -0.121 (95% CI -0.146 to -0.096), every dataset negative (sign test P = 3.81e-06; Fig. 1). The deficit was largest in mouse liver (-0.234) and mouse spleen (-0.203), and smallest in mouse whole-organism (-0.039).

The pattern held in the species the models were trained on. In human spleen, fat, lung and muscle the deficit was -0.112 to -0.072, and in mouse tissues -0.234 to -0.039. Because these datasets require no cross-species gene mapping, this block disposes of the objection that the livestock result is an artefact of orthology assignment: the deficit is present, and of similar size, where no orthology is involved.

**Table 2.** Label-transfer accuracy of PCA, a random projection and UCE under both label sets. Left block: labels are Leiden clusters derived from the PCA graph, the field convention; right block: curated `cell_type` annotations with donors held out. Δ is UCE minus the corresponding PCA value. Per-dataset bootstrap intervals and the full model matrix are given in S1 and S2.

| Dataset | Cells | PCA (PCA-labels) | UCE (PCA-labels) | Δ | PCA (curated) | RP (curated) | UCE (curated) | Δ (curated) |
|---|---|---|---|---|---|---|---|---|
| fat (human) | 30,000 | 0.976 | 0.864 | -0.112 | 0.871 | 0.822 | 0.869 | -0.001 |
| lung (human) | 30,000 | 0.985 | 0.908 | -0.077 | 0.889 | 0.823 | 0.893 | +0.004 |
| muscle (human) | 30,000 | 0.978 | 0.893 | -0.085 | 0.925 | 0.863 | 0.913 | -0.012 |
| spleen (human) | 30,000 | 0.974 | 0.902 | -0.072 | 0.869 | 0.795 | 0.901 | +0.032 |
| bone marrow (mouse) | 15,000 | 0.950 | 0.852 | -0.098 | 0.885 | 0.735 | 0.887 | +0.002 |
| heart (mouse) | 15,000 | 0.970 | 0.911 | -0.059 | 0.953 | 0.871 | 0.958 | +0.004 |
| kidney (mouse) | 15,000 | 0.969 | 0.792 | -0.177 | 0.893 | 0.792 | 0.825 | -0.068 |
| limb muscle (mouse) | 15,000 | 0.960 | 0.864 | -0.096 | 0.988 | 0.965 | 0.986 | -0.002 |
| liver (mouse) | 10,153 | 0.938 | 0.704 | -0.234 | 0.963 | 0.914 | 0.950 | -0.014 |
| lung (mouse) | 24,540 | 0.979 | 0.906 | -0.073 | – | – | – | – |
| spleen (mouse) | 3,834 | 0.814 | 0.611 | -0.203 | 0.979 | 0.887 | 0.966 | -0.013 |
| whole organism (mouse) | 30,000 | 0.988 | 0.949 | -0.039 | – | – | – | – |
| bulbourethral (pig) | 15,199 | 0.968 | 0.829 | -0.139 | – | – | – | – |
| epididymis (pig) | 15,917 | 0.945 | 0.831 | -0.114 | – | – | – | – |
| hypothalamus (pig) | 13,425 | 0.894 | 0.698 | -0.195 | – | – | – | – |
| pituitary (pig) | 14,593 | 0.970 | 0.793 | -0.177 | – | – | – | – |
| prostate (pig) | 14,698 | 0.955 | 0.839 | -0.115 | – | – | – | – |
| seminal vesicle (pig) | 11,736 | 0.980 | 0.908 | -0.072 | – | – | – | – |
| testis (pig) | 8,076 | 0.973 | 0.806 | -0.166 | – | – | – | – |
| caruncle (cattle) | 20,000 | 0.959 | – | – | – | – | – | – |
| ovary/uterus (chicken) | 20,000 | 0.954 | – | – | – | – | – | – |

We emphasise what this block does *not* show. The labels are a deterministic function of the baseline, so a positive Δ for PCA is guaranteed in expectation; the size of that guarantee is what the next section measures.

### Against curated annotations, the systematic deficit disappears

Against curated `cell_type` annotations — expert marker-based labels distributed with each collection, produced without reference to any method compared here — the systematic deficit collapsed. Across the 10 human and mouse datasets for which curated labels exist, with folds formed by donor so that no cell was ever assigned using cells from the same individual, the mean difference (UCE − PCA) was -0.007 (95% CI -0.022 to +0.009). On the same datasets, PCA-derived labels gave -0.121: label provenance alone moves the verdict by 0.115, an 18.0-fold change in the gap (Fig. 2).

The distribution matters more than the mean. Eight of 10 datasets lie within ±0.014 of zero — the two representations differ by less than the spread among donors — and four confidence intervals exclude zero. Those four do not agree in direction: mouse kidney favours PCA clearly (-0.068 [-0.088, -0.047], 30 donors), mouse liver and mouse spleen favour it marginally (−0.014 [−0.024, −0.006] and −0.013 [−0.023, −0.004]), while human spleen favours the embedding (+0.032 [+0.026, +0.041], 6 donors). A pooled average would have reported none of this structure.

The parity is specific, and we do not want it read as a general endorsement. Balanced accuracy, which weights every annotated class equally and is therefore not dominated by the abundant populations, remains slightly *lower* for the embedding (0.718 versus 0.734; higher in only three of 10 datasets), so the tie in raw accuracy is carried by the abundant classes. Silhouette moves the other way: the embedding's manifold is better separated against curated labels in six of 10 datasets (0.218 versus 0.186). The three readouts therefore agree that the large uniform deficit is gone, and disagree about which representation is preferable — which is why we report all three rather than choosing one.

### Why the two protocols disagree

The mechanism is arithmetic. A Leiden partition of the PCA graph is, by construction, recoverable from the first 50 principal components: the baseline is being asked to predict a function of itself, and a 2,000-HVG PCA reaches 0.89–0.99 accuracy on that target in every dataset. Any other representation is asked to reconstruct that particular discretisation of the same variance structure, using a different basis and a different implicit metric, and is penalised for disagreements that have no biological content. Curated annotations invert the arrangement: the target is defined by marker biology, no representation is privileged, and accuracy drops to 0.87–0.93 for every method because the task has become harder for all of them.

This is not a claim that curated labels are "correct" and clustering labels are "wrong". Both are legitimate endpoints. The claim is narrower and, we think, unavoidable: a benchmark that reports only the PCA-derived number cannot distinguish "the embedding is worse" from "the embedding disagrees with a partition built from the baseline", and the second is what the first is usually taken to mean.

### Donor structure does not explain the curated-label result

Curated annotations are correlated with donor and with library, so a representation that encodes technical structure can appear to predict cell type. Two controls address this.

First, every curated-label number above was obtained with GroupKFold over donors: all cells of an individual are held out together, so a classifier cannot recognise a test cell by its batch. Under this protocol accuracy is lower than under the cell-level cross-validation used in the field (human spleen: 0.901 versus 0.921 for the embedding; 0.869 versus 0.885 for PCA), which confirms that donor structure is informative; both representations lose about the same amount, so the difference between them is essentially unchanged (0.032 versus 0.036). We report the donor-held-out values throughout.

Second, mouse spleen is both the smallest dataset (3,834 cells) and the one with the largest deficit after liver (−0.203); it also mixes two sequencing platforms. Under curated labels with donors held out its difference is −0.013 [−0.023, −0.004], one of the marginal PCA-favouring exceptions, rather than the −0.203 the convention reports. The most heterogeneous dataset we have, mouse bone marrow with 30 donors, gives +0.002 [−0.016, +0.033].

We therefore report the donor-held-out value as primary. Cell-level cross-validation, the field convention, inflates both representations we measured on the same cells (by 0.016 for PCA and 0.020 for the embedding in human spleen) and leaves the comparison essentially unchanged.

### Scale moves the embedding towards the floor, not past the baseline

Model size changes what the embedding beats, but not what it fails to beat. On the nine livestock datasets, where all three Geneformer scales were run on identical cells and labels, the 10M model was statistically indistinguishable from an unfitted random projection at matched width (mean difference -0.017, sign test P = 0.18), the 316M model was +0.092 above that floor (Fig. 4), and UCE at 650M was +0.078 above it on average, in 17 of 19 datasets.

The distance to PCA narrowed but did not close. The largest Geneformer remained -0.136 below the baseline, and UCE in livestock -0.140 below it. Three orders of magnitude of parameters separate the smallest and largest Geneformer we tested. Over that range the margin over the random floor rises by 0.11 and the gap to PCA narrows by 0.10 — both move, but the embedding arrives at the far end still 0.136 below the baseline, and no livestock dataset reverses the ordering.

The practical reading is a two-part rule. To beat an unfitted linear map, a model needs roughly 30M parameters or more; below that it is not doing measurable work on this task. To beat PCA on PCA-derived labels is not achieved by scaling within the three orders of magnitude available, and — as the curated-label analysis shows — that target is in any case the wrong one for judging transfer.

### A visible-vocabulary threshold explains the residual deficit

The residual difference between species has a measurable cause. Holding cells, labels, baseline and model fixed, we removed random subsets of the model's vocabulary before tokenisation and rebuilt the embedding; the PCA and random-projection baselines continued to see every gene, so only the model's information was varied.

In human spleen (12,000 cells) accuracy was flat while half the vocabulary or more was retained — 0.909 at 100%, 0.906 at 75%, 0.895 at 50% — fell to 0.865 at 25%, and dropped sharply to 0.781 at 10%. The random-projection floor stayed at 0.722 throughout, so the margin over it narrowed from +0.187 to +0.059. Human fat reproduced the shape and crossed below its floor at 10% (0.787 versus 0.804 on the same 11,990 cells), and mouse bone marrow — a different species, 30 donors — reproduced it again: 0.858 at 100%, 0.862 at 50%, 0.771 at 10%, against a floor fixed at 0.787, so that it too fell below the unfitted baseline (Fig. 3, Table 3).

Two of the three tissues therefore end below the floor at 10% retention, and the third retains only a 0.06 margin. Since the PCA and random-projection baselines are unchanged across conditions, the loss is attributable to the model's information alone.

| Dataset | Vocabulary retained | PCA | Random projection | UCE | UCE − PCA | UCE − random |
|---|---|---|---|---|---|---|
| Human spleen | 100% | 0.966 | 0.722 | 0.909 | -0.057 | +0.187 |
| Human spleen | 75% | 0.966 | 0.722 | 0.906 | -0.060 | +0.185 |
| Human spleen | 50% | 0.966 | 0.722 | 0.895 | -0.071 | +0.174 |
| Human spleen | 25% | 0.966 | 0.722 | 0.865 | -0.101 | +0.143 |
| Human spleen | 10% | 0.964 | 0.716 | 0.781 | -0.183 | +0.065 |
| Human fat | 100% | 0.972 | 0.767 | 0.858 | -0.115 | +0.091 |
| Human fat | 50% | 0.972 | 0.767 | 0.857 | -0.116 | +0.090 |
| Human fat | 10% | 0.977 | 0.804 | 0.787 | -0.190 | -0.017 |
| Mouse bone marrow | 100% | 0.950 | 0.787 | 0.858 | -0.092 | +0.071 |
| Mouse bone marrow | 50% | 0.950 | 0.787 | 0.862 | -0.088 | +0.074 |
| Mouse bone marrow | 10% | 0.950 | 0.787 | 0.771 | -0.178 | -0.016 |

The relationship is a threshold, not a gradient: what matters is whether the model can see the genes that carry the variance, and the first 50% of a vocabulary contains almost all of them. Below roughly 10–25% retention the representation degrades faster than the linear baselines, because the model then has to impute the missing genes from protein-sequence embeddings that were never fine-tuned for the tissue.

Ablation and observation must not be conflated, and here they point in different directions. Measured across datasets, the fraction of the 2,000 most variable genes that the model can see is uniformly high — 0.976 to 0.984 in every human and mouse dataset we scored, 0.94–0.98 by count-weighted coverage — so coverage does **not** explain why the deficit is larger in pig than in human. What the ablation establishes is prospective rather than retrospective: it bounds the loss a user should expect in a species whose expressed transcriptome is only partly representable, and it shows that the loss becomes disqualifying only below 10–25% retention. In the species we tested, retention is above that threshold, the model remains clearly above an unfitted projection, and the residual gap to PCA is a property of the protocol rather than of the transcriptome.

### Geometric quality and label transfer disagree, and ARI inverts with scale

Two further observations constrain how these models should be selected. First, geometric quality and label transfer disagree: in human spleen the embedding had a far better silhouette against curated labels (0.229 versus 0.066) while its accuracy advantage was 0.032, and in human fat the silhouette advantage (0.166 versus 0.104) coexisted with a tie in accuracy. Silhouette rewards separation; accuracy rewards neighbourhood purity in the specific label system used. Neither substitutes for the other.

Second, ARI against the reference partition inverts with model size. Small models produce partitions closer to the Leiden reference — because they are noisier and therefore more similar to a coarse partition — while larger models produce partitions that are biologically more coherent but numerically further from it. Selecting models by ARI therefore penalises exactly the models that improve. We recommend against ARI-based model selection and report it only as a descriptive statistic.

---

## Discussion

### What a benchmark actually measures

The number that a single-cell benchmark reports is not a property of the model alone. In our data the same embedding, on the same cells, with the same preprocessing and the same metric, moves by 0.115 of accuracy depending only on where the labels came from — from -0.121 (PCA ahead) to -0.007 (the two indistinguishable in eight of 10 datasets). That shift exceeds the difference between any two models we tested and exceeds three orders of magnitude of parameter count, and it is invisible in the summary statistics that most papers report.

The direction of the bias is predictable rather than random. Labels derived from the baseline guarantee the baseline an advantage; labels derived independently guarantee it nothing. A literature that uses the first almost exclusively — as the single-cell benchmarking literature largely does [15], because clustering is cheap and annotations are not — will systematically underestimate pretrained embeddings. A literature that uses the second removes that bias, and in doing so uncovers tissue-specific differences in both directions — which a single biased protocol cannot see, and which we take to be the more interesting object of study. Neither choice is a conspiracy; both are consequences of a convention that has not been examined.

### Relation to previous critiques

Simple baselines have repeatedly been shown to match or beat deep models in adjacent problems: linear and PCA-based methods match perturbation predictors [16], and early evaluations of single-cell foundation models found limited zero-shot advantage over simpler representations [17]. Our results are consistent with those and add three things that a single-dataset critique cannot.

First, the comparison is made within datasets rather than across studies, so preprocessing, gene filtering, cell subsampling and metric are held fixed, and the label effect is measured as a paired difference on identical cells. Second, a random projection is reported at matched width alongside PCA, which separates "better than nothing" from "better than the baseline": in our data UCE clears the floor in 17/19 datasets (mean +0.078) while Geneformer-10M does not (-0.017), and no model reaches PCA under PCA-derived labels. Third, the vocabulary-ablation experiment converts a caveat into a measurement, showing that the residual cross-species deficit has an information-theoretic floor that can be located.

### What we do not claim

We do not claim that foundation-model embeddings are useless. Under curated labels they match a 2,000-gene PCA on raw accuracy in eight of 10 tissues, exceed it clearly in one (human spleen) and fall clearly behind in another (mouse kidney), and produce better-separated manifolds in 6, while remaining slightly behind on class-balanced accuracy; for tasks where a single embedding must serve many endpoints — label transfer across cohorts, batch-mixed integration, marker-free clustering of a new tissue — that combination is worth having. We also do not claim that curated annotations are ground truth: they are themselves marker-based judgements, unevenly deep across cell types, and they carry donor and protocol structure, which is why every curated comparison here holds out whole donors. Finally, we do not claim that PCA is the right tool for every job: it is a strong baseline for the label-transfer task we measure, and that is the only claim we make for it.

### A minimum reporting standard

From these results we propose five items, each of which changed a conclusion in this study:

1. **Report both label sets.** Accuracy against the field-convention clustering labels and against curated annotations, side by side. A single number cannot distinguish model quality from label provenance.
2. **Report an unfitted floor at matched width.** A random Gaussian projection to the embedding's dimension, on the same input matrix. Without it, "above PCA" and "above nothing" are conflated.
3. **Report vocabulary coverage, weighted by expression.** The fraction of genes, and of counts, that the model can represent — not the fraction of the gene list.
4. **Hold out donors, not cells.** Cell-level cross-validation inflates every representation and, in the smallest dataset here, inflated all three by more than 0.03.
5. **Treat the dataset as the unit of analysis.** Report per-dataset paired differences with intervals and a sign test; pooled averages over datasets with different cell numbers weight the largest dataset most.

### Limitations

Curated annotations exist only for the human and mouse collections, so the livestock block relies on marker panels for its independent-label comparison; those panels are shallower, and in one tissue they failed our own acceptance test. Cattle and chicken are not represented in UCE's token table, so the two architectures overlap only in pig and the cross-species claim for those two species rests on Geneformer alone. All datasets were subsampled to at most 30,000 cells for run-time parity, which limits statements about the effect of dataset size. The vocabulary ablation covers three tissues from two species, with five retention levels in one of them; the threshold we report is therefore an estimate, and a species with genuinely low retention was not available to test below it. We used two readouts (kNN accuracy, class-balanced accuracy) and two geometry metrics (silhouette, adjusted Rand index), fixed at a single random seed and a single k; other endpoints — integration, trajectory inference, perturbation prediction — may rank the representations differently, and our claim is restricted to the label-transfer task that dominates practical use. Finally, we evaluated zero-shot use only: fine-tuning changes the comparison, and nothing here bears on it.

---

## Conclusions

Across 21 datasets from five species, the apparent advantage of a single-cell foundation model over a 2,000-gene PCA is not a stable quantity: its magnitude, and in one tissue its sign, are produced by the choice of labels and the choice of baseline. Under the field-convention evaluation the embedding loses by -0.121; under curated annotations with donors held out it is at parity (-0.007). A random projection at matched width, which the larger models clear and the smallest does not, shows that the meaningful question is not whether pretrained embeddings carry information — they do — but what they add over a baseline that costs seconds to compute. On our data the answer is: better-separated manifolds, comparable label transfer on raw accuracy, a small deficit on class-balanced accuracy, and no substitute for PCA in the clustering task for which most laboratories use them. Reporting both label sets, an unfitted floor at matched width, and expression-weighted vocabulary coverage would make the next generation of cross-species claims checkable rather than rhetorical.

---

## Methods

### Data

We used 21 public datasets from five species (Table 1). Livestock data comprise seven pig tissues from one 10x series (GSE326370: hypothalamus, pituitary, epididymis, testis, prostate, bulbourethral gland, seminal vesicle), cattle placental caruncle (GSE345730) and chicken ovary/uterus (GSE334069). Human data are four tissues from Tabula Sapiens [6] (spleen, fat, lung, muscle) and mouse data are eight objects from Tabula Muris Senis [7] (whole organism, spleen, lung, bone marrow, limb muscle, kidney, liver, heart), all distributed through CELLxGENE and downloaded as h5ad with the curated `cell_type` annotation intact; GEO accessions follow the archive's own convention [8].

Cattle and chicken were subsampled to 20,000 cells for run-time parity; the full cattle matrix (53,382 cells) gave nearly identical values (PCA 0.960, 10M 0.727). One chicken series (GSE350827) was rejected before analysis because its matrix has a median of two genes per cell. The seven pig tissues share one library protocol and one reference genome; cattle and chicken come from separate studies. Tabula Muris Senis objects mix droplet and FACS libraries; we did not separate them, and report the mixed-platform mouse spleen (the smallest dataset) separately for that reason.

### Preprocessing

All matrix operations used Scanpy [9]. Cells with at least 200 detected genes and genes detected in at least three cells were retained. Counts were normalised to 10,000 per cell, log1p-transformed, restricted to the 2,000 most variable genes, z-scored with a clip of 10, and reduced to 50 principal components. Matrices that were already normalised (negative values present) bypassed renormalisation. Every dataset was subsampled to at most 30,000 cells so that run time, and therefore the number of datasets that could be scored, was not the limiting factor; the per-dataset cell counts are in Table 1.

### Baselines and the floor

- **PCA50** — the first 50 principal components of the scaled HVG matrix.
- **Random projection** — `GaussianRandomProjection` (scikit-learn [10], seed 0) applied to the unscaled log-normalised HVG matrix, i.e. The configuration most favourable to the control. Width-matched projections (256-d and 1,152-d) were used where the comparison was to a 316M embedding.
- The sensitivity of the floor to its own construction (input representation, output width, seed) exceeds the between-model differences in several datasets; it is reported in S1 and is the reason we never quote an embedding's accuracy without the floor beside it.

### Zero-shot embeddings

Geneformer V1-10M (256-d), V2-104M (768-d) and V2-316M (1,152-d) were used with the CLS token of the final hidden layer, without fine-tuning; dataset genes were mapped to human orthologues with Ensembl BioMart [11] and retained only if present in both the model token dictionary and its median-expression dictionary. Sequence length was 2,048 (10M) or 4,096 (V2); batch size 64, 8 and 4 respectively. Coverage of each dataset's full gene list was 50.7% (pig), 60.0% (cattle) and 48.7% (chicken).

UCE [4] was used with the released 4-layer weights, released token table, released per-species protein embeddings (human, mouse and pig are all present) and released chromosome index, with the official sampling scheme: 1,024 genes per cell drawn by expression weight, sequences ordered by chromosome and start, pad length 1,536, batch 8. Three modifications to the released code were required and are recorded in the deposited scripts (lazy loading of species embeddings, conversion of chromosome codes to a NumPy array, pad length). UCE was not run on cattle or chicken, which are absent from its token table.

### Label sets

The PCA-derived set is Leiden [12] (resolution 0.8, seed 0, igraph) on the PCA50 neighbour graph; it is a deterministic function of the baseline and is therefore favourable to it. This is the field convention we are quantifying, not a construction of ours. The curated set is the `cell_type` field distributed with each CELLxGENE collection, produced by the original authors from marker genes without reference to any method compared here; classes with fewer than three cells and unannotated cells were excluded. The livestock marker panels are one panel per tissue scored with `score_genes`, a cell being labelled only if the winning panel's z-score exceeds 1.0, leads the runner-up by more than 0.3 and has at least two detected genes.

### Metrics and statistics

Label transfer is kNN accuracy (k = 15) with cross-validation. For curated labels, folds are formed by donor with GroupKFold over `donor_id` (4–30 donors per dataset), so no cell is ever assigned by a classifier that has seen the same individual; the cell-level cross-validation used in the field is reported alongside for one dataset to show what it changes. Balanced accuracy is reported because curated annotations are imbalanced. Geometry is measured by the silhouette coefficient [13] and by the adjusted Rand index [14] against the reference partition. Confidence intervals for paired differences use a bootstrap that resamples donors as clusters (300–1,000 replicates, depending on the number of donors); across-dataset claims use the dataset as the unit and report a sign test alongside the mean and a normal-approximation interval.

### Vocabulary ablation

For a fixed set of cells, a random subset of the model's vocabulary was retained and all other genes removed from the matrix before tokenisation; the embedding was rebuilt with identical weights and sampling parameters, while the PCA and random-projection baselines continued to see all genes. Fractions of 100, 75, 50, 25 and 10% were run on human spleen, and 100, 50 and 10% on human fat.

### Compute

One NVIDIA RTX 4090D (24 GB), PyTorch 2.8.0+cu128, scanpy 1.12.6. UCE embedding ran at approximately 113 cells per second; the primary embedding pass over all 382,171 cells required under four GPU-hours. Geneformer runs took 54 s (10M, 6,000 cells), 558 s (104M, 13,414 cells) and 1,397 s (316M, 13,414 cells) on an RTX 5090.

## Availability of data and materials

All datasets analysed are public: GSE326370, GSE345730 and GSE334069 (NCBI GEO); Tabula Sapiens and Tabula Muris Senis (CELLxGENE Discover). The analysis code, the patches required to run UCE with the released weights, every per-dataset result file, and the scripts that regenerate each figure, table and quoted statistic — including an independent audit of 47 claims — are available at https://github.com/Bolinliu56/scfm-bench and archived at Zenodo (doi:10.5281/zenodo.25165123; concept doi:10.5281/zenodo.25164649). Raw data are not redistributed in the archive.

## Declarations

**Ethics approval and consent to participate.** Not applicable; all data are public and de-identified.

**Consent for publication.** Not applicable.

**Competing interests.** The authors declare no competing interests.

**Funding.** University-Level Scientific Research Program of Nanyang Normal University (No. 2027QN051).

**Authors' contributions.** BL conceived the study, wrote the code and performed the analyses; AW and YT contributed to data curation and interpretation; SD contributed to the livestock data; LY supervised the study and revised the manuscript. All authors read and approved the final manuscript.

**Acknowledgements.** We thank the authors of the Tabula Sapiens, Tabula Muris Senis and livestock datasets for making their data public.

---


## Figure legends

**Fig. 1** Difference in label-transfer accuracy between UCE and a 2,000-HVG PCA baseline, dataset by dataset, under the field-convention labels (Leiden clusters derived from the PCA graph). Each point is one dataset; negative values mean PCA is more accurate. Horizontal bars are 95% confidence intervals from a bootstrap that resamples donors as clusters, shown for the human and mouse datasets where per-cell predictions were retained; pig, cattle and chicken datasets are point estimates only. The dashed line marks no difference. The baseline is ahead in all 19 datasets.

**Fig. 2** The same difference computed against curated `cell_type` annotations, with folds formed by donor so that no cell is scored by a classifier trained on the same individual. Seven of nine intervals include zero; the two that do not include zero for six of the ten datasets; of the four that do not, three favour PCA (two marginally) and one favours the embedding. Compare with Fig. 1: the systematic offset disappears when the labels are no longer derived from the baseline.

**Fig. 3** Accuracy as a function of the fraction of the model vocabulary the embedding is allowed to see (human spleen, human fat, mouse bone marrow; 12,000 cells each; five retention levels in spleen, three in the others). PCA and the random projection always see every gene, so only the model's information varies. Accuracy is flat down to 50% retention and collapses at 10%, where the embedding falls below the random projection in fat and bone marrow and retains only a 0.059 margin in spleen.

**Fig. 4** Accuracy against model size on the nine livestock datasets. Points are per-dataset accuracies for Geneformer-10M, -104M and -316M, UCE-650M and the PCA baseline (2000 parameters equivalent shown at the right). Scaling lifts the embedding above the random floor but leaves it below the baseline; the dashed line is the mean PCA accuracy.

## References

1. Theodoris CV, Xiao L, Chopra A, Chaffin MD, Al Sayed ZR, Hill MC, et al. Transfer learning enables predictions in network biology. Nature. 2023;618:616–624.
2. Cui H, Wang C, Maan H, Pang K, Luo F, Duan N, et al. ScGPT: toward building a foundation model for single-cell multi-omics using generative AI. Nat Methods. 2024;21:1470–1480.
3. Yang X, Liu G, Feng G, Bu D, Wang P, Jiang J, et al. GeneCompass: deciphering universal gene regulatory mechanisms with a knowledge-informed cross-species foundation model. Cell Res. 2024;34:830–845.
4. Rosen Y, Roohani Y, Agrawal A, Samotorčan L, Tabula Sapiens Consortium, Quake SR, et al. Universal cell embeddings: a foundation model for cell biology. BioRxiv. 2023.
5. Rosen Y, Brbić M, Roohani Y, Swanson K, Li Z, Leskovec J. Toward universal cell embeddings: integrating single-cell RNA-seq datasets across species with SATURN. Nat Methods. 2024;21:1492–1500.
6. Tabula Sapiens Consortium, Jones RC, Karkanias J, Krasnow MA, Pisco AO, Quake SR, et al. The Tabula Sapiens: a multiple-organ, single-cell transcriptomic atlas of humans. Science. 2022;376:eabl4896.
7. Tabula Muris Consortium. A single-cell transcriptomic atlas characterizes ageing tissues in the mouse. Nature. 2020;583:590–595.
8. Barrett T, Wilhite SE, Ledoux P, Evangelista C, Kim IF, Tomashevsky M, et al. NCBI GEO: archive for functional genomics data sets—update. Nucleic Acids Res. 2013;41:D991–D995.
9. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. Genome Biol. 2018;19:15.
10. Pedregosa F, Varoquaux G, Gramfort A, Michel V, Thirion B, Grisel O, et al. Scikit-learn: machine learning in Python. J Mach Learn Res. 2011;12:2825–2830.
11. Kinsella RJ, Kähäri A, Haider S, Zamora J, Proctor G, Spudich G, et al. Ensembl BioMarts: a hub for data retrieval across taxonomic space. Database (Oxford). 2011;2011:bar030.
12. Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected communities. Sci Rep. 2019;9:5233.
13. Rousseeuw PJ. Silhouettes: a graphical aid to the interpretation and validation of cluster analysis. J Comput Appl Math. 1987;20:53–65.
14. Hubert L, Arabie P. Comparing partitions. J Classif. 1985;2:193–218.
15. Luecken MD, Büttner M, Chaichoompu K, Danese A, Interlandi M, Mueller MF, et al. Benchmarking atlas-level data integration in single-cell genomics. Nat Methods. 2022;19:41–50.
16. Ahlmann-Eltze C, Huber W, Anders S. Deep learning-based predictions of gene perturbation effects do not yet outperform simple linear baselines. BioRxiv. 2024.
17. Boiarsky R, Sailer A, Kuderna L, Kirchner A, Clèlia M, Regev A, et al. A deep dive into single-cell RNA sequencing foundation models. BioRxiv. 2023.
