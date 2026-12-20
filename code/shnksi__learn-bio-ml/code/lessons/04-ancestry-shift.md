# When ancestry confounds the predictor

> **Before this:** [Unit 03 · Make a network learn on purpose](#03-training) · **Biology companion:** *Learn Genomics* Part 5 (Ch 26–29), `S5` & `S7` (PCA), and `lab-07` / `lab-08` · **Time:** 3–4 h

Welcome to **Phase 2**. From here onward, every unit runs on real biological data shared directly with *Learn Genomics*. We start with human DNA: **1,163 real human genomes from the 1000 Genomes Project Phase 3** (`data/genotypes_chr22.npz` — 660 African [AFR] and 503 European [EUR] individuals across 256 common genetic variants on chromosome 22).

In *Learn Genomics* Lab 08 you see how mixing two ancestry groups with different disease rates manufactures hundreds of fake GWAS hits even when genetics plays zero role. The exact same trap hits machine learning models trained on biobanks and clinics — except an ML model quietly scores **80%+ accuracy** on a standard random split, then **collapses below 20% (worse than a coin flip!)** the moment it moves to a new hospital or ancestry group.

## What you'll be able to do

- Explain **confounding** and **distribution shift** in plain terms, and why a model trained on a confounded cohort takes shortcuts instead of learning causal biology
- Explain geometrically what **Principal Component Analysis (PCA)** finds in a high-dimensional genotype table (and how it relates to the SVD $X = U \Sigma V^\top$)
- Remove a nuisance direction from a dataset using **orthogonal projection** ($x_\perp = x - (x \cdot v)v$), fit strictly on training humans
- Explain the unavoidable trade-off of projecting out genotype PCs — and why a narrow 1 Mb chromosomal slice spreads ancestry across *several* PCs rather than just PC1

## The core idea

Machine learning models are lazy in a very specific way: **they optimize for whatever pattern predicts the training label most easily, not the pattern that is biologically causal.**

Suppose a trait is genuinely driven by **6 causal DNA variants** on chromosome 22, *and* in your training clinic, 90% of cases happened to come from one ancestry group while 90% of controls came from another (`agreement = 0.9`). You now have two signals sitting inside the 256-SNP input table:
- **The causal signal:** 6 subtle SNPs that actually cause the trait.
- **The shortcut (confounder):** ~200 ancestry-informative SNPs that scream *"which population is this person from?"*

A classifier happily latches onto the loud ancestry shortcut and gets **~81% accuracy** on patients from the *same* clinic (`matched` cohort). Now deploy that exact model to a second clinic where recruitment flips (`shifted` cohort, `agreement = 0.1`): accuracy crashes to **~20%**. The model wasn't predicting disease; it was predicting ancestry!

> **Fixing a shortcut costs matched-cohort accuracy.** Removing ancestry directions stops the model from cheating under shift, but because unsupervised PCA cannot tell pure ancestry apart from causal signal pointing in the same direction, you always trade away some in-distribution score for out-of-distribution robustness.

---

## 1. What PCA actually finds (geometrically)

Picture each person as a point in 256-dimensional space, where each coordinate is their standardized dosage (`0, 1, 2` copies of the alternate allele) at one of the 256 chromosome-22 SNPs.

**Principal Component Analysis (PCA)** rotates your coordinate system to find the directions along which that cloud of people spreads out the widest:
- **PC1** is the single unit-length direction $v_1 \in \mathbb{R}^{256}$ ($\|v_1\|_2 = 1$) along which projected coordinates $X v_1$ have the largest variance.
- **PC2** is the next widest spread perpendicular (orthogonal) to PC1, and so on.

Under the hood, the **Singular Value Decomposition (SVD)** of the training-standardized genotype matrix $X = U \Sigma V^\top$ hands you all those orthonormal axes directly as the rows of $V^\top$, sorted by descending singular values $\sigma_1 \ge \sigma_2 \ge \dots$. The fraction of total genotype variance captured by axis $j$ is:

$$f_j = \frac{\sigma_j^2}{\sum_k \sigma_k^2}$$

### Why PCA is blind to biology vs. confounding

PCA is **unsupervised** — it never sees the disease label $y$. It simply chases whichever combinations of SNPs vary most across people:
- Across an entire genome (with nearby correlated SNPs pruned out), continental ancestry is the biggest source of variation, so **PC1 alone** separates AFR and EUR cleanly.
- Inside a narrow **1 Mb window of chromosome 22**, however, local **linkage disequilibrium (LD) blocks** (*Learn Genomics* Ch 29) — long stretches of SNPs inherited together — create huge local variance that competes with continental ancestry. As a result, ancestry spreads across the top *several* PCs (look at `max_top5_pc_ancestry_correlation` in this lab: around **0.79**!).

## 2. Stripping out nuisance directions by orthogonal projection

Once you have a unit-length axis $v$ that you want to erase from a centered data vector $x$, how do you strip out *only* the piece of $x$ pointing along $v$?

Think of casting a shadow onto the line $v$. The dot product $(x \cdot v)$ measures how far $x$ reaches along $v$, so $(x \cdot v)\, v$ is the exact component of $x$ parallel to $v$. Subtract it:

![Ancestry confounding on chromosome 22 genotypes: a raw classifier splits along genetic PC1 and collapses under ancestry shift, whereas projecting out nuisance PCs forces the model onto the invariant biological axis.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-04-pca-ancestry-shift.svg)

$$x_\perp = x - (x \cdot v)\, v$$

Check with a 2D sanity example: take $x = (3, 4)$ and unit axis $v = (1, 0)$ (the x-axis). Then $x \cdot v = 3$, and $x_\perp = (3, 4) - 3(1, 0) = (0, 4)$. Everything along $v$ vanished ($x_\perp \cdot v = 0$), and everything perpendicular stayed untouched!

To project out the top $k$ orthonormal PCs stacked as rows of $B \in \mathbb{R}^{k \times d}$:

$$X_\perp = X - (X B^\top) B$$

Just like Unit 01's scaling rule, **fit $\mu$, $\sigma$, and $B$ strictly on the 810 training humans**, then apply that frozen projection to the 353 held-out evaluation humans.

## 3. Reading the real trade-off on 1000 Genomes chr22

Watch what happens when you compare a raw classifier against a PC-residualized classifier on the 353 held-out humans:

- **Raw classifier:** Exploits ancestry-informative SNPs to hit **~81%** on the matched cohort, then plunges to **~20%** when ancestry-outcome agreement flips to `0.1`.
- **Removing top 5 PCs (`remove_pcs = 5`):** Strips away most of the ancestry shortcut and rescues shifted accuracy by **~25 percentage points** — while lowering matched-cohort accuracy, because projecting out unsupervised PCs discards any genuine trait variance aligned with those axes.

Notice the direct connection to **polygenic score (PGS) portability** (*Learn Genomics* Ch 53): even with zero clinic-recruitment bias, allele frequencies and LD patterns differ across populations, so genetic predictors trained in one ancestry routinely lose accuracy when deployed in another.

## At the bench

After running the interactive workshop above, verify your orthogonal projection function and inspect the full split in Python:

```sh
python practice/check.py 4
python course.py run 4
```

1. Open `practice/learner.py`, implement `remove_axis`, and check it with `python practice/check.py 4`.
2. Inspect `ancestry_shift` in `bioml/foundations.py` — verify that the 1,163 humans are split with zero person overlap (810 train, 353 evaluation).
3. Before running the workshop, predict the ordering of all four accuracies: `(matched, shifted) × (raw, residualized)`. Then compare `remove_pcs ∈ {1, 5, 10}` across shifted agreements `0.1`, `0.5`, and `0.9`.

## Hand in

1. Draw the causal diagram (DAG) connecting `Ancestry`, `Local LD / 256 SNPs`, `6 Causal SNPs`, `Recruitment Site`, and `Outcome`. Mark which arrow reverses under distribution shift.
2. Tabulate `pc1_variance_fraction`, `max_top5_pc_ancestry_correlation`, and all four accuracies for `remove_pcs ∈ {1, 5, 10}`.
3. Explain why removing only PC1 barely helps on a 1 Mb chr22 slice whereas removing 5 PCs recovers substantial shifted accuracy — connecting directly to LD blocks (*Learn Genomics* Ch 29 and Lab 07).
4. Propose a validation split for a clinical genetic model intended to generalize across ancestries (for example, *PPP2R2B* repeat testing across South Asian vs. European cohorts in SCA12): what unit must be held out, and which subgroup metrics must you report?

<details><summary>Check your reasoning</summary>

PCA chases total feature variance, not confounding. In a narrow 1 Mb slice of chr22, correlated LD haplotypes carry large variance alongside continental ancestry, spreading population structure across PC1–PC5. Projecting out top PCs trades away matched-cohort shortcut accuracy to protect against recruitment shift — and if ancestry and outcome were 100% collinear, no unsupervised transformation could ever separate them without external data or metadata.

</details>
