# The 13 decoders do not resemble each other, and none stands in for a brain one

> **Three figures.** (1) The 91 pairs among the model's 13 `mean_delta_global` vectors have a median
> correlation of **+0.013** — the null is 0.000 ± 0.008. (2) The only group that does resemble each
> other are the CRISPR screens in cell lines (hepg2, jurkat, k562, norman, rpe1, vcc: 0.23 to 0.57),
> and **even that is nearly all magnitude**: k562 against hepg2 goes from +0.425 to **+0.013** when
> compared within each |delta| decile. (3) The **brain** vector we built correlates with **none**
> (maximum +0.032) — and **it is not noise**: two independent halves of its 184 perturbations
> correlate **+0.949**.
>
> **What this gives back:** neurology's "no", by a clean route. The percentile confounded with
> expression is not needed: it is enough that a neuron's mean response **resembles no tissue the
> model ships**, and that this mean response is, besides, the only thing estimated reliably.

**6 Dec 2026.** `are_the_decoders_alike.py`. Outputs in
`findings/are-the-decoders-alike-output.txt`, `findings/scale-of-the-vectors.txt` and
`findings/brain-control-halves.txt`. CPU only.

## This finding's assumption, already checked (6 Dec)

This compares a vector built by us with thirteen built by Google, and that is only valid if the two
constructions are the same class of object. **Checked and it passes**: redoing Norman's
`mean_delta_global` with our code from the public data gives **+0.935** with the `norman` the model
ships, while the vector against itself with half the data gives +0.940.
`findings/validate-pipeline-norman.md`.

## The question

The model ships 13 `mean_delta_global` vectors, one per training set, and the card presents them as
if choosing yours mattered. Nobody has published whether they resemble each other. And we now have a
**fourteenth, of brain**, built from public data (`findings/brain-decoder.md`), which is a tissue
not among the 13.

## The matrix

Spearman over the shared genes (between 10,004 and 19,860 depending on the pair). Everything above
+0.2:

| | hepg2 | jurkat | k562 | norman | rpe1 | vcc |
|---|---|---|---|---|---|---|
| **hepg2** | . | 0.39 | 0.43 | 0.27 | **0.52** | 0.23 |
| **jurkat** | 0.39 | . | **0.57** | 0.34 | 0.35 | 0.24 |
| **k562** | 0.43 | 0.57 | . | **0.51** | 0.39 | 0.27 |
| **rpe1** | 0.52 | 0.35 | 0.39 | 0.32 | . | 0.27 |

Outside that block, nothing: `tahoe` (the drug screen) does not exceed +0.08 with any of them,
`sciplex` stays at ±0.02 with all, `l1000` reaches −0.19 with `parse`, `dong` only resembles `parse`
(+0.20), `emeraldbay` and `tisch` resemble nobody. **Median of the 91 pairs: +0.013.**

The block that does correlate has a name: **they are the cell-line Perturb-seqs** (Replogle in K562,
RPE1, HepG2 and Jurkat; Norman in K562; the Virtual Cell Challenge). What they share is the type of
experiment as much as the tissue.

**And even that deflates when magnitude is controlled.** Comparing only genes from the same |delta|
decile:

| pair | raw | by deciles |
|---|---|---|
| k562 vs hepg2 | **+0.425** | **+0.013** |
| k562 vs tahoe | +0.016 | +0.037 |
| brain vs k562 | +0.011 | +0.020 |
| brain vs l1000 | +0.024 | +0.053 |

That is: almost everything two decoders of the CRISPR block share is **which genes move a lot in
general**, not which way each one moves. It is the same confounder that invalidated the neural
percentile (`findings/brain-decoder.md`), found here in another place.

## The correlation being ~0 is not an artefact: the vectors are full

Before reading a zero you have to check the vectors can correlate. None is degenerate: between
11,923 and 19,860 genes, from 0 % to 14.8 % exact zeros, and between 11,919 and 19,491 distinct
values. Our brain one also falls **in the same scale band** as the model's (median |delta| 4.19e-03,
sd 1.31e-02; `vcc` 4.35e-03 and 1.36e-02), which is an independent check that the normalisation
pipeline is the right one.

## The control that makes this mean something

"The brain vector correlates with none of them" would have a trivial explanation: that it is noise.
**It is not.** Splitting its 184 perturbations into two halves of 92 and building two independent
vectors:

    Spearman +0.949   ·   Pearson +0.969   ·   shuffled null −0.001 ± 0.007

And with fewer perturbations it still holds: 50 against 50 gives +0.913; 25 against 25, +0.843;
**10 against 10, +0.716**. The mean response to a perturbation is a **very** stable quantity: ten
perturbations already estimate it reasonably.

## The contrast that matters, and it is the night's result

| | reproducibility |
|---|---|
| **one specific perturbation** (two halves of its cells) | **+0.002** |
| **the mean of 184 perturbations** (two halves of the perturbations) | **+0.949** |

What is specific to a perturbation is below the noise
(`findings/reproducibility-ceiling.md`), but **the average is rock solid**. And that average is
**tissue-specific**: it resembles none of the 13.

From there comes the verdict on neurology without going through the confounded percentile:

> The only thing estimated reliably in this data is the tissue's mean response. For a neuron, that
> mean response **resembles none of the 13 tissues CellGemma ships** (maximum +0.032). So the number
> the model would give for a neuron is the mean of the wrong tissue, and there is no way to tell by
> looking at the answer.

## What is really shared across tissues: how much, not which way (6 Dec)

The correlations above are over the **signed** value. Separating the two questions gives the
cleanest part of all this.

**Magnitude is shared, a little.** Spearman of `log |delta|` across tissues: tahoe–k562 **0.413**,
tahoe–norman 0.372, brain against the three 0.272 / 0.296 / 0.288. And between `k562` and `norman`,
which are **the same cell line**, **0.770**. A gene that moves a lot in one place tends to move
somewhat in another: it is the same expression confounder, seen head-on.

**Direction is not shared at all.** Among the **500 genes that move most** in each pair, how many
agree in sign. *The null is not 50 %*: it is computed from each vector's proportion of positives
**within that same selection**, because a vector skewed negative would disagree by itself.

| pair | agree | expected by chance | p |
|---|---|---|---|
| **k562 vs norman** (same cell line) | **97.8 %** | 59.1 % | 9.2e-95 |
| tahoe vs k562 | **41.4 %** | 48.8 % | 0.00055 |
| tahoe vs norman | **36.6 %** | 47.2 % | 1.1e-06 |
| **brain vs k562** | 52.6 % | 50.4 % | **0.17** |
| **brain vs tahoe** | 46.2 % | 48.0 % | **0.23** |
| **brain vs norman** | 54.4 % | 52.5 % | **0.21** |

Three things, and the third is the one that matters:

1. **Within the same cell line the direction is almost identical**: 97.8 % between two different
   K562 screens (one essential CRISPRi, one CRISPRa with doubles). The measurement works and has a
   very high ceiling.
2. **Across different tissues the direction is worse than chance**: A549 with drugs runs, in the
   genes that move most, in the **opposite direction** to K562 with CRISPR (41.4 % against the
   48.8 % expected; p = 0.00055).
3. **For a neuron, all three are a coin flip.** 52.6 %, 46.2 % and 54.4 % against expectation, with
   p between 0.17 and 0.23. There is nothing there.

> **In one sentence: across cell types what is shared is how much a gene moves, not which way. And
> the sign is exactly what CellGemma's stage 1 emits (`+GENE` / `−GENE`). For a tissue that is not
> among the 13, the decoder's prior contributes no direction: it contributes a coin.**

Outputs: `findings/sign-match.txt`, `findings/sign-match-confounder.txt`,
`findings/magnitude-across-tissues.txt`.

## What it does not say

- **It does not measure correct directions**, only similarity between priors. Two decoders not
  resembling each other says nothing about which is right.
- **The CRISPR block may be correlated by method**, not by tissue: they are the same type of
  experiment. It cannot be separated with this data.
- **The brain vector is iPSC neurons with CRISPRi**, not adult brain or drugs. Its not resembling
  `tahoe` (drugs in A549) mixes both differences.
- **The decile control is conservative**: if what two tissues really share *is* which genes move a
  lot, this control deliberately erases it. That is why both figures are given.

## Reproduce

    python -I scripts/are_the_decoders_alike.py

One minute, CPU only. If `results/mean_delta_global_brain.json` exists, it is put into the matrix.
