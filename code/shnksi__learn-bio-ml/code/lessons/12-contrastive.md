# Align biological modalities contrastively

> **Before this:** [Unit 10 · Single-cell count VAEs](#10-single-cell) · **Biology companion:** *Learn Genomics* Part 10 (Ch 47–50: single-cell multi-omics & chromatin profiling) · **Time:** 3–4 h

Modern biology increasingly measures **two completely different assays on the exact same cell**: **CITE-seq** reads both surface proteins and mRNA; **10x Multiome** reads both open chromatin (ATAC-seq) and mRNA; **OpenPhenom** (Recursion) links microscope images of cells to genetic or chemical perturbations.

Those assays live in totally different coordinate systems — you can't just compute a dot product between a microscope image and a gene-expression vector. **Contrastive learning (InfoNCE / CLIP / SimCLR)** solves this without manual class labels: it learns two neural encoders that project both modalities into **one shared map**, using *co-measurement of the same biological entity* as the supervision signal.

In this unit you train a symmetric dual encoder on **real 10x PBMC3k single cells** (`data/pbmc_panel.npz`), splitting each cell's 128 genes into two completely disjoint 64-gene views (**View A** and **View B**) to simulate aligning two distinct assays measured on the same cell.

## What you'll be able to do

- Explain **embeddings**, **L2 normalization**, and **cosine similarity** geometrically (measuring the angle between two arrows)
- Explain **symmetric InfoNCE** as a cross-modal matching game across a minibatch, and calculate by hand how **softmax temperature $\tau$** sharpens or softens hard negatives
- Diagnose three failure modes specific to biological contrastive learning: **collapse**, **same-cell-type false negatives**, and **batch / depth shortcuts**
- Audit cross-modal retrieval against **chance**, **raw cosine**, and **shuffled-label** baselines

## The core idea

Picture a **matching game** played on every minibatch of $N$ cells. Each cell $i$ comes with two separate measurements: View A ($a_i$) and View B ($b_i$).

Two separate neural encoders — $f_\theta$ for View A and $g_\phi$ for View B — map each measurement to a unit-length arrow ($u_i$ and $v_i$) in the same $d$-dimensional embedding space. Now form an $N \times N$ grid of similarities between every View A arrow and every View B arrow:
- **True pairs (the diagonal, $i = j$):** View A and View B from the *same* cell — pull their arrows together!
- **Mismatched pairs (off-diagonal, $i \neq j$):** View A from cell $i$ and View B from a *different* cell $j$ — push their arrows apart!

That's the entire engine behind CLIP, OpenPhenom, and multi-modal single-cell alignment.

---

## 1. Cosine similarity, temperature $\tau$, and symmetric InfoNCE

Given a minibatch of $N$ paired cells $(a_i, b_i)$, encode each view and **L2-normalize** both vectors onto the unit sphere (length `1`) so similarity depends only on direction, never on vector magnitude:

![Symmetric InfoNCE cross-modal similarity matrix (pulling matched diagonal pairs together while pushing off-diagonal negatives apart) and three biology-specific failure modes: batch shortcuts, homolog false negatives, and collapse.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-12-infonce-alignment.svg)

$$u_i = \frac{f_\theta(a_i)}{\|f_\theta(a_i)\|_2}, \qquad v_i = \frac{g_\phi(b_i)}{\|g_\phi(b_i)\|_2}$$

The dot product $u_i \cdot v_j$ is now the exact **cosine similarity** between the two arrows (`+1` = identical direction, `0` = perpendicular, `-1` = opposite). Divide by a positive **temperature** $\tau > 0$ to form the $N \times N$ logit matrix $S_{ij} = (u_i \cdot v_j) / \tau$.

- **Row $i$** is an $N$-way classification problem: given View A of cell $i$, pick its true View B partner on the diagonal ($j = i$) out of all $N$ candidates.
- **Column $i$** is the symmetric reverse: given View B of cell $i$, pick its true View A partner.

Averaging both cross-entropy losses gives **symmetric InfoNCE**:

$$\mathcal{L}_{\text{InfoNCE}} = \frac{1}{2N}\sum_{i=1}^{N}\left[-\ln\frac{e^{S_{ii}}}{\sum_{j=1}^N e^{S_{ij}}} - \ln\frac{e^{S_{ii}}}{\sum_{j=1}^N e^{S_{ji}}}\right]$$

### Feel what temperature $\tau$ does with two numbers

Suppose a cell's true partner has cosine similarity `0.8`, while a competing wrong cell sits close by at `0.6` (a difference of `0.2`):
- At small temperature **$\tau = 0.1$**: the softmax odds ratio favoring the true partner is $\exp(0.2 / 0.1) = e^2 \approx \mathbf{7.4}$.
- At large temperature **$\tau = 1.0$**: the odds ratio is only $\exp(0.2 / 1.0) = e^{0.2} \approx \mathbf{1.22}$.

Smaller $\tau$ focuses the gradient sharply on **hard negatives** (similar cells right next to the decision boundary). Shrink $\tau$ too far, though, and gradients become spiky and overfit to measurement noise.

## 2. Three failure modes unique to biological contrastive learning

1. **Representation collapse:** If an encoder maps every cell to the exact same vector, all similarities tie and loss freezes at $\ln N$ (zero useful information).
2. **Biological false negatives:** In a batch of 64 human blood cells, 20 of them might all be nearly identical naive CD4⁺ T cells! Standard diagonal InfoNCE treats those 19 biologically identical T cells as *negatives* and pushes them apart. That is why single-cell `top-1` retrieval (`~45%`) is much harder than `top-5` retrieval (`~84%`) — the top 5 neighbors are often genuine biological twins of the exact same cell type!
3. **Technical-artifact shortcuts:** If batch 1 has slightly higher ambient RNA or sequencing depth than batch 2, a contrastive encoder can cheat — achieving high retrieval by matching **library depth or plate fingerprints** instead of cell state! Always test whether learned embeddings transfer across **independent donors** and survive depth normalization.

## At the bench

After running the interactive workshop above, verify your retrieval metric and inspect the four baselines:

```sh
python practice/check.py 12
python course.py run 12
```

1. Open `practice/learner.py`, implement `recall_at_one`, and verify with `python practice/check.py 12`.
2. Inspect `contrastive` in `bioml/spatial.py`. Evaluation tests retrieval inside pools of 32 unseen PBMC3k cells:
   - **Chance top-1:** $1/32 \approx \mathbf{0.031}$
   - **Raw cosine top-1:** **`~0.064`** (because View A and View B measure *disjoint* sets of 64 genes, raw coordinates don't match at all!)
   - **Learned dual encoder:** **top-1 `~0.453`**, **top-5 `~0.840`**!
   - **Label-shuffle negative control:** **`~0.041`** (confirming the score truly depends on real cell pairing)
3. In the workshop above, sweep temperature `τ ∈ {0.05, 0.15, 0.5}` at fixed seed and compare `learned_top1` and `learned_top5`.

## Hand in

1. Report `chance_top1`, `raw_cosine_top1`, `learned_top1`, `learned_top5`, and `shuffled_label_top1` across `τ ∈ {0.05, 0.15, 0.5}`.
2. Explain why `raw_cosine_top1` sits near chance here whereas it could sit near `1.0` if View A and View B measured the *same* 64 genes — and what that tells you about genuine cross-modal retrieval (such as ATAC-seq ↔ RNA-seq).
3. Design a contrastive study aligning **microscopy morphology** with **single-cell transcriptomics** across multiple patients (or across *PPP2R2B* cerebellar perturbations): specify the positive-pair definition, how to mitigate false negatives from the same cell type, and the donor-level split required to prove cross-patient generalization.

<details><summary>Check your reasoning</summary>

Two disjoint 64-gene panels live in completely unrelated coordinate axes, so unlearned dot products only align by accidental index order; dual encoders learn the biological co-expression bridge mapping both assays into shared cell-state space. Still, retrieving paired views within a single PBMC donor (`donors = 1`) cannot prove those cross-modal embeddings generalize to new donors or new laboratories.

</details>
