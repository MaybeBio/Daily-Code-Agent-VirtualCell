# Sequence transformers and zero-shot variant scoring

> **Before this:** [Unit 03 · Make a network learn on purpose](#03-training) · **Biology companion:** *Learn Genomics* Part 7 (Ch 33–35A: neutral theory, purifying selection, sequence conservation) & `lab-10` · **Time:** 4–6 h

Evolution has been running a four-billion-year mutagenesis experiment across every genome on Earth. Protein positions that tolerate changes vary freely across species; positions essential for folding, catalysis, or binding stay tightly conserved.

**Protein language models** like **ESM-2** and **Evo 2** tap into that evolutionary record **without a single disease or lab label**. You hide ("mask") random amino acids in real protein sequences and train a **Transformer** to fill in the blanks from context. Once trained, you can ask it **zero-shot** (with zero task-specific fine-tuning) whether a proposed mutation looks evolutionarily plausible or shocking!

In this unit you learn how self-attention and **Rotary Positional Embeddings (RoPE)** work from first principles, build a real multi-head `SequenceTransformer` from scratch (`Builder 2`), train it on **1,133 real *E. coli* proteins** (`data/ecoli_proteins.npz`), and score mutations on **267 unseen proteins sharing zero 8-mers with training**.

## What you'll be able to do

- Explain **token embeddings** and **self-attention** (Queries, Keys, and Values) using a clear dictionary-lookup mental model
- Explain why plain attention ignores sequence order, and how **Rotary Positional Embeddings (RoPE)** encode exact relative spacing $(n - m)$ via 2D rotations
- Compute **zero-shot variant effect scores** ($\Delta\text{LLR}$) from a masked language model — and state what evolutionary likelihood can and cannot prove clinically
- Explain why **homology clustering** (zero shared 8-mers here; MMseqs2 at frontier scale) is mandatory before evaluating any sequence model
- Build and verify a multi-head RoPE `SequenceTransformer` from scratch (`Builder 2: transformer`)

## The core idea

Think of **self-attention** as a **soft, differentiable dictionary lookup** where every amino acid in a protein talks to every other amino acid at the same time.

For each residue at position $m$:
- It broadcasts a **Key ($k_m$):** *"Here is what kind of residue/context I offer."*
- It asks a **Query ($q_m$):** *"Here is what kind of partner I am looking for."*
- It holds a **Value ($v_m$):** *"If you attend to me, here is the information I'll send you."*

To update position $m$, we compare its Query $q_m$ against every position's Key $k_n$ using a dot product, turn those similarity scores into weights summing to 1 via **softmax**, and take the weighted blend of everyone's Values. Do this in parallel across $H = 4$ independent **heads**, and one head can track local helix neighbors while another links distant coevolving contacts!

---

## 1. Turning amino acids into vectors — and giving them positions with RoPE

<div class="step-walkthrough" data-walkthrough="ml-rope-attention"></div>

A protein sequence enters the model as integer token IDs of shape `[B, L]` (`0..19` for the 20 standard amino acids, plus `20 = MASK`). First, a lookup table (**embedding layer**) replaces each integer ID with a learned vector of width $W = 32$, giving a tensor $h \in \mathbb{R}^{B \times L \times W}$.

Inside each **pre-norm Transformer block**, we normalize `LayerNorm(h)` (keeping vector scales steady during training) and project it into $Q, K, V \in \mathbb{R}^{B \times H \times L \times D}$, where $W = H \cdot D$ ($H = 4$ heads $\times D = 8$ dims per head).

![Pre-Norm `SequenceTransformer` block (Builder 2) and Rotary Positional Embeddings (RoPE) rotating Qₘ and Kₙ in 2D subspaces so attention scores depend purely on relative residue distance (m − n).](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-06a-transformer-rope.svg)

### Why plain attention needs positional geometry

Notice a quirk of dot-product attention: if you shuffle all the amino acids in a sequence, every pair $(q_m, k_n)$ still produces the exact same dot product! Without position information, attention treats a protein as an unordered bag of letters — it cannot tell whether residue $j$ sits 3 spots away (one turn of an $\alpha$-helix!) or 50 spots away.

Modern frontier sequence models (**ESM-2**, **Evo 2**, **LLaMA**) solve this elegantly with **Rotary Positional Embeddings (RoPE)**. Slice each query/key vector into 2D coordinate pairs $(x_1, x_2)$ and rotate the pair at position $m$ by angle $\theta_k m$:

$$\text{RoPE}(x, m) = \begin{pmatrix} \cos(\theta_k m) & -\sin(\theta_k m) \\ \sin(\theta_k m) & \cos(\theta_k m) \end{pmatrix} \begin{pmatrix} x_1 \\ x_2 \end{pmatrix}$$

Why is rotation magic? Because rotating $q$ by $m$ and $k$ by $n$ satisfies $R(m)^\top R(n) = R(n - m)$: **their dot product depends purely on the relative distance $n - m$!** Shift a motif 10 residues downstream and its internal attention pattern stays identical.

### Scaled dot-product attention and residual blocks

Each head computes:

$$\text{Attn}(Q, K, V) = \text{softmax}\!\left(\frac{Q K^\top}{\sqrt{D}}\right) V$$

Why divide by $\sqrt{D}$? As head dimension $D$ grows, random dot products grow in magnitude like $\sqrt{D}$, pushing softmax into flat `0/1` saturation where gradients vanish. Dividing by $\sqrt{D}$ keeps logit variance near `1`. (When writing `softmax` yourself, always subtract the row maximum before exponentiating to avoid overflow!)

Finally, concatenate the heads, project back to width $W$ with a **residual skip connection** $h \leftarrow h + \text{Proj}(\text{context})$ (giving gradients a clean highway during backpropagation), and follow with a small per-position **feed-forward MLP** $h \leftarrow h + \text{FFN}(\text{LN}(h))$.

## 2. Masked language modeling and zero-shot $\Delta\text{LLR}$

During training, we randomly replace **18%** of residues with `MASK` and compute cross-entropy loss **only on those masked positions** (scoring visible positions would let the model trivially copy its input).

Always compare your Transformer against a **per-position empirical prior** — a simple table that knows, for example, that position 0 is almost always start Methionine (`M`), without reading a single neighboring residue.

![Zero-shot variant effect prediction via masked language modeling: masking residue i and scoring ΔLLR = log P(alt | x₋ᵢ) − log P(ref | x₋ᵢ) separates tolerated conservative substitutions from deleterious radical changes.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-06b-mlm-delta-llr.svg)

Now comes the payoff. Once trained, how do ESM-2 and Evo 2 score whether a missense mutation `ref → alt` at position $i$ is harmful **without ever training on clinical labels**? Mask site $i$, keep the rest of the protein intact ($x_{\setminus i}$), ask the model for its log-probabilities over all 20 amino acids at site $i$, and take the **masked marginal log-likelihood ratio ($\Delta\text{LLR}$)**:

$$\Delta\text{LLR}(i, \text{ref} \to \text{alt}) = \ln P(x_i = \text{alt} \mid x_{\setminus i}) - \ln P(x_i = \text{ref} \mid x_{\setminus i})$$

- **$\Delta\text{LLR} \approx 0$:** the mutant amino acid fits the evolutionary context just as well as wild type.
- **$\Delta\text{LLR} \ll 0$:** the mutant looks deeply surprising to evolution.

Even on our compact 9,876-parameter Transformer trained for 5 seconds on 1,133 *E. coli* proteins, real biochemistry emerges zero-shot on unseen proteins: mutating the start codon gets $\Delta\text{LLR} \approx -3.9$ nats, and **radical hydrophobic → charged mutations** receive nearly twice the penalty ($\approx -0.67$) of **conservative hydrophobic → hydrophobic swaps** ($\approx -0.39$)!

## 3. Why homology splits are non-negotiable

Proteins come in families: paralogs and duplicated genes share nearly identical sequences. If you split proteins randomly, near-twins sit in both train and test and a memorizing Transformer looks artificially brilliant.

In `data/ecoli_proteins.npz`, all proteins were clustered into connected components sharing any exact 8-amino-acid substring (**8-mer**) before splitting — guaranteeing **zero shared 8-mers** between the 1,133 training proteins and 267 validation proteins. At frontier scale (UniRef50, ProteinGym), the exact same principle uses MMseqs2 clustering at 30–50% sequence identity.

## At the bench

After running the interactive workshop above, implement numerically stable attention and run the CLI experiments:

```sh
python practice/check.py 6
python course.py run 6
python course.py run 6 --epochs 1 --out runs/06-one
```

1. Open `practice/learner.py`, implement `attend` (remembering row-max subtraction before `exp` and scaling by $\sqrt{D}$), and verify with `python practice/check.py 6`.
2. In the workshop above, toggle **Token mixing** from `attention` to `independent` (turning off all communication between residues!) and try clicking **Try unscaled attention** (`softmax(scores) @ v`) to see the effect of dropping $1/\sqrt{D}$.

## Builder 2: Build your own `SequenceTransformer`

Open `practice/builders.py` and implement `SequenceTransformer(vocab=21, width=32, heads=4)`:
- Embed residue tokens, apply pre-norm multi-head self-attention (with `F.scaled_dot_product_attention` and RoPE), residual output projection, and a pre-norm 2-layer GELU FFN, exposing `self.decode` (`width -> 20`).
- Run the automated test verifying tensor shapes, **batch independence** (changing sequence 2 in a batch must change sequence 1 by strictly `0.0`), and real *E. coli* masked loss:

```sh
python practice/build.py transformer
python practice/build.py transformer --reference
```

## Hand in

1. Trace tensor shapes `[B, L, W] → [B, H, L, D] → [B, H, L, L] → [B, L, W]` through `SequenceTransformer.forward`, and calculate how much larger the `[L, L]` attention matrix becomes if sequence length grows $100\times$ from $L = 64$ to $L = 6{,}400$.
2. Report `masked_dev_nats`, `per_position_prior_nats`, `vep_start_codon_delta_llr`, `vep_conservative_delta_llr`, and `vep_radical_delta_llr` for both `attention` and `independent` mixing.
3. Explain why a strongly negative $\Delta\text{LLR}$ is evidence of **evolutionary purifying selection**, not automatic proof of clinical disease — connecting to *Learn Genomics* Ch 33 and Ch 55 (think about late-onset dominant disorders or gain-of-function variants).

<details><summary>Check your reasoning</summary>

Growing sequence length $100\times$ grows the $L \times L$ attention score matrix by **$10{,}000\times$** per head — which is exactly why long-genome models need dilated convolutions (Unit 07) and tiled FlashAttention/SDPA (Unit 08). Evolutionary likelihood measures purifying selection across phylogeny, so it can miss late-onset disorders that strike after reproductive age as well as novel gain-of-function mechanisms not visible from single-site conservation alone.

</details>
