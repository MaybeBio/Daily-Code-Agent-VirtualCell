# Adapt a pretrained model under homology splits

> **Before this:** [Unit 06 · Sequence transformers](#06-sequence-transformer) · **Biology companion:** *Learn Genomics* Part 11 (Ch 51–54: GWAS, rare variants, Mendelian disease) & optional `D3` · **Time:** 4–6 h

In biological AI, unlabeled sequences are abundant (hundreds of millions of proteins and genomes), while high-quality experimental labels — deep mutational scanning (DMS), binding assays, or clinical pathogenicity calls — often number only in the tens or hundreds.

That asymmetry is why modern bio-AI uses a **two-stage transfer learning recipe**: first **pretrain** a foundation model (**ESM-2**, **Evo 2**, **scGPT**) on unlabeled evolutionary data (as you did in Unit 06), then **adapt** it to your small labeled assay.

The crucial engineering question is: **how many weights should you let move when you only have ~96 labeled proteins?** Freeze everything and you might leave useful signal on the table; unfreeze *every* weight (**full fine-tuning**) and the model memorizes your 96 proteins, destroying probability calibration on genuinely unseen protein families!

In this unit you pretrain your Unit 06 RoPE Transformer on 1,133 unlabeled *E. coli* proteins, reveal labels for just **96 training proteins**, compare four adaptation regimes on **267 homology-held-out proteins (0 shared 8-mers)**, and build **LoRA (Low-Rank Adaptation)** from scratch (`Builder 6`).

## What you'll be able to do

- Compare four transfer-learning regimes: **random frozen**, **pretrained frozen (linear probe)**, **LoRA adapter**, and **full fine-tuning**
- Explain **low-rank adaptation (LoRA)** geometrically — approximating a big weight update $\Delta W$ with two skinny matrices $B$ and $A$ — and explain why initializing $B = 0$ (with random $A$) preserves step-0 pretrained behavior while still learning on step 1
- Distinguish **ranking quality (AUROC)** from **probability calibration (Brier score)**, and explain why full fine-tuning can keep high AUROC while catastrophically wrecking Brier score
- Build and verify `LoRALinear` from scratch (`Builder 6: lora`) and optionally attach it to Meta's real public `esm2_t6_8M` model

## The core idea

Imagine a pretrained linear layer $W \in \mathbb{R}^{d_{\text{out}} \times d_{\text{in}}}$ with thousands (or millions) of carefully learned evolutionary weights. Updating every single entry in $W$ gives the optimizer way too many degrees of freedom for a 96-protein dataset.

**LoRA (Hu et al., 2021)** freezes $W$ completely and bolts a tiny, trainable **detour branch** alongside it: instead of learning a giant $d_{\text{out}} \times d_{\text{in}}$ delta matrix $\Delta W$, it forces the update to squeeze through a skinny bottleneck of width $r$ (**rank** $r \ll d$, e.g. $r = 4$) using two small matrices $A$ and $B$:

$$y = \underbrace{x W^\top}_{\text{frozen pretrained path}} + \underbrace{(x A^\top) B^\top}_{\text{tiny trainable rank-}r\text{ detour}}$$

You cut trainable parameters by 80–99%, keep the pretrained backbone intact, and still let the attention layers steer toward your biological assay!

---

## 1. LoRA math and the clever $B = 0$ initialization trick

Look at the exact parameter count for a $32 \times 96$ `qkv` attention projection at rank $r = 4$:
- **Frozen base weight $W$:** $32 \times 96 = \mathbf{3{,}072}$ parameters.
- **Trainable LoRA matrices ($A \in \mathbb{R}^{4 \times 32}$, $B \in \mathbb{R}^{96 \times 4}$):** $4 \times 32 + 96 \times 4 = \mathbf{512}$ parameters (a $6\times$ reduction here, and $100\times+$ on large foundation models!).

![`LoRALinear` forward pass (Builder 6) adding a rank-r adapter (α/r)·B(Ax) in parallel with frozen pretrained weights W₀: initializing B = 0 preserves pretrained ESM-2 behavior at step 0 while slashing trainable parameters by >95%.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-14-lora-architecture.svg)

### Why initialize $B = 0$ and $A$ randomly?

If you initialized *both* $A$ and $B$ randomly, step 0 would inject random noise into your carefully pretrained model. If you initialized *both* $A$ and $B$ to zero, every gradient would multiply by zero and nothing would ever move!

Initializing **$B = 0$ and $A$ random** threads the needle cleanly:
- **At step 0 (forward):** $(x A^\top) B^\top = 0$, so the adapted model behaves **identically** to the pretrained model.
- **At step 0 (backward):** $\partial \mathcal{L}/\partial A$ flows through $B = 0$ (zero on step 0), **but** $\partial \mathcal{L}/\partial B = (\partial \mathcal{L}/\partial y)^\top (x A^\top)$ is **immediately nonzero**! That moves $B$ away from zero on step 0, so both $A$ and $B$ update freely from step 1 onward!

*(Systems note from Unit 08: LoRA drastically shrinks optimizer memory and saved checkpoint files — you only store the tiny adapter weights! — **but** because gradients still backpropagate through the frozen backbone to reach early adapters, activation memory stays significant unless paired with activation checkpointing.)*

## 2. AUROC vs. Brier score on a real homology split

We evaluate four adaptation strategies on predicting distal transmembrane-core architecture (`residues[64:]`) using only **96 labeled training proteins** (48 positive / 48 negative), scored on **267 unseen proteins sharing zero 8-mers with training**:

| Strategy | Trainable params | Held-out Brier (lower = better) | Held-out AUROC (higher = better) |
|---|---:|---:|---:|
| **`random_frozen`** (untrained encoder + linear head) | 33 | `~0.240` | `~0.745` |
| **`frozen`** (pretrained encoder + linear probe) | 33 | `~0.229` | `~0.757` |
| **`adapter` (LoRA, $r = 4$)** | **801** | **`~0.165`** | **`~0.781`** |
| **`full`** (unfreeze all weights) | 9,249 | `~0.306` *(badly miscalibrated!)* | `~0.785` |

Pause and look closely at the bottom two rows — this is one of the most important lessons in applied bio-AI:
- **AUROC** only checks *ranking order* ("are positives scored higher than negatives?"). It does not care whether your predicted probabilities are `0.51` or `0.9999`!
- **Brier score** ($\frac{1}{n}\sum (p_i - y_i)^2$) measures whether your predicted **probabilities are actually trustworthy** — heavily punishing confident wrong predictions.

Full fine-tuning on 96 proteins pushes logits to extreme magnitudes on training examples, wrecking Brier score (`0.306`, worse than guessing 50/50 at `0.25`!) even though AUROC looks slightly higher. **LoRA wins cleanly on calibration while keeping strong ranking with <10% of the trainable weights.**

## 3. Optional frontier bridge: real `esm2_t6_8M` on your Mac

Once you finish the offline lab and want to test your exact `LoRALinear` class on a real Meta/EvolutionaryScale protein language model (`facebook/esm2_t6_8M_UR50D`, ~30 MB), run the optional bridge script on Apple Silicon MPS:

```sh
uv pip install --python .venv/bin/python transformers   # optional, outside core requirements.txt
python tools/esm2_probe.py --device mps
```

## At the bench

After running the interactive workshop above, check the low-rank matrix math and compare seeds from your terminal:

```sh
python practice/check.py 14
python course.py run 14
python course.py run 14 --seed 29 --out runs/14-seed29
```

1. Open `practice/learner.py`, implement `low_rank` (make sure it handles non-square matrices!), and verify with `python practice/check.py 14`.
2. In the workshop above, sweep LoRA rank `r ∈ {1, 4, 8}` and compare trainable parameter count against homology-held-out Brier score and AUROC.

## Builder 6: Build your own `LoRALinear`

This is your **sixth and final PyTorch builder**. Open `practice/builders.py` and implement `LoRALinear(base, rank=4)`:
- Freeze `base` (`requires_grad_(False)`), create bias-free `a` and `b` linear layers, zero-initialize `b.weight`, and add the residual `(x -> a -> b)` inside `forward`.
- Run the automated test confirming step-0 exact identity, zero trainable weights in `base`, exact parameter count, and frozen `base` weights after an optimizer step:

```sh
python practice/build.py lora
python practice/build.py lora --reference
```

## Hand in

1. Tabulate `trainable`, `dev_brier`, and `dev_auroc` for `random_frozen`, `frozen`, `adapter` (`r ∈ {1, 4, 8}`), and `full` across two seeds (`17` and `29`).
2. Explain how `full` fine-tuning can beat `adapter` slightly on AUROC while scoring nearly twice as poorly on Brier — linking directly to logit overconfidence under scarce labels.
3. Inspect the evaluation protocol of **ProteinGym** or **ESM-2** and name one leakage trap when evaluating fine-tuned variant predictors on deep mutational scanning data (for example, randomly splitting mutations *within the same protein* vs. holding out whole proteins/families).

<details><summary>Check your reasoning</summary>

AUROC only inspects score ordering, whereas Brier score penalizes overconfident wrong probabilities quadratically. Full fine-tuning on 96 proteins pushes logits toward extreme values on training examples, causing harsh probability errors on unseen homology clusters even when ranking stays intact. In DMS benchmarks, splitting mutations randomly within the same protein leaks protein- and site-level information; holding out whole proteins or homology clusters tests whether adaptation actually transfers to a new gene.

</details>
