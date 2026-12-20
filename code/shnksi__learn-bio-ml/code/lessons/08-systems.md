# Keep training correct at scale

> **Before this:** [Unit 06](#06-sequence-transformer) & [Unit 07](#07-regulatory-dna) · **Biology companion:** *Learn Genomics* Part 9 (Ch 40–45: long reads, genomes & pangenomes) · **Time:** 3–4 h

Real genomic foundation models (**AlphaGenome** at 1,000,000 bp, **Evo 2** across whole operons, million-cell atlases) slam into **GPU memory walls** long before they run out of data.

This is where software-systems discipline shines in bio-AI. To fit large models on finite hardware, engineers use four standard techniques: **gradient accumulation**, **stateful checkpoint restarts**, **mixed precision (`bf16`)**, and **activation checkpointing + tiled Flash/SDPA attention**. Done right, they slash memory while keeping your math exact (or bounded). Done sloppily, they silently distort batch weighting, blow up training after a crash restart, and produce uninterpretable science.

## What you'll be able to do

- Calculate exact **VRAM budgets** for both model/optimizer state (`16P` bytes for FP32 AdamW) and quadratic $O(L^2)$ attention matrices before launching a run
- Explain how **FlashAttention / SDPA** reduces attention memory from $O(L^2)$ to $O(L)$ without changing the math, and why **`bf16`** avoids `fp16` gradient underflow
- Implement **exact gradient accumulation** across uneven microbatches without distorting row weights
- Verify **stateful checkpoint restarts** (including optimizer moments) and **activation checkpointing** to numerical precision

## The core idea

Think of GPU memory like RAM on a production server: **never guess whether a job fits — calculate the bytes first.**

When training small tabular models, weights and optimizer states take most of the memory. The moment you train Transformers on long DNA or protein sequences, **intermediate activations and attention score matrices explode quadratically ($O(L^2)$)** and dwarf the weights by orders of magnitude.

Every systems trick in this unit either:
- **Recomputes** cheap values instead of storing them (activation checkpointing, FlashAttention),
- **Splits** one logical batch across time (gradient accumulation), or
- **Shrinks** the byte width of matrix multiplies while keeping sensitive sums in 32-bit float (`bf16` mixed precision).

---

## 1. Account for every byte before you train

Start with **parameter and optimizer memory**. In `FP32` (4 bytes per float), training a model with $P$ parameters using `AdamW` keeps four persistent parameter-sized tensors in memory:
- Model weights: $4P$ bytes
- Gradients (`param.grad`): $4P$ bytes
- First moment $m$ (momentum): $4P$ bytes
- Second moment $v$ (squared-gradient scale): $4P$ bytes
- **Total:** **$16P$ bytes** (~16 MB per million parameters, or ~1.6 GB for a 100M-parameter model).

![Byte-level GPU VRAM accounting for FP32 AdamW versus mixed-precision BF16 activations, paired with the two exactness contracts verified in Unit 08: microbatch gradient accumulation and activation checkpointing.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-08-memory-and-contracts.svg)

Now compare that to **one single layer's dense attention score matrix** of shape `[batch, heads, L, L]` in `FP32` (4 bytes per element), at $B = 8, H = 8$:
- At length **$L = 4{,}096$**: $8 \times 8 \times 4{,}096^2 \times 4 = \mathbf{4{,}096\text{ MiB}}$ (**4 GiB** — just one layer!)
- At length **$L = 65{,}536$**: $\mathbf{1{,}048{,}576\text{ MiB}}$ (**1 TiB** — impossible on any single GPU!)

That quadratic $O(L^2)$ cliff explains two staples of modern PyTorch:
- **FlashAttention / `F.scaled_dot_product_attention` (SDPA):** Computes exact softmax attention in small fast on-chip SRAM tiles without ever writing the giant $L \times L$ matrix out to main GPU memory (HBM), dropping attention memory from $O(L^2)$ down to **$O(L)$**.
- **`bfloat16` (`bf16`) mixed precision:** Uses 2 bytes instead of 4 (cutting memory bandwidth in half) while keeping the exact same **8-bit exponent range** as `FP32` — unlike `FP16`, whose tiny 5-bit exponent frequently underflows small gradients to zero.

*(On Apple Silicon Macs, CPU and GPU share one unified memory pool — 48 GiB on this MacBook Pro — so the OS, dataset arrays, weights, and activations all draw from the same physical budget.)*

## 2. Four exactness contracts to verify in code

When you turn on systems optimizations, treat them like a refactoring commit: **verify the math didn't silently change.**

1. **Exact gradient accumulation across uneven microbatches:**
   Suppose your logical batch has **101 rows**, but only 24 fit on the GPU at once, giving microbatches of sizes `24, 24, 24, 24, 5`. To match one full-batch mean gradient identically:
   - Clear gradients **once** before the first chunk.
   - For each chunk, backpropagate the **sum** of losses divided by the *total* logical batch size `101`:
     ```python
     loss = F.binary_cross_entropy_with_logits(z, y_chunk, reduction="sum") / N_total
     loss.backward()
     ```
   - Call `optimizer.step()` **once** after the final chunk.
   *(Why not average each chunk's mean equally? That would weight the 5 rows in the last chunk nearly $5\times$ too heavily! Also note: exact equivalence requires row-independent normalization — `LayerNorm` and `GroupNorm` preserve it, while `BatchNorm` breaks it.)*

2. **Stateful checkpoint restarts:**
   Because `AdamW` relies on its running moments $m_t$ and $v_t$, resuming a crashed job from only `model.state_dict()` wipes out the optimizer's memory and alters the trajectory. Save and reload `optimizer.state_dict()`, step count, learning-rate schedule, and RNG state together.

3. **Activation checkpointing (`torch.utils.checkpoint.checkpoint`):**
   Normally PyTorch saves every layer's output during the forward pass so backward can use them. Activation checkpointing **discards** intermediate activations during forward and recomputes them on the fly during backward — slashing peak activation memory from $O(\text{depth})$ to $O(\sqrt{\text{depth}})$ at ~33% extra compute, with **zero mathematical change to gradients** (`activation_ckpt_max_grad_error == 0.0`).

4. **Mixed precision (`bf16` autocast):**
   Runs heavy matrix multiplies in 2-byte `bf16` while keeping master weights and loss reductions in 4-byte `FP32`. Compare `fp32` vs. `bf16` parameter drift in this lab so you know how tiny rounding noise looks versus a real bug.

## At the bench

After running the interactive workshop above, benchmark CPU vs. Apple Silicon MPS and profile memory from your terminal:

```sh
python practice/check.py 8
python course.py run 8 --device cpu --out runs/08-cpu
python course.py run 8 --device mps --out runs/08-mps
/usr/bin/time -l python course.py run 6 --out runs/06-profile
```

1. Open `practice/learner.py`, implement `effective_loss`, and verify with `python practice/check.py 8`.
2. Inspect `systems` in `bioml/systems.py`. In the workshop above, vary `micro ∈ {8, 24, 50}` and toggle `precision` between `fp32` and `bf16`.
3. **Timing rule:** GPU kernels run asynchronously! Always synchronize (`torch.mps.synchronize()` or `torch.cuda.synchronize()`) before trusting any wall-clock benchmark.

## Hand in

1. Budget memory on separate lines for a 100M-parameter DNA Transformer trained in `FP32` vs. `BF16` AdamW (mixed-precision master weights) with 16 heads, batch size 4, and sequence length 16,384 — comparing dense attention against Flash/SDPA.
2. Report `microbatch_max_parameter_error`, `restart_max_parameter_error`, and `activation_ckpt_max_grad_error` under both `fp32` and `bf16`, and explain why `bf16` shows small nonzero microbatch drift while `fp32` sits near machine epsilon ($\sim 10^{-8}$).
3. Repeat the restart test in a working copy *without* reloading `optimizer.state_dict()`, and measure how much the next step diverges.
4. Explain how to distinguish an **input-pipeline bottleneck**, a **compute-bound GPU step**, and an **out-of-memory crash** when scaling to a multi-GPU cluster (DDP / FSDP).

<details><summary>Check your reasoning</summary>

100M FP32 parameters with AdamW take ~1.6 GB for weights, gradients, and two moment tensors. One single dense FP32 attention matrix at $B=4, H=16, L=16{,}384$ takes $4 \times 16 \times 16{,}384^2 \times 4 = 64\text{ GiB}$ — dwarfing parameter memory and making tiled Flash/SDPA mandatory. Dropping `optimizer.state_dict()` on resume resets AdamW's variance estimates, causing abrupt step-size spikes that can destabilize deep Transformers.

</details>
