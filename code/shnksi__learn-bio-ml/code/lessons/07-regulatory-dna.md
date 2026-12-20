# Regulatory DNA, reverse-complement CNNs and ISM

> **Before this:** [Unit 06 · Sequence transformers](#06-sequence-transformer) · **Biology companion:** *Learn Genomics* Part 9 (Ch 39–45), Part 4 (Ch 21–22), and `lab-01`–`lab-04` · **Time:** 4–5 h

Most disease-associated genetic variants sit **outside** protein-coding regions — inside promoters, enhancers, splice sites, and 5′ untranslated regions (like the *PPP2R2B* 5′ UTR CAG repeat in SCA12). Those non-coding regions do not specify a protein's amino acids; they specify *where, when, and how much* protein gets made.

Frontier regulatory DNA models (**SpliceAI**, **Enformer**, **Borzoi**, **AlphaGenome**) solve two coupled engineering problems on raw A/C/G/T sequence:
1. Scan DNA with **dilated 1D Convolutional Neural Networks (CNNs)** that automatically respect double-stranded **reverse-complement symmetry**.
2. Turn a sequence classifier into a single-base **variant effect predictor** using **In-Silico Mutagenesis (ISM)** — systematically mutating every base in software to see which letters the model actually relies on.

In this unit you train a reverse-complement equivariant dilated CNN on **real *E. coli* REL606 genomic DNA** (`data/dna_regulatory.npz`, shared with *Learn Genomics* Labs 01–04), audit two-layer genomic splits, build `RCEquivariantCNN` from scratch (`Builder 3`), and watch ISM rediscover real bacterial regulatory motifs without ever being told where they sit.

## What you'll be able to do

- Represent raw DNA as a **one-hot tensor** (`[4, L]`) and explain why reversing both axes computes its exact **reverse complement**
- Explain a **1D convolution** intuitively as a sliding motif scanner, and explain how **dilations** expand its receptive field exponentially without losing single-base resolution
- Enforce exact **reverse-complement invariance** ($f(X) = f(\text{RC}(X))$) by construction, and benchmark a CNN against a **canonical 4-mer** baseline
- Run **In-Silico Mutagenesis (ISM)** to discover which base pairs drive a model's prediction — and spot where single-base ISM fails on tandem repeats
- Build and verify `RCEquivariantCNN` from scratch (`Builder 3: dnacnn`)

## The core idea

What is a **1D Convolutional Neural Network** doing on DNA? Nothing exotic: it is a **bank of learned sliding motif scanners**.

Each filter is a small scoring table (say 7 bases wide × 4 channels for A, C, G, T) that slides across a 96-base DNA window one nucleotide at a time. Wherever the DNA matches its preferred pattern — like a bacterial ribosome-binding site (`AGGAGG`) or promoter (`TATAAT`) — that filter fires brightly. Stack a second and third layer on top, and deeper filters recognize *combinations and spacings* of motifs (like a ribosome-binding site sitting 6–10 bases upstream of an `ATG` start codon).

---

## 1. One-hot DNA and exact double-stranded symmetry

Convert a 96-base DNA string into a binary matrix (**one-hot tensor**) $X \in \{0, 1\}^{4 \times 96}$ using channel order `A = 0, C = 1, G = 2, T = 3`: each column has a single `1` marking which base sits at that position.

Now check a beautiful quirk of ordering the channels `A, C, G, T`: Watson–Crick pairing swaps `A ↔ T` (`0 ↔ 3`) and `C ↔ G` (`1 ↔ 2`), while taking the opposite strand reverses $5' \to 3'$ order. Together, computing the **reverse complement** of $X$ is literally reversing both array axes:

![Reverse-complement equivariant dilated CNN (Builder 3): sharing weights across both forward and reverse-complement strands enforces |f(x) − f(RC(x))| < 10⁻⁵, while exponentially growing dilations span distal enhancers.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-07a-rc-equivariant-cnn.svg)

$$\text{RC}(X) = X[\text{::-1}, \text{::-1}]$$

Because double-stranded DNA is the exact same physical molecule whichever strand you read, a regulatory element should receive the **exact same prediction** whether presented forward or reverse-complemented. A **strand-naive** CNN has to waste capacity learning every motif twice and still drifts when you flip a read.

Instead, wrap any 1D ConvNet encoder $g_\theta$ in symmetric strand pooling:

$$f_\theta(X) = \frac{1}{2}\Big(g_\theta(X) + g_\theta(\text{RC}(X))\Big)$$

Because $\text{RC}(\text{RC}(X)) = X$, plugging $\text{RC}(X)$ into $f_\theta$ swaps the two terms inside the sum and guarantees $f_\theta(\text{RC}(X)) = f_\theta(X)$ **identically by construction** (`rc_max_logit_diff = 0.0`).

## 2. Dilated convolutions vs. a bag-of-k-mers baseline

Ordinary convolutions only look at adjacent bases, so seeing 30–100,000 bases apart would take dozens of layers. A **dilated convolution** inserts gaps of size $d$ between filter taps, expanding the **receptive field** (how much DNA one output sees) exponentially while keeping exact base-pair resolution:
- **Layer 1** (`kernel=7, dilation=1`): spans **7 bp** — captures individual motifs like Shine–Dalgarno (`AGGAGG`) or the Pribnow box (`TATAAT`).
- **Layer 2** (`kernel=5, dilation=2`): spans **15 bp** — bridges a motif and its spacer.
- **Layer 3** (`kernel=5, dilation=4`): spans **31 bp** — sees the exact spacing between upstream regulatory elements and the `ATG`/`GTG` start codon!

![Dilated CNNs versus bag-of-k-mers: bag-of-k-mers discards motif order and spacing (scoring cooperative 10-bp dimers identically to flipped 200-bp hits), whereas dilated filters learn regulatory motif syntax and helical phasing.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-07c-cnn-vs-kmer-bag.svg)

Before celebrating your CNN, always run a strong simple baseline: **canonical (strand-invariant) 4-mer counts** fed into a linear classifier. On 1,444 training windows, 4-mer composition alone reaches **~79% balanced accuracy** by picking up local GC/purine bias — proving why simple baselines are essential, and highlighting what a CNN truly adds: **syntax (motif order & spacing)** and **base-pair-resolution attribution** via ISM.

## 3. Genomic splits: blocks plus 21-mer homology exclusion

Splitting random DNA windows leaks overlapping bases across train and test. Even splitting distant genomic regions can leak duplicated operons and mobile elements! In `bioml/genomics.py` we enforce **two layers of protection**:
1. Hold out entire contiguous **100 kb genomic blocks** (`block % 5 == 2`).
2. Extract every canonical 21-mer from training windows and drop any validation window sharing an exact 21-mer with training (compare `dev_before_exclusion` vs. `dev_after_exclusion`).

## 4. In-Silico Mutagenesis (ISM): asking the model what it actually learned

How do we verify the CNN learned real regulatory biology rather than a weird sequence artifact? **Poke every single nucleotide and watch the prediction move.**

Take held-out positive windows aligned in canonical orientation `[-60, +36)` (so positions `48..56` hold the Shine–Dalgarno ribosome-binding site and `60..62` hold the start codon). **In-Silico Mutagenesis (ISM)** replaces each position $i \in \{0, \dots, 95\}$ with each of the 3 alternative bases and averages how much the logit shifts:

![In-Silico Mutagenesis (ISM) sensitivity profile across a regulatory DNA window: saturating single-base edits reveal a sharp core transcription-factor binding motif standing cleanly above neutral flanking bases.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-07b-ism-saliency.svg)

$$\text{ISM}(i) = \frac{1}{3} \sum_{b \neq x_i} \big|f_\theta(X_{i \to b}) - f_\theta(X)\big|$$

When you run `course.py run 7`, even though the CNN was *never given a single motif annotation*, `ism_peak_position` lands squarely at **position 50–61**, with core regulatory sensitivity (`[46:63]`) nearly **2× higher** than neutral flanking DNA (`[0:30]`)!

## At the bench

After running the interactive workshop above, check your reverse-complement function and run the CLI experiments:

```sh
python practice/check.py 7
python course.py run 7
python fieldwork.py chloroplast   # optional: plant chloroplast k-mer holdout
```

1. Open `practice/learner.py`, implement `rc_dna`, and verify with `python practice/check.py 7`.
2. In the workshop above, toggle **Strand symmetry** between `rc_equivariant` and `strand_naive` and compare `rc_max_logit_diff`, `cnn_accuracy`, and `ism_core_to_flank_ratio`. Try varying `kernel ∈ {3, 7, 11}`.

## Builder 3: Build your own `RCEquivariantCNN`

Open `practice/builders.py` and implement `RCEquivariantCNN(channels=24, kernel=7)`:
- Stack dilated 1D convolutions (`dilation=1, 2, 4`) with residual connections, pool across sequence length, and enforce exact reverse-complement invariance in `forward`.
- Run the automated RC-symmetry assertion and real *E. coli* DNA benchmark:

```sh
python practice/build.py dnacnn
python practice/build.py dnacnn --reference
```

## Hand in

1. Report `dev_before_exclusion`, `dev_after_exclusion`, `kmer_baseline_accuracy`, `cnn_accuracy`, `rc_max_logit_diff`, `ism_peak_position`, and `ism_core_to_flank_ratio` for both `rc_equivariant` and `strand_naive`.
2. Explain why exact 21-mer filtering still allows diverged paralogs (e.g., 80% identity with 1 mismatch every 10 bp) to cross splits, and name what tool you would use on human or multi-species data (chromosome holdouts + MMseqs2/BLAST clustering).
3. Sketch how an AlphaGenome-style regulatory model uses ISM to evaluate a non-coding variant in the 5′ UTR of *PPP2R2B* (SCA12) — and state one failure mode of single-base ISM on **tandem repeat expansions** vs. point mutations.

<details><summary>Check your reasoning</summary>

Single-base ISM only tests fixed-length point substitutions, whereas a tandem repeat expansion (such as the CAG expansion in *PPP2R2B*) changes sequence length, promoter/chromatin spacing, and RNA secondary structure all at once. Instead of summing single-base ISM scores, you must score full-length reference vs. expanded haplotypes — and verify that the model's receptive field spans the entire locus.

</details>
