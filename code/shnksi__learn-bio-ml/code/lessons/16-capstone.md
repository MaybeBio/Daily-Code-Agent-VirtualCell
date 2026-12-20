# Freeze a model and defend the study

> **Before this:** Units 01–15 · **Biology companion:** *Learn Genomics* Part 12 (Ch 57–58: practice & ethics) & optional Part D (`D4`–`D5` SCA12, `lab-11`, `lab-12`) · **Time:** 6–10 h

Across 15 units you have moved from splitting 72 mice all the way to RoPE protein Transformers, reverse-complement DNA CNNs, flow matching, single-cell VAEs, spatial graphs, contrastive alignment, SE(3)-equivariant 3D networks, LoRA, calibration, and active learning.

Now comes the final discipline that every serious bio-AI lab — **Chai Discovery**, **Lila Sciences**, **Anthropic/OpenAI Bio**, academic research groups — looks for first: **can you preregister a fair baseline, freeze a reproducible artifact before ever touching test labels, defend an honest or negative result without moving the goalposts, and design the next independent experiment?**

This capstone comes in two parts:
1. **Part 1 — The Frozen Study Protocol (Hands-On):** Run, hash-freeze, independently score, and replay the complete mouse protein study (`40 train / 12 dev / 10 calibration / 10 reserved final` animals) alongside a completed [MODEL-CARD.md](https://github.com/shnksi/learn-bio-ml/blob/HEAD/MODEL-CARD.md).
2. **Part 2 — Your Frontier Bio-AI Capstone Track (Portfolio Project):** Apply this exact scientific protocol to one of three open-ended portfolio tracks — including an explicit **SCA12 (*PPP2R2B*) regulatory & therapeutic track** — in [STUDY-GUIDE.md](https://github.com/shnksi/learn-bio-ml/blob/HEAD/STUDY-GUIDE.md).

## What you'll be able to do

- Execute a **four-way biological split** (`train / dev / calibration / final`) where model selection, probability calibration, and final evaluation never touch the same animals
- Explain why **logit pooling** differs from **probability averaging** across replicates — and why freezing preprocessing and pooling inside the checkpoint prevents training–serving skew
- **Preregister** a trivial **prevalence baseline** alongside linear and MLP candidates, hash-freeze the winner with **SHA-256**, and open the reserved final mice exactly once
- State precisely what a **test-set bootstrap interval** does (and does *not*) measure, and write a peer-defensible **Model Card**

## The core idea

In science, the easiest person to fool is yourself. If you peek at the test set, notice the MLP beat logistic regression by one mouse, tweak a hyperparameter, and report the new score, your test set is no longer a test set — it just became a second training set.

The **frozen-study protocol** turns scientific honesty into verifiable engineering:
1. Lock the candidate list and selection rule **before** running.
2. Bundle preprocessing statistics, feature order, model weights, and calibration temperature into **one immutable checkpoint** (`frozen.pt`) with a **SHA-256 fingerprint**.
3. Open the 10 reserved final mice **only once**, verify the checkpoint's hash automatically, and report whatever happens — even if the trivial prevalence baseline wins!

---

## 1. Register, pool, calibrate, and freeze the analysis

Use the fixed whole-mouse partition (`SPLIT_SEED = 381`): **40 training**, **12 development**, **10 calibration**, and **10 reserved final** mice (15 technical replicates per mouse, zero animal overlap across all four splits). All training medians, means, standard deviations, exact feature names, and column order are stored **inside** `frozen.pt` so inference never silently breaks on a reordered CSV.

![Preregistered five-stage capstone workflow — locking cohort splits, thresholds, calibration, untouched test evaluation, and bit-for-bit shuffled CSV replay — plus the three Frontier Bio-AI Capstone Tracks.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-16-frozen-study-pipeline.svg)

### Lock down the exact pooling equation

At inference time, we average a mouse's replicate **logits**, divide by calibration temperature $T$, and apply sigmoid once:

$$p_{\text{mouse}} = \sigma\!\left(\frac{1}{T} \cdot \frac{1}{m}\sum_{r=1}^{m} z_r\right)$$

Check by hand why **pooling logits ≠ averaging probabilities**: for two replicates with logits `[-2, 1]` at $T = 1$:
- Mean logit is `-0.5`, giving $\sigma(-0.5) \approx \mathbf{0.378}$.
- Averaging probabilities gives $(\sigma(-2) + \sigma(1))/2 \approx \mathbf{0.425}$.

Writing and freezing the exact pooling equation in code eliminates silent **training–serving skew**.

### The four-step freeze checklist (before touching final test mice)

1. Fit three preregistered candidates on the **40 training mice**: **`prevalence`** (always predicts the training base rate), **`linear`**, and **`mlp`**.
2. Pick the winner strictly by lowest animal-level **development Brier score** on the **12 dev mice** (breaking exact ties by simplicity).
3. Fit scalar temperature $T$ on the **10 separate calibration mice** (keeping calibration strictly independent of model selection!).
4. Save `frozen.pt` and record its **SHA-256 hash** and all development scores in your Model Card **before** running `course.py final`.

> **Why keeping `prevalence` in the race matters:** On small, noisy biological cohorts (40 training / 12 dev mice), the constant **prevalence baseline can legitimately win on Brier score!** Accepting and defending that negative result — instead of secretly tweaking hyperparameters until a neural network looks better — is the single strongest signal of real research judgment.

## 2. Audit what the bootstrap interval does — and does not — cover

After opening the 10 reserved final mice (`runs/16/final.json` and `predictions.csv`), report sensitivity and specificity **with exact denominators** (with only 5 mice per class, a single mistake shifts sensitivity or specificity by `0.20`!), alongside raw vs. calibrated Brier and log loss.

The **95% percentile bootstrap interval** resamples those 10 test mice with replacement. Be exact about what it measures:
- **It covers:** finite-sample noise on the test set *conditional on this fixed checkpoint and this study*.
- **It does NOT cover:** variance from retraining on new training mice, calibration variance, or transport error to a different laboratory or instrument!

## Run the frozen study in exact order

After completing the interactive workshop above (where **Step 4** keeps final evaluation behind its own separate button), execute the exact CLI freeze-and-replay workflow:

```sh
python practice/check.py 16
python course.py run 16
```

Inspect `runs/16/metrics.json`. Record the selected candidate, all three development Brier scores, fitted temperature $T$, and `artifact_sha256` inside your Model Card **before** running `course.py final`:

```sh
cp MODEL-CARD.md runs/16/model-card.md
python course.py final
python course.py predict data/example-panel.csv runs/16/example-predictions.csv
```

- `course.py final` verifies that `frozen.pt`'s SHA-256 hash, dataset checksum, feature order, and reserved test mouse IDs match the registered run byte-for-byte before scoring the 10 final animals.
- `course.py predict` tests fresh-process CSV inference on an arbitrary column ordering containing missing values.

## Part 2: Choose a Frontier Bio-AI Capstone Track

Once your frozen mouse study passes the graduation rubric (`80/100`), apply this exact same discipline (preregistration, homology/donor/context split, strong simple baseline, calibration, Model Card, reproducible code) to one of the three **Frontier Portfolio Tracks** in [STUDY-GUIDE.md](https://github.com/shnksi/learn-bio-ml/blob/HEAD/STUDY-GUIDE.md):
- **Track 1 — Genomics & SCA12 (*PPP2R2B*) Track:** Regulatory sequence, variant effect & isoform analysis uniting *Learn Genomics* Part D (`D1`–`D5`, `lab-11`, `lab-12`) with Units 06, 07, 14, and 15.
- **Track 2 — Virtual Cell & Perturbation Track:** Multi-donor single-cell NB-VAE & perturbation response study audited against control-mean and linear baselines (uniting Units 05, 10, 12, 15).
- **Track 3 — Protein Structure & Active Design Track:** Homology-split ESM-2 / EGNN stability & active-learning wet-lab batch selector (uniting Units 06, 09, 13, 14, 15 and `tools/esm2_probe.py`).

## Hand in

Submit `runs/16/model-card.md`, `frozen.pt`, `metrics.json`, `final.json`, `predictions.csv`, and `example-predictions.csv`. Include **one negative result from earlier units** (for instance, naive VAE perturbation arithmetic losing to linear transfer in Unit 10, or full fine-tuning miscalibrating Brier in Unit 14), **one untested biological confound**, and **the exact independent experiment you would fund next**.

<details><summary>Check your reasoning</summary>

Touching the final 10 mice to break a tie or tune a setting turns your test split into a development split and invalidates the final estimate. Defending an honest negative result — such as keeping a prevalence or linear baseline when sample size cannot justify a neural network — shows far stronger scientific rigor than an overfitted accuracy headline.

</details>
