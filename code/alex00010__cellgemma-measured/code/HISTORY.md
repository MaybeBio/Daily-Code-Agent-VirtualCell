# History of the CellGemma repo

> **This was `README.md` until 6 Dec 2026.** The current front page, ordered by the line of work
> rather than by date, is [`README.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/README.md); the current direction is
> [`RESEARCH-LINE.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/RESEARCH-LINE.md). This file keeps what came before: what was tried day by
> day, the ideas dropped, and why. Translated and condensed on 7 Dec 2026; nothing was removed
> except working notes that live outside the published repo.

Downloaded 3 Dec 2026 from https://huggingface.co/google/cellgemma-e4b (version `6212145`, the only
one published at that date). Licence **Apache 2.0**: it can be used, modified, retrained and
published, commercially included. 51 files verified (size and SHA-256 of the weights).

## What is in this folder

| path | what it is |
|---|---|
| `model/` | the whole model (15.6 GB). Do not touch: it is the reference |
| `model/model-0000X-of-00003.safetensors` | language-model weights (Gemma 4 E4B, 8B parameters, 4.5B effective) |
| `model/decoders/<dataset>/` | 13 small decoders (3-layer MLPs of 32), one per dataset: `tahoe, l1000, emeraldbay, sciplex` (drugs), `k562, hepg2, jurkat, rpe1, vcc, norman` (CRISPR), `parse, dong, tisch` (cytokines and clinical). Each ships `mean_delta_global.json`, the dataset's "mean prediction" |
| `model/controls_sample.json` | example control cells: **only `tahoe` and `k562`** (100 each). For other datasets you must supply your own |
| `model/kg_sentences.json` | a descriptive sentence for 19,881 genes (to describe knockdowns and cytokines) |
| `docs/cellgemma-report.pdf` | the official technical report (92 pp.). Methods on pp. 20–38 |
| `try_model.py` | ready-made test script (the model card's code plus community fixes), loads from `model/` |
| `results/` | where every prediction is saved (JSON) |

## How the model works

**It is not a chat.** It takes text in a fixed format and returns a list of genes.

1. **Prompt**, always in this order with these exact labels: the official preamble, word for word
   (it is in `try_model.py`); the perturbation (drug: `Drug name:` + `Drug SMILES:` +
   `Concentration: 0.5 uM`; knockdown: `Gene knockdown:` + the gene's sentence from
   `kg_sentences.json`, not just the symbol; cytokine: the gene name plus its sentence; clinical
   treatment: the name as text; combinations one after another, each complete); `Source:` = the
   1,000 most expressed genes of the baseline cell, descending; `Mean Global prediction:` = the same
   for `max(0, control + mean_delta_global)` of the chosen decoder; then `Target: `, all wrapped in
   `<bos><|turn>user\n…<turn|>\n<|turn>model\n`.
2. **Stage 1 (the large model):** returns genes ordered `+GENE` (up) / `-GENE` (down) **relative to
   the dataset mean** (the residual), not relative to the cell. The order matters: the first ones
   move most.
3. **Stage 2 (the decoder):** turns that list into continuous expression and log-fold change.

Prepare expression data as in training: pseudobulk of the counts → coding genes only → normalise by
library size → `log1p`. HGNC symbols in upper case. Official settings: `do_sample=True`,
`temperature=0.7`, `max_new_tokens=8192`, no system prompt, no "thinking" mode. **Choose the decoder
of the dataset closest to your experiment**; they do not transfer across techniques (bulk vs single
cell), and for new data you have to train a new decoder, which is cheap and runs on a laptop.

## Known traps (Hugging Face discussions, 3 Dec 2026)

- **#9 SMILES:** the same drug written with a different SMILES (PubChem Kekulé, a different atom
  order) gives different predictions. Always use RDKit's canonical SMILES (`try_model.py` does).
  ~~The drug name barely matters~~ **corrected 4 Dec: the name matters a lot.**
  `cellgemma-microglia-eval` replaced `Drug name:` with `Unknown_Compound` keeping the same SMILES
  and the gene overlap collapsed (signed Jaccard 0.028 for rapamycin, 0.066 for MCC950; MCC950 went
  from +0.181 to −2.885). The model leans on the name as a shortcut. When comparing drugs, include
  or drop the name for all of them alike.
- **Run-to-run variability (4 Dec):** at `temperature=0.7`, two runs of the same prompt share only
  **0.124** gene overlap in their measurement. Anything serious needs several repeats and a
  consensus (they use 5 and require 3 of 5). Dose response is not monotonic either: MCC950 gave
  +3.51 → −6.31 → +1.23 at 0.05 / 0.5 / 5.0 µM.
- **It never predicts "nothing happens" (4 Dec):** DMSO (inert vehicle) produced 758 genes on
  average, sucrose 913, and a knockdown of `OR1A1` (olfactory receptor, 0 reads in microglia) 709.
  You have to subtract the background of an inert control, which is ~23 % of the genes.
- **#9 decoder:** it sometimes gives the opposite sign (a `+GENE` that goes down). It gets worse
  with very long outputs (~8,192 tokens), and can happen with short ones too.
- **#9 order of two drugs:** A+B ≠ B+A; averaging both orders helps. **#8 repeated genes:** keep the
  first mention of each (the official demo does). **#7** the model card's example has an
  indentation bug. **#12** `controls_sample.json` only ships `tahoe` and `k562`. **#16** the `vcc`
  decoder uses some old gene names (`HIST4H4` = `H4C16`): map them. **#4** if the baseline cell has
  many ribosomal/mitochondrial genes (`RPL*`, `RPS*`, `MT-*`) the model gets stuck repeating;
  remove them first. Batching (`padding_side="left"`, 8 at a time) is ~7× faster. **#5**
  `Concentration: 0.0 uM` is not "no drug": use an inert control (DMSO) and decoy drugs.
- A criticism worth keeping (`di-omics/cellgemma-knockdown-check`): over 20 knockdowns in K562 it
  did not beat the simple mean. **Always compare against the mean-shift baseline.**

## Running it on a laptop

32 GB of RAM, Intel Arc 140V GPU (no NVIDIA). It takes ~16 GB in bf16. **It works on CPU at
~1 token/s**; the Intel GPU runs out of memory, so the script defaults to CPU.

    .venv\Scripts\python scripts/try_model.py                                 # MYC knockdown in K562, 256 tokens (~5 min)
    .venv\Scripts\python scripts/try_model.py --example farmaco --tokens 1024 # Panobinostat in Tahoe (~18 min)

CPU timings: ~35 s to load plus ~1 token/s (256 tokens ≈ 4–5 min; 1,024 ≈ 18 min; the official 8,192
≈ 2.5 h). Fine for one-off checks; for many predictions, a free T4 or L4 is ~5–50× faster. Without
installing anything there is also the official browser demo
(https://huggingface.co/spaces/google/cellgemma).

## Retraining it: what it would take

Not possible on this laptop (a powerful NVIDIA GPU is needed). Full retraining needs > 60 GB of GPU;
with **QLoRA** (4-bit model plus a small trainable LoRA layer) it fits in a 16 GB T4, and the
checkpoint can be carried between free sessions through a private Hugging Face repo (a few hundred
MB with LoRA). Hugging Face's `Trainer` with `resume_from_checkpoint` saves the optimiser and the
data position; the same configuration must be used in both places; T4s do not do bf16 well, so
compute in **fp16** and watch for `NaN` (Gemma 4 in pure fp16 overflows: load in 4-bit with
`bnb_4bit_compute_dtype`); the per-layer embedding table (PLE, 6 GB) is not trained and stays
frozen.

**The hard part is the data, not the GPU.** Google did not publish the training code, but the
technical report's Methods describe the format in some detail.

## How the "correct" answer is built (from the technical report)

What you would need to reproduce in order to retrain is almost all written down. **Documented:**

- **The residual (M.2, p. 21):** `y_perturbed = max(0, x_control + Δ̄) + δ_residual`. The baseline is
  `x_base = max(0, x_control + Δ̄)` and what the model learns to predict is `δ = y_perturbed − x_base`.
- **Four kinds of mean `Δ̄`** (M.4–M.7, pp. 21–22), all mixed during training: per perturbation, per
  cell line, global (the one shipped in this repo) and additive for combinations. It was also
  trained with no prior (`Δ̄ = 0`), omitting the field. The prompt field and the instruction sentence
  change with each (Table M.2, p. 26).
- **How genes are ordered (M.8, p. 22):** by **absolute magnitude of the residual** `|δ_g|`, and
  **interleaved** one up and one down: `+g⁺₁ −g⁻₁ +g⁺₂ −g⁻₂ …`. When one direction runs out, the
  rest follow in a block.
- **How many genes:** not a fixed number; a per-dataset significance filter decides (Table M.4,
  p. 31): Wilcoxon score ≥ 3.0 / 3.7 / 4.2 depending on the dataset, or `|LFC| ≥ 2.0` in L1000. Some
  datasets filter nothing (Table A.2, p. 52).
- **Exact preprocessing (M.2.2, pp. 30–31):** 19,881 HGNC symbols; pseudobulk by balanced k-means on
  50 principal components with per-dataset `k` (3 to 20); normalise to a specific target depth per
  dataset (e.g. K562/Replogle 12,142, Parse 52,998) and `log1p`; pair each perturbed sample with its
  control by **optimal transport** (Sinkhorn); discard conditions with fewer than 3 pseudobulks.
- **Genetic perturbations and cytokines (M.1.1, p. 21):** the gene's sentence comes from **STRING**
  — its 20 strongest partners (confidence ≥ 0.700, backed to ≥ 0.400), serialised as
  `GENE functional OTHER`, the gene with its partners first and then the partners among themselves,
  capped at 500 words. That is exactly what is in `kg_sentences.json`.
- **Training (M.1.2, pp. 23–25):** full fine-tune with nothing frozen, 13,000 steps, batch of 256
  sequences, 16,384 context with packing, LaProp optimiser (not Adam), learning rate 5e-4 → 5e-5
  with 100 warm-up steps, bf16 with fp32 master weights, on 512 TPU v5p chips. Small datasets were
  weighted ×10. Prompt fields were dropped at random (p = 0.5) during training so the model would
  not depend on any one of them.
- **The decoder (M.1.3, pp. 27–28):** 12 features (sign, rank, number up, number down, plus 8 of
  prior type), 3 layers of 32, **asymmetric** MSE loss penalising overshoot ×50, 1 epoch with Adam
  at 1e-3, batches of 4,096 genes. This can be retrained entirely on a laptop.

**Left unclear, and why it matters:**

- **Sign and rank, from 0 or from 1.** The report says sign ±1 and rank from 1 (M.1.3); the model
  card's code uses 1/0 and rank from 0, per direction. Discussion #14 checked the 13 decoders'
  `BatchNorm` and they are compatible with **0/1**, not ±1: the published code is right and the
  report is miswritten. For the rank there is no way to tell, and it changes every reconstructed
  value (up to 0.09). **Whoever retrains the decoder must use the same convention for generation
  and evaluation, and say so.**
- **The instruction sentences** come from a curated set that was not published: only the 4 in
  Table M.2 are known. Use the same one always (the global one, as `try_model.py` does).
- **The train/test splits** were not published (discussion #1, unanswered). For new data it does not
  matter — you choose the split — but **you cannot check whether a gene was already in training**;
  discussion #17 asks exactly that, also unanswered.
- **The Pearson Δ metric** is defined two different ways within the report itself (discussion #13):
  over all genes, or only over the most changed. Pick one, say which, and give both if publishing.
- **The simple-mean column** in the report and in the model card do not agree (discussion #10), so
  numbers cannot be copied: compute the simple mean with your own data.
- **A real data bug:** SciPlex 3 was trained with the genes shifted by one position (discussion #6,
  unanswered). Careful with that decoder.
- **#23** (4 Dec): with greedy decoding (`do_sample=False`), in 3.6 % of 8,448 runs the sign pattern
  breaks and the model emits only `+` genes. Reproduced on CPU in float32, so it is not rounding.
  Another reason not to use greedy decoding.
- **#20:** confirms the per-dataset normalisation depths by measuring the repo's controls (Tahoe
  1,543, K562 12,142). Useful: normalising to 10,000 changes up to 26 genes of the top 1,000.
- **#18:** a real problem for combinations. With the global prior, the mean is counted **twice** when
  adding two single knockdowns and once in the double, so comparing "double" against "sum of
  singles" produces a false non-additivity effect. Unanswered.

**Conclusion:** reconstructing the format is feasible and the decoder is cheap to retrain. The real
risk is not getting the format wrong but **having nothing to compare against**: without the original
splits and with an ambiguous metric, the honest move is to fix the convention, publish it, and always
compare against the simple mean computed on your own data.

## 4 Dec 2026: the neurology gap was already taken

The most important thing found that day. **Someone had done the whole plan, with a negative result,
on 3 Dec 2026** — one day after the idea was written down.

**Hugging Face discussion #19 + the repo `raphaelhauser/cellgemma-brain`** (MIT, published 3 Dec):
"Fine-tuning on human brain Perturb-seq gives no gene-specific skill on held-out studies".

- LoRA rank 16, 96 updates, **24 Perturb-seq cohorts** of microglia, astrocytes, neurons and neural
  progenitors (Tian 2021, Leng, Lalli, Dräger and 8 more; the GEO accession table is in their
  README).
- **A brain decoder trained from scratch**, exactly step 2 of the plan here.
- **64 pass criteria fixed before training** (a preregistration), of which 30 failed.
- **No retrained variant beat the simple mean**, and neither did the model without retraining.
- The devastating part: **predictions scored just as well when assigned to the wrong gene**, and
  non-targeting controls (control sgRNA) still produced hundreds of genes in 3 of the 4 cohorts.
- Only 151 of 513 target genes had a strong measurable response: public brain data give little power.
- An independent audit of the result files confirms the verdict, and a Google employee replied
  acknowledging the result and the controls.

The same author's earlier repo, **`cellgemma-microglia-eval`** (2 Dec): zero-shot evaluation in
primary human cortical microglia with 5 documented failure modes, and one detail that matters a
lot — in their validation against real lab data, **stage 2's Spearman equalled the simple mean's in
every comparison**.

**What that meant here:** the 3–5 week plan (evaluate in neurons + QLoRA) was already done and
published, negative result included, with a preregistration and an audit. Redoing it adds nothing.
Two things of theirs could be reused without repeating work: the 24-cohort GEO table, and the fact
that public brain data give little power (151/513).

## The Hacker News points, checked against the technical report (4 Dec 2026)

**1. The simple mean: confirmed, and worse than HN said** (abstract, §2.2, Table A.9). CellGemma
recovers **48.9 %** of the achievable signal; the simple mean **32.7 %**; TxPert 30.8 %. The **7
published models all fall below the simple mean** on average, so under the usual convention (simple
mean = 0) they all score negative. Per individual fit: CellGemma beats the mean in **32 of 32**,
TxPert in 10 of 30, **GEARS in 0 of 16**. "Achievable signal" (Normalized Recovery, eq. M.13) is
normalised between the unperturbed control (= 0) and an **empirical ceiling of split replicates**
(= 1): half the observed cells are the prediction and half the truth. A reasonable definition, worth
copying.

**2. An unfair comparison? Half true, and it is two different things** (§M.3.2). **The freezing is
not general**: only the pretrained encoders of 3 models were frozen (Tx1-3B, STATE-SE 600M, scGPT),
with their heads retrained. **TxPert, GEARS, C2S-Scale 27B, Rhaister and the MLP were retrained in
full** — so the criticism does not apply to TxPert, which was the leading rival. The **residual
connection** is a legitimate warning, and Google measured it (A.3.2): an MLP given the same
empirical residual goes from 0.164 to 0.352 Pearson Δ, more than double. So **the larger half of the
advantage comes from the residual trick, not from the model** — and even so CellGemma reaches 0.426
and beats the residual MLP in 30 of 32 fits. The real bias nobody pointed out: TxPert was evaluated
with its public graphs (GO and STRING), not with Recursion's private graphs from the original paper.
Google says so: "may influence predictive performance".

**3. Nearest neighbour: not in the report, but already tried in the literature, and it loses.** The
report's unlearned rivals are only three: unperturbed control (δ=0), the simple mean in its four
variants, and the replicate ceiling. But **AmbiModBench** (arXiv 2609.32527, 26 Sep 2026) includes
exactly that predictor, the "nearest embedding", which copies the response of the most similar
training target. Result: **negative estimates**, i.e. worse than the simple mean. That gap is not a
mine, it is an alley already walked.

**4. Separating text from data: Google did the ablation, but only half of it** (A.3.2). **Removing
STRING from the prompt** drops Pearson Δ from 0.444 to 0.429 over the 16 genetic and cytokine fits,
and DEG Δ² (k=20) from 0.552 to 0.377. It shows most in knockdowns of genes never perturbed (K562:
0.453 against 0.372) — so the STRING text does contribute, above all for new genes. The pretraining
mix is **45 % CZ CELLxGENE + HCA, 45 % scBaseCount and 10 % WikiCrow** (gene summaries from the
literature): **the model did see unperturbed nervous tissue**, and gene summaries written as text.
**What Google did NOT measure, and it is the good criticism:** there is no pretraining ablation, so
nobody knows how much of the advantage comes from the 564 M cell profiles and how much from
WikiCrow. That gap is open. Also: it was fine-tuned from an already instruction-tuned Gemma 4
checkpoint, nothing frozen, with the 19,881 gene tokens randomly initialised. Third ablation: the
decoder's asymmetric loss (×50) raises Pearson Δ from 0.406 to 0.426, and even with a symmetric loss
CellGemma beats everything.

**5. Google's own strongest use case** is a genomic and 15,000-compound virtual screen to raise
GPNMB in thyroid carcinoma, **with real lab validation** (M.4). It is the strongest part of the work
and the least discussed. **6. Chronobiology:** there is no time or circadian variable anywhere. A
real, uncovered limitation.

## The literature context HN was missing (4 Dec 2026)

- **Ahlmann-Eltze, Huber and Anders, *Nature Methods* 2025** — "Deep-learning-based gene
  perturbation effect prediction does not yet outperform simple linear baselines". **This is the
  paper the whole simple-baseline debate comes from**, a year before CellGemma: 5 foundation models
  and 2 deep ones, none beat deliberately simple linear baselines. When CellGemma's report says
  "under the criterion of recent evaluation frameworks, where the simple mean is 0", this is what it
  means. **Cite it in anything published.**
- **AmbiModBench** (arXiv 2609.32527) — three evaluation failures: absolute metrics do not separate
  target-specific effects from shared background; **the usual metrics stay high even when the genes
  are shuffled**, so per-gene accuracy is never checked; and a score at one training size says
  nothing about coverage. It agrees with what the brain repo found (predictions score the same with
  the wrong gene). Hard fact: in K562, RPE1 and Norman, high absolute scores mostly reflect the
  shared background.
- **"Deep learning perturbation models can outperform baselines on calibrated metrics",
  *Nature Biotechnology*, Oct 2026** — **the counterpoint, and it goes straight at CellGemma's
  metric.** Over 14 datasets and 18 metrics it argues that the usual metrics, **Pearson Δ included**,
  are poorly calibrated and insensitive to real accuracy; they propose a positive control and
  recalibration. With well-calibrated metrics, deep models **do** beat uninformative baselines.

**Conclusion:** the HN debate ("the simple mean wins!") is a year behind. The real 2026 argument is
whether the metric itself works. For any evaluation of your own: report Pearson Δ **and** a
calibrated metric, and run the gene-shuffling test.

## The six ideas that were dropped, and why (3–4 Dec 2026)

All of them clinical, all dropped the same way — not for lack of ideas but for lack of access to
samples.

1. **Neurology / brain fine-tuning.** Taken on 3 Dec by `cellgemma-brain`, with a negative result,
   a preregistration and an audit.
2. **IFN-β in multiple sclerosis.** The finding ("high baseline ISG → weaker interferon response")
   is already published in Parse's preprint, and its link to MS non-responders is already in the
   literature (Comabella 2009, PLoS ONE 2013).
3. **Neuro-oncology.** The glioma cohort `GSE141383` has 9 samples, **no anti-PD-1** and a single
   treated patient (8 primary against 1 recurrent with radiotherapy + temozolomide).
4. **ICANS (CAR-T neurotoxicity).** Checked in the primary source: **GSE269379 has no CAR-T patient
   without ICANS** — the authors declare it ethically impossible, you do not tap a patient who is
   well — and **the blood was not sequenced** (the abstract's "paired blood and CSF" is cytometry),
   so the between-compartment comparison, which was the core, cannot be made. And the field filled
   up in 2025–2026: CART-GPT already predicts ICANS with scGPT (AUC ~0.8).
5. **Gene dosage in ALS (ATXN2 and SOD1).** Measured here: ATXN2, the only gene with a good gold
   standard, is **invisible to the model** — 0 of 11 replicates name it, with lists of 317–553 genes
   that closed on their own, while **APP is named 11 of 11**. There is a **detection threshold by
   baseline expression rank** (~top 300 in A549): APP sits at 268, ATXN2 at 462. The one time ATXN2
   appeared (panobinostat, rank 740) was in a list of > 1,024 genes, twice as long → **detection
   follows list length, not biology**. And the potent drug is indistinguishable from the vehicle
   (466 vs 438 genes on average). Meanwhile the genes the model **can** see have no right answers:
   APP has 1,113 AIDs in PubChem but all are literature extractions over 1–69 substances about Aβ
   aggregation and γ-secretase, **none measures expression**; SOD1, ~4 structures and zero inactives.
   **The gene with answers is not measured; the gene that is measured has no answers.**
6. **A compound screen against public actives.** The labels are artefacts — see
   [`OPEN-QUESTIONS.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/OPEN-QUESTIONS.md) A11: 25 distinct Murcko scaffolds in 25 compounds, 19 of
   25 with a structural alert, and the "clean" ones are etoposide, digoxin and similar.

**Two corrections this file owes:** neither SOD1 nor ATXN2 is an L1000 landmark (`pr_is_lm=0`, BING
only) → validating against L1000 on them is **circular**; and the note "the name does matter" was
premature when written — what is firm is that **the model is not invariant to the molecular graph**
(Kekulé degrades 8/8; reordering atoms, 3/16), so always canonicalise with RDKit.

**And a risk worth keeping in view:** Bai et al. 2026, seven L1000 models with the SMILES zeroed →
Δ ≤ 0.012 Pearson, and a drug-blind MLP ties (0.637 vs 0.633). They may not be reading the molecule
at all.

## 7 Dec 2026, afternoon: the audit of the preprint's limitations (v1.2.0)

Every limitation of the manuscript was listed -- the ones written down and the ones a hostile
reviewer would raise -- and each was checked against runs and results already stored. Five analyses
came out of it, five new findings, and one retraction:

- **Retraction #17.** "The turn wrapper raises sign agreement from 69.2 % to 86.4 %" does not hold:
  those batches also differed in which compounds were prompted and in how long the lists are. With
  both held fixed, 74.7 % against 72.6 %. What the format does change -- the shape of the output and
  the agreement between two replicates of one compound -- survives every control
  (`format_or_compounds.py`).
- **Weakened.** With the run as the unit the shipped prior beats the emitted sign by 2.19 points in
  the wrapped compound batch; the model only wins in the globin knockdowns, by 1.29 points over the
  whole list (`sign_unit_is_the_run.py`). And "agrees with real K562" means agreement with a mean
  over 236 CRISPRa perturbations: for KLF1, the only perturbation whose own response is stored,
  agreement drops from 82.6 % to 50.2 % (`reference_is_a_mean.py`).
- **Strengthened.** The identity result replicates over 50 compounds, including 12 that differ by a
  single substituent and 4 prompted with real drug names and aromatic SMILES
  (`identity_other_batches.py`). The neuron ceiling is not just smaller effects: the typical Tian
  response is the size of its own split-half noise (`ceiling_effect_size.py`).
- **Numbers corrected in the preprint**: what was reported as "median 192 generated tokens" are gene
  mentions (the median run generates 716 tokens), and the all-"+" count is 61 of 112 runs, not of 96
  (96 came from the old alternation filter, which the paper does not use).

The preprint was rewritten accordingly. Still not done, and still the cleanest test: the four B2
compounds at 4 bits **with** the wrapper.

## From 5 Dec 2026 on: measuring instead of looking for an idea

The repo changed direction. Instead of looking for a clinical application, it characterises what the
model does, with one script per claim and no GPU. The current line, the seven rules and the next steps
are in [`RESEARCH-LINE.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/RESEARCH-LINE.md); the measurements, in `findings/`; the seventeen
retracted headlines, in [`findings/what-fell-apart.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/what-fell-apart.md). The abstention
wrapper that came out of this period is in [`IDEA-abstention.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/IDEA-abstention.md), and
`preflight.py` — the pre-check that says, gene by gene, whether CellGemma can see your gene in your
cell — in [`findings/neurology-table.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/neurology-table.md).

## First test run (3 Dec 2026)

`try_model.py` (MYC knockdown in an example K562 cell, 256 tokens, CPU): prompt of 4,484 tokens, 33 s
to load, 256 tokens in 260 s. Result in `results/20261203-195511_knockdown_k562.json`.

- Down: NPM1, NOLC1, HSPD1, HSPE1, PAICS, C1QBP, PABPC4, HMGA1, PTMA → classic MYC targets
  (ribosome biogenesis, nucleolus, nucleotide synthesis, chaperones).
- Up: TXNIP, BTG1, BTG2, DDIT3 (growth arrest, stress) and GYPB, ALAS2 (erythroid differentiation of
  K562 on losing MYC).
- Biologically sensible. Note that at 256 tokens the output is clipped (the official setting is
  8,192). With the Intel GPU (`--xpu`) it failed: `UR_RESULT_ERROR_OUT_OF_RESOURCES`.

## Links

- Model: https://huggingface.co/google/cellgemma-e4b · discussions:
  https://huggingface.co/google/cellgemma-e4b/discussions
- Documentation: https://gemma.ai/models/cellgemma/model-card/ · technical report:
  https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf · the official demo's
  code: https://huggingface.co/spaces/google/cellgemma/blob/main/engine.py
- SMILES and decoder test bench (discussion #9): https://github.com/dsugurtuna/cellgemma-chemistry-bench
- AnnData bridge + decoder kit: https://github.com/LEEGIYEONG/anndata-cellgemma
- **Brain, negative result with a preregistration:** https://github.com/raphaelhauser/cellgemma-brain
  · discussion https://huggingface.co/google/cellgemma-e4b/discussions/19
- **Microglia, zero-shot and 5 failure modes:** https://github.com/raphaelhauser/cellgemma-microglia-eval
- The paper that started the simple-baseline debate: Ahlmann-Eltze, Huber and Anders,
  *Nature Methods* 2025, https://doi.org/10.1038/s41592-025-02772-6
- The counterpoint, arguing Pearson Δ is poorly calibrated: *Nature Biotechnology*, Oct 2026,
  https://doi.org/10.1038/s41587-026-03307-w
- AmbiModBench (gene-shuffling test and nearest-neighbour predictor): https://arxiv.org/abs/2609.32527

**To download the weights** (they are not in this repo; it only fetches what has changed):

    .venv\Scripts\python -c "from huggingface_hub import snapshot_download as s; s('google/cellgemma-e4b', local_dir='model')"
