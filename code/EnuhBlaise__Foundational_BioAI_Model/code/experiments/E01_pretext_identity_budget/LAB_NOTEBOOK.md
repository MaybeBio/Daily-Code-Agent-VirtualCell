# Lab notebook — E01 pretext budget

Dated log. Short entries. Observation → interpretation → decision.

## 2026-12-01

**00:15 Set-up.** Read README, CONSTRAINTS, project findings
(`claude/model-training-evaluation-findings.md`). Prior result: pretraining
gain +0.016 probe F1 (CI includes 0); depth R² rises during training. Prior
next step proposed "give the model depth as an input". I decided to first
measure *why* depth wins: how much loss each factor can explain.

**00:17 Environment.** The user's computer VM had 1.5 GB disk free; a torch
wheel did not fit. Work moved to the cloud workspace (2 CPU, 7 GB RAM). The
repo was copied file by file. `download.pytorch.org` blocked; torch from PyPI.

**00:19 Full repo checks.** `pytest`: 114 passed. `smoke_test`: runs; verdict
"does NOT beat scaled_pca" (0.378 vs 0.841). Started `pretrain_synthetic`
and `leakage_ablation` in the background (140 s per epoch at 512 tokens).

**00:20 Real data.** Census, 10x, GEO, figshare, zenodo, HF: all blocked.
`raw.githubusercontent.com` open. Found cellxgene's example PBMC3k. `.X` is
scaled, `.raw` is log1p CP10K. Recovered integer counts exactly by dividing
each cell by its smallest non-zero expm1 value (max deviation 6e-5).
Decision: use PBMC3k as the real-data check. Limitation: one donor, so
random split only.

**00:27 Estimator problem.** Count-table oracle on default regime: reducible
loss 0.033 nats at 3k cells, 0.073 at 12k; the identity share moved from
0.20 to 0.45. Full-conjunction tables are too sparse; "unique" contributions
came out negative (impossible for a true oracle). Decision: a small MLP
oracle (gene embedding + depth + batch + type) is the primary estimator.
Tables stay as a non-parametric lower bound.

**00:40 MLP oracle, default regime, 3k cells.** Reducible 0.135 nats = 5.7 %
of the gene-only loss. Shares: depth 0.46, batch 0.27, type 0.28. All
unique contributions positive. Supports H1.

**00:45 Workspace restart** killed all background jobs, including
`pretrain_synthetic` at epoch 3. Decision: every long job is now a
resumable script writing JSONL (`scripts/run_budget.py`, `run_sweep.py`).

**00:50 Added module tokenizer** (`lib/module_tokenizer.py`). k-means on
z-scored genes gives uneven modules (sizes 1 to 55, many singletons). Kept
as is for the first test; better gene grouping is a follow-up.

**00:55 First sweep result.** Default regime, seed 0: pretrained probe F1
0.185, untrained 0.326, PCA 0.855. Pretraining *reduced* identity
information by 0.14. Earlier notebooks (64 tokens) saw +0.016. With 256
tokens the depth channel (sequence length) is open, and the model uses it.

**01:05 Notebook 00 finding.** PBMC3k has 70 % singleton non-zero counts;
the simulator has 20–29 % at the same depth. Cause: the simulator has 1,000
genes, real data ~14k, so simulated per-gene counts are higher. The
simulator is optimistic for any per-gene prediction task. Record as a
simulator realism gap (suggest `n_genes` ≥ 5,000 for budget studies).

**01:20 Sweep: every regime so far has a NEGATIVE gain** (−0.10 to −0.16).
Probe F1 falls steadily over epochs while val loss falls.

**01:25 Key anomaly.** The trained model's val loss (2.142, default) is
BELOW the oracle that knows depth + batch + cell type (2.254). The oracle
is not an upper bound for the model. Something other than these factors
predicts the target.

**01:30 Hypothesis: the per-cell bin histogram.** Per-cell equal-frequency
bins fix each cell's bin histogram by construction. The visible tokens'
bins tell which bins the masked tokens must fill. Test: MLP oracle at the
masked positions with only (gene, histogram of visible bins).
Result (default): CE gene-only 2.404 → gene+histogram 2.077 (−0.327 nats).
All biological factors: 2.288 (−0.116). Histogram + all factors: 2.026.
Cell type adds 0.015 nats on top of the shortcut.
**Interpretation:** the masked-value loss with per-cell bins is mostly a
counting puzzle about the cell's own histogram. That shortcut is ~3× the
whole biological budget. The model learns it (loss 2.142 sits between).
**Decision:** add RQ3c — `global_binned` tokenizer (bin edges fitted once on
pooled training values). The histogram is then free, so the shortcut should
shrink.

**01:32 Real data (PBMC3k) budget:** 12.1 % of CE(gene), type share 0.58.
My prediction in notebook 00 (smaller on real data) was WRONG. PBMC types
(monocytes, T, B, NK) differ much more than the simulator's types, and that
outweighs the extra sampling noise. Recorded as a falsified prediction.

**01:40 Second workspace restart** killed the sweep after 9 runs. Resumed
from `sweep.jsonl`; no work lost.

**01:45 Global bins (RQ3c) budget.** Biological budget rises to 0.387 nats
(15 % of CE(gene); PBMC3k 0.687, 28 %) but depth takes 78–80 % of it.
Reason: with CP10K values and corpus-level edges, a count of 1 maps to a
bin that depends only on the cell's depth. Global bins remove the counting
puzzle but open a pure depth channel. The histogram oracle still gains
0.40 nats (now as a depth readout). Prediction: no improvement in gain.

**01:50 Shortcut oracle, all 9 regimes.** Shortcut 0.15–0.41 nats vs
biological budget 0.08–0.17 nats. Largest when shallow (more ties), smallest
when deep (0.145). Type information beyond the shortcut: 0.005–0.071 nats,
largest in `ideal` and `strong_identity`. The trained model's loss lies
between the biology oracle and the histogram oracle in 8 of 9 regimes;
in `deep` (small shortcut) it stays above the biology oracle.

**01:55 Seed-0 sweep complete for regimes.** Gain is negative in all 9
regimes (−0.10 to −0.25). Spearman(gain, identity nats) = −0.27. **H2 is
not supported** in its pre-registered form. The probe curve shows a small
positive gain at epoch 2 in several regimes, then a steady fall. Depth R²
of the embedding is higher than untrained in every regime.

**02:00 Interventions, seed 0.** thin_q10: −0.147 (sim), −0.198 (PBMC3k).
global: −0.178 (sim). module32: +0.006 (sim), but its untrained baseline
is only 0.305 (k-means modules discard information; PCA 0.855). Per-cell
bins on PBMC3k: −0.060.

**02:05 Repo reference run** `pretrain_synthetic` restarted at 1 thread:
272 s/epoch, ~90 min. Running beside the sweep.

**02:25 Seed-1 sweep complete** (36 runs total, 2 seeds × 18 configs).
Gains for every regime are negative for both seeds. Spearman(gain, identity
nats) = −0.33 (p 0.38). H2 not supported. Exploratory: retention
(pre/untrained) vs identity nats ρ = 0.63 (p 0.07).

**02:30 Competing explanation.** The fall in probe F1 might be generic
(training overwrites a strong random-feature encoder). Designed a causal
control: `presence` stem sees detected genes and a mask flag, no bins.
Target unchanged. Prediction if the shortcut drives the fall: presence
model loses less.

**02:40 Arms for test-donor confirmation fixed before any presence result:**
repo default, presence-only (causal control), modules (only arm with
non-negative validation gain).

**02:55 Presence-only, default, seed 0 (val):** +0.060 (0.479 vs 0.419).
First positive gain in the study.

**03:00 Test donors (notebook 04, seed 0):** default −0.105 [−0.141,
−0.055]; presence −0.002 [−0.017, +0.028]; modules −0.003 [−0.016,
+0.028]. All far below scaled PCA (0.869). The shortcut explains the
damage. Without it, pretraining is neutral, not useful.

**03:15 Presence-only, all 4 validation runs positive:** sim +0.060 / +0.018,
PBMC3k +0.046 / +0.029. PBMC3k presence-only probe F1 0.79 vs 0.57 for the
repo default. Its validation loss is the highest of all arms (2.37 sim).

**03:20 Synthesis written** (notebook 05, README §7–9). Corrected one range
during the check: shortcut/biology ratio is 1.1–3.7× (the `deep` regime is
1.1×), not 1.3–3.7×.

**03:25 Repo reference runs.** `pretrain_synthetic` at epoch 10/20 after
53 min (1 thread). Started `leakage_ablation` in parallel.

**03:55 Repo `pretrain_synthetic` finished** (20 epochs, 97 min at 1
thread). Test donors (2): pretrained 0.203, untrained 0.350, scaled PCA
0.893. Depth R² 0.92 vs 0.83. Same direction and size as E01's small
models (−0.15). The finding is not an artefact of the small E01 model.

**04:50 Repo `leakage_ablation` finished.** Random split: pretrained 0.190,
untrained 0.375, PCA 0.902 (donor split: 0.203 / 0.350 / 0.881). Split
leakage barely moves any row; the pretraining loss of identity (−0.19) is
the dominant effect. All three repo experiments and the test suite were run.
