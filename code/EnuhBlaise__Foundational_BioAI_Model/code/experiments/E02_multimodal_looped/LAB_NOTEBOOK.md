# Lab notebook — E02 multimodal budget and looped transformers

Dated log. Short entries. Observation → interpretation → decision.

## 2026-12-01

**05:00 Scope.** User request: repeat E01's approach on a multimodal dataset;
add the looped transformer as a research objective. Decision: RNA + surface
protein (CITE-seq), because protein counts are high (low sampling noise)
and antibody panels mark identity — the two properties that bear directly on
E01's constraints.

**05:02 Data access.** Reachable: GitHub raw, PyPI only. Zenodo, figshare,
ExperimentHub, 10x, GEO, S3/GCS blocked; GitHub code search needs a login.
Found the CiteFuse package's `CITEseq_example.rda` (ECCITE-seq PBMC control,
Mimitou et al. 2019): 500 cells, RNA 19,521 genes, ADT 49, HTO 4. Parsed
without R (`rdata`). Integer counts confirmed.

**05:05 Real-data facts used for calibration.** ADT library median 1,510
(p5 588, p95 4,100); zero fraction 0.18; isotypes 0–8; CD4 protein bimodal
(median 5, p90 401) while CD4 mRNA is detected in 12 % of cells; several
weak antibodies (CD3 median 4, CD45 median 1; CD14, CD19 weak in this
sample); RNA–ADT depth correlation 0.42.

**05:10 Simulator calibration (3 rounds).** First version: ADT library
p95/p5 = 42 (real 7) and zeros 9.5 % (real 18 %). Cause: protein level
scaled exponentially with the continuous programme weight. Fix: a sigmoid
on/off link (surface markers are near binary) plus lower background. Final:
library p5/p25/p50/p75/p95 = 459/965/1476/2210/3937 (real 583/973/1450/
1981/3751 after QC), zeros 0.16 (0.19), depth correlation 0.45 (0.37).

**05:15 Hashtags and labels.** Otsu per hashtag on CLR: 4 samples
(93–130 cells), 39 doublets removed → 461 cells. Three Leiden label sets
(RNA / protein / joint). Agreement only partial: ARI 0.43 (RNA vs protein).
Decision: report every real-data probe against all three; joint = headline.

**05:20 Design.** Subclass the repo `SingleCellDataModule` (no change to
`src/`); register source `citeseq_synthetic`, stem `mm_expression`, backbone
`looped_set_transformer` (repo `_Block` reused, input injection, state starts
at 0 so the first pass sees x, not 2x).

**05:25 Oracle bug.** First real-data budget: ADT budget 0.04 nats — not
credible. Cause: E01's oracle uses 8,192-token batches → ~2 optimizer steps
per epoch on 11k real protein tokens. Fixed: batch scaled to ~50 steps per
epoch, 40 epochs for small data. Re-estimate: 0.175 nats.

**05:28 Real runs too short.** 223 training cells × 10 epochs = 20 steps;
RNA CE stayed near uniform. Fixed: 70 epochs on real (~140 steps, matched to
simulated). Restarted the sweep; no results lost (none kept).

**05:31 RQ1 results.** Protein tokens (per-protein bins): budget 0.285
nats sim / 0.175 real (RNA 0.138 / 0.118); identity 0.20 vs 0.04 nats sim.
Shortcut < biology for protein (0.13 vs 0.25 sim). Per-cell protein bins:
shortcut 0.63 sim / 0.33 real — 3–5× biology. RNA PCs explain 62–67 % of the
protein budget. H1 supported.

**05:45 Early RQ2 (real, std2).** A −0.13/−0.08 (E01 reproduced on real
multimodal RNA). B −0.02/−0.02. C −0.11/−0.03 (against prediction). D
+0.01/+0.03. F −0.12/−0.14 (shortcut arm worst, as predicted). E (protein
only) probe F1 0.30 untrained AND pretrained, while protein PCA gets 0.84.

**05:50 Binding problem (new finding).** With a fixed protein panel every
cell has the same 49 tokens. The stem adds gene and value-bin embeddings;
mean pooling of the pooled tokens keeps the bin histogram, not which
protein is high. Test at initialization (real): protein-only 0.30 → 0.58
with a value-scaled gene embedding (`bind_values`); vs protein labels 0.26 →
0.72. Decision: add arms G (= C + binding) and H (= E + binding), run after
the planned sweep. Pre-registered: binding raises protein-only probe F1 by
> 0.2 after training as well.

**06:40 Simulated RQ2 (std2), both seeds in.** Gains: A −0.09, B −0.06,
C −0.04, D +0.00, E −0.04, F −0.12. Absolute probe F1 0.24–0.45, far below
PCA (RNA 0.85, protein 0.96, joint 0.95). Protein-only (E) 0.36 vs protein
PCA 0.96: the binding problem dominates on simulated data too. H2 not
supported in its pre-registered form (no protein arm is positive); the F
prediction (worst) holds on both datasets.

**06:45 Started arms G/H** (binding) as a third process.

**06:50 Pre-registration of the test-group confirmation (notebook 04),
written before G/H and the remaining RQ3 results are seen.** Simulated
data, seed 0, repo `evaluate()` on test donors, all mandatory baselines:
A/std2 (E01 reference), D/std2 (best planned arm on validation, both
datasets), G/std2 (binding), G/looped1x4 and G/std1 (iso-parameter looping
contrast on the bound arm). Real data: same arms, probe on the held-out
test sample only (one sample → no donor-level interval).

**07:30 Arms G/H (binding), 2 seeds.** Untrained probe F1 rises strongly:
H (protein only) sim 0.88–0.90 (E: 0.36–0.43; protein PCA 0.96), real
0.58–0.68 (E: 0.30–0.35). Pre-registered prediction (binding raises
protein-only probe F1 by > 0.2 *after training*): sim H 0.76 vs E 0.36
(+0.40) — supported; real H 0.41–0.47 vs E 0.30–0.40 (+0.09) — not
supported. Gains after pretraining: H −0.12 (sim), −0.18/−0.22 (real);
G +0.01/+0.00 (sim), −0.10/−0.05 (real).
**Interpretation:** binding fixes access to protein information in the
pooled embedding. Masked-protein pretraining still degrades it, even where
the oracle shows biology > shortcut for protein tokens. So the histogram
shortcut is not the only cause. Candidate: the pooled embedding is not what
the objective trains (objective–readout mismatch). Test: probe the model's
imputed protein profile (added as a metric to notebook 04).

**07:32 Notebook 04 (test confirmation) started.**

**08:10 Test-group confirmation (notebook 04, seed 0).** Simulated test
donors, repo evaluator: A −0.114 [−0.177, −0.069]; D +0.016 [−0.010,
+0.027]; G/std2 +0.003; G/looped +0.006; G/std1 +0.007 (all intervals span
0). All far below scaled PCA (0.869) and protein PCA (0.951). Real test
sample: A 0.626 vs untrained 0.702; D 0.778 vs 0.783; G 0.69–0.72 vs
0.76–0.77; joint PCA 0.944.

**08:12 Readout result (key).** The protein profile the model imputes from
RNA alone (all proteins masked) is WORSE after training: D sim 0.105 vs
0.318 untrained; real 0.325 vs 0.735; G 0.10–0.13 vs 0.30–0.32 (sim).
**Interpretation:** with 25 % of proteins masked, the model learns to
predict a masked protein from the *other proteins* (and ADT capture), not
from RNA. The cross-modal route that the oracle values at 62–67 % of the
protein budget is not learned. Caveat: 100 % masking is outside the
training distribution.
**Decision:** direct test — arms I (RNA presence → all proteins masked) and
J (RNA values → all proteins), 2 seeds, both datasets, readout recorded.
Prediction (pre-registered): I and J have a positive gain and a readout
above untrained, on both datasets.

**08:35 Arms I/J (all proteins masked), 10 epochs, 2 seeds.** Sim: I +0.065
/ +0.014 (both > 0), J +0.004 / −0.025. Real: I −0.019 / −0.016, J −0.047
/ −0.063. Readout still below untrained in every run. Masked-protein CE
(sim) 2.36–2.41 — no better than the protein-marginal oracle (2.338); the
RNA-PC oracle reaches 2.146. **The model has not learned the RNA → protein
map in 140 steps.** Pre-registered prediction: partly supported (sim I
only).

**08:55 Decisive check: arm I, 40 epochs, sim seed 0.** Gain **+0.106**
(0.381 → 0.487), the largest gain in E01 + E02. Masked-protein CE 2.271
(below the marginal level). Readout 0.43 vs 0.28 untrained (now above).
Probe F1 rises with training (0.448, 0.484, 0.467, 0.479, 0.487 at epochs
8–40) while CE falls: loss and embedding improve together, for the first
time in either study.
**Decision:** replicate (I, 40 epochs, seed 1) and control for length (C,
25 % protein masking, 40 epochs, seed 0). Prediction: I seed 1 > +0.05;
C at 40 epochs ≤ 0.

**09:15 Replication and length control (40 epochs, sim).** I seed 1: gain
+0.029 (CE 2.334) — positive but much smaller than seed 0 (+0.106).
**C seed 0 (25 % protein masking): gain +0.139, CE 2.193** — the
pre-registered control prediction (C ≤ 0 at 40 epochs) is FALSIFIED.
**Revised interpretation:** the 10-epoch budget (~140 steps), not the
masking design, was the main limit for the protein-masking arms. Notebook
04's readout collapse described a model early in training. The "other
proteins" route is not what blocks learning at 40 epochs.
**Decision:** the right length control is the RNA-only arm. Run A at 40
epochs (seed 0) and replicate C at 40 epochs (seed 1). Prediction: A stays
≤ 0 (E01's repo reference run at 20 epochs was −0.15); C seed 1 > 0.

**09:50 Length control results (40 epochs, sim).** A seed 0: +0.028 (dips
below 0 until epoch ~20, then recovers). C seed 1: +0.109 (replicates
+0.139). Prediction "A ≤ 0" falsified (small positive); "C seed 1 > 0"
supported. Summary: with 4× training, protein masking gives +0.11 to +0.14,
RNA-only +0.03. The 10-epoch sweep (RQ2, RQ3) describes an under-trained
regime; recorded as the main limitation, RQ3 at a longer schedule is the
first future study.

**10:00 Write-up.** Notebooks 00–05 executed; README §7–10; figures
exported. E02 tests 9/9, repo tests 114/114, smoke test runs.
