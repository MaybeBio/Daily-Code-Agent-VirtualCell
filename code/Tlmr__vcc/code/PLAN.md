# VCC 2026 — analytic causal track

Execution plan for an agent. Supersedes PLAN.md entirely. Work top to bottom.
Each stage has a GATE — evaluate it, write the result to reports/gates.md, and
stop and report if it fails. Do not work around a failed gate silently.

## State of the plan (2026-09-19) — read this before the stages below

The stages that follow were written around one idea, the inverse Jacobian, and
that idea is **closed**: GATE 1 failed on every target form (Stage 1), and the
reason is measured — the response matrix cannot be inverted at this SNR, and
the signed curated graph covers 351 of 1,835 essential genes. Everything after
Stage 1c is what replaced it. The text of Stages 1–2 is kept as the record of
why, not as instructions.

**What is actually being built.** Zero-shot, per target gene and per context:
1. direction — k=100 NMF program coefficients over the K562 Replogle screen,
   predicted from curated gene-set membership by closed-form weighted ridge;
2. magnitude — log-norm predicted from DepMap Chronos essentiality;
3. calibration — per-expression-bin slopes back to log2FC units, fitted on
   K562 (the c=5 target shrinks amplitude by design; Stage 12);
4. the target gene itself knocked down explicitly (Stage 13, queued);
5. baseline offset from the *context's own* control cells, and cells sampled by
   Poisson from those controls (Stages 10–11).

Two entries are on the validation leaderboard: `Dr1drwuE7fXwlrHE6ALN`
(overall 0.0102, rank 604) and `llcHaL0zBoaWI9ROqYeu` (0.0175, rank 590).
Submissions are ~2/day and 28 minutes each; `src/stage10_submission.py`
scores candidates locally with the official `cell-eval` first.

| stage | status | one line |
|---|---|---|
| 0, 0b | done | composition term is RPE1-specific (p53); target form matters more than any model choice |
| 1, 1b | **closed** | J at chance everywhere; J transfers at 82% of a 0.16 ceiling — noise agreeing with noise |
| 1c | done, primary | NMF programs are real machines and transfer at 0.52 (ceiling 0.98) |
| 2 (Lyapunov) | **moot** | depends on J. Its *goal* — adapt to a context from controls — is now served by the per-context baseline + calibration; 2b (NMF on controls, stiffness) is untested and still live |
| 3 (Δw) | **not done** | worth ~1/3 of the score on a p53-competent line (0b.4); the challenge lines' p53 status is unknown |
| 4 | done piecemeal | replicate ceilings (Stage 1j/7), STATE comparison (Stage 6), baselines (Stage 13/14) |
| 5 | done | membership predicts direction (r 0.63), DepMap predicts magnitude (0.51 cross-line); signed network adds nothing |
| 6 | untouched | low priority |

**Correction from the Stage 15/16 work (overnight 19–20 Sep).** The predictor
is now a **lookup**, not a model. 269 of the 300 challenge targets are measured
directly in the K562 genome-wide Replogle screen; both essential screens cover
zero of them, so this track spent its length training on 2,057 essential genes
to predict 300 genes of which **none is essential** (DepMap mean effect median
+0.099, nothing below −0.5). What ships is: each target's own measured gwps
profile transferred to the context, the 31 uncovered ones from the old model
with the target gene knocked down, and the context's own controls as the
baseline. Cross-line validation on RPE1 with `cell-eval`: overlap_at_N 0.080
and discrimination 0.542, against 0.053/0.510 for kNN over the same pool and
0.032/0.503 for knocking down the target alone.

Two further factors were measured and are being A/B-tested on the leaderboard
rather than assumed: an **arrest direction** (RPE1 minus its own gwps lookup,
essentiality-gated, applied per context by p53-target expression) which doubles
DE overlap on essential genes and does almost nothing on non-essential ones;
and plain **amplitude** (doubling the transferred log2FC), which on the
non-essential tail is worth more than the arrest term — discrimination 0.551 →
0.618 — at a 16% MAE cost.

**Correction from the Stage 14 review (same day).** The Tier A
"nearest-public-perturbation" baseline the original plan listed was finally
run, and it beats the stack above on every locally scorable metric: kNN-10 over
measured K562 profiles in the same membership feature space, plus the
target-gene knockdown, scores overlap_at_N 0.0661 / mae 0.0546 /
discrimination 0.611 against the model's 0.0528 / 0.0554 / 0.578. The model's
only measurable contribution is discrimination; on DE identity it equals
"knock down the target gene and nothing else". The next submission is kNN +
target gene, and the model is a component to justify, not the backbone.

## FINAL PHASE (2026-10-23) — read first

Contexts D/E/F (MOLM-13, U-87 MG, a fibroblast-like line), deadline 5 Nov
23:59 UTC, 2 entries/day, **only the last entry counts**, no feedback. Build
with `scripts/harness/gen_final.sh` (sets `VCC_RAW=data/raw/final`); per-context
pools take `ctxD/E/F` in stage81/83. Current final entry: `zdpvkKMWXmMwIjsHdCN0`
(`pp5s050`: pinned scatter at dispersion 0.5, pseudobulk ×0.50; AUDIT Part 19). A later entry replaces it, so submit only what
the H1 / Jurkat / HepG2 benches favour. See AUDIT Part 18.

## Roadmap from here (written 2026-09-19, after the Stage 14 review)

Ordered by expected value per hour. Every item is scored locally with
`src/stage10_submission.py` (official `cell-eval`) before any slot is spent.

**A — cheap, no slot needed**
- **A1 neighbour pool across lines.** kNN currently draws from K562 essential
  only (2,057 perturbations). The bulk files carry K562 gwps (9,866), RPE1 and
  the others. Averaging a neighbour's profile ACROSS lines isolates the
  line-invariant half, which is the half that transfers (0.51 measured). Likely
  the single largest available gain.
- **A2 a better neighbour space.** Membership is crude. Try DepMap
  co-essentiality (correlated Chronos profiles over 1,208 lines = functional
  similarity, strongest known signal for essential genes) and the predicted
  Stage 5 coefficients (a learned metric).
- **A3 per-gene knockdown depth.** Self log2FC correlates -0.48 with control
  expression; predict it instead of using -1.71 for everything.
- **A4 sparsify the tail.** `jac`/`overlap`/`fid` score significant genes; a
  kNN average carries weak noise across all 8,562. Zeroing below a threshold
  should raise DE calling and leave `pds` (scale-free) alone.

**B — one session each**
- **B5 the composition term, i.e. Stage 3 at last.** 0b.4: a third of the
  response on a p53-competent line is cells leaving the cycle. Hypothesis:
  arrested fraction ~ essentiality (DepMap) x the context's propensity to
  arrest, the latter readable from control cells (phase fractions, p53-pathway
  expression). Testable on K562 <-> RPE1 where the answer is known.
- **B6 per-gene transferability weights.** From the shared K562/RPE1
  perturbations, estimate which genes reproduce across lines and shrink the
  rest toward zero.
- **B7 Stage 2b, stiffness from the context's controls.** The only untested
  source of context-specific amplitude: project the profile onto the control
  covariance's soft directions. Test on K562 -> RPE1.
- **B8 sample real cells, not Poisson.** The metrics run on cells; we hand them
  a mean plus Poisson noise. Real perturbed populations are bimodal
  (responder/non-responder). Resampling a neighbour's real cells should help
  mse/mae and the DE metrics.

**H — global hypotheses worth testing, not assuming**
- **H1 two factors and noise.** A generic essential-gene stress/proliferation
  axis (amplitude set by essentiality) plus the specific machine's programme.
  If true, the ceiling is reached by good essentiality + good complex
  assignment, and the challenge is amplitude calibration, not network inference.
  Everything measured so far is consistent with this.
- **H2 the between-line difference is low-rank and readable from controls.**
  Direct test on K562/RPE1: how much of the cross-line residual does ONE
  per-gene scaling vector explain? If a lot, transfer reduces to estimating a
  few numbers from control cells.
- **H3 zero-shot breaks on amplitude and arrest, not direction** (already
  measured: direction transfers at 0.51, magnitude 0.32, arrest is
  line-specific). Architecture that follows: three heads, three sources.
- **H4 more lines beat a better model.** Each additional public line improves
  both the invariant estimate and the estimate of what varies. H2 is not
  testable with two lines.

**Stopped, with the measurement that stopped it:** the Jacobian (GATE 1);
boosting co-complex genes (enrichment 0.95); 50/50 model+kNN blending (halves
kNN's amplitude); tuning on within-line scores (the task is cross-line).

**Open, in order of expected value for the ranking:** the DE-identity metrics
(`fid`, `jac`, `overlap_at_N`) — the target gene is the first fix and it is
measured; the composition/arrest term for whichever contexts turn out to be
checkpoint-competent; Stage 2b as the only untested source of context-specific
amplitude; and the still-unresolved disagreement between local K562 scoring
and the leaderboard over analytic vs fitted de-shrinkage (Stage 13).

## Stage 68 — knockdown validity: failed guides and guide-RNA readout artifacts  [added 2026-10-04]

**Why.** Two published effects say a target's measured self-knockdown is not a
reliable proxy for whether the perturbation happened:
- *Real failure.* In public CRISPRi Perturb-seq only ~40–50 % of sgRNAs knock
  their target down efficiently (bioRxiv 2025.10.23.684112: 97/240 and 56/377).
- *Readout artifact.* Guide RNAs co-purify bound to their target RNA and block
  reverse transcription across/upstream of the binding site, giving apparent
  knockdown with no real one (Nat Biotechnol 2026, s41587-026-03291-1;
  Huang…Jain, bioRxiv 2026.08.16.745121 — RNA-seq unbiased in their hands).
  Shown only for RNA-targeting CRISPR (Cas13, Csm) and RT-qPCR.

**Mapping onto our data — a hypothesis, not established.**
- Challenge and VCC 2025 H1: dCas9-KRAB, dual guides (`GENE_P1P2_A|GENE_P1P2_B`),
  **10x Flex** — probe hybridisation + ligation, no RT on the mRNA. The only
  analogous route is a spacer complementary to the mRNA occluding a probe site.
  Computable from guide and probe sequences.
- Replogle K562/RPE1 donors: 10x 3′ chemistry. CRISPRi guides sit at −50…+300
  from the TSS, so ~half are antisense to the 5′ end of the mRNA; a guide
  stalling RT there loses the TSO and the molecule is never amplified →
  apparent knockdown. Unpublished.
- Scoring: `pds` excludes the target gene, so the self entry itself is nearly
  worthless; what matters is the **downstream** amplitude a target gets. Both
  failure and artifact mean "downstream ≈ control" for that target in the
  measuring screen.

**68.0 — guide annotation (no slot).** Guide sequences for the H1 / challenge
library and the Replogle gwps library; per guide: inside the transcript,
antisense to the mRNA, distance to TSS (GENCODE v46). 10x Flex human probe set:
does the reverse-complemented spacer hit a probe target (≤2 mismatches)?
Output `data/proc/stage68_guides.tsv`, one row per guide, and a per-target
roll-up (`any_rt_capable`, `any_probe_overlap`).

**68.1 — measure (decides everything after it).**
1. Per target per screen (H1 Flex; K562 gwps/essential and RPE1 3′; Orion):
   self log2FC and downstream response (energy outside the target, n DE genes).
   Fit response ~ self-KD + control expression + essentiality; test the
   residual by guide class (RT-capable in 3′; probe-overlap in Flex).
2. Per-cell coupling within a target: real KD → cells with less target
   respond more; artifact → target down, response uncoupled.
3. Cross-platform: K562 gwps and H1 share the dual library — the artifact
   predicts a class-specific gap in self-KD between 3′ and Flex.
4. Within-gene (single guides, if HipSci has them).
GATE: guide class explains ≥5 % of the residual response variance or a
class-specific self-KD gap of ≥0.3 log2 between platforms. Fail → drop the
artifact branch, keep only the real-failure model (M1).

**68.2 — models, H1 harness first, then the two cell-eval2 harnesses.**
- M0: shipped pool (reference).
- M1 `p_real`: per-target probability the knockdown is real (guide class, probe
  overlap, donor KD–response coupling, same-guide failure in K562, expression,
  essentiality); downstream scaled by `p_real_challenge / p_real_donor`.
- M2 three-state per-cell mixture (responder / failure / artifact): per-target
  `--penetrance` instead of the global one; self-KD follows the platform model.
- M3 self-gene model for Flex (replaces the constant −1.71) — DE members only.
- Hedge: M0 blended with the best of M1/M2.
Submission only under Protocol 2b (`pds` CI excludes zero on H1).

**Status 2026-10-04.** 68.0 done (`src/stage68_guides.py`). 68.1 first pass
(`src/stage68_check.py`, reports/gates.md): the artifact's signature is not
there — antisense guides do not deepen apparent knockdown beyond sense guides,
the Flex probe route covers 0 H1 constructs, and guide class adds 0.003
pseudo-R² to response. Per-cell coupling (`src/stage68_cells.py`) is
null too (antisense − sense ρ +0.007 ± 0.009): **artifact branch closed.** M1 is
deprioritised — `pds` is cosine, blind to a per-target amplitude, and the
agreement shrink already covers the amplitude members.

## Context

Task: zero-shot prediction of CRISPRi knockdown responses in cell lines with no
challenge-specific training data. At inference you get unperturbed profiles for
a cell line plus a list of genes to knock down. Six cell lines, six metrics
averaged. Organizers report that hybrid models (deep learning + classical
statistical features) beat pure neural approaches in the 2025 round.

Core idea: the response operator is the inverse Jacobian, and with genome-wide
perturbation data the Jacobian is directly identifiable.

Linearise around steady state, x-dot = f(x) + u. Then

    Delta_x = -J^-1 u        J[i,j] = d(x-dot_i)/dx_j

So R = -J^-1 is the response operator; column g of R predicts a knockdown of
gene g. Matrix inversion sums all path lengths, so feedback loops enter with
correct sign and gain — a truncated diffusion kernel cannot do this.

If every node was perturbed, the measured response matrix IS R, so J = -R^-1.
No prior network is needed for identifiability. Prior structure is still useful,
but as variance reduction.

The system is row-separable: from (J R)_ik = -delta_ik, each row of J solves
independently. Each gene's incoming edges are one small least-squares problem.
Parallelises trivially, scales to 5000+ genes with no large inversion.

**Caveat that shapes the whole plan:** J is the linearisation about ONE steady
state. Cells in different cycle phases or stress states are not fluctuations
around one state — they move along a trajectory. A Jacobian fitted to
unstratified pseudobulk is not the Jacobian of any state. Hence Stage 0b comes
before Stage 1.

## Non-goals

Do not do these without being asked. Each was tested or is documented as failing.

- Unsigned diffusion kernels / heat kernels on symmetrised PPI as the feature
  basis. Measured: column correlation ~0.00, perturbation discrimination ~0.45
  against 0.5 for chance. Not weak — absent.
- Precision matrix / graphical lasso as a network estimator for response
  prediction. Measured pdisc ~0.87, systematically anti-correlated with truth.
  C^-1 is proportional to J only for symmetric J; in a directed system the sign
  inverts.
- GRN inference from observational expression alone (GENIE3, GRNBoost) as a
  primary source. Near chance in BEELINE/DREAM5.
- Autoencoders trained on reconstruction of expression. The loss is dominated by
  highly-expressed genes and zero-inflation, not by the response.
- PCA as a default decomposition. Prefer NMF or a linear decoder with
  non-negative latents.
- Knowledge-graph-backed neural models as the main approach. On Perturb-seq
  target prediction GEARS, GENEPT and PDGrapher all sit near chance (rank
  0.41-0.56) while a Wilcoxon test gets 0.79-0.89 (Wu et al., ICML 2025).
- kNN in measured-profile space is a ceiling probe, not a submission.
- Hyperparameter search loops where a closed form exists.

## Layout

    data/raw/            downloaded, never modified
    data/proc/           .npz matrices, documented in data/proc/README.md
    src/strata.py        cell-state assignment, per-stratum pseudobulk
    src/jacobian.py      row-separable MRA fit, J -> R, context adaptation
    src/programs.py      NMF of responses and of controls
    src/merge.py         per-stratum predictions + composition shift -> pseudobulk
    src/rrr_perturb.py   provided — closed-form weighted reduced-rank ridge
    src/lyapunov.py      from lyapunov_test.py — Lyapunov fit of J from C
    src/eval.py          metrics + gate checks
    reports/gates.md     append-only log of gate results

Python 3.11+, numpy/scipy/sklearn/anndata/scanpy. float32 for big matrices.
Each stage runnable as `python -m src.stageN`.

## Stage 0 — data

Acquire:
- Replogle 2022 genome-wide Perturb-seq: K562 (~9866 perturbations, 8248 genes),
  RPE1 (~2393). Figshare 20029387.
- Nadig 2024: HepG2, Jurkat. GSE220095.
- Challenge baseline (non-targeting) profiles for the released cell lines.
- DepMap CRISPR gene effect (needed in Stage 0b for the composition model).

Build per dataset, same row order:
- Y: pseudobulk logFC per perturbation vs BATCH-MATCHED NTC cells, not a global
  control.
- n_cells per perturbation
- residual target level / knockdown efficiency per perturbation
- per-gene variance in NTC cells
- expressed-gene mask per cell line

Two data-hygiene rules specific to this track:
- Drop genes that do not vary in the line from the system entirely. A gene with
  no variation has an undefined row in J; keeping it as zeros adds empty
  equations and wrecks conditioning.
- Collect knockdowns of genes NOT expressed in the line. Their true response is
  zero, so the measured response gives an empirical noise level for this exact
  experiment with no assumptions. Use it to set ridge lambda analytically
  instead of by cross-validation.

Canonicalise gene IDs to HGNC symbols matching the challenge var_names. Write
mapping failures to reports/id_mapping.md, do not drop silently.

GATE 0 — leakage check. Hold out NTC cells, run them through the identical
pipeline as if they were perturbations. They must score at the context mean
(perturbation discrimination ~0.5). Anything better means the control matching
leaks. Method-independent and non-negotiable.

## Stage 0b — cell-state stratification  [NEW — run before Stage 1]

Rationale. Pseudobulk averages over cells in different states. If the effect of a
knockdown depends on state, the mean is the effect in no real state. Worse, the
population composition itself shifts under perturbation:

    Delta_observed = sum_s w_s * Delta_s      true effect within each state
                   + sum_s Delta_w_s * x_s    shift in population composition

The second term is not a transcriptional response at all — it is cells
redistributing. For CRISPRi of essential genes it may dominate. Modelling it as
transcriptional response is a mixing artefact.

### 0b.1 Measure whether this matters

Before building anything: in Replogle K562, compute cycle-phase fractions in
control and in every perturbation. Plot the distribution of |Delta_w|, and its
correlation with DE magnitude.

- If composition barely shifts for most perturbations, stratification buys
  precision but does not change the formulation.
- If it shifts substantially, and especially if |Delta_w| correlates with DE
  strength, then a large share of the apparent transcriptional response in the
  data is compositional. This changes everything downstream.

Expect the second, at least for essential genes. Record the answer in
reports/gates.md either way.

**Done (2026-09-18), on RPE1 rather than K562** — the RPE1 single-cell file is
8.7GB against K562_essential's 10.66GB and gwps' 65.8GB, and RPE1 is the line
Stage 0 already has pseudobulk gates for. K562_essential has since been pulled
and the whole of 0b rerun on it — see 0b.4 below, which overturns the
generality of what this step found.
`src/stage0b.py`, results in `reports/gates.md` and
`reports/stage0b1_RPE1_summary.json`.

It is the second branch, decisively: median |Δw| 0.266 against a multinomial
sampling floor of 0.064, 87.6% of the 2,204 powered perturbations shifting
beyond 0.05, and |Δw| correlated with response magnitude at Spearman ρ = 0.906
(0.870 after subtracting each perturbation's own sampling floor). The
compositional term carries a median 31% of the norm of the observed logFC and
45% in the top response decile, where it alone explains R² = 0.39 of it.
Strongest responders (DDX21, WDR12, EXOSC9, SMC6, PPAN, RPS4X, RPL14, CUL2)
sit at w_G1 = 1.000 — complete proliferation exit.

Consequence for what follows: stratification is mandatory, and the phase call
cannot be treated as an exogenous covariate in 0b.2, because it is scored from
the same expression matrix being decomposed (see the caveat in
`reports/gates.md` — under global transcriptional collapse a cell reads G1 for
want of a proliferation signature, so 0b.1's share-of-response figures are
upper bounds).

### 0b.2 Define strata

In order of value-to-risk:
1. Cell-cycle phase — largest single axis of variation, most reliably scored
   (scanpy/Seurat S and G2M signatures). Mandatory.
2. Library size / depth — technical, creates pseudo-states. REGRESS OUT, do not
   stratify on.
3. Stress programs — ISR, heat shock, hypoxia, scored against known signatures.
4. Data-driven discrete modes (see Stage 6) — if they survive the noise floor,
   they become strata sources. Not optional any more, but later.

Trap: stratification divides an already small number of cells per perturbation
(tens to hundreds). Four strata quadruple the noise in each. Choose the number
of strata by a power calculation against the silent-gene noise floor from
Stage 0, not by preference.

**Done (2026-09-18)** — `src/stage0b2.py`. The floor was measured directly
from NTC cells (disjoint halves, gem_group-stratified, n-cell groups scored
against a matched reference) instead of taken from Stage 0's silent-gene rows,
which have no phase and no per-n resolution. It is pure counting noise:
`noise = a·n^b` with b within 0.02 of −0.5 in every stratum, fit error under
3%, and **at equal n a stratum's floor equals the unstratified floor** — so
stratification costs nothing in noise and everything in cells. Floor at 20
cells 0.42, at 80 cells 0.21 RMS log2FC. Cells available per perturbation:
G1 34, S 12, G2M 17, unstratified 72 (medians). Depth sits a median +0.016
log10 above the matched control with 15–18% of perturbations past ±0.1;
regressed out per gene as the plan requires (removes 0.5–1.3% of variance).
Per-gene noise SD is also stored at 20 and 80 cells — Stage 1's gene weighting
needs it.

### 0b.3 Build stratified targets

For each perturbation produce:
- Y_s: per-stratum pseudobulk logFC vs NTC cells OF THE SAME STRATUM
- w_s: stratum fractions in control
- Delta_w_s: stratum fractions in the perturbed population, minus control

Keep the unstratified Y as well — it is the evaluation target and the fallback.

GATE 0b — per-stratum power. For each stratum, the median cells per perturbation
must clear the level where the silent-gene noise floor swamps the signal. Report
the number of perturbations retained per stratum. If a stratum is
underpowered, merge it rather than carrying a noisy estimate forward.

**Done (2026-09-18), and the gate FAILS** — `src/stage0b3.py`. n_swamp = the
cell count where the measured floor equals the stratum's median response.
G1 passes (34 cells vs 27.8, 111 perturbations at SNR ≥ 2); S fails (12 vs
36.3), G2M fails (17 vs 38.8). Merging S+G2M into one cycling stratum — the
remedy this section prescribes — fails harder: 28 cells against n_swamp 52.4,
because the within-stratum signal is *weaker* (0.256 vs 0.322 unstratified).
That is 0b.1 seen from the other side: a third of the unstratified magnitude
was the compositional term, so staying inside a stratum removes signal while
the cell count also drops.

**Consequence for the formulation.** Per-stratum Y_s is not the target. The
composition, unlike per-stratum gene means, is estimated from CELL COUNTS and
is therefore cheap: subtract it from the unstratified target instead.

    Y_corrected = Y_unstratified − log2( Σ_s w_pert,s·x_s / Σ_s w_ctrl,s·x_s )

Resampling w_pert from the multinomial at each perturbation's own cell count
puts the injected noise at 0.024 against a floor of 0.214 — nearly free. It
removes 13% of the target norm and cuts ρ(|Δw|, signal) from 0.906 to 0.809.
It does not decouple them fully: strong perturbations genuinely arrest *and*
respond, and the correction is linear in one global x_s.

**The unstratified target is usable, and the RMS/floor ratio of 1.38 understates
it.** Against a *measured* null of 400 genes (what an empty comparison already
pushes past 2× each gene's own SD), the median perturbation moves 1,456 genes —
1,057 above the null — and 1,595 of 2,204 clear twice the null. Stage 1 must
therefore weight genes by the per-gene floor rather than treat all 8,744
equally; RMS over the whole panel is a dilution metric, not a signal metric.

### 0b.4 Replicate 0b.1 in a second line  [added 2026-09-18]

**Done (2026-09-18)** — `src/stage0b4.py`, after rerunning 0b.1–0b.3 unchanged
on `K562_essential` (310,385 cells, 2,057 targets, 2,055 of them shared with
the RPE1 screen). **The compositional finding does not replicate.** Median
|Δw| 0.074 against a floor of 0.049, compositional share 0.062 (0.081 in the
top response decile, against RPE1's 0.455), ρ(|Δw|, response) 0.623. On the
same genes RPE1 shifts 4.1× more while responding only 1.7× more strongly.

The artefact reading of 0b.1 — that a collapsed cell is called G1 for want of a
proliferation signature — is **rejected**: RPE1's arrested cells have the same
library size as control G1 cells (−0.014 log10) and phase scores barely below
them, while K562's G1 cells under the same knockdowns have lost 28% of their
UMIs. Where collapse appears, it appears in the line whose compositional term
is negligible. RPE1-hTERT is p53-competent and K562 is p53-null, which is the
obvious reading of a G1-arrest difference this large.

GATE 0b also inverts: in K562 only G1 *fails* the power gate (23 cells vs
n_swamp 27.7) and S, G2M and cycling all pass — but passing buys nothing, since
every stratum retains fewer perturbations at SNR ≥ 2 than the unstratified
target (152 vs 260). The noise floor itself is identical across lines
(a ≈ 1.80–1.95, b ≈ −0.51), which is the strongest available check that 0b.2
measures counting noise and nothing else.

**Consequence.** The compositional term is line-specific state, not a universal
correction. Stage 1 fits J on K562, where composition carries ~6% of the
target; applied to a p53-competent line it cannot reach the ~31% of the target
that is cells redistributing. Stage 3's Δw model is therefore not an optional
refinement — for a p53-competent target line it is a third of the score. Its
input is the target line's checkpoint status, a context property, which is
Stage 2's business, not Stage 1's.

## Stage 1 — recover J from interventions (K562), per stratum

Solve row by row. For each gene i:

    sum_j J[i,j] R[j,k] = -delta_ik     for every measured perturbation k

with R the measured response matrix (columns = perturbations). Unknowns are the
entries of row i of J; restrict them to a support if using prior structure.
Ridge-regularise with lambda from the silent-gene noise level of Stage 0.

Fit J separately within each stratum. This is a correctness requirement, not a
refinement: J is the linearisation about one steady state.

Support and signs, if used, come from signed sources only: CollecTRI (TF-target,
signed), SIGNOR 3.0 (manually curated causal, signed, typed), OmniPath
`interactions(datasets='omnipath')` with consensus_stimulation /
consensus_inhibition. Do NOT pad coverage with STRING; see Measured findings.

Enforce stability: all eigenvalues of J must have negative real part. If not,
shift the diagonal.

Validate on held-out K562 perturbations: columns of -J^-1 against measured logFC.
Report per-column correlation and perturbation discrimination.

GATE 1a — how different are the strata? Compare J_G1, J_S, J_G2M: shared edges,
sign agreement, amplitude correlation. If they are nearly identical,
stratification can be dropped for the Jacobian (keep it for the composition
term). If they differ substantially, a single per-line Jacobian is not a
well-defined object and everything downstream must stay stratified.

GATE 1b — does J transfer across cell lines? THIS IS THE LOAD-BEARING
ASSUMPTION OF THE TRACK. Run it early.

Recover J_K562 and J_RPE1 independently, each from its own interventional data,
within matched strata. Compare: fraction of edges shared, fraction of shared
edges with matching sign, amplitude correlation on shared edges.

If transfer is weak, the "structure from K562 + amplitudes from target control"
design fails and the fallback is a per-line skeleton from co-expression, or
Stage 1c becomes the primary route. Report before investing in Stage 2.

**Done (2026-09-18), and GATE 1 FAILS** — `src/stage1j.py`, `stage1j_diag.py`,
`stage1j_reliability.py`; full numbers in `reports/gates.md`.

The estimator is right: on a synthetic system with a known J it returns the
exact inverse at full coverage (max abs error 4.7e-8, col_corr 1.000), and the
same self-test shows the curated support is mandatory rather than optional —
with a quarter of the genes unperturbed the dense estimator predicts held-out
perturbations at col_corr 0.02 *with perfect noiseless data*, against 0.50 for
the support-constrained fit.

On the real matrices every variant sits at chance. K562_essential (1,835 x
1,835): best pdisc 0.453, col_corr 0.000, against a constant mean-profile
baseline of 0.212. RPE1 (1,928 x 1,928): pdisc 0.471, col_corr -0.008 against
0.281. Same result without the per-gene weighting, and across lambda from 1e-3
to 1e2. It fails IN SAMPLE too (per-row R^2 0.33, ||JR off-diag||/||JR diag|| =
2.46), so this is not only the identifiability problem.

Two structural reasons, both measured:
- The curated *signed* skeleton does not cover this gene set. Essential genes
  are ribosome, spliceosome, proteasome, polymerases; OmniPath + DoRothEA with
  a consensus sign give 655 edges over 351 of 1,835 genes. Curated complexes
  (CORUM/hu.MAP) raise that to 44,771 edges over 1,691 genes and do score best
  — but 0.453 is still chance.
- R cannot be inverted at this SNR. Split-half replicates of the SAME
  perturbation (disjoint cells, disjoint controls) correlate at **0.212** in
  K562 and **0.425** in RPE1 at full depth. In K562 that is exactly what the
  constant baseline already scores: whole-panel correlation is saturated, and
  what reproduces is the generic essential-gene response.

**But discrimination survives.** A replicate ranks its own profile at pdisc
**0.092** (K562) / 0.104 (RPE1), first out of ~1,900 in 17-26% of cases. So
perturbation-specific reproducible structure exists; the Jacobian route
captures ~12% of it and none of the correlation.

GATE 1a and GATE 1b were NOT run: comparing Jacobians across strata or across
lines is comparing noise while the estimator is at chance. GATE 1b — the
load-bearing assumption of this track — therefore remains untested, and cannot
be tested through this estimator.

**Consequences, carried into the plan below:**
1. Stage 1c is promoted to PRIMARY. It averages over perturbations instead of
   inverting them, which is the operation this noise level permits.
2. The figure of merit changes. Whole-panel col_corr is saturated in K562 and
   is no longer a target there; discrimination, and correlation restricted to
   each perturbation's own responding genes (replicate r = 0.47 in K562, 0.73
   in RPE1), are the metrics with headroom.
3. Any further attempt at J needs a different R, not a different regulariser:
   K562 gwps (39 GB, ~2.5x the cells) or a target cut down to the few hundred
   genes that reproduce.

**Curated pathway databases, measured 2026-09-18** (`src/stage1p.py`,
`stage1m.py`, `stage1q.py`; full numbers in `reports/gates.md`). Reactome, KEGG
and WikiPathways were tested in three roles:

- As a SUPPORT for J they add almost nothing. Fully-perturbed modules: Reactome
  1, WikiPathways 1, KEGG 0, against 51 from the CORUM/hu.MAP complexes already
  in use. Pathways describe large partly-perturbed processes; complexes describe
  small machines whose members are all essential and therefore all screened.
- On those modules, GATE 1b was finally measurable, because a fully-perturbed
  subsystem makes J identifiable even though held-out prediction never is.
  **Cross-line J agreement is 82% of the within-line ceiling** (r 0.129 vs
  0.252 in K562 / 0.064 in RPE1; sign agreement on the largest entries 0.679 vs
  0.813). Transfer is NOT the binding constraint. Reproducibility of J is.
- As the BASIS OF THE TARGET they pay heavily. Replicate correlation of a
  pathway-level profile: 0.413 in K562 (KEGG) against 0.221 gene-level, and
  0.720 in RPE1 (Reactome) against 0.429. A size-matched RANDOM set null lands
  on the gene-level number in both lines (0.227 / 0.437), so the gain is the
  curation, not the smoothing. Cost: discrimination worsens (pdisc 0.075 ->
  0.14-0.17 in K562).

**The form of the target, measured 2026-09-18** (`src/stage1r.py`). The
submission is raw counts, which raised the question of whether logFC is the
right target at all. Same cells, same control, only the transform changed:

- The **pseudocount was the most expensive choice in the track**. Replicate
  reliability of the target goes from 0.221 (eps=0.1, used everywhere until now)
  to 0.551 at eps=5 in K562, and 0.429 -> 0.768 in RPE1. The median expressed
  gene sits at 0.33 CP10k in control and 81% are below 1, so with eps=0.1 the
  ratio is mostly amplified noise. The pseudocount is the shrinkage strength,
  not a numerical guard.
- **Dividing by a matched control costs discrimination.** Centring the log1p
  level per gene across perturbations halves the replicate pdisc: 0.075 -> 0.035
  (K562), 0.093 -> 0.036 (RPE1). The per-perturbation control carries its own
  sampling noise; a mean over ~1,900 perturbations does not.
- **Uncentred levels are a trap**: replicate r 0.991 (the baseline transcriptome
  dominates) with the WORST pdisc, 0.127.
- Caveat: a heavier pseudocount is soft gene selection (effective genes per
  perturbation 2,169 -> 435) and pdisc does not improve with it, so it removes
  noise rather than adding information. And the centred level is not an MRA
  object, so the ratio form stays correct for any revival of the J route.

Consequence: Stage 1c's primary target is the per-gene-centred level, with the
eps=5 ratio as the fold-change-shaped alternative, and it is built on a
pathway-level target and expands back to genes through the membership matrix
for scoring.

**MSigDB added 2026-09-18** (h.all, c2.cgp, c2.cp, c3.tft, c5.go.bp, c5.go.cc,
c6.all), with the random-set null now matched per collection in count AND size.
**Hallmark is the best curated basis in both lines** -- replicate
reproducibility 0.521 in K562 and 0.865 in RPE1 (nulls 0.288 / 0.479), against
KEGG's 0.413 / 0.712 and GO-BP's 0.320 / 0.629. Fifty de-redundant sets beat
5,300 GO terms and 17,000 sets pooled, and the null controls for size. On
discrimination the collections split against their own nulls: Hallmark, KEGG,
C6 and C3:TFT beat random sets, while Reactome, C2:CP, GO-BP and the pooled
collection are WORSE than random sets of the same sizes -- large overlapping
collections erase perturbation identity. For transferable coefficients the
learned NMF basis still wins (cross-line 0.510 vs Hallmark's 0.294, both about
half of their own ceilings), because NMF spends all its components on
directions this screen moves while most Hallmark sets are irrelevant to
essential-gene knockdowns. So: NMF is the modelling basis, Hallmark is the
interpretable read-out and the feature source. That expansion is itself a
measurement, not an assumption -- the gene-level ceiling still applies after
projection, and how much survives it decides the route.

## Stage 1c — response programs  [PROMOTED TO PRIMARY, 2026-09-18: GATE 1 failed]

Not a supplement. Fit and evaluate against the same held-out perturbations as
Stage 1, and let the numbers decide the priority.

NMF on the DE-profile matrix from public Perturb-seq -> K response programs.
Predict mixture coefficients rather than full profiles.

The decisive question: do the same programs appear in K562 and RPE1, and do a
given gene's coefficients correlate across lines?

Note on why this is not deprioritised: truncating the response matrix to rank 15
of 60 still recovered J to within 0.03 — but that answers whether low rank
obstructs Jacobian recovery, not whether low-rank structure is useful as a
predictor in its own right. Different question, measured separately here.

GATE 1c — if programs transfer across lines better than J does, priorities swap:
programs become the backbone and J becomes a way to refine coefficients.

**Done (2026-09-18), GATE 1c PASSES decisively** — `src/stage1c.py`, on the
centred c=5 target; numbers in `reports/gates.md`.

NMF with k=10 on K562 returns programs each driven by ONE coherent machine:
40S, 60S, spliceosome, proteasome, TFIID, Mediator (+GATA1), and mitochondrial
transcription/RNA turnover, the last one lowering MT transcripts and raising
ribosomal ones. The factorisation finds real structure without being told any
of it.

Transfer, components matched between lines by Hungarian assignment on cosine
similarity, against a within-line half-vs-half ceiling and a gene-permutation
null:

|  | J (per module) | programs (NMF k=10) |
|---|---|---|
| cross-line agreement | 0.129 | **0.519** |
| within-line ceiling | 0.158 | **0.984** |
| null | ~0 | 0.033 |

J's 82%-of-ceiling was two noise estimates agreeing on nothing; programs
reproduce at 0.98 within a line and carry half of that across lines. A
perturbation's coefficient vector transfers at 0.42-0.58 against a 0.87-0.92
ceiling. NMF beats PCA at every k above 5 — parts-based components transfer,
rotated variance directions do not.

What programs do NOT buy is discrimination: used as a denoiser they raise
replicate correlation (0.553 -> 0.682 in K562) and LOWER replicate pdisc
(0.033 -> 0.050), approaching but never beating the raw profile as k grows.
The perturbation's identity lives in the residual, outside the top 100
components. The learned basis beats the curated one at the same job (r 0.682
vs KEGG's 0.413), so curated sets stay as features and priors, not as the basis.

**Consequence for the model shape.** Two parts, not one predictor:
1. a PROGRAM part — 10-20 coefficients, transfers across lines at half of a
   near-perfect ceiling, predicted from gene features (this is Stage 5's
   regression, now with a 10-20 dimensional target instead of 8,562);
2. a RESIDUAL part — carries perturbation identity, does not compress, and is
   the only place discrimination can still be won.

**Both parts measured and built, 2026-09-18/19.** Current operating point:
NMF with **k = 100** on the centred c=5 target, coefficients predicted by the
weighted RRR from curated set membership (11k columns), magnitude predicted
separately from **DepMap essentiality** (5 columns), profile reassembled as
direction x magnitude.

| | K562 within | RPE1 within | cross-line |
|---|---|---|---|
| pdisc (z-cosine) | 0.174 | 0.222 | 0.317 |
| pdisc (L1, scored) | 0.245 | 0.255 | 0.396 |
| replicate ceiling (L1) | 0.114 | 0.050 | — |

Stage 9 showed why k matters: the residual left by the leading components is
reproducible (replicate r 0.36 in K562, 0.49 in RPE1) and carries MORE identity
than the projection does (residual pdisc 0.039 vs projection 0.075 at k=10),
so capacity spent on the first ten programs is capacity spent in the wrong
place. Every setting improves monotonically in k to a plateau near 100.

Remaining headroom, all measured: direction, not magnitude (the cross-line L1
sits 0.015 from its oracle-magnitude bound). Next: ESM-2 for the 3% of genes in
no curated set, and cross-line tuning of k and lambda, which are currently
chosen within line.

## Stage 2 — adapt to a new context

Given a target line with control cells but no perturbations:

1. Assign strata in the target line using the same definitions as Stage 0b.
2. Mask: remove genes not expressed in the target line.
3. Fix supp(J) and edge signs from J_source (Stage 1), per stratum.
4. Re-fit amplitudes only, via the Lyapunov equation on the target line's
   per-stratum control covariance:

       J C + C J' + D = 0

   Linear in the free entries of J given C and D, so a constrained linear least
   squares, not an optimisation loop. See lyapunov_test.py for the design-matrix
   construction.

   Stratification matters here too: Lyapunov assumes stationarity, and mixing
   cycle phases injects trajectory structure into C that has nothing to do
   with J.
5. Enforce stability, then R_target = -J_target^-1. Use solve(J, e_g) per
   requested gene rather than a full inverse.

Rationale for the split: interventional data supplies direction and sign, which
covariance provably cannot (the Lyapunov solution set has n(n-1)/2 free
antisymmetric directions — verified numerically: a J_alt built from an arbitrary
antisymmetric S satisfies the equation to 9e-16 while predicting something
entirely different). Target-line covariance supplies context, which K562 cannot.

Two traps:
- Fixing signs from the source prevents the data from correcting an edge whose
  sign really differs in the target line — worse than having no edge. Mitigation:
  allow signs to flip where the fit insists, and count how often it happens. A
  high rate is evidence that transfer is weak.
- If expressed-gene sets overlap above 90% across lines, masking generates too
  little interaction variance and per-line co-expression reweighting must carry
  the load. Check this before investing here.

## Stage 2b — decompose the controls

NMF on NTC cells of each line, per stratum.

The measurement that decides its value: what fraction of the variance of known
DE profiles lies inside the span of the same line's control variation?

- High: predict coefficients in that basis instead of full profiles. The basis is
  context-specific for free, and dimensionality drops from ~5000 to K.
- Low: the basis must be transferred externally. Also worth knowing.

Also extract stiffness from the control covariance: directions with large natural
variation are soft and move easily; near-invariant directions are stiff. This
gives response amplitude from control alone, no perturbation data needed.

Note: structure in control cells is NOT noise. It is real heterogeneity — cycle,
metabolic state, stress — and it is the only context-specific structure
available at inference time.

## Stage 3 — merge strata back for evaluation

The challenge scores a pseudobulk difference, so the merge must reproduce that
object, including the compositional part:

    Delta_hat = sum_s w_s * Delta_hat_s  +  sum_s Delta_w_hat_s * x_s

Do NOT merge by averaging per-stratum predictions alone. That recovers the first
term and discards the second, giving a cleaner quantity than the one being
scored.

This means predicting Delta_w — how the perturbation shifts stratum fractions —
as its own model. It is effectively a proliferation/arrest/apoptosis phenotype
prediction and may be the easier half: it tracks gene essentiality, which DepMap
predicts well. Most competitors will model one quantity where there are two;
this is a plausible edge.

GATE 3 — ablate the composition term. Score with and without it. Report the
contribution. If it is negligible, drop it and simplify; if it is large, it
deserves as much modelling effort as the transcriptional term.

0b.4 already answers this per line, so run the ablation per line and do not
average: the term is ~31% of the observed logFC norm in RPE1 and ~6% in K562.
A single global verdict on it would be wrong in both.

## Stage 4 — ceilings and calibration

- Ceiling probe: kNN in measured-profile space on held-out perturbations. No
  method beats neighbourhood in the target space itself. If the ceiling is low,
  perturbations are not predictable from one another and the formulation must
  change — report, do not proceed.
- Baseline: context mean.
- Calibration: the median correlation in logFC for the same perturbation, across
  two experiments in the same cell line by the same lab, is 0.16 (Nadig et al.
  2024, via Wu et al. 2025). This bounds achievable held-out correlation.
  Substantially more means measuring something else, or leaking.

GATE 4 — report the gap between analytic transfer score and ceiling. If
within-K562 held-out is fine but transfer collapses, the deficiency is context
conditioning: prioritise Stage 2 over Stage 5.

## Stage 5 — fallback for genes outside R

Genes never perturbed in Replogle have no column in R. Predict these from gene
features using the closed-form weighted reduced-rank ridge in src/rrr_perturb.py
(weighted least squares, LOO from the hat matrix, one SVD covers the whole
lambda path).

Already verified: column weights have NO effect on plain ridge, which separates
across output columns. They matter only under the rank constraint, where columns
compete for shared components. Row weights (per perturbation, from n_cells and
knockdown efficiency) always matter.

Features must be signed and directed — signed Neumann series (I - alpha*A)^-1 on
CollecTRI/SIGNOR, signed regulon membership, position in positive feedback loops.
Not unsigned diffusion. ESM-2 as last resort for genes absent from every network.

**Done (2026-09-18), and it WORKS — but not through the features this section
expected** (`src/stage5.py`; numbers in `reports/gates.md`). Target: the k=10
NMF coefficients from Stage 1c. Estimator: the closed-form weighted RRR here,
row-weighted by cells, lambda by LOO from the hat matrix.

Held-out genes, within line: coefficient r **0.628** in K562 (ceiling 0.886, so
71% of it) and 0.510 in RPE1; end-to-end discrimination **0.217** against 0.500
chance and a 0.033 replicate ceiling — 61% of the available gap, and the first
estimator in this track to beat chance at all. The degree-matched null sits at
chance, so it is not degree.

The ablation overturns this section's premise: **curated set membership alone
reproduces the full model exactly** (r 0.628, pdisc 0.217), while the signed
influence block plus scalars gives r 0.061 and pdisc 0.484 — nothing. The
signed graph covers 351 of 1,835 essential genes with 655 edges, so it has
almost nothing to say here. What a gene BELONGS TO predicts its response; what
regulates it is unavailable at this coverage. Drop the signed-influence block
until a graph that covers essential machinery exists; ESM-2 for genes in no
curated set is now the binding constraint, not network signs.

**Magnitude, added 2026-09-18** (`src/stage7_geometry.py`). The challenge scores
`discrimination_score_l1` (read from cell_eval's VCC_METRICS), i.e. L1 on raw
effects with magnitude included, while every number in this repo had been
measured under correlation. The geometries disagree: the replicate ceiling is
0.033 under cosine and 0.114 under L1 in K562, and Stage 5 sits at 0.218 vs
0.373. Under cosine we close 60% of the chance-to-ceiling gap, under L1 only
33% -- because ridge shrinkage leaves predicted profiles at a median 0.336 of
the true norm. Predicting log||Y|| as an extra target column of the same ridge
(log-norm correlation 0.568 within line) takes L1 from 0.370 to 0.291 in K562
and 0.392 to 0.304 in RPE1, i.e. 33% -> 54% of the gap, against an oracle-
magnitude 0.259. Magnitude transfers worse than direction (log-norm correlation
0.323 across lines), which is consistent with 0b.4.

Cross-line (fit on K562, predict RPE1 genes never seen in training): r 0.214
against the 0.51 transfer ceiling = 42% of what is transferable, pdisc 0.358.
That is the challenge's actual task, and the two losses are now separated: 51%
of the signal does not transfer between lines at all, and the model captures
42% of the rest.

Guard against degree bias: compare against a degree-matched configuration-model
null. Degree in curated networks largely tracks publication count.

## Stage 6 — data-driven modes (feeds back into Stage 0b)

Per perturbation, estimate the number of modes in the cell-level response
distribution — do not assume two. Persistent homology H0 barcodes (modes with
persistence), spectral gap of the kNN graph Laplacian, or Silverman/dip tests
along the response axis. Regress out cycle phase and measured target level first.

Run the identical procedure on NTC cells for the noise floor. But note: modes
found in controls are candidate STRATA, not artefacts to discard. The
discriminator between biology and batch is whether the structure reproduces
across independent experiments on the same line.

Decisive question: does per-gene mode count correlate between K562 and RPE1? If
yes it is a transferable gene property and a feature almost nobody will have. If
no, close the branch.

## Measured findings (synthetic benchmarks, not literature)

Source: lyapunov_test.py, interventional_id.py, jacobian_demo.py. Linear SDE
ground truth, corrupted structural skeleton, Jacobian never observed directly.

Observational regime (covariance only):
- Unsigned heat kernel: col-corr ~0.00, pdisc ~0.45 vs 0.5 chance.
- Edge signs carry nearly all the signal: true signs pdisc ~0.05, randomised
  signs 0.47-0.53, all-positive 0.35-0.45.
- Lyapunov from covariance improves profile shape (col-corr 0.48 vs 0.31 for
  structure-only signed Neumann) but structure-only wins discrimination
  (pdisc 0.05 vs 0.11). Amplitude vs direction — keep both.
- Precision matrix worse than chance (pdisc ~0.87).
- Control-cell count saturates around 2000; skeleton quality is the binding
  constraint. Degrading it from -20%/+20% to -45%/+45% drops Lyapunov col-corr
  from 0.48 to 0.21.
- Misspecifying noise covariance D barely matters (0.48 -> 0.52).

Interventional regime:
- All n nodes perturbed, noiseless: J = -R^-1 recovers exactly (error 7e-16).
- With noise the support constraint is variance reduction, not identifiability.
  At 40% noise, max |J error| is 17.1 free vs 3.1 with support.
- Partial coverage degrades gracefully in J but sharply in predictions: response
  correlation 0.41 at m=10, 0.44 at m=20, 0.38 at m=45, 0.999 at m=n=60. A few
  badly determined rows corrupt all columns of the inverse. Replogle genome-wide
  is near-square and should work; 2000-gene essential subsets lean heavily on
  the skeleton.
- Rank truncation of R: rank 15 of 60 recovers J to 0.030; rank 5 fails (3.25).

Caveat on all of the above: the synthetic system is linear, stationary, and the
skeleton has correct signs wherever an edge exists. Real databases get signs
wrong, and the ablation says that is the most expensive error available. Add a
run with 10-20% flipped signs before trusting these numbers. The synthetic
system also has a single steady state, which is exactly the assumption Stage 0b
questions — these numbers are an upper bound on the unstratified case.

## References

- Borg, Colinge, Ravel. Modular response analysis reformulated as a multilinear
  regression problem. Bioinformatics 39(4), btad166, 2023.
  https://doi.org/10.1093/bioinformatics/btad166
  Preprint: https://www.biorxiv.org/content/10.1101/2022.08.11.503572v1
  Code (R): https://github.com/J-P-Borg/BioInformatics
  Reference implementation for Stage 1. Validate a numpy port against their
  synthetic networks.
- Wu, Padia, Murphy, Barzilay, Jaakkola. Identifying biological perturbation
  targets through causal differential networks. ICML 2025.
  https://arxiv.org/abs/2410.03380 — https://github.com/rmwu/cdn
  Source of the deep-learning negative results and the 0.16 reproducibility
  number. Appendix C gives an analytic target-identification rule: for scale
  interventions, Cov changes at the target while Corr does not. Their stated
  limitation is no cyclic/feedback relationships — exactly what -J^-1 handles.
- Lorch, Krause, Schölkopf. Causal modeling with stationary diffusions.
  AISTATS 2024, PMLR 238:1927-1935. Not yet read. Formally the same idea as the
  Lyapunov route; read before investing further in covariance-to-Jacobian.
- Nadig et al. 2024, bioRxiv 2024.07.03.601903, GSE220095.
- Replogle et al. 2022, Cell 185(14):2559-2575.

## Reporting

After each stage append to reports/gates.md: stage, gate criterion, measured
value, pass/fail, decision taken. Keep every intermediate score; the comparison
against the analytic baseline is the point of this track.