# Gate log

Append-only. Each row: stage, cell line, gate criterion, measured value, pass/fail, decision.

## Stage 0 — data

**Note on GATE 0's metric construction (kept here for transparency, not
silently fixed):** the naive ways to operationalize "held-out NTC should
score ~0.5" are both mathematical identities of `perturbation_discrimination`,
not empirical measurements — `P == Y` (row compared against itself) always
gives exactly 0.0 (self-correlation is trivially the maximum), and constant
`P` tiled across all rows always gives exactly 0.5, regardless of the data.
Neither failure/pass from those forms meant anything about real leakage.
The test actually run below instead randomly splits held-out NTC rows into
two disjoint halves and pairs row *k* of half A with row *k* of half B — a
correspondence that carries no true biological meaning — then scores that
arbitrary pairing with the same discrimination metric, averaged over 25
random splits to damp sampling noise (RPE1 has only 26 held-out NTC rows).
Landing near 0.5 means NTC pseudobulk rows behave like exchangeable noise;
landing well below would mean some rows are more self-similar than others
for a non-noise reason (batch clustering, duplicated pseudobulk groups),
which the plan calls "leakage in the control matching."

| Stage | Line | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|---|
| Stage 0 | K562 (gwps) | NTC held-out arbitrary-pairing discrimination ≈ 0.5 | 0.4938 | PASS | proceed to Stage 1 |
| Stage 0 | RPE1 (essential) | NTC held-out arbitrary-pairing discrimination ≈ 0.5 | 0.4756 | PASS | proceed to Stage 1 |

Context: Replogle et al. 2022 pseudobulk h5ad files from Figshare (article
20029387) — `K562_gwps_raw_bulk_01.h5ad` (10,673 real perturbations, 468/117
train/held-out NTC rows) and `rpe1_raw_bulk_01.h5ad` (2,549 real
perturbations, 104/26 train/held-out NTC rows). These are pre-pseudobulked
by Replogle's own pipeline at **one row per guide/target**, not per
gem_group — the gem_group-resolved granularity only exists in the 10–65GB
single-cell files, which were deliberately not downloaded (Stage 0's actual
requirement is pseudobulk, and the size difference is two orders of
magnitude). Consequence: "batch-matched NTC" is approximated by pooling many
independent NTC pseudobulk rows (train pool, weighted by `num_cells_filtered`)
rather than matching gem_group ids exactly. GATE 0 passing is the check that
this approximation doesn't introduce detectable leakage; if a future stage
needs true per-gem_group matching, it will require going back for the
single-cell files.

Gene-ID canonicalization details (dedup + panel-membership check) are in
`reports/id_mapping.md`. Verified there that genes flagged as "no match in
the challenge panel" are real — the challenge's 10x Flex probe panel
excludes most ribosomal-protein genes and most lncRNA/antisense/uncharacterized
loci, not an artifact of the matching code (spot-checked CDC42/RPL22/RPL5:
genuinely absent from `context_A.h5ad`'s 18,533 `var_names`).
| Stage 1 | all | fraction of 300 challenge knockdown genes present as graph nodes >= 60% | 0.963 (OmniPath only) | PASS | used OmniPath only (signalling + Dorothea + Enzsub + Complexes[CORUM/hu.MAP]); proceed to Stage 2 |

## Stage 1 — network and features

STRING wasn't needed -- OmniPath alone cleared GATE 1 (96.3%) by a wide
margin, so the "secondary source only if coverage is short" branch never
triggered.

Deviations from the plan text worth flagging:
- The plan says `pip install omnipath-client` and "IDs in OmniPath are
  UniProt; use `omnipath_client.utils.map_name`". Neither matches the
  actual PyPI package (`omnipath`, already installed for Stage 0's
  scaffolding) -- its `.get(genesymbols=True, ...)` calls return
  `*_genesymbol` columns directly, so no separate ID-mapping step exists or
  was needed.
- Combined graph: 17,199 nodes / 383,397 undirected edges from four
  separately-persisted layers (`data/proc/network/*.parquet`) — OmniPath
  signalling (86,189 directed edges), Dorothea A/B-confidence TF→target
  (15,267), Enzsub enzyme-substrate (41,506), and Complexes filtered to
  CORUM + hu.MAP only (28,204/52,086 complexes; expanded to within-complex
  cliques, max complex size 149, no cap needed — full expansion was already
  under 700k edge-instances before dedup). All four are unioned as plain
  unsigned/undirected edges for this stage's diffusion graph only; direction
  and sign are preserved in the persisted per-layer files for Stage 4's
  reweighting.
- Heat kernel (`p=300`, `t=1`) was computed on the **largest connected
  component only** (17,100/17,199 nodes) — `eigsh(..., which="SA")` on the
  full normalised Laplacian is compromised by the extra exact-zero
  eigenvalues disconnected components add, and those components carry no
  diffusion signal anyway. Consequence: a target gene can show as "present"
  in GATE 1's raw node-membership count but still get a zero-filled feature
  row from `src/features/network_diffusion.py` if it sits in a small
  disconnected fragment (observed: 289/300 present as nodes vs 288/300 with
  a nonzero heat-kernel row — one gene in a non-giant component).

**Post-hoc fix to Stage 0 (2026-09-17, discovered while building Stage 2):**
`kd_efficiency` could be `NaN` (238/10,673 K562, 61/2,549 RPE1 perturbations,
where `fold_expr` was undefined because the target gene wasn't measurably
expressed in controls to begin with). `rrr_perturb.row_weights()` divides by
`w.mean()`, so a single `NaN` silently poisoned the *entire* weight vector
and broke `np.linalg.svd` with "SVD did not converge" in Stage 2 — a data
gap, not a Stage 2 bug. Fixed by setting undefined `kd_efficiency` to `0.0`
(lowest reliability, consistent with what the weight is for) instead of
leaving it `NaN`. `data/proc/*.npz` and this table's GATE 0 numbers were
regenerated and are unchanged (0.4938 / 0.4756) — the fix only touches
`kd_efficiency`, not the NTC baseline or logFC computation.
| Stage 2 | K562 | held-out perturbation discrimination clearly < 0.5 (context mean is always exactly 0.5 by construction, not a target) | ridge row-weighted pdisc=0.4429, 95% CI [0.4369,0.4481], rank90=61 | PASS | CI entirely below 0.49; estimator beats chance; proceed to Stage 3 |

## Stage 2 — closed-form baseline

Train/test split is by **unique target gene** (7,893 train / 1,973 test
genes), not by row: ~8% of K562 perturbations have a second guide (P1/P2
alongside a combined P1P2) targeting the same gene, and X depends only on
target-gene identity, so a row-level random split would leak a gene's
response across train and test through its other guide. 718/8,538 train and
166/2,135 test rows were additionally dropped for having an all-zero X (the
target gene absent from Stage 1's giant component — consistent with the
~92% coverage `network_diffusion.build` reports, slightly below GATE 1's
96.3% because that number was measured on the full graph, not just the
giant component used for the actual features).

`sweep_lambda` picked λ=34.55 (LOO MSE 0.0041). `rank_spectrum` found the
fitted operator needs only 61 of 300 input dimensions to reach 90% of its
energy — a first empirical answer to "how many response programs," to be
weighed against Stage 6's independent mode-count estimate later.

GATE 2's "clearly below 0.5" was made evidence-based rather than an
arbitrary cutoff: 300x subsampling 80% of test rows (without replacement,
so no row is ever trivially compared against a duplicate of itself) gives
a 95% CI of **[0.4369, 0.4481]** on the row-weighted ridge model's pdisc,
entirely below both 0.5 (chance) and a 0.49 pass bar — a small but real,
statistically clear effect. Row weighting and rank truncation both help
marginally over the unweighted full-rank fit (0.4429–0.4444 vs 0.4496); col
weights alone don't move K=61 vs K=60 meaningfully, consistent with the
plan's own note that column weights only bite under a rank constraint and
even there aren't doing much work yet.

Worth reporting honestly rather than only citing the metric that improved:
DE@100 rose modestly over the context-mean baseline (0.103–0.107 vs 0.093)
but Pearson r did not (0.085–0.097 vs 0.087, i.e. flat/mixed) — pure
topology, with no expression-based features yet, moves the *ranking* of
which genes respond (what pdisc and DE@100 measure) more than it moves
per-gene *magnitude* correlation. That's consistent with 2025's winning
teams treating raw correlation/MAE as a weak signal and discrimination-style
metrics as the ones that separate real models from baselines (PLAN.md §1).

## PLAN.md pivot (2026-09-17): analytic causal track

`PLAN.md` now holds a different plan entirely (Jacobian/MRA-based response
recovery, `R = -J^-1`, superseding the heat-kernel/RRR approach above) --
its own "Measured findings" section cites synthetic-benchmark numbers
(unsigned heat kernel: pdisc ~0.45) that match the real Stage 2 result above
(0.4429) almost exactly, and lists it as a documented non-goal. Stage 0/1/2
above are kept as a real, verified negative result, not deleted. New work
below follows the new plan; stage numbers restart at Stage 0 under the new
definition (adds cell-state stratification, drops nothing else from Stage 0's
own leakage gate).

### Stage 0 rerun — new data-hygiene rules

Two rules from the new plan, applied to the same K562/RPE1 pseudobulk data
(no new download needed for this part):

- **Drop genes with no raw-expression variation** (undefined row in J
  otherwise). Measured on raw expression across every row, not logFC.
  Empirical finding: **zero genes dropped** for either line beyond what
  `in_matrix` already excludes -- the minimum raw-expression variance among
  Replogle's own QC-passed ("in_matrix") genes is ~9e-4, far above the
  1e-6 floor used here. Replogle's own per-gene QC already screens out
  flatline probes; this rule is a no-op on this dataset but will matter for
  other sources (Nadig 2024) that may not QC the same way.
- **Flag (don't exclude) knockdowns of genes not expressed in the line**
  (`control_expr < 0.05`) as an empirical noise-floor sample: **1,509/10,673
  K562** and **217/2,549 RPE1** perturbations. These feed Stage 1's
  analytic ridge-lambda choice instead of cross-validation.

GATE 0 unaffected by either change (same NTC baseline/logFC construction):
K562 0.4938, RPE1 0.4756, both still PASS.

| Stage | Line | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|---|
| Stage 0 | K562 | NTC held-out self-discrimination ~0.5 (no leakage in control matching) | 0.4938 | PASS | proceed to Stage 0b |
| Stage 0 | RPE1 | NTC held-out self-discrimination ~0.5 (no leakage in control matching) | 0.4756 | PASS | proceed to Stage 0b |

**Open blocker before Stage 0b (cell-state stratification):** it needs
per-cell cycle-phase fractions per perturbation, which requires single-cell
resolution data. Only the pseudobulk `*_raw_bulk_01.h5ad` files were
downloaded so far (375MB/95MB) -- the single-cell equivalents are much
larger (RPE1 8.7GB, K562_essential 10.66GB, K562_gwps 65.8GB). Not yet
acquired; needs a decision on scope before pulling tens of GB.

## Stage 0b — cell-state stratification

Single-cell RPE1 acquired after all: `rpe1_raw_singlecell_01.h5ad` (8.70 GB,
figshare file 35775606, md5 `6a2a9d0d2bf4ec147f4d1104043b268c` verified),
247,914 cells x 8,749 genes, 56 gem_groups, 2,393 targeted genes + 11,485
non-targeting cells. This closes the "open blocker" noted at the end of Stage 0
for RPE1 only; K562_essential (10.66 GB) and K562_gwps (65.8 GB) are still not
downloaded.

### 0b.1 — does composition shift under perturbation? (`src/stage0b.py`)

Cycle phase per cell from the Tirosh 2016 S/G2M signatures scored
scanpy-style on log1p(CP10k) (expression-bin-matched control genes, 25 bins,
50 controls/gene; phase = argmax if positive else G1). 42/43 S genes and 54/54
G2M genes found in the panel (missing: E2F8). Control phase mix per
perturbation is the gem_group-matched NTC mix, weighting each gem_group's NTC
cells by that perturbation's share of cells in the same gem_group — the true
batch matching that the pseudobulk files could not support.

| Stage | Line | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|---|
| Stage 0b.1 | RPE1 | does phase composition shift beyond the sampling floor? | median \|Δw\| 0.266 vs multinomial floor 0.064; 87.6% of powered perturbations >0.05, 71.6% >0.10 | SHIFTS | stratification is mandatory, not optional |
| Stage 0b.1 | RPE1 | does \|Δw\| correlate with response magnitude? | Spearman ρ = 0.906 (p≈0, n=2204); 0.870 on floor-subtracted excess \|Δw\|; 0.889 against the independent Stage 0 pseudobulk logFC norm | CORRELATED | the compositional term is confounded with the signal we score |

Powered set = 2,204 / 2,393 perturbations with >= 20 cells (median 77 cells).
NTC phase mix overall G1 0.261 / S 0.335 / G2M 0.404. Batch heterogeneity
among NTC cells themselves is small next to the perturbation effect: median
gem_group-to-global TV 0.038, max 0.090.

**The plan's second branch is what the data shows.** Direct measurement of the
compositional term `log2(Σ_s w_s x_s / Σ_s w_ctrl,s x_s)` against the observed
pseudobulk logFC over 8,744 expressed genes:

- ‖composition‖ / ‖observed Δ‖: median **0.309**, upper quartile 0.435,
  **0.455** in the top decile of response magnitude.
- Variance of the observed logFC explained by a least-squares fit on the
  compositional term alone: median R² **0.188**, and **0.391** in the top
  response decile; cosine 0.434 / **0.625** respectively.

So for the strongest responders — exactly the perturbations that carry the
score — something like 40% of the apparent transcriptional response is cells
redistributing between cycle phases, not genes responding within a state.

The extreme cases are total proliferation exit: DDX21, WDR12, EXOSC9, SMC6,
PPAN, RPS4X, RPL14, CUL2 all land at w_G1 = 1.000 (|Δw| ~ 0.74, floor ~ 0.10),
i.e. not a single surviving cell scores S or G2M. Ribosome-biogenesis and
nucleolar knockdowns, as expected.

**Caveat recorded deliberately, not fixed:** the phase label is itself derived
from the expression matrix being decomposed. When a knockdown collapses the
transcriptome globally, S/G2M signature genes fall with everything else, so a
cell can be called G1 for lack of a proliferation signature rather than by
genuine G1 arrest. For the w_G1 = 1.0 group the compositional and
transcriptional terms are therefore not cleanly separable, and the 40% figure
for top responders should be read as an upper bound on how much is "mere"
redistribution. It does not weaken the gate's conclusion — a scoring axis that
saturates under strong perturbation is still an axis the unstratified target
mixes in — but it does mean Stage 0b.2's stratum definitions must not treat
the phase call as an exogenous covariate.

Two resolution limits in the numbers above: the empirical shift p-value uses
50 multinomial draws per perturbation, so its floor is 0.02 and the
"p<0.01" and "p<0.001" fractions are the same 0.655 by construction (both mean
"no draw reached the observed TV"). And |Δw| is anti-correlated with cell count
(ρ = -0.57), as is response magnitude (ρ = -0.75), because essential-gene
knockdowns kill cells — but subtracting the exact per-perturbation sampling
floor leaves ρ = 0.870, so the composition/response coupling is not a cell-count
artifact.

Artifacts: `reports/stage0b1_RPE1_summary.json`,
`reports/stage0b1_RPE1_per_perturbation.csv`,
`reports/figs/stage0b1_RPE1.png`, `data/proc/RPE1_strata_0b1.npz`
(per-cell phase, scores, batch, libsize + per-perturbation w/Δw/TV/null/comp),
`data/proc/RPE1_pert_phase_sums.npz` (per-(perturbation, phase) CP10k sums —
the input Stage 0b.3 builds stratified targets from).

**Decision: proceed to 0b.2/0b.3 for RPE1.** Stage 1's Jacobian recovery must
be run per stratum with the composition term modelled separately, not on the
unstratified pseudobulk. Keep the unstratified Y as the evaluation target and
fallback, per the plan.

### 0b.2 — the power budget (`src/stage0b2.py`)

The noise floor is measured, not assumed. Each phase's NTC cells are split
into two gem_group-stratified halves; half A is cut into disjoint random
groups of n cells; each group is scored against a reference mixed out of half
B's per-gem_group means with the group's own gem_group weights. Nothing real
is present in such a comparison, so its RMS log2FC over the 8,744 expressed
genes is the floor a per-stratum estimate has to clear. 8 splits per stratum.

The floor is pure counting noise, cleanly:

| Stratum | a | b | max rel. error of the fit | floor at 20 cells | floor at 80 cells |
|---|---|---|---|---|---|
| G1 | 1.935 | −0.489 | 2.9% | 0.447 | 0.227 |
| S | 1.900 | −0.501 | 2.9% | 0.424 | 0.212 |
| G2M | 1.881 | −0.501 | 2.6% | 0.419 | 0.209 |
| cycling (S+G2M) | 1.914 | −0.508 | 1.8% | 0.417 | 0.206 |
| unstratified | 1.950 | −0.509 | 1.8% | 0.425 | 0.210 |

Fitted `noise = a · n^b` with b within 0.02 of −0.5 everywhere. **At equal n,
a stratum's floor is indistinguishable from the unstratified floor** — so
stratification itself costs nothing in noise; the entire cost is having fewer
cells per estimate. That is the number that decides the gate.

Cells actually available, per perturbation:

| Stratum | median cells | IQR | perturbations with 0 cells | with ≥ 20 cells |
|---|---|---|---|---|
| G1 | 34 | 22–52 | 0 | 1,923 |
| S | 12 | 3–32 | 153 | 927 |
| G2M | 17 | 5–39 | 88 | 1,101 |
| cycling (S+G2M) | 28 | 15–61 | 0 | 1,479 |
| unstratified | 72 | 41–117 | 0 | 2,204 |

Why NTC cells rather than Stage 0's `target_silent` perturbations: the plan
names the silent-gene sample, and Stage 0 carries 217 of them for RPE1, but
they are pseudobulk rows at one row per guide with no phase and no cell-count
resolution, so they cannot give noise as a function of n *within a stratum*.
Their median RMS log2FC (0.089) is recorded as a scale reference only and is
NOT comparable term-for-term: Stage 0 uses a pseudocount of 1.0 in its own
units over the 18,533-gene challenge space, this track uses 0.1 in CP10k over
the 8,744-gene Replogle panel, and a smaller pseudocount inflates low-count
genes' log-ratios. Same idea, different scale.

Depth (0b.2's item 2: regress out, do not stratify on). Each perturbation's
cells sit a median +0.016 log10 above their matched control's library size,
with 15–18% of perturbations past ±0.1. Regressing Y on that offset per gene
removes 1.3% of the variance in G1 and 0.5–0.8% elsewhere. Small but free, so
it is applied and both versions are saved.

### 0b.3 — stratified targets and GATE 0b (`src/stage0b3.py`)

`n_swamp` = the cell count at which the measured floor equals that stratum's
median response magnitude. A stratum passes only if the median perturbation
has more cells than that.

| Scheme | Stratum | median cells | median signal | floor there | n_swamp | Result | kept at SNR ≥ 2 |
|---|---|---|---|---|---|---|---|
| phase3 | G1 | 34 | 0.381 | 0.345 | 27.8 | PASS | 111 |
| phase3 | S | 12 | 0.315 | 0.548 | 36.3 | **FAIL** | 2 |
| phase3 | G2M | 17 | 0.301 | 0.454 | 38.8 | **FAIL** | 5 |
| cycle2 | G1 | 34 | 0.381 | 0.345 | 27.8 | PASS | 111 |
| cycle2 | cycling (S+G2M) | 28 | 0.256 | 0.352 | 52.4 | **FAIL** | 10 |
| none | unstratified | 72 | 0.322 | 0.221 | 34.4 | PASS | 349 |

**GATE 0b FAILS, and merging does not rescue it.** The plan's remedy for an
underpowered stratum is to merge it, so S+G2M were pooled into one "cycling"
stratum — and it fails harder (n_swamp 52.4 against 28 cells available). The
reason is not the floor, which barely moves: it is that the within-stratum
signal is *weaker* (0.256 vs 0.322 unstratified). That is 0b.1's finding seen
from the other side — roughly a third of the unstratified magnitude was the
compositional term, and staying inside a stratum removes it while the cell
count also drops. Both effects push the same way.

**Decision.** Do not carry per-stratum Y_s as the primary target. Carry the
unstratified Y with the measured compositional term subtracted:

    Y_corrected = Y_unstratified − log2( Σ_s w_pert,s·x_s / Σ_s w_ctrl,s·x_s )

This is affordable because the composition is estimated from **cell counts**,
not per-gene means: 0b.1 showed |Δw| clears its own multinomial floor for
87.4% of perturbations, and x_s rests on all 11,485 NTC cells. Resampling
w_pert from the multinomial at each perturbation's own cell count puts the
noise this subtraction injects at a median of 0.024 RMS log2FC, against a
floor of 0.214 — i.e. it is nearly free.

| | before | after |
|---|---|---|
| median signal (RMS log2FC) | 0.322 | 0.280 |
| median SNR vs floor | 1.38 | 1.20 |
| perturbations at SNR ≥ 2 | 348 | 134 |
| Spearman ρ(\|Δw\|, signal) | 0.906 | 0.809 |

Read that honestly: the correction *lowers* SNR, because it removes magnitude
(13% of the norm) while adding almost no noise. SNR-against-an-empty-comparison
is the wrong figure of merit for it — the point is that what it removes is not
transcriptional response. The entanglement with composition drops from
ρ = 0.906 to 0.809 but does **not** vanish, for two reasons worth carrying
forward: strong perturbations genuinely arrest *and* mount a real response, and
the correction is linear in a single global x_s, while the true within-stratum
profiles differ.

G1 is kept as the one stratum that passes (111 perturbations at SNR ≥ 2), and
the phase3/cycle2 Y_s arrays are saved rather than discarded, so a later stage
with a deeper dataset can use them without re-deriving anything.

**Is the unstratified target actually usable at a median SNR of 1.38?** RMS
over all 8,744 genes is a diluted metric: a response carried by a thousand
genes is averaged against seven thousand that do not move. The per-gene floor
answers it directly. Each gene's noise SD was measured at 20 and 80 cells from
the same NTC groups, and the count of genes an *empty* comparison already
pushes past 2× its own gene's SD was measured too, rather than assumed
Gaussian: **400 genes** of 8,744. Against that null:

- median perturbation: **1,456** genes past 2× their own SD → **1,057 above the null**
- top response decile: 2,887 genes
- 2,127 of 2,204 powered perturbations are above the null, 1,595 are past twice it

So the RPE1 targets carry real per-gene signal for the large majority of
perturbations. The RMS-vs-floor ratio of 1.38 measures dilution across the
panel, not absence of signal — and it is the reason Stage 1 must weight genes
by the per-gene floor (now saved) instead of treating all 8,744 equally.

| Stage | Line | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|---|
| Stage 0b | RPE1 | per-stratum power: median cells per perturbation > n_swamp | G1 34 > 27.8; S 12 < 36.3; G2M 17 < 38.8; cycling 28 < 52.4 | FAIL (G1 only passes) | no per-stratum targets; subtract the compositional term from the unstratified target instead |
| Stage 0b | RPE1 | is the surviving target informative per gene? | 1,456 genes past 2× per-gene SD vs a measured null of 400; 1,595/2,204 past twice the null | PASS | proceed to Stage 1 on the corrected unstratified target, weighting genes by the per-gene floor |

Artifacts: `reports/stage0b2_RPE1_summary.json`,
`reports/stage0b2_RPE1_noise_floor.csv`, `reports/figs/stage0b2_RPE1.png`,
`reports/stage0b3_RPE1_summary.json`, `reports/stage0b3_RPE1_gate.csv`,
`reports/stage0b3_RPE1_*.csv` (one per stratum),
`reports/figs/stage0b3_RPE1.png`, `data/proc/RPE1_noise_floor_0b2.npz`
(floor curves + per-gene SD at 20/80 cells + depth offsets),
`data/proc/RPE1_stratified_targets_0b3.npz` (Y_s per scheme, depth-corrected
versions, w_s, Δw_s, the corrected unstratified target and its SNR).

## Stage 0b replicated in K562_essential (2026-09-18)

`K562_essential_raw_singlecell_01.h5ad` (9.93 GiB) downloaded: 310,385 cells x
8,563 genes, 48 gem_groups, 2,057 targeted genes + 10,691 non-targeting cells.
2,055 of those targets are also targeted in the RPE1 screen, so the two lines
can be compared gene by gene rather than only distribution to distribution.
Same three scripts, same seeds, no parameter changed: `stage0b.py`,
`stage0b2.py`, `stage0b3.py` each with `--line K562_essential`.

### 0b.1 in K562 — the composition finding does NOT replicate

| | RPE1 | K562_essential |
|---|---|---|
| cells / perturbation (median) | 72 | 121 |
| NTC phase mix G1 / S / G2M | 0.261 / 0.335 / 0.404 | 0.162 / 0.435 / 0.403 |
| median \|Δw\| | 0.266 | 0.074 |
| multinomial floor | 0.064 | 0.049 |
| perturbations shifting at p<0.01 | 65.5% | 24.1% |
| ρ(\|Δw\|, response magnitude) | 0.906 | 0.623 |
| ρ(excess \|Δw\|, response) | 0.870 | 0.434 |
| compositional share of the observed logFC (median) | 0.309 | 0.062 |
| same, top response decile | 0.455 | 0.081 |
| R² of the observed logFC on the compositional term (top decile) | 0.391 | 0.023 |

The effect that 0b.1 called decisive in RPE1 is roughly a fifth the size in
K562, and it is nowhere near dominant in any subset: even the strongest K562
responders carry only ~8% of their logFC norm in the compositional term. So
0b.1's conclusion was a statement about RPE1, not about Perturb-seq.

### 0b.2 in K562 — the noise floor is the same physical object

| Line | stratum | a | b | floor at 20 | floor at 80 |
|---|---|---|---|---|---|
| RPE1 | unstratified | 1.950 | −0.509 | 0.425 | 0.210 |
| K562 | unstratified | 1.804 | −0.506 | 0.396 | 0.196 |
| RPE1 | G1 | 1.935 | −0.489 | 0.447 | 0.227 |
| K562 | G1 | 1.906 | −0.480 | 0.453 | 0.233 |

Two independently measured screens, different cell line, different chemistry
batch, and the floor lands within 7% with the same exponent. It is counting
noise and nothing else, which is the strongest evidence available that the
0b.2 construction measures what it claims. The measured per-gene null (genes an
*empty* comparison pushes past 2× their own SD) is 406 of 8,562 in K562 against
400 of 8,744 in RPE1 — again the same number.

Cells per perturbation (median): G1 23, S 50, G2M 47, cycling 98,
unstratified 121 — against RPE1's 34 / 12 / 17 / 28 / 72. K562 has more cells
overall *and* its cells sit in S and G2M rather than G1, which is the same
biological fact as the small \|Δw\|, seen in the cell budget.

### 0b.3 in K562 — GATE 0b inverts

| Scheme | Stratum | median cells | median signal | n_swamp | Result | kept at SNR ≥ 2 |
|---|---|---|---|---|---|---|
| phase3 | G1 | 23 | 0.387 | 27.7 | **FAIL** | 60 |
| phase3 | S | 50 | 0.268 | 45.3 | PASS | 32 |
| phase3 | G2M | 47 | 0.264 | 40.9 | PASS | 73 |
| cycle2 | cycling (S+G2M) | 98 | 0.211 | 66.9 | PASS | 152 |
| none | unstratified | 121 | 0.203 | 74.5 | PASS | 260 |

Exactly the opposite pattern to RPE1, where G1 was the only stratum that
passed. The gate is a power statement, not a biology statement: a stratum
passes where the line keeps its cells.

**But passing the gate does not make per-stratum targets better.** Every
stratum that passes retains *fewer* perturbations at SNR ≥ 2 than the
unstratified target (152 for cycling, 260 unstratified) and has a lower median
SNR (1.04–1.11 vs 1.14). The gate asks whether a stratum's median response
clears its own floor; it does not ask whether splitting bought anything. In
K562 it did not. The unstratified target stays primary in both lines, and the
per-stratum arrays are saved for a later stage that has more cells.

The composition correction, which removed 13% of the target norm in RPE1, is
almost a no-op here: median signal 0.2035 → 0.2030 (0.2%), injected noise
0.009, ρ(\|Δw\|, signal) 0.623 → 0.615. It is kept for uniformity, not because
it changes anything in this line.

Per-gene detection is weaker than RPE1's: median 815 genes past 2× their own SD
against a measured null of 393, i.e. **422 above the null** (RPE1: 1,057).
1,860 of 2,021 powered perturbations are above the null, 1,040 past twice it.
Part of RPE1's apparent advantage was the compositional term inflating its
logFC norms; the rest is that these 2,057 essential knockdowns simply move less
in K562.

### 0b.4 — arrest or collapse? (`src/stage0b4.py`)

0b.1 left two readings of the RPE1 result open: real p53-dependent G1 arrest,
or a scoring artefact in which a transcriptionally collapsed cell has no
proliferation signature left and is called G1 by default. K562 is p53-null and
RPE1-hTERT is p53-competent (literature, not measured here), so the second line
separates them. Joined on the 1,875 shared targets powered in both:

| across lines | Spearman ρ |
|---|---|
| \|Δw\| | 0.463 |
| excess \|Δw\| | 0.447 |
| response magnitude | 0.568 |
| compositional share | 0.299 |
| G1 fraction | 0.430 |

On the same genes, RPE1 shifts composition **4.1×** more than K562 while
responding only **1.7×** more strongly. If the shift were a by-product of
response magnitude, those two ratios would track.

The direct diagnostic settles it. For the top response decile, the cells that
were *called G1* against NTC cells called G1:

| Line | Δ log10 library size | S score (pert vs NTC) | G2M score (pert vs NTC) |
|---|---|---|---|
| RPE1 | **−0.014** | −0.214 vs −0.185 | −0.372 vs −0.332 |
| K562 | **−0.141** | −0.255 vs −0.083 | −0.259 vs −0.131 |

RPE1's arrested cells are ordinary G1 cells: same library size as control G1
cells (−3%), phase scores barely below them. They are out of cycle, not
falling apart. K562's G1 cells under the same knockdowns have lost 28% of their
UMIs and sit far below control G1 on both scores — *that* is what collapse
looks like. And 54.8% of RPE1's top-decile perturbations reach w_G1 > 0.9
against **0.0%** in K562, on an NTC baseline of 0.261 vs 0.162.

So the artefact reading is rejected for RPE1, and the residual artefact risk
sits in the line where the compositional term is negligible anyway.

| Stage | Line | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|---|
| Stage 0b.1 | K562_essential | does phase composition shift beyond the sampling floor? | median \|Δw\| 0.074 vs floor 0.049; 24.1% of powered perturbations at p<0.01 | BARELY | composition is not a leading term in this line |
| Stage 0b.1 | K562_essential | does \|Δw\| correlate with response magnitude? | ρ = 0.623 (0.434 on excess); compositional share 0.062 median, 0.081 top decile | WEAK | no correction needed here, applied anyway for uniformity |
| Stage 0b | K562_essential | per-stratum power: median cells > n_swamp | G1 23 < 27.7; S 50 > 45.3; G2M 47 > 40.9; cycling 98 > 66.9 | PASS except G1 | gate passes but buys nothing: every stratum retains fewer perturbations at SNR ≥ 2 than unstratified — keep the unstratified target |
| Stage 0b | K562_essential | is the target informative per gene? | 815 genes past 2× per-gene SD vs a measured null of 393 → 422 above null; 1,860/2,021 above the null | PASS (weaker than RPE1) | proceed to Stage 1 on K562 with per-gene floor weighting |
| Stage 0b.4 | RPE1 vs K562 | does the compositional finding replicate? | 4.1× more shift in RPE1 at 1.7× the response; ρ(\|Δw\|) across lines 0.463 | DOES NOT REPLICATE | treat the compositional term as line-specific state, not a universal correction |
| Stage 0b.4 | RPE1 | is RPE1's arrest a scoring artefact of transcriptional collapse? | arrested cells' library size −0.014 log10 vs NTC G1 (K562's: −0.141) | ARTEFACT REJECTED | 0b.1's RPE1 numbers stand as biology; 0b.3's correction is justified |

**Consequence for the plan.** Stage 1 recovers J from K562, and Stage 2 asks
whether it transfers to another line. 0b.4 says the target itself differs in
kind between lines: in RPE1 roughly a third of the observed logFC is cells
redistributing, in K562 essentially none is. A J fit on K562 sees almost no
compositional content, so applied to RPE1 it cannot predict the third of the
signal that is composition — and that is not a failure of the Jacobian, it is a
missing second model. Stage 3's composition term (Δw_hat) is therefore not an
optional refinement to ablate at the end; for a p53-competent target line it is
the difference between a third of the target and nothing. Predicting Δw needs
the target line's checkpoint status, which is a property of the context, not of
the perturbed gene — and it is exactly the kind of thing control cells of the
target line can reveal (Stage 2).

Artifacts: `reports/stage0b{1,2,3}_K562_essential_*.{json,csv}`,
`reports/figs/stage0b{1,2,3}_K562_essential.png`,
`reports/stage0b4_crossline_summary.json`, `reports/stage0b4_crossline.csv`,
`reports/figs/stage0b4_crossline.png`,
`data/proc/K562_essential_{strata_0b1,pert_phase_sums,noise_floor_0b2,stratified_targets_0b3}.npz`.

## Stage 1 — recover J from interventions (2026-09-18)

`src/stage1j.py` (estimator + K-fold over perturbations), `src/stage1j_diag.py`
(why it fails), `src/stage1j_reliability.py` (what the data allows at all),
`src/stage1j_fig.py`. The old `src/stage1.py` is the pre-pivot network/feature
stage and is untouched.

### The estimator, and its self-test

MRA in the Borg/Colinge/Ravel form: normalising J[i,i] = −1 turns `J R = −P`
into one ordinary regression per gene — gene i's response profile on the other
genes' profiles, across perturbations — and every unknown knockdown strength
p_k sits in the equations that get dropped (k = i). No efficiency estimate is
needed. Two variants: `dense` (all n−1 predictors, closed form for all rows at
once) and `support` (predictors restricted to curated regulators, one small
weighted ridge per row).

Synthetic self-test first (`--synthetic`, 200 genes, known J):

| noise | genes perturbed | estimator | J max abs err | col_corr on the scored columns |
|---|---|---|---|---|
| 0 | 100% (in-sample) | dense | **4.7e−8** | **1.000** |
| 0 | 75% | dense | 2.5 | 0.020 |
| 0 | 75% | support | 4.2 | 0.502 |
| 0 | 50% | dense | 1.7 | 0.002 |
| 0 | 50% | support | 3.0 | 0.496 |
| 0.2 | 75% | support | 1.5 | 0.480 |

Two things are established before any real data is touched. The implementation
is right: at full coverage and no noise it returns the exact inverse. And the
support constraint is not a refinement — **with even a quarter of the genes
unperturbed, the dense estimator predicts held-out perturbations at zero, with
perfect noiseless data.** A corrupted skeleton (20% of edges dropped, 20%
spurious) restores it to ~0.5. That is the same conclusion the earlier
synthetic ablations reached from the other side.

### On real data: every estimator sits at chance

Subsystem = genes both measured and perturbed with ≥ 20 cells: 1,835 × 1,835 in
K562_essential, 1,928 × 1,928 in RPE1. 5-fold over perturbations; a fold's J is
fit without those columns and scored on the matching columns of −J⁻¹.

| K562_essential | col_corr | pdisc |
|---|---|---|
| mean training profile (baseline) | **0.212** | 0.500 |
| dense | 0.000 | 0.497 |
| curated signed support | 0.000 | 0.497 |
| curated + complexes support | 0.000 | **0.453** |
| screened k=30 (data-driven support) | −0.010 | 0.481 |

| RPE1 | col_corr | pdisc |
|---|---|---|
| mean training profile (baseline) | **0.281** | 0.500 |
| curated + complexes support (best) | −0.008 | 0.471 |
| dense | 0.000 | 0.503 |

Not a scaling artefact: rerunning K562 with the per-gene floor weighting
switched off gives the same numbers (best pdisc 0.453). Not a lambda artefact:
the grid spans 1e−3 to 1e2 and the metric moves in the fourth decimal.

Why the curated support is so thin here: this subsystem is *essential genes* —
ribosome, spliceosome, proteasome, polymerases — and signalling databases
barely describe them. OmniPath signalling + DoRothEA, restricted to consensus
direction AND consensus sign, put **655 edges over 351 of 1,835 genes**, and
only 217 genes regulate anything at all. Adding curated complexes (CORUM /
hu.MAP co-membership, ≤ 60 members) raises it to 44,771 edges over 1,691 genes
— and that is the variant that scores best, which is consistent, but it still
lands at 0.453.

### Why (`src/stage1j_diag.py`)

| diagnostic | K562_essential |
|---|---|
| IN-SAMPLE col_corr, dense (all columns used to fit AND score) | −0.002 |
| IN-SAMPLE col_corr, curated + complexes | −0.005 |
| largest real eigenvalue of the dense J | **+472** (needs a diagonal shift of 472 to stabilise) |
| median per-row in-sample R², screened support | 0.331 |
| ‖J R off-diagonal‖ / ‖J R diagonal‖ (should be ≪ 1) | 2.46 |
| variance in the first singular direction of R | 12.4% |
| variance in the top 10 / top 50 | 32.6% / 44.4% |
| median correlation of a profile with the global mean profile | 0.185 |

The estimator fails **in sample**, which rules out non-identifiability as the
whole story. The regressions themselves do not fit: gene i's profile is only
33% explained by its 30 most-correlated peers, so `J R` is nowhere near
diagonal (2.46), so −J⁻¹ does not reproduce R. And the dense fit is violently
unstable (+472), so enforcing the plan's stability requirement by shifting the
diagonal replaces J with ≈ −472·I, whose inverse is a scaled identity — i.e.
stability enforcement, applied to a J this badly conditioned, destroys the
model rather than repairing it.

### What the data actually allows (`src/stage1j_reliability.py`)

Every perturbation's cells were split into two halves, stratified by gem_group,
each half scored against a batch-matched NTC reference built from the NTC cells
of the **same** half. Nothing is shared — not cells, not controls. This is the
Stage 4 calibration item pulled forward, because Stage 1 cannot be judged
without it.

| | K562_essential | RPE1 |
|---|---|---|
| perturbations scored | 1,922 | 1,807 |
| median cells per half | 52 | 32 |
| r between halves, all genes | 0.119 | 0.270 |
| **same, Spearman-Brown to full depth** | **0.212** | **0.425** |
| r on the top 200 genes (selected on the other half) | 0.308 | 0.578 |
| same, to full depth | 0.471 | 0.733 |
| sign agreement on the top 50 genes | 0.66 | 0.82 |
| **pdisc of a replicate (the true ceiling)** | **0.092** | **0.104** |
| replicate ranked first out of ~1,900 | 17.1% | 26.2% |

This reframes the whole stage.

**In K562, whole-panel correlation is a dead metric.** A perturbation's own
replicate correlates with it at 0.212 — and the constant mean-profile baseline
already scores 0.212. There is nothing left for any model to win on that
metric; what reproduces about a K562 essential-gene profile is, to within
measurement error, the generic essential-gene response.

**Discrimination is not dead.** A replicate ranks the right profile at 0.092
(17% of the time first out of 1,900), against 0.5 for chance. So
perturbation-specific structure *is* there and *is* reproducible — it is simply
not in the whole-panel correlation. Stage 1's best estimator reaches 0.453 of
the 0.5 → 0.092 range, i.e. it captures about 12% of the available
discrimination, and its col_corr contribution is zero.

**RPE1 is the better line to learn in**, at twice the reliability on half the
cells per half (0.425 vs 0.212; 0.733 vs 0.471 on top genes). Caveat, from
0b.4: this uses the uncorrected profiles, and roughly a third of RPE1's
response norm is the compositional/arrest term — a large, highly reproducible
signal that is not transcriptional response. Part of RPE1's reliability
advantage is the arrest axis reproducing well.

| Stage | Line | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|---|
| Stage 1 | synthetic | does the estimator recover a known J? | max abs error 4.7e−8, col_corr 1.000 at full coverage | PASS | implementation is correct; proceed to real data |
| Stage 1 | synthetic | is the curated support optional? | dense col_corr 0.020 at 75% coverage with NO noise; support 0.502 | REQUIRED | never report a dense-only result as evidence about J |
| Stage 1 | K562_essential | held-out perturbations: col_corr above the mean-profile baseline | 0.000 vs 0.212 | **FAIL** | J adds nothing to the metric |
| Stage 1 | K562_essential | held-out perturbations: pdisc clearly below chance, toward the 0.092 replicate ceiling | 0.453 | **FAIL** | ~12% of the available discrimination |
| Stage 1 | RPE1 | same | col_corr −0.008 vs 0.281; pdisc 0.471 vs a 0.104 ceiling | **FAIL** | not a K562 peculiarity |
| Stage 1 | K562_essential | is the target reproducible enough to invert? | replicate r = 0.212 whole-panel, equal to the constant baseline | **NO** | the response matrix cannot be inverted at this SNR |
| GATE 1a | — | how different are J_G1, J_S, J_G2M? | not run | N/A | comparing Jacobians that score at chance would compare noise |
| GATE 1b | — | does J transfer across lines? | not run | N/A | same reason; the load-bearing assumption cannot be tested through an estimator that is at chance |

**Decision.** Stage 1's Jacobian route is closed as the primary track, exactly
along the branch PLAN.md set up for it: *"if transfer is weak … Stage 1c becomes
the primary route"*. The reason is sharper than the plan anticipated — it is not
that J fails to transfer, it is that R cannot be inverted at this measurement
quality. Three consequences carried forward:

1. **Stage 1c is promoted to primary.** Response programs average over
   perturbations instead of inverting them, which is the operation this noise
   level permits. The ceiling it has to be judged against is now measured, not
   assumed: pdisc 0.092, top-gene r 0.47 (K562) / 0.73 (RPE1).
2. **The evaluation metric changes.** Whole-panel col_corr is reported but is no
   longer a target in K562, where it is saturated at the replicate ceiling by a
   constant prediction. Discrimination, and correlation restricted to each
   perturbation's own responding genes, are the metrics with headroom.
3. **Any future attempt at J needs a different R**, not a different regulariser:
   either far more cells per perturbation (K562 gwps, 39 GB, ~2.5x the cells) or
   a target restricted to the few hundred genes that reproduce. The failure is
   in the data's rank and noise, and no prior fixes that.

Artifacts: `reports/stage1j_synthetic.csv`,
`reports/stage1j_{K562_essential,RPE1}_unstratified_floor_{folds,summary}.csv`,
`reports/stage1j_K562_essential_unstratified_none_*.csv` (no gene weighting),
`reports/stage1j_diag_K562_essential_unstratified_floor.{csv,json}`,
`reports/stage1j_reliability_{K562_essential,RPE1}.{csv,json}`,
`reports/figs/stage1j_{K562_essential,RPE1}.png`,
`data/proc/{line}_J_unstratified.npz`,
`data/proc/{line}_halfsplit_sums.npz`.

## Stage 1, follow-up — curated pathway databases (2026-09-18)

Question asked after GATE 1 failed: would Reactome, KEGG or WikiPathways give a
better skeleton than the OmniPath/DoRothEA/complex layers Stage 1 used?
Measured in three different roles rather than argued.
`src/stage1p.py` (module inventory), `src/stage1m.py` (per-module MRA and
GATE 1b), `src/stage1q.py` (pathway-level target). Sources pulled fresh:
`ReactomePathways.gmt` (2,868 sets), KEGG REST `link/hsa` + `list/hsa` (372
pathways), WikiPathways GMT (989), against the CORUM/hu.MAP complexes already
in hand.

### Role 1 — as a support for J: they add almost nothing

The synthetic self-test says the regime where MRA works is FULL coverage: every
gene of the subsystem perturbed. The screen perturbs 1,835 of 8,562 measured
genes, but a curated set whose members are all perturbed is a fully covered
subsystem. So: how many such modules does each source give?

| source (K562_essential) | sets | genes in source | of them perturbed | fully-perturbed modules (4–80 genes) | ≥80% perturbed | subsystem genes covered |
|---|---|---|---|---|---|---|
| Reactome | 2,868 | 11,990 | 1,511 | **1** | 55 | 300 |
| KEGG | 372 | 9,263 | 1,038 | **0** | 0 | 0 |
| WikiPathways | 989 | 8,936 | 1,063 | **1** | 4 | 101 |
| complexes (CORUM/hu.MAP) | 2,849 | 3,884 | 1,114 | **51** | 75 | 499 |

Beyond the complexes Stage 1 already had, Reactome adds 77 genes, WikiPathways
26, KEGG none — 585 genes in modules instead of 499. Pathway databases describe
large, partly-perturbed processes; complexes describe small machines whose
members are all essential and therefore all in the screen. **Adding them would
not have changed GATE 1.**

### Role 2 — per-module MRA, and GATE 1b at last (`src/stage1m.py`)

On a fully-perturbed module R is square and J = −R⁻¹ row-normalised is exact up
to noise, so J itself can be compared even though held-out prediction cannot
(the synthetic says a dense fit predicts a held-out column at col_corr 0.002
even at 95% coverage and zero noise — leaving one gene out removes its outgoing
column from identification entirely). 170 modules usable in both lines, sizes
4–37, median 7.

| comparison | J off-diagonal r | sign agreement on the largest entries |
|---|---|---|
| within K562: half the cells vs the other half | 0.252 | 0.813 |
| within RPE1: half vs half | 0.064 | 0.621 |
| **across lines: K562 vs RPE1** | **0.129** | **0.679** |

Cross-line agreement is **82% of the within-line ceiling**. Read carefully:
this is the first direct measurement of GATE 1b, the assumption the whole track
rests on, and it says *transfer is not the binding constraint* — a Jacobian
estimated in K562 agrees with one estimated in RPE1 nearly as well as two
halves of K562 agree with each other. The problem is that the ceiling itself is
0.25, i.e. J is barely reproducible within one experiment. Signs of the
strongest interactions are the part that survives: 0.68 across lines against
0.81 within, versus 0.5 for chance.

RPE1's within-line J reproducibility (0.064) is far worse than K562's despite
RPE1's *profiles* being twice as reproducible — 32 cells per half, and a
response dominated by one arrest axis, make each module's R nearly rank-1 and
its inverse meaningless. Reproducible profiles do not imply an invertible
response matrix.

### Role 3 — as the target's basis: this is where they pay (`src/stage1q.py`)

The 0.212 replicate ceiling is a property of the gene-level target, not of any
model, so the other way to attack it is to change the target. Averaging each
profile over curated set members, measured on exactly the same half-splits:

| features (K562_essential) | sets | replicate r, half | **to full depth** | pdisc of a replicate |
|---|---|---|---|---|
| genes, no aggregation | 8,562 | 0.125 | 0.221 | **0.075** |
| Reactome | 1,693 | 0.233 | 0.377 | 0.141 |
| **KEGG** | 345 | **0.260** | **0.413** | 0.160 |
| WikiPathways | 738 | 0.243 | 0.391 | 0.147 |
| complexes | 469 | 0.188 | 0.317 | 0.169 |
| all four pooled | 3,245 | 0.226 | 0.369 | 0.122 |
| **random sets, size-matched** | 3,245 | 0.128 | **0.227** | 0.109 |

| features (RPE1) | replicate r, half | to full depth | pdisc |
|---|---|---|---|
| genes | 0.273 | 0.429 | **0.093** |
| **Reactome** | **0.563** | **0.720** | 0.145 |
| KEGG | 0.553 | 0.712 | 0.137 |
| WikiPathways | 0.481 | 0.649 | 0.126 |
| random sets, size-matched | 0.279 | 0.437 | 0.109 |

The random size-matched null is the control that makes this a result: averaging
*per se* buys nothing (0.227 against the gene-level 0.221 in K562; 0.437 against
0.429 in RPE1). Curated sets nearly double it — 0.41 in K562, 0.72 in RPE1. The
perturbation response is organised along curated pathway axes, and that is
measurable in the reproducibility of the target itself, before any model.

Note which source wins: **KEGG, which produced zero usable MRA modules, is the
best aggregation basis in K562, and Reactome in RPE1.** Usefulness as a
skeleton and usefulness as a basis are unrelated properties of a database.

The cost is real and is reported: discrimination gets *worse* under aggregation
(pdisc 0.075 → 0.14–0.17 in K562, 0.093 → 0.13–0.21 in RPE1). Fewer features
that are more shared between perturbations makes profiles easier to correlate
and harder to tell apart.

| Stage | Line | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|---|
| Stage 1p | both | do pathway DBs give fully-perturbed modules the complexes do not? | Reactome +77 genes, WikiPathways +26, KEGG +0, over the complexes' 499 | NO | not adopted as a support; GATE 1 stands |
| **GATE 1b** | K562 vs RPE1 | does J transfer across lines? | cross-line r 0.129 against a within-line ceiling of 0.252/0.064; sign agreement 0.679 vs 0.813 | **TRANSFERS AT 82% OF THE CEILING** | transfer is not the binding constraint — reproducibility of J is |
| Stage 1q | K562 | does a pathway-level target reproduce better than a gene-level one? | 0.413 (KEGG) vs 0.221, random-set null 0.227 | **PASS** | Stage 1c is built on a pathway-level target |
| Stage 1q | RPE1 | same | 0.720 (Reactome) vs 0.429, null 0.437 | **PASS** | same |
| Stage 1q | both | is the gain just averaging? | random size-matched sets land on the gene-level number in both lines | NO | the gain is the curation, not the smoothing |

**Decision.** Curated pathway databases are adopted — as the *basis of the
target*, not as a network skeleton. Stage 1c predicts pathway-level responses,
where the measurement supports r ≈ 0.41 (K562) and 0.72 (RPE1) instead of 0.22
and 0.43, and expands back to genes through the membership matrix for scoring,
since the challenge is scored per gene. The expansion step must be measured, not
assumed: a pathway-level prediction projected back to genes cannot exceed the
gene-level ceiling, and how much of it survives the projection is the number
that decides whether this route is worth it.

Artifacts: `reports/stage1p_modules_{K562_essential,RPE1}.{json,csv}`,
`reports/stage1m_modules.csv`, `reports/stage1m_summary.json`,
`reports/stage1q_pathway_level_{K562_essential,RPE1}.{csv,json}`,
`data/proc/{line}_pathway_modules.npz`, sources under `data/raw/pathways/`.

## Stage 1, follow-up 2 — the form of the target (2026-09-18)

Question asked: the submission is raw counts, so why model logFC at all — would
normalised counts be a better target? Expression = control + effect and the
challenge ships control cells, so the two carry the same information; what
differs is where measurement noise lands. `src/stage1r.py` measures that on the
same half-splits, changing only the transform: same cells, same batch-matched
control, same depth normalisation.

| target (K562_essential) | replicate r, half | **to full depth** | **pdisc of a replicate** | ranked first |
|---|---|---|---|---|
| log2 ratio, pseudocount 0.1 *(used everywhere above)* | 0.125 | **0.221** | 0.075 | 19.0% |
| log2 ratio, pseudocount 1 | 0.224 | 0.366 | 0.072 | 25.4% |
| **log2 ratio, pseudocount 5** | 0.381 | **0.551** | 0.072 | 33.2% |
| log1p(x_pert) − log1p(x_ctrl) | 0.224 | 0.366 | 0.072 | 25.4% |
| √x_pert − √x_ctrl (variance-stabilising) | 0.285 | 0.443 | 0.069 | 26.4% |
| level log1p(x_pert), no control at all | 0.991 | 0.995 | 0.127 | 16.0% |
| **level, centred per gene over perturbations** | 0.235 | 0.380 | **0.035** | 32.9% |

| target (RPE1) | to full depth | pdisc |
|---|---|---|
| log2 ratio, pseudocount 0.1 | 0.429 | 0.093 |
| log2 ratio, pseudocount 5 | **0.768** | 0.059 |
| √ difference | 0.670 | 0.062 |
| level, centred over perturbations | 0.633 | **0.036** |

Three results, and the first two say the pipeline was handicapping itself.

**1. The pseudocount was the single most expensive choice in the track.** Moving
it from 0.1 to 5 takes the target's replicate reliability from 0.221 to 0.551 in
K562 and from 0.429 to 0.768 in RPE1 — a larger gain than pathway aggregation
(0.413) and it costs nothing. The reason is in the panel: the median expressed
gene sits at **0.33 CP10k in control, 81% of them below 1**, and a log-ratio of
two such numbers with a 0.1 pseudocount is mostly noise amplified. The
pseudocount is not a numerical guard here, it is the shrinkage strength.

**2. Dividing by a matched control costs discrimination.** Centring the log1p
LEVEL per gene across perturbations — i.e. never dividing by a control at all —
halves the replicate pdisc, 0.075 → 0.035 in K562 and 0.093 → 0.036 in RPE1.
The control estimate is per perturbation (batch-matched NTC) and carries its own
sampling noise; the mean over ~1,900 perturbations does not. So the reference a
fold change uses is the noisier of the two available references.

**3. Raw levels without any centring are a trap**, and the numbers show why: a
replicate correlates at 0.991 because the baseline transcriptome dominates every
profile, while discrimination is *worse* than any centred form (0.127). Anything
scored on uncentred levels mostly scores the cell line.

Caveat on 1, measured rather than waved away: a heavier pseudocount is soft gene
selection. The effective number of genes carrying a perturbation's variance
(participation ratio) drops from 2,169 at ε=0.1 to 1,481 at ε=1 and 435 at ε=5.
And pdisc does **not** improve with ε (0.075 → 0.072). So shrinkage removes
noise, it does not add information — the correlation gain is real but it comes
from no longer counting unreliable genes as signal. It is the same effect as the
top-200-gene ceiling (0.471) reached by a different route.

Caveat on 2: the centred level is not an MRA object. `J R = −P` is a statement
about responses to perturbations measured against an unperturbed reference;
deviation-from-the-average-perturbation is a different quantity. For the
Jacobian route the ratio form is the theoretically correct one — which matters
only if that route is revived.

| Stage | Line | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|---|
| Stage 1r | K562 | does a heavier pseudocount improve the target's reliability? | 0.221 (ε=0.1) → 0.551 (ε=5) | **YES** | ε=0.1 retired; the target form is now an explicit argument (`--target-form`) |
| Stage 1r | RPE1 | same | 0.429 → 0.768 | **YES** | same |
| Stage 1r | both | does dropping the control reference improve discrimination? | pdisc 0.075 → 0.035 (K562), 0.093 → 0.036 (RPE1) | **YES** | Stage 1c's primary target is the per-gene-centred level |
| Stage 1r | both | is an uncentred level usable? | replicate r 0.991 but pdisc 0.127 | **NO** | never score on uncentred levels |

**Consequence, and an honest flag on what came before.** Every number in the
Stage 1 sections above was computed on the ε=0.1 ratio — the worst of the seven
forms tested. GATE 1's conclusion is unlikely to move, since the estimator also
failed in sample and the synthetic says held-out prediction is unreachable
without a support at any coverage below 100%; but the gate was measured against
a target that was carrying half the reliability available, so Stage 1 is being
re-run on `--target-form lfc5` and `--target-form centred` before the failure is
treated as final. The reliability ceilings quoted in those sections
(0.212 / 0.425 gene-level, 0.092 / 0.104 pdisc) should be read as ceilings *for
that parameterisation*, not for the data: the data supports 0.551 / 0.768 and
pdisc 0.035.

Artifacts: `reports/stage1r_target_form_{K562_essential,RPE1}.{csv,json}`,
`src/stage1r.py`, `--target-form` in `src/stage1j.py`.

### The two knobs are independent, and they stack

"Shrinkage" and "which reference the profile is measured against" were confounded
in the table above. Crossing them (`src/stage1r.py`, same half-splits):

| K562_essential | replicate r (full) | pdisc | ranked first |
|---|---|---|---|
| lfc vs matched control, c=0.1 | 0.221 | 0.075 | 19.0% |
| lfc vs matched control, c=5 | 0.551 | 0.072 | 33.2% |
| centred over perturbations, c=1 | 0.380 | 0.035 | 32.9% |
| **centred over perturbations, c=5** | **0.553** | **0.033** | **39.5%** |
| lfc vs control, then centred, c=5 | 0.550 | 0.036 | 38.4% |

So: **shrinkage buys correlation, centring buys discrimination, and they are
additive.** Once a profile is centred over perturbations it barely matters
whether the control was divided out first (0.553/0.033 vs 0.550/0.036) — the
per-perturbation control offset is largely removed by the centring anyway.

### How to choose the shrinkage constant: by pdisc, not by correlation

| c | K562: r (full) | K562: pdisc | effective genes | RPE1: r | RPE1: pdisc |
|---|---|---|---|---|---|
| 1 | 0.380 | 0.0349 | 1,524 | 0.633 | 0.0364 |
| 2 | 0.451 | 0.0334 | 985 | 0.699 | 0.0307 |
| **5** | 0.553 | **0.0327** | 433 | 0.779 | 0.0239 |
| 10 | 0.637 | 0.0334 | 211 | 0.829 | 0.0201 |
| 20 | 0.711 | 0.0352 | 107 | 0.869 | 0.0172 |
| 50 | 0.782 | 0.0408 | 49 | 0.905 | **0.0153** |
| 100 | 0.814 | 0.0479 | 29 | 0.920 | 0.0152 |

Correlation rises monotonically with c and keeps rising to 0.81 while the
effective number of genes carrying a perturbation's variance falls to 29 — that
is deletion being rewarded, not signal being found. Discrimination has a real
optimum: **c ≈ 5 in K562** (0.0327, worsening to 0.048 by c=100), and c ≈ 50 in
RPE1, whose reproducible signal sits in more highly expressed genes (the arrest
programme). Choose the shrinkage by pdisc; report the correlation, do not
optimise it.

### GATE 1 re-run on the better targets: the verdict stands

| K562_essential, best estimator | col_corr | pdisc | mean-profile baseline col_corr |
|---|---|---|---|
| target `lfc0.1` (original) | 0.000 | 0.453 | 0.212 |
| target `lfc5` | −0.010 | 0.476 | 0.276 |
| target `centred` | 0.007 | 0.465 | −0.074 |

Every estimator is still at chance, on every target form. GATE 1's failure was
not an artefact of the pseudocount. (The centred target's mean-profile baseline
collapsing to ≈0 is the expected consistency check: centring removes exactly the
shared component that baseline exploited.)

## Stage 1c — response programs (2026-09-18)

`src/stage1c.py`. Target: the per-gene-centred level at c=5, the form stage1r
measured as most discriminative. NMF cannot take a signed matrix, so it is
fitted on the [positive part ; negative part] stack and the signed loading
recovered as the difference; PCA runs on the same matrix as the control that
has no such constraint. K562_essential 1,922 perturbations, RPE1 1,807; the
cross-line comparison uses 7,223 shared genes and 1,468 shared perturbations.

### The programs are real biology, not a basis fitted to noise

NMF with k=10 on K562, each program's strongest loadings and the perturbations
that drive it (`reports/stage1c_programs_K562_k10.csv`):

| share of variance | up | down | driven by knockdown of |
|---|---|---|---|
| 0.211 | PTMA HSPA8 HSPD1 HSPE1 NPM1 NCL | MALAT1 HBZ FTH1 GAS5 BTG1 | EIF2S1 EIF2S3 EP400 HSPA5 SUPT6H |
| 0.163 | MALAT1 SRM EIF5 YBX1 SET | EEF1A1 RPS3 TPT1 RPL13A RPL3 | **RPS4X RPS6 RPS3** EIF2S1 EIF2S3 |
| 0.110 | GAS5 MALAT1 HBZ APOE | **MT-ATP6 MT-ND2 MT-ND4 MT-CYB** | **RPL17 RPL23A RPL6 RPL27A RPL23** |
| 0.099 | B2M H3F3A STMN1 MT-CO2 CD63 | NPM1 RPS12 PTMA RPS2 | **GATA1 MED30 MED9 MED12 MED4** |
| 0.099 | SNHG1 ZFAS1 SLC3A2 RPL26 GAS5 | PRKDC GP1BB PRDX2 HIST1H4C | **AQR SLU7 PLRG1 DDX41 U2AF1 PPIE** |
| 0.080 | **HBZ HBG2 HBG1 BLVRB SLC25A37** | HIST1H4C SET HIST1H1E CCT5 | EP400 DMAP1 BCR MAX CASP8AP2 |
| 0.063 | VIM MALAT1 FTL NEAT1 UBC SQSTM1 | GP1BB RANBP1 RPS7 HBZ | **PSMD2 PSMC4 PSMD6 PSMC1** |
| 0.040 | HIST1H1C MT-ND2 MT-ND3 MT-ND5 | SNHG29 ZFAS1 GAS5 RPL28 | **TAF1 TAF10 TAF2 TAF8 TAF12** |
| 0.031 | **RPL12 RPL13A RPL3 RPS3 RPS6** | **MT-CO3 MT-CO2 MT-ATP6 MT-ND4** | **LRPPRC MTPAP POLRMT SSBP1 PNPT1 SUPV3L1** |

Each program is driven by one coherent machine: small ribosomal subunit,
large subunit, spliceosome, proteasome, TFIID, Mediator (+GATA1, the erythroid
TF of K562), mitochondrial transcription/RNA turnover. The last one is the
clearest sanity check available — knocking down the mitochondrial RNA machinery
lowers mitochondrial transcripts and raises ribosomal ones, and NMF found it
without being told any of that.

### GATE 1c — do programs transfer across lines?

Components matched between lines by Hungarian assignment on cosine similarity
of gene loadings. The ceiling is the same matching between a basis fit on half
the cells and a basis fit on the other half of the SAME line; the floor is a
gene-permutation null.

| method | k | basis: cross-line | within-line ceiling | permuted null | **% of ceiling** | coefficients: cross | within | % of ceiling |
|---|---|---|---|---|---|---|---|---|
| NMF | 5 | 0.467 | 0.994 | 0.030 | 47% | 0.581 | 0.920 | 63% |
| **NMF** | **10** | **0.519** | 0.984 | 0.033 | 53% | 0.510 | 0.886 | 58% |
| NMF | 20 | 0.518 | 0.858 | 0.031 | 60% | 0.417 | 0.872 | 48% |
| NMF | 50 | 0.479 | 0.813 | 0.033 | 59% | 0.417 | 0.846 | 49% |
| NMF | 100 | 0.455 | 0.721 | 0.036 | 63% | 0.334 | 0.716 | 47% |
| PCA | 10 | 0.375 | 0.891 | 0.028 | 42% | 0.506 | 0.912 | 55% |
| PCA | 100 | 0.172 | 0.364 | 0.031 | 47% | 0.324 | 0.650 | 50% |

**GATE 1c PASSES, and the comparison with J is not close.**

| | J (per module) | programs (NMF k=10) |
|---|---|---|
| cross-line agreement | 0.129 | **0.519** |
| within-line ceiling | 0.158 | **0.984** |
| null | ~0 | 0.033 |

J's 82%-of-ceiling looked reassuring only because its ceiling was 0.16 — two
noise estimates agreeing on nothing in particular. Programs reproduce almost
perfectly within a line (0.98) and carry half of that across lines, four times
J's absolute agreement. NMF beats PCA on transfer at every k above 5, which is
the plan's original choice vindicated: parts-based components transfer, rotated
variance directions do not.

A perturbation's coefficient vector transfers at 0.42–0.58 against a 0.87–0.92
ceiling — so **which programs a knockdown turns on is roughly half-shared
between a p53-null leukaemia line and a p53-competent epithelial one.**

### What programs do NOT buy: discrimination

The same basis, used as a denoiser (fit on training perturbations, project a
held-out perturbation's half-A profile, score against its half-B profile):

| line | basis | replicate r (full) | replicate pdisc |
|---|---|---|---|
| K562 | none (raw) | 0.553 | **0.0327** |
| K562 | PCA k=100 | **0.682** | 0.0500 |
| K562 | NMF k=100 | 0.671 | 0.0651 |
| RPE1 | none (raw) | 0.779 | **0.0239** |
| RPE1 | PCA k=100 | **0.853** | 0.0396 |
| RPE1 | NMF k=50 | 0.836 | 0.0752 |

Projection raises correlation (0.553 → 0.682) and *lowers* discrimination
(0.033 → 0.050), monotonically improving toward the raw value as k grows but
never beating it. So the perturbation-specific identity lives in the residual,
outside the top 100 components — the programs are the shared, transferable
part, and identity is what is left over. This is the same trade the curated
pathway sets made (0.41 correlation, pdisc 0.14 against a raw 0.075), and the
learned basis is strictly better at it: at k=100, r 0.682 against KEGG's 0.413.

| Stage | Line | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|---|
| Stage 1c | K562 | are the programs biologically coherent? | each of 10 driven by one machine: 40S, 60S, spliceosome, proteasome, TFIID, Mediator, mito-RNA | PASS | the factorisation is finding real structure |
| **GATE 1c** | K562 vs RPE1 | do programs transfer better than J? | basis 0.519 vs J's 0.129; ceiling 0.98 vs 0.16; coefficients 0.51 vs a 0.89 ceiling | **PASS, decisively** | programs are the backbone; the J route stays closed |
| Stage 1c | both | does a program basis improve discrimination? | pdisc 0.033 → 0.050 (K562), 0.024 → 0.040 (RPE1) | **NO** | programs denoise, they do not identify; identity is in the residual |
| Stage 1c | both | learned vs curated basis | r 0.682 (PCA k=100) vs 0.413 (KEGG) in K562 | LEARNED WINS | curated sets stay as features/priors, not as the basis |

**Decision.** The model shape that follows from these numbers is a split, not a
single predictor: a program part, which transfers across lines at half of a
near-perfect ceiling and should be predicted from gene features, and a residual
part, which carries the perturbation's identity, does not compress, and is the
only place where discrimination can still be won. Stage 5's coefficient
regression now has a concrete target — 10 to 20 NMF coefficients rather than
8,562 genes — and a measured ceiling to be judged against.

Artifacts: `reports/stage1c_denoising.csv`, `reports/stage1c_transfer.csv`,
`reports/stage1c_summary.json`, `reports/stage1c_programs_K562_k10.csv`.

## Stage 1q/1c follow-up — MSigDB collections (2026-09-18)

Suggested addition: MSigDB gene sets. Seven collections pulled
(`h.all`, `c2.cgp`, `c2.cp`, `c3.tft`, `c5.go.bp`, `c5.go.cc`, `c6.all`,
2025.1.Hs, symbol GMTs) and put through the same two tests as Reactome/KEGG/
WikiPathways. The null is now matched **per collection** — random sets with the
same count and the same sizes — because a collection of 50 sets scores higher
than one of 5,000 for reasons that have nothing to do with curation.

### As the target's basis: Hallmark wins, and not narrowly

Replicate reproducibility of the aggregated target (its own size-matched null in
brackets):

| basis | sets | K562: r (full) | RPE1: r (full) |
|---|---|---|---|
| genes, no aggregation | 8,562 | 0.221 | 0.429 |
| **MSigDB Hallmark** | 50 | **0.521** (0.288) | **0.865** (0.479) |
| MSigDB C2:CGP (perturbation signatures) | ~3,100 | 0.407 (0.222) | 0.764 (0.428) |
| MSigDB C6 (oncogenic) | 186 | 0.398 (0.249) | 0.750 (0.430) |
| KEGG | 345 | 0.413 (0.247) | 0.712 (0.469) |
| MSigDB C5:GO-CC | ~800 | 0.372 (0.225) | 0.708 (0.445) |
| Reactome | ~1,700 | 0.377 (0.227) | 0.720 (0.432) |
| MSigDB C2:CP | ~3,200 | 0.353 (0.225) | 0.685 (0.436) |
| WikiPathways | ~750 | 0.391 (0.238) | 0.649 (0.414) |
| complexes (CORUM/hu.MAP) | ~465 | 0.317 (0.235) | 0.663 (0.426) |
| MSigDB C3:TFT | ~1,070 | 0.336 (0.242) | 0.648 (0.415) |
| MSigDB C5:GO-BP | ~5,300 | 0.320 (0.224) | 0.629 (0.430) |
| everything pooled | ~17,000 | 0.354 (0.223) | 0.691 (0.432) |

Hallmark beats every other collection in both lines and by the largest margin
over its own null (+0.233 in K562, +0.386 in RPE1, against KEGG's +0.166/+0.243
and GO-BP's +0.096/+0.199). Fifty deliberately de-redundant sets beat 5,300 GO
terms and 17,000 sets pooled. Size is not the reason — the null controls for it.

**Discrimination, and a finding worth keeping:** every collection is worse than
the gene-level target on pdisc (0.075 in K562), as aggregation always is. But
compared against *their own* nulls the collections split. Hallmark (0.214 vs
null 0.301), KEGG (0.160 vs 0.196), C6 (0.179 vs 0.230) and C3:TFT beat random
sets; Reactome (0.141 vs 0.130), C2:CP (0.144 vs 0.105), C5:GO-BP (0.127 vs
0.099) and everything pooled (0.112 vs 0.088) are **worse than random sets of
the same sizes**. Large overlapping collections average over shared biology and
erase perturbation identity more thoroughly than random sets do.

### As a basis for transferable coefficients: the learned basis still wins

A curated basis is identical in both lines by construction, so the only transfer
question is whether the coefficients agree. Same within-line half-vs-half
ceiling as GATE 1c:

| basis | sets/k | coefficients: cross-line | within-line ceiling | % of ceiling |
|---|---|---|---|---|
| **NMF (learned)** | 10 | **0.510** | 0.886 | 58% |
| MSigDB C5:GO-BP | 4,745 | 0.300 | 0.521 | 58% |
| MSigDB C3:TFT | 1,064 | 0.295 | 0.565 | 52% |
| **MSigDB Hallmark** | 50 | 0.294 | **0.727** | 41% |
| MSigDB C2:CGP | 2,874 | 0.255 | 0.479 | 53% |
| WikiPathways | 700 | 0.255 | 0.557 | 46% |
| KEGG | 337 | 0.254 | 0.596 | 43% |
| Reactome | 1,639 | 0.245 | 0.507 | 48% |
| complexes | 449 | 0.213 | 0.433 | 49% |

Every basis transfers about half of its own ceiling — the *fraction* is a
property of the two cell lines, not of the basis. What differs is the absolute
level, and there the learned NMF basis is roughly twice any curated one (0.51
vs 0.21–0.30). The reason is visible in the ceilings: Hallmark's coefficients
are the most reproducible of the curated bases (0.727) because its sets are
clean, but most of its 50 sets are irrelevant to essential-gene knockdowns
(adipogenesis, myogenesis) and contribute coefficient noise to the median, while
NMF spends all 10 of its components on directions this screen actually moves.

| Stage | Line | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|---|
| Stage 1q | both | does MSigDB beat the pathway DBs as a target basis? | Hallmark 0.521 / 0.865 vs KEGG 0.413 / 0.712, both over per-collection nulls | **YES** | Hallmark adopted as the curated/interpretable basis |
| Stage 1q | both | do large collections help? | GO-BP 5,300 sets: 0.320 / 0.629 and *worse than its null* on pdisc | **NO** | size hurts; prefer small de-redundant collections |
| Stage 1c | K562 vs RPE1 | does a curated basis transfer coefficients better than a learned one? | 0.294 (Hallmark) vs 0.510 (NMF k=10), both ~half of their ceilings | **NO** | NMF stays the modelling basis; Hallmark is the interpretable read-out and the feature source |

Artifacts: `reports/stage1q_pathway_level_{K562_essential,RPE1}.{csv,json}`
(now 12 bases with per-collection nulls),
`reports/stage1c_curated_transfer.csv`, sources under
`data/raw/pathways/msigdb/`.

## Stage 5 — predicting program coefficients for unseen genes (2026-09-18)

`src/stage5.py`. Target: the k=10 NMF coefficients from Stage 1c, on the
centred c=5 profile. Estimator: the closed-form weighted reduced-rank ridge in
`src/rrr_perturb.py`, row-weighted by cells per perturbation, lambda chosen by
LOO from the hat matrix (one SVD covers the whole path). Features of the
PERTURBED gene, in a feature space shared by both lines (2,051 genes x 11,224
columns): curated set membership (Reactome, KEGG, WikiPathways, complexes, and
the six MSigDB collections), signed influence — column g of (I − 0.3A)⁻¹ on the
signed OmniPath/DoRothEA graph, reduced to 150 SVD dimensions — and two scalars
(control expression, cells recovered).

### It works, and it is the first thing in this track that does

| | coefficient r | end-to-end pdisc | end-to-end col_corr |
|---|---|---|---|
| **K562, held-out genes** | **0.628** | **0.217** | 0.351 |
| K562, degree-shuffled null | 0.044 | 0.496 | 0.019 |
| K562, mean-coefficient baseline | — | 0.500 | −0.087 |
| **RPE1, held-out genes** | **0.510** | **0.258** | 0.390 |
| RPE1, degree-shuffled null | 0.033 | 0.473 | 0.059 |
| **K562 → RPE1, genes never in training** | **0.214** | **0.358** | 0.111 |
| K562 → RPE1, mean baseline | — | 0.500 | −0.028 |

Read against the ceilings measured earlier, not against zero:

- coefficient prediction reaches **0.628 of a 0.886 within-line ceiling — 71%**;
- discrimination goes from 0.500 (chance) to 0.217 against a **0.033 replicate
  ceiling**, i.e. it closes **61% of the available gap**. Every estimator in
  Stage 1 sat between 0.45 and 0.50;
- the degree-matched null is at chance, so this is not network degree, and the
  mean-coefficient baseline is at chance by construction.

### The ablation is blunt: it is all gene-set membership

Same protocol, K562, feature blocks switched off:

| features kept | coefficient r | pdisc |
|---|---|---|
| everything (11,224) | 0.628 | 0.217 |
| **curated membership only (11,074)** | **0.628** | **0.217** |
| signed influence SVD + scalars (153) | 0.061 | 0.484 |
| scalars only (3) | 0.072 | 0.485 |

The signed network block contributes **nothing measurable**, and the full model
is exactly the membership model. This is the same fact Stage 1 met from the
other side: the signed curated graph covers 351 of 1,835 of these genes with
655 edges, so for essential machinery it has almost nothing to say. The plan's
instruction to prefer signed, directed features over unsigned diffusion is not
wrong in principle — it is simply inapplicable to this gene set, and the
honest statement is that *what a gene belongs to* predicts its response while
*what regulates it* is unavailable at this coverage.

### Cross-line is where it degrades

0.214 against the 0.51 coefficient-transfer ceiling measured in Stage 1c is
**42% of what is transferable**, and discrimination drops from 0.217 to 0.358.
This is the number that matters for the challenge, which is exactly this task:
fit on public screens, predict in a context never perturbed. Two components are
now separated and both are measured: 51% of the coefficient signal is lost
because the lines genuinely differ (Stage 1c), and of what remains the model
captures 42%.

| Stage | Line | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|---|
| Stage 5 | K562 | do gene features predict coefficients for held-out genes above a degree-matched null? | r 0.628 vs null 0.044 | **PASS** | the route works |
| Stage 5 | K562 | does it beat chance end-to-end on held-out perturbations? | pdisc 0.217 vs 0.500 chance, 0.033 ceiling | **PASS** | 61% of the available gap; first in this track |
| Stage 5 | RPE1 | same | r 0.510, pdisc 0.258 | **PASS** | not a K562 peculiarity |
| Stage 5 | K562 → RPE1 | does it transfer to a line whose genes were never in training? | r 0.214 against a 0.51 ceiling; pdisc 0.358 | **PASS, weakly** | 42% of transferable signal; this is the challenge's actual task |
| Stage 5 | K562 | which features carry it? | membership alone 0.628; signed network alone 0.061 | MEMBERSHIP | drop the signed-influence block until a graph that covers essential genes exists |

**Decision.** The working model is now: NMF programs from Stage 1c + a ridge
from curated set membership to their coefficients. Next, in order of expected
value: (1) tune k and the basis on the cross-line objective rather than the
within-line one, since cross-line is the task; (2) add the residual model, which
is where the remaining discrimination lives (Stage 1c showed programs do not
carry identity); (3) only then revisit features — ESM-2 embeddings are the
plan's fallback for genes in no curated set, and that is now the binding
constraint rather than network signs.

Artifacts: `reports/stage5_k10_all.{csv,json}`,
`reports/stage5_k10_{curated,network,scalar}.csv`, `src/stage5.py`.

## Stage 6 — where a public model lands (2026-09-18)

`src/stage6_public.py`. The reference public model for this task is Arc's
STATE. `arcinstitute/ST-SE-Replogle` publishes, per cell line, a **zeroshot**
split (the model never saw that line) and a **fewshot** one, with
per-perturbation metrics from `cell-eval` — the same two regimes Stage 5
measured. Metric mapping read from the installed source
(`cell_eval/metrics/_anndata.py`): `discrimination_score = 1 − rank/n`, higher
better, 0.5 chance. Our pdisc is the rank itself, so `pdisc ≈ 1 − their score`.

| | line | n | pdisc-equivalent | their pearson_delta |
|---|---|---|---|---|
| STATE, zeroshot | K562 | 1,383 | 0.344 | 0.200 |
| **STATE, zeroshot** | **RPE1** | 1,499 | **0.491** | 0.104 |
| STATE, fewshot | K562 | 968 | 0.255 | 0.321 |
| STATE, fewshot | RPE1 | 1,061 | 0.261 | 0.468 |
| **Stage 5, within-line** | K562 | 1,748 | **0.217** | 0.351 |
| **Stage 5, within-line** | RPE1 | 1,560 | **0.258** | 0.390 |
| **Stage 5, cross-line** | RPE1 | 1,257 | **0.358** | 0.111 |
| mean-profile baseline | both | — | 0.500 | — |
| replicate ceiling | K562 | 1,922 | **0.033** | 0.553 |
| replicate ceiling | RPE1 | 1,807 | **0.024** | 0.779 |

Three things follow, in decreasing order of confidence.

**1. STATE zeroshot on RPE1 is at chance (0.491).** That is not a marginal
result and it lines up exactly with what Stage 0b.4 measured: RPE1's response
is dominated by a p53-dependent G1-arrest axis carrying ~31% of the observed
logFC norm, an axis that is essentially absent in the p53-null lines
(K562, Jurkat, HepG2) the zeroshot model trains on. A model cannot learn from
its training lines a component those lines do not have. Our analytic finding
predicted where the public model would fail, and it does fail there.

**2. A ridge on gene-set membership is in the same range as STATE**, and ahead
of it in the settings we can compare: 0.217 against fewshot's 0.255 in K562,
0.258 against 0.261 in RPE1, and 0.358 in a cross-line setting stricter than
their zeroshot. That is a statement about this metric on pseudobulk profiles,
not about the models in general — STATE predicts single cells and whole
distributions; Stage 5 predicts ten coefficients and expands them. The
comparison is fair on discrimination and not on anything else.

**3. Everything is far from the ceiling.** The best number anywhere in this
table is 0.217 against a measured replicate ceiling of 0.033. Public model and
analytic model alike are using well under a third of the reproducible signal.

Caveats, kept in front of the numbers rather than in a footnote: their score
ranks by L1 distance between perturbation effects and ours by correlation after
z-scoring; their predictions are per-cell and bulked by cell-eval, ours are
pseudobulk on the centred c=5 target; and their zeroshot holds out a cell line
while the same genes are perturbed in the training lines, whereas our
cross-line setting also removes every shared gene from training. The first two
caveats are removed by re-scoring their published predictions with our metric,
which `--rescore` does once the 3 GB prediction files finish downloading.

| Stage | Line | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|---|
| Stage 6 | RPE1 | does the public SOTA transfer to a p53-competent line zero-shot? | STATE zeroshot pdisc-equivalent 0.491 vs 0.500 chance | **NO** | the arrest axis is not learnable from p53-null training lines; Stage 3's Δw model is the missing piece for both approaches |
| Stage 6 | both | is the analytic route competitive on discrimination? | 0.217 / 0.258 / 0.358 against STATE's 0.255 / 0.261 / 0.344–0.491 | COMPARABLE OR BETTER | keep the analytic route; use STATE as the baseline to beat, not as the model to adopt |
| Stage 6 | both | is anyone near the ceiling? | best 0.217 against a replicate ceiling of 0.033 | **NO** | headroom is real and the binding constraint is not model capacity |

Artifacts: `reports/stage6_public_published.csv`, `reports/stage6_public.json`,
`data/raw/state_eval/*` (Arc's published per-perturbation metrics).

## Stage 7 — the geometry of discrimination, and magnitude (2026-09-18)

Prompted by the observation that L2 and z-cosine are the geometries that work
on expression data. They are, and it matters more than expected — but the
challenge does not score in them. Read from the installed source,
`cell_eval/_pipeline/_runner.py`:

    VCC_METRICS = ["mae", "discrimination_score_l1", "overlap_at_N"]

so the official discrimination is **L1 on raw perturbation effects, magnitude
included**. `src/stage7_geometry.py` measures the same objects under five
geometries (L1 on z-scored profiles gives the same ranking as z-cosine, so it
is not computed twice).

| | cosine | z-cosine | L2 | **L1 (scored)** | z-L1 |
|---|---|---|---|---|---|
| replicate ceiling, K562 | 0.0329 | 0.0327 | 0.0713 | **0.1135** | 0.1282 |
| replicate ceiling, RPE1 | 0.0241 | 0.0239 | 0.0251 | **0.0502** | 0.0710 |
| Stage 5 within-line, K562 | 0.2176 | 0.2171 | 0.3594 | **0.3732** | 0.2754 |
| Stage 5 within-line, RPE1 | 0.2588 | 0.2582 | 0.3726 | **0.3968** | 0.2908 |
| Stage 5 cross-line | 0.3606 | 0.3579 | 0.4800 | **0.4803** | 0.3895 |
| mean baseline | 0.500 | 0.500 | 0.500 | 0.500 | 0.500 |

Two separate effects are tangled here and they need separating.

**The geometry changes the ceiling.** A perfect predictor — an independent
replicate of the same perturbation — scores 0.033 under cosine and 0.114 under
L1 in K562. L1 is intrinsically the noisier retrieval metric on this data,
because it charges for magnitude, and magnitude is the part of a pseudobulk
profile that counting noise moves most.

**The geometry changes our position more than it changes the ceiling.** Under
cosine, Stage 5 closes 60% of the gap from chance to ceiling; under L1, 33%.
So our predictions are relatively worse at magnitude than at direction — which
is exactly what a ridge does: it shrinks. Measured: predicted profiles carry a
median **0.336** of the true norm within line and **0.190** across lines.

### Predicting the magnitude explicitly

The fix costs one extra target column sharing the same SVD: log‖Y‖ as an
eleventh output of the same ridge, then rescale each predicted profile to the
predicted norm. Correlation of predicted with true log-norm: **0.568**
within-line, 0.323 cross-line.

| | L1 as predicted | **L1 with predicted magnitude** | L1 with oracle magnitude | z-cosine (unchanged) |
|---|---|---|---|---|
| K562 within-line | 0.3704 | **0.2910** | 0.2588 | 0.2185 |
| RPE1 within-line | 0.3915 | **0.3044** | 0.2688 | 0.2594 |
| cross-line | 0.4803 | **0.4541** | 0.3961 | 0.3579 |

In terms of the gap from chance to the L1 ceiling, K562 goes from **33% to
54%** closed. The oracle row says 63% is what perfect magnitude would give, so
the magnitude model recovers about two thirds of what was being lost. Under L2
the same rescaling takes K562 from 0.356 to 0.261 against a 0.225 oracle.

Cross-line gains much less (0.480 → 0.454) because the norm itself transfers
poorly: log-norm correlation drops from 0.568 to 0.323. Response *magnitude* is
more line-specific than response *direction* — consistent with 0b.4, where
RPE1's magnitude is inflated by an arrest axis K562 does not have.

| Stage | Line | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|---|
| Stage 7 | both | do the geometries agree? | ceiling 0.033 (cosine) vs 0.114 (L1) in K562; Stage 5 0.218 vs 0.373 | **NO** | always report the geometry; the scored one is L1 |
| Stage 7 | both | is the L1 penalty a magnitude problem? | predicted profiles carry 0.336 of the true norm; oracle rescaling recovers 0.373 → 0.259 | **YES** | magnitude must be modelled, not left to ridge shrinkage |
| Stage 7 | both | does an explicit magnitude model help? | L1 0.370 → 0.291 (K562), 0.392 → 0.304 (RPE1); 33% → 54% of the gap | **PASS** | adopted into Stage 5 as an extra ridge target |
| Stage 7 | cross-line | does magnitude transfer? | log-norm correlation 0.568 within, 0.323 across; L1 0.480 → 0.454 | **WEAKLY** | magnitude is more line-specific than direction |

Artifacts: `reports/stage7_geometry.csv/json`, `reports/stage7_magnitude.csv`,
`src/stage7_geometry.py`, magnitude target added in `src/stage5.py`.

### Re-scoring STATE's own predictions, geometry by geometry

The 3 GB published prediction and ground-truth h5ads for the zeroshot K562
split were downloaded and re-scored with our code (`stage6_public.py
--rescore`). Their evaluation space is 2,000 anonymous log-normalised genes
(`var` carries no names), so this runs in **their** space with **their**
effects — the comparison isolates the geometry, not the target transform.

**First, a validation.** Our recomputed L1 pdisc for their predictions is
**0.3443**; their published `discrimination_score_l1` is 0.6559, i.e. a
pdisc-equivalent of **0.3441**. The metric implementation used throughout this
repo is therefore identical to cell-eval's, to three decimals.

| STATE zeroshot K562 | cosine | z-cosine | L2 | L1 (scored) | z-L1 |
|---|---|---|---|---|---|
| as published | 0.2683 | 0.2691 | 0.3233 | **0.3443** | 0.3666 |
| target-gene proxy excluded | 0.2682 | 0.2691 | 0.3230 | 0.3442 | 0.3684 |

Excluding the target gene changes nothing here — one column out of 2,000, and
most knocked-down genes are not in their HVG set anyway.

**The geometry ordering is the same for a deep model as for ours**: cosine
0.268 < L2 0.323 < L1 0.344 < z-L1 0.367. Direction is what both models get
right; magnitude is what both lose on, and the scored metric is the one that
charges for magnitude.

| K562, same metric code | cosine | L1 (scored) |
|---|---|---|
| STATE zeroshot (line unseen) | 0.268 | 0.344 |
| STATE fewshot (line seen) | 0.251 | 0.255 |
| Stage 5 within-line (line seen, genes unseen) | **0.218** | 0.373 → **0.291** with the magnitude model |
| Stage 5 cross-line, on RPE1 (line and genes unseen) | 0.358 | 0.480 → 0.454 |
| replicate ceiling | 0.033 | 0.114 |

Reading it honestly, with the caveat that the gene spaces differ (2,000 HVGs
against our 8,562):

- **Under cosine — direction only — the ridge is ahead of both STATE regimes**
  (0.218 against 0.251 fewshot and 0.268 zeroshot).
- **Under the scored L1 it is not.** After the magnitude model, 0.291 against
  STATE's fewshot 0.255; before it, 0.373. The remaining gap is magnitude, which
  STATE gets closer to because it predicts counts per cell and therefore has to
  represent amplitude, while a coefficient regression has to be told to.
- On RPE1 the ordering flips entirely: STATE zeroshot is at chance (0.491)
  while our cross-line prediction, which also never sees the line or the genes,
  reaches 0.454 under L1 and 0.358 under cosine.

| Stage | Line | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|---|
| Stage 6 | K562 | does our pdisc agree with cell-eval's? | 0.3443 vs their 0.3441 | **VALIDATED** | metric code is interchangeable; earlier comparisons stand |
| Stage 6 | K562 | is the geometry ordering model-specific? | cosine < L2 < L1 < z-L1 for STATE, same for ours | **NO** | direction is easy, magnitude is what the scored metric charges for |
| Stage 6 | K562 | does the analytic route beat STATE on the scored metric? | 0.291 vs fewshot 0.255, zeroshot 0.344 | **MIXED** | ahead of zeroshot, behind fewshot; magnitude is the remaining gap |

## Stage 8 — DepMap essentiality, and a lambda-selection trap (2026-09-18)

`src/features/essentiality.py`, `src/stage8_magnitude.py`. Stage 7 left
magnitude as the one clearly identified gap. DepMap measures exactly the
quantity the screen's own "cells recovered" was proxying, across 1,208 cell
lines, and for genes this screen never perturbed. Pulled from figshare 31660582
("Chronos parameters, Public 26Q1"), `gene_effect.csv`, 413 MB → five gene
features: mean effect across lines, SD, K562's own score (ACH-000551 is
present), fraction of lines below −0.5, and a found/not-found flag.

### What predicts the response magnitude

Log-norm correlation, features fitted with the same ridge and the same folds:

| features | K562 within | RPE1 within | **cross-line** |
|---|---|---|---|
| all (11,224) | 0.419 | **−0.106** | 0.283 |
| curated membership (11,074) | 0.395 | −0.079 | 0.273 |
| signed network (153) | 0.150 | 0.163 | 0.038 |
| scalars only (3) | 0.279 | 0.429 | 0.433 |
| **DepMap (5)** | **0.459** | **0.537** | **0.510** |
| DepMap + scalars (7) | 0.450 | 0.541 | 0.510 |

Five DepMap columns beat eleven thousand curated ones, and the curated block is
actively harmful for RPE1's magnitude (−0.106 with everything, −0.079 on its
own). This is the mirror image of the Stage 5 ablation, where membership
carried all of the *direction* and the scalars none: **direction and magnitude
are carried by different features**, and mixing them in one design lets the
11,000 membership columns drown the five that matter.

### A lambda-selection trap worth recording

The DepMap magnitude head first scored 0.316 cross-line inside Stage 5 while
scoring 0.510 in a standalone script with identical features, rows and weights.
The cause was the target: Stage 5 fitted a **centred** log-norm while the
intercept column sits **inside** the ridge penalty. With a zero-mean target the
intercept is unnecessary, the LOO curve goes nearly flat, and the search runs to
the top of the grid — λ = 1e5 instead of 7.9, and the prediction is shrunk into
noise. Measured, on identical inputs:

| design | target | λ chosen | cross-line r |
|---|---|---|---|
| DepMap, intercept penalised | raw log-norm | 7.9 | **0.510** |
| DepMap, intercept penalised | centred log-norm | 1e5 | 0.328 |

Exempting the intercept fixes the magnitude head but **costs the coefficient
head**: with 11,224 features the penalised intercept was doing useful work, and
removing it made LOO pick λ = 0.28 instead of 1170, pushing cross-line pdisc
from 0.358 to 0.398 and coefficient r from 0.216 to 0.173. So the fix applied
is to the target, not the design: the magnitude head is fitted on the raw
log-norm.

### End to end, on the scored metric

| | L1, no magnitude | joint 11k head | **DepMap head** | average | oracle magnitude |
|---|---|---|---|---|---|
| K562 within-line | 0.3677 | **0.2823** | 0.2912 | 0.2837 | 0.2550 |
| RPE1 within-line | 0.3888 | 0.2908 | 0.2890 | **0.2864** | 0.2628 |
| **cross-line** | 0.4801 | 0.4112 | **0.4079** | 0.4094 | 0.3938 |

Cross-line log-norm correlation with DepMap is 0.490 against the joint head's
0.336, and the resulting L1 lands at **0.408 against an oracle-magnitude bound
of 0.394** — the magnitude question is now essentially closed for the
cross-line case, which is the challenge's setting. Within line there is still
0.03 of oracle headroom.

Per-gene rescaling, tested as the alternative to one global scale (a
one-parameter fit per gene, leave-one-out over perturbations so it cannot see
the profile it corrects), does **nothing**: 0.3660 against 0.3677 in K562, and
it slightly hurts cross-line. Ridge shrinkage here is uniform across genes.

| Stage | Line | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|---|
| Stage 8 | both | does DepMap predict response magnitude better than what we had? | cross-line log-norm r 0.510 vs 0.433 (scalars) and 0.283 (11k curated) | **PASS** | DepMap adopted as the magnitude head's feature set |
| Stage 8 | both | should direction and magnitude share a design? | membership: direction 0.628 / magnitude −0.08; DepMap: direction untested / magnitude 0.51 | **NO** | two heads, two feature sets |
| Stage 8 | cross-line | is magnitude still the binding constraint? | L1 0.408 against an oracle bound of 0.394 | **CLOSED** | remaining cross-line loss is direction, not amplitude |
| Stage 8 | both | does per-gene calibration add anything? | 0.3660 vs 0.3677; worse cross-line | **NO** | dropped |

Artifacts: `reports/stage8_norm_features.csv`, `reports/stage8_calibration.csv`,
`reports/stage8_magnitude_heads.csv`, `reports/stage8_magnitude.json`,
`data/proc/depmap_gene_features.npz`, `data/raw/depmap/gene_effect_26Q1.csv`.

## Stage 9 — the residual carries the identity, so predict more of it (2026-09-19)

`src/stage9_residual.py`, plus a k-sweep of `src/stage5.py`. Stage 8 closed
magnitude; what remained was direction. Stage 1c had said identity lives
outside the leading components, but never measured whether that part is
reproducible — if two halves of the same cells disagree about the residual,
nothing can predict it.

### Is the residual signal or noise?

Both half-split profiles of the same perturbation are projected onto the top-k
basis; projection and residual are then compared between the halves.

| K562_essential | replicate r (full) | replicate pdisc |
|---|---|---|
| whole profile | 0.553 | 0.033 |
| k=10 projection | **0.978** | 0.075 |
| k=10 residual | 0.358 | **0.039** |
| k=50 projection | 0.950 | 0.046 |
| k=50 residual | 0.218 | 0.060 |
| k=100 projection | 0.938 | 0.038 |
| k=100 residual | 0.158 | 0.096 |

| RPE1 | replicate r (full) | replicate pdisc |
|---|---|---|
| whole profile | 0.778 | 0.024 |
| k=10 projection | 0.994 | 0.057 |
| k=10 residual | 0.493 | **0.022** |
| k=50 projection | 0.981 | 0.030 |
| k=50 residual | 0.356 | **0.022** |

Two things are now measured rather than inferred. The residual is **not noise**:
disjoint halves of the same cells agree on it at r = 0.36 (K562) and 0.49
(RPE1). And it is the better half for identification — at k=10 the residual
discriminates at 0.039 against the projection's 0.075 in K562, and in RPE1 the
residual **alone** (0.022) beats the whole profile (0.024) while holding only a
small share of its variance. The leading components hold almost all the
reproducible variance and almost none of the identity.

### The consequence: predict more components

Stage 5 predicted exactly the k coefficients, so its prediction lived entirely
inside the subspace that carries the least identity. Re-running the whole
pipeline across k:

| k | K562 within (pdisc) | RPE1 within | **cross-line** | K562 col_corr | coef r |
|---|---|---|---|---|---|
| 10 | 0.2166 | 0.2539 | 0.3526 | 0.350 | 0.627 |
| 20 | 0.1977 | 0.2398 | 0.3352 | 0.372 | 0.568 |
| 50 | 0.1832 | 0.2283 | 0.3217 | 0.387 | 0.457 |
| 100 | **0.1736** | **0.2219** | **0.3168** | 0.397 | 0.355 |
| 200 | 0.1707 | 0.2209 | 0.3158 | 0.397 | 0.183 |

Every setting improves monotonically and plateaus around k = 100. The
per-coefficient accuracy falls exactly as expected (median coefficient
correlation 0.627 → 0.183) and the assembled profile still gets better: the
later components are individually harder to predict and individually more
informative about which perturbation this is.

Against the ceilings: within-line K562 moves from 0.217 to 0.174 where the
replicate ceiling is 0.033, i.e. from 61% to **70%** of the chance-to-ceiling
gap; cross-line from 0.353 to 0.317, i.e. 31% to **39%**.

| Stage | Line | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|---|
| Stage 9 | both | is the residual reproducible? | replicate r 0.358 (K562) / 0.493 (RPE1) at k=10 | **YES** | it is signal, not noise |
| Stage 9 | both | does the residual carry identity? | residual pdisc 0.039 vs projection 0.075 (K562); RPE1 residual beats the whole profile | **YES** | the leading components are the wrong place to spend capacity |
| Stage 9 | both | does predicting more components help? | K562 0.217 → 0.174, cross-line 0.353 → 0.317, plateau at k≈100 | **PASS** | k = 100 is the operating point |

Artifacts: `reports/stage9_residual_nmf.csv/json`,
`reports/stage5_k{10,20,50,100,200}_all.csv`.

### The scored metric at the new operating point

k = 100 with the magnitude heads from Stage 8:

| | L1, no magnitude | joint head | DepMap head | both | oracle magnitude |
|---|---|---|---|---|---|
| K562 within-line | 0.3408 | 0.2473 | 0.2509 | **0.2450** | 0.2172 |
| RPE1 within-line | 0.3602 | 0.2608 | 0.2568 | **0.2548** | 0.2329 |
| cross-line | 0.4764 | 0.4000 | **0.3962** | 0.3979 | 0.3809 |

Against k = 10: 0.2823 → **0.2450** (K562), 0.2864 → **0.2548** (RPE1),
0.4079 → **0.3962** (cross-line). Magnitude remains nearly saturated — the
cross-line number is 0.015 from its oracle bound — so the remaining headroom is
direction, and direction is what k bought.

**Head to head with STATE on K562, same metric code, scored geometry:**

| | L1 |
|---|---|
| STATE ST-SE-Replogle, zeroshot | 0.344 |
| STATE ST-SE-Replogle, fewshot | 0.255 |
| **this pipeline, within-line (k=100 + magnitude)** | **0.245** |
| this pipeline, cross-line on RPE1 | 0.396 |
| replicate ceiling | 0.114 |

The gap to STATE's fewshot regime on the metric the challenge actually scores
is now closed, with the same caveat as before: their gene space is 2,000 HVGs
and ours is 8,562, and they predict single cells while this predicts a
pseudobulk profile from 100 coefficients plus a scalar magnitude. What is not
caveated is the direction of travel — every gain since Stage 5 came from
measuring where the signal was (magnitude in DepMap, identity in the residual)
rather than from a larger model.

### Does the comparison with STATE depend on the gene space?

Their evaluation space is 2,000 HVGs, ours 8,562 genes, which was the largest
caveat on the head-to-head. Tested directly, by scoring our own K562
predictions (k=100, both magnitude heads) in three spaces:

| gene space | L1 | z-cosine |
|---|---|---|
| all 8,562 | 0.2450 | 0.1736 |
| **top 2,000 by variance (HVG-like)** | **0.2204** | 0.1740 |
| random 2,000 | 0.2470 | 0.1828 |

Restricting to a 2,000-gene HVG-like space **improves** our L1 (0.245 → 0.220)
rather than flattering the larger space, because high-variance genes carry the
signal and the discarded 6,500 mostly add magnitude noise. So the gene-space
difference does not explain the comparison; if anything our reported number is
the conservative one. A random 2,000 is indistinguishable from the full panel,
which is the control that makes the point about HVGs rather than about size.

**What this still does not establish.** Only the discrimination component has
been compared. The VCC profile scores `mae`, `discrimination_score_l1` and
`overlap_at_N`; two of those three have never been computed for this pipeline,
and no submission-format prediction has ever been produced — the step from 100
coefficients to 400 sampled cells per perturbation in an 18,533-gene space is
untested. Splits differ too: their fewshot/zeroshot protocol is not our K-fold.
The claim supported by evidence is narrow: *on perturbation discrimination, in
a gene space that is not flattering us, this pipeline is level with STATE's
fewshot regime and ahead of its zeroshot one.*

## Stage 10 — the first score from the challenge's own scorer (2026-09-19)

`src/stage10_submission.py`. Everything until now was pseudobulk scored with
our own metric code. The challenge scores CELLS through `cell-eval --profile
vcc`: `mae`, `discrimination_score_l1`, `overlap_at_N`. Two of the three had
never been computed here, and the step from a predicted profile to sampled
cells did not exist.

**The sampler.** Undo the centring and the predicted shrinkage to get a mean
CP10k profile `x_hat`, then for each output cell take a real NTC cell, keep its
own library size and variation, and draw
`counts[g] ~ Poisson(n_ctrl[g] · (x_hat[g]+ε)/(x_ctrl_mean[g]+ε))`. The
prediction enters only as a per-gene ratio against the control mean — the
smallest sampler that yields integer counts and invents no structure the model
did not predict. 300 held-out perturbations × 150 cells + 2,000 control cells,
both sides written as log1p CP10k.

**Scored by cell-eval, K562:**

| model | discrimination_l1 ↑ | mae ↓ | overlap_at_N ↑ |
|---|---|---|---|
| STATE zeroshot (line unseen) | 0.6559 | 0.0564 | **0.0939** |
| STATE fewshot (line seen) | **0.7451** | **0.0475** | **0.1494** |
| **this pipeline, k=100, within-line** | 0.6788 | 0.0571 | 0.0627 |

This is the honest picture, and it is less flattering than the
discrimination-only comparison suggested:

- **Discrimination**: ours 0.679 beats STATE's zeroshot 0.656 and loses to its
  fewshot 0.745. Since our model has seen other perturbations in this line,
  fewshot is the fair comparison, so on the scored discrimination metric **we
  are behind**.
- **MAE**: 0.0571 against 0.0564 zeroshot and 0.0475 fewshot — level with the
  weaker regime, behind the stronger one.
- **overlap_at_N**: 0.0627 against 0.0939 and 0.1494. **This is the clear
  loss**, and it is the metric about naming the right differentially expressed
  genes. A low-rank profile predicted from 100 coefficients is smooth by
  construction, so its top-N genes are the least precise thing about it.

The earlier statement that the gap to fewshot was "closed" was based on
discrimination measured our way on pseudobulk. Measured their way on cells,
across all three scored components, it is not closed. What stands is the
zeroshot comparison and the RPE1 result.

| Stage | Line | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|---|
| Stage 10 | K562 | does the pipeline produce a scorable submission at all? | 36,455 cells scored by cell-eval, all three VCC metrics | **PASS** | the sampler works; the path to a submission exists |
| Stage 10 | K562 | does it beat STATE on the challenge's own metrics? | 0.679/0.0571/0.0627 vs fewshot 0.745/0.0475/0.1494 | **NO** | behind on all three against the comparable regime |
| Stage 10 | K562 | where is the loss concentrated? | overlap_at_N 0.063 vs 0.149, a 2.4x gap, against 1.1x on discrimination | **DE GENE IDENTITY** | the next work is sharpening which genes move, not how much |

Artifacts: `reports/stage10_celleval_K562_essential_k100.json`,
`data/proc/submission/` (predicted and real h5ads, cell-eval outputs).

### Running STATE on our own splits: blocked by the embedding step

The second half of the comparison — taking Arc's checkpoint and running it on
*our* splits in *our* gene space, so that only the models differ — is set up
and blocked on compute, measured rather than guessed.

Downloaded and assembled: `ST-SE-Replogle zeroshot/k562` (`best.ckpt` 510 MB,
`config.yaml`, `pert_onehot_map.pt`) and `SE-600M` (`se600m_epoch16.ckpt`
11.5 GB, `protein_embeddings.pt` 411 MB). Pre-flight passed: **266 of our 300
evaluated perturbations are in the model's 2,024-entry vocabulary**, and
**8,102 of our 8,562 genes (94.6%)** map to its protein embeddings.

The blocker is the input side. That checkpoint is the ST-**SE** variant, whose
config declares `embed_key: X_state`, so every input cell must first be encoded
by SE-600M. Measured throughput on this machine (RTX 2060 Super, 8 GB, model
resident at 7.9 GB and 100% utilisation): **151 s per batch of 16 cells, i.e.
9.4 s per cell.**

| cells needed | wall clock |
|---|---|
| the 36,455-cell set used in Stage 10 | **≈ 95 hours** |
| a reduced 2,000-cell set | ≈ 5.2 hours |
| a 300-cell proof-of-chain | ≈ 48 minutes |

A 600M-parameter encoder over 2,048 tokens should cost ~0.35 s/cell at this
card's peak, so this is roughly 25x off — some of it recoverable with larger
batches or half precision, neither exposed by the CLI, and neither closing a
50x gap. The ST model itself is small and fast; the cell encoder in front of it
is what is out of reach here.

**Not substituted with something easier.** The HVG variants of ST, which skip
SE entirely, exist only for Tahoe and Parse, not for Replogle; running one of
those would be a different experiment — an out-of-domain model on our data —
not the comparison that was asked for. What stands instead is Stage 6, where
STATE's published predictions were re-scored with our metric code, and Stage
10, where our predictions were scored by their code. Each removes one of the
two differences; neither removes both.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 10b | can STATE be run on our splits here? | 9.4 s/cell in SE-600M → 95 h for the Stage 10 evaluation set | **BLOCKED** | the comparison stays indirect; a larger GPU, or a reduced 40-perturbation set at ~3 h, would settle it |

Artifacts: `data/proc/st_model/` (assembled model directory),
`data/raw/state_se/` (SE-600M weights and protein embeddings).

## Stage 11 — first submission to the 2026 validation leaderboard (2026-09-19)

`src/stage11_challenge.py`. The challenge is zero-shot: per context we get
control cells and 300 knockdown targets, and must return 400 predicted cells
per target across 18,533 genes. That is exactly the regime Stage 5 measures as
"cross-line, genes never trained on".

What was assembled, every piece already measured elsewhere:

| part | source | measured basis |
|---|---|---|
| direction | k=100 NMF coefficients from curated set membership | Stage 9: k=100 is the plateau |
| magnitude | log-norm from DepMap Chronos, averaged with the joint head | Stage 8: cross-line log-norm r 0.49 |
| baseline | the **context's own** control cells supply the per-gene offset | the one free piece of context adaptation |
| sampling | Poisson on that context's control cells via the predicted ratio | Stage 10 |

All 300 targets in all three contexts got a prediction — the feature-based
route has no notion of "unseen gene", which is the whole reason it was chosen
over anything that needs the gene's own perturbation data. 7,941 of our 8,562
genes are in the challenge panel; the remaining 10,592 panel genes are
predicted unchanged from control.

`vcc prep` passed every check: 360,000 cells, 18,533 genes, contexts A/B/C at
120,000 each, targets verified against the official list, counts preserved.
Uploaded 2.8 GiB in 28 minutes. **Entry `Dr1drwuE7fXwlrHE6ALN`, model
`programs-k100+depmap`, scoring started.**

Two limitations that belong to the sampler, not the model, and are worth
carrying: a cell with zero counts for a gene stays zero, because the prediction
enters multiplicatively — so a gene switched on from nothing cannot be
represented; and "cells recovered", one of the two scalar features, does not
exist for an unperturbed context, so it is held at the training median and
contributes only an offset.

### Scored: rank 604, overall 0.0102 — and the first submission found a real bug in the design

`vcc status Dr1drwuE7fXwlrHE6ALN`, published 2026-09-19. The six metrics are
reference-normalised, so 0 is the reference baseline and negative is worse
than it:

| metric | score |
|---|---|
| **Overall** | **0.0102** (rank 604) |
| Perturbation discrimination `pds` | **+0.0670** |
| Expression accuracy `mse` | **0.0000** |
| DE log-FC accuracy `nmae` | −0.0316 |
| DE direction fidelity `fid` | −0.0361 |
| DE direction reach `reach` | +0.0767 |
| DE significance overlap `jac` | −0.0151 |

An `mse` of exactly zero is the tell: the submission is indistinguishable from
the reference on expression. Measured directly, the predicted cells differ from
their control cells by a mean **|log2 ratio| of 0.035**, i.e. barely at all.

The cause is not a coding error — the pipeline faithfully reproduces the model.
It is a unit mismatch that only a real submission could expose. The target
chosen in Stage 7, the per-gene-centred level with shrinkage **c = 5**, was
selected because it maximised *discrimination*, and c = 5 works by shrinking
amplitude: on the training data that target has ‖Y‖ = 2.64 over 8,562 genes,
a **per-gene RMS of 0.036**. Predicting it accurately and then exponentiating
back gives per-gene fold changes of a few percent — correct in the units the
model was fitted in, and far too small in the units the challenge scores.

The scores line up with that reading exactly: the two scale-free metrics are
positive (`pds` +0.067, `reach` +0.077), expression accuracy is exactly the
baseline, and everything that depends on DE amplitude is negative.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 11 | does the pipeline produce a valid, scorable submission? | prep passed, 2.8 GiB uploaded, scored and published | **PASS** | the submission path works end to end |
| Stage 11 | is the submitted amplitude in the right units? | mean \|log2 ratio\| vs control 0.035; mse exactly 0 | **FAIL** | the c=5 target is a discrimination parameterisation, not an expression one |
| Stage 11 | which metrics survive the mismatch? | pds +0.067 and reach +0.077 positive; nmae, fid, jac negative | AS PREDICTED | scale-free metrics carry the signal that is really there |

**Next, and it is cheap.** Keep c = 5 for fitting the direction, but calibrate
the output back to true fold-change units before sampling — the mapping from
the shrunken centred quantity to the measured log2FC can be fitted on K562,
where both sides are known. That is a one-parameter-per-gene (or even global)
regression, and it should move `nmae`, `fid` and `jac` without touching what
`pds` already earns.

## Stage 12 — amplitude calibration, and the second submission (2026-09-19)

`src/stage12_calibrate.py`. The fix for the units mismatch: keep c = 5 for
fitting direction, then map the prediction back into log2FC units before
sampling. The shrinkage is analytic to first order — `dY_c5/dL ≈ x/(x+5)`, so
the inverse factor is `(m+5)/m` at control mean m — but applying that
analytically would re-inflate exactly the noise c = 5 suppresses. So the factor
is **fitted** per expression bin, by regressing measured log2FC(ε=0.1) on the
prediction through the origin, on K562 out-of-fold predictions.

The fitted slopes sit far below the analytic inverse, which is the regression
correctly distrusting the noisy end:

| control CP10k (bin median) | analytic factor | **fitted slope** |
|---|---|---|
| 0.079 | 64.0 | 9.0 |
| 0.31 | 17.1 | 5.0 |
| 0.99 | 6.1 | 2.7 |
| 2.51 | 3.0 | 1.4 |
| 6.72 | 1.7 | 0.74 |

On K562, in log2FC units: MAE 0.1677 predicting zero, 0.1639 uncalibrated,
**0.1593 calibrated**; prediction RMS 0.035 → **0.083** against a true 0.231;
entry-wise correlation 0.266 → **0.360**.

### Scored: the diagnosis was right, the gain is real and modest

Entry `llcHaL0zBoaWI9ROqYeu`, `programs-k100+depmap+amplitude-cal`:

| metric | first submission | **calibrated** |
|---|---|---|
| **Overall** | 0.0102 | **0.0175** |
| **Rank** | 604 | **590** |
| Perturbation discrimination `pds` | +0.0670 | **+0.0908** |
| Expression accuracy `mse` | 0.0000 | 0.0000 |
| DE log-FC accuracy `nmae` | −0.0316 | **+0.0039** |
| DE direction fidelity `fid` | −0.0361 | −0.0350 |
| DE direction reach `reach` | +0.0767 | +0.0620 |
| DE significance overlap `jac` | −0.0151 | −0.0169 |

Overall rose 72%. `nmae` crossed from negative to positive, which is precisely
the metric the diagnosis predicted would move. `pds` also improved (+0.067 →
+0.091) — per-bin scaling is not a per-profile rescaling, so it changes the
relative weight of genes inside the L1 distance and can help discrimination.

What did **not** move: `mse` is still exactly the baseline, because at RMS
0.115 the predicted fold changes are still half the true 0.231 and a shrunken
predictor cannot beat the control on squared error. And `fid` and `jac` are
still negative, both of them measuring *which* genes move and in which
direction rather than by how much — the same weakness `overlap_at_N` showed in
Stage 10, untouched by an amplitude fix because it is not an amplitude problem.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 12 | does calibration fix the units? | predicted log2FC RMS 0.035 → 0.115; nmae −0.032 → +0.004 | **PASS** | keep it |
| Stage 12 | does it improve the ranking? | overall 0.0102 → 0.0175, rank 604 → 590 | **PASS** | +72%, still low in absolute terms |
| Stage 12 | does it fix the DE-identity metrics? | fid −0.036 → −0.035, jac −0.015 → −0.017 | **NO** | those need the right genes, not the right amplitude |

Artifacts: `reports/stage12_calibration_k100.{csv,json}`,
`data/proc/K562_essential_amplitude_calibration_k100.npz`.

## Stage 13 — the sparse corrections, measured before spending a submission slot

Submissions are rate limited (~2/day) and each upload costs ~28 minutes, so
both candidate fixes for the still-negative `fid` and `jac` were measured on
K562 first, with the official scorer. `src/stage13_sparse.py`.

### The target gene: a large, perfectly reliable signal we were throwing away

| | value |
|---|---|
| true log2FC of a target on itself, median | **−1.71** (IQR −2.23 … −1.21) |
| knockdowns pushing their own transcript below −0.5 | **96%** |
| what the pipeline predicted there, median | **−0.0065** |
| correlation of that log2FC with control expression | −0.48 |

CRISPRi knocks the target down in 96% of cases by a median of 1.7 log2 units,
and the low-rank profile gave it **zero** special treatment among 18,533 genes.

### Co-complex members: measured, and the idea is wrong

The other candidate was to boost genes sharing a curated complex with the
target, on the strength of Stage 1c. Measured over 996 perturbations with
partners (median 12 partners):

| | true | predicted |
|---|---|---|
| mean \|log2FC\| on co-complex partners | 0.166 | 0.0687 |
| mean \|log2FC\| over all genes | 0.174 | 0.0589 |
| **enrichment** | **0.95** | **1.17** |

Co-complex genes do **not** move more than average — enrichment 0.95, slightly
*below* one — and the model already over-calls them at 1.17. Boosting them
would have made things worse. Complexes organise which perturbations share a
response (Stage 1c) without predicting which genes respond, and those are
different claims.

### Locally scored with cell-eval, same code path, 300 perturbations

| variant | overlap_at_N ↑ | mae ↓ | discrimination_l1 ↑ |
|---|---|---|---|
| calibrated (what was submitted second) | 0.0428 | 0.0557 | 0.5765 |
| **calibrated + target gene** | **0.0528** | **0.0554** | **0.5778** |

The self-gene insertion lifts DE overlap by **23%** and nudges the other two the
right way. That is the change worth a slot.

### An unresolved disagreement, recorded rather than smoothed over

The first submission reconstructed expression analytically, `x̂ = (m+5)·2^P − 5`,
which de-shrinks by the full `(m+5)/m`; the second used Stage 12's fitted
slopes. The leaderboard preferred the fitted version (overall 0.0102 → 0.0175),
but locally on K562 the analytic path scores *better* (overlap_at_N 0.0627 vs
0.0428, discrimination 0.6788 vs 0.5765).

The likely reason is in the control expression, and it is measurable: the
median gene sits at **0.326 CP10k in the K562 panel** but **0.092 in context
A**, so the analytic factor at the median gene is **16x in K562 and 55x in the
challenge context**. An unbounded de-shrinkage that is merely aggressive on
K562 becomes wild on the contexts. The fitted calibration is bounded and
transfers; the analytic one flatters itself on the line it was measured on.
Keeping the calibration, and keeping this contradiction written down.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 13 | is the target gene worth inserting? | true median −1.71, 96% below −0.5, predicted −0.007 | **YES** | insert it explicitly |
| Stage 13 | do co-complex genes move more? | enrichment 0.95 true, 1.17 already predicted | **NO** | idea dropped before it cost a slot |
| Stage 13 | does the insertion pay on the official scorer? | overlap_at_N 0.0428 → 0.0528 locally | **PASS** | queued for the next submission slot |

Artifacts: `reports/stage13_sparse_k100.json`,
`reports/stage10_celleval_K562_essential_k100_cal{,_self}.json`.

## Stage 14 — review: baselines, and a leakage check (2026-09-19)

Two things a review has to do: put the model next to the baselines it should
have been compared with from the start, and check the within-line numbers for
the one leak they could have. `src/stage10_submission.py --baseline`,
`src/stage14_honest_cv.py`.

### The leak is negligible

Every within-line Stage 5/9 number used an NMF basis fitted on **all**
perturbations of the line, with only the ridge cross-validated — so the
held-out profile helped shape the basis it was later expanded with. Refitting
the basis inside each fold:

| k | basis on all (as reported) | basis per fold | gap |
|---|---|---|---|
| 10 | 0.2166 | 0.2169 | 0.0003 |
| 100 | 0.1736 | 0.1762 | 0.0026 |

The within-line numbers stand. (Cross-line numbers and the submissions never
had this exposure.)

### Baselines, scored with the official `cell-eval` on K562 (300 perturbations × 150 cells)

All baselines use only what a real submission could use: the training line's
measured profiles and the target's identity. kNN is leave-one-out in the same
curated-membership feature space the model predicts from, averaging the
*measured* log2FC profiles of the nearest training perturbations.

| predictor | overlap_at_N ↑ | mae ↓ | discrimination_l1 ↑ |
|---|---|---|---|
| control (predict no change) | 0.0302 | 0.0569 | 0.5054 |
| one mean K562 profile for every target | 0.0362 | 0.0561 | 0.5067 |
| control + target-gene knockdown only | 0.0423 | 0.0569 | 0.5064 |
| **model**, calibrated (submission 2) | 0.0428 | 0.0557 | 0.5765 |
| model + target gene | 0.0528 | 0.0554 | 0.5778 |
| kNN-10 (measured profiles) | 0.0555 | **0.0546** | 0.6106 |
| kNN-20 + target gene | 0.0596 | 0.0547 | 0.5832 |
| ½ model + ½ kNN-10, + target gene | 0.0618 | **0.0546** | 0.5926 |
| **kNN-10 + target gene** | **0.0661** | **0.0546** | 0.6112 |
| **kNN-5 + target gene** | 0.0655 | 0.0548 | **0.6272** |

Four things this table says that nothing before it did:

1. **A ten-neighbour average of measured profiles beats the whole ridge + NMF +
   DepMap + calibration stack on all three metrics.** That is the
   "nearest-public-perturbation" Tier A baseline the original plan listed and
   this track never ran. It should have been the first thing scored.
2. **The model's DE-identity contribution is nil.** On `overlap_at_N` the
   calibrated model (0.0428) is indistinguishable from "control + knock down
   the target gene" (0.0423). What the model buys is discrimination — 0.577
   against 0.506 for every trivial baseline — and only that.
3. **The target-gene insertion is worth +0.010 on overlap for every predictor**
   it is added to. It goes into whatever is submitted next.
4. **Averaging model and kNN is worse than kNN alone** (0.0618 vs 0.0661;
   0.593 vs 0.611). The model's amplitude is still about half the true one, so
   a 50/50 blend halves kNN's. Sharper neighbourhoods help discrimination
   (k=5: 0.627) and cost a little overlap; k=20 is worse on both.

Why kNN wins is not mysterious: it returns measured profiles at full amplitude
and full gene resolution, with real sparsity structure; the ridge returns a
shrunken projection onto 100 components, and Stage 12's calibration recovers
only part of the amplitude. For the challenge both are K562 objects applied to
another context, so kNN's cross-line footing is the same as the model's.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 14 | did the basis leak inflate the within-line numbers? | 0.1736 → 0.1762 at k=100 | **NO** | numbers stand |
| Stage 14 | does the model beat the strongest simple baseline? | kNN-10+self 0.0661 / 0.0546 / 0.611 vs model+self 0.0528 / 0.0554 / 0.578 | **NO** | kNN + target gene is the next submission; the model is not the backbone it was declared to be |
| Stage 14 | does the model add anything over "knock down the target gene"? | overlap 0.0428 vs 0.0423; discrimination 0.577 vs 0.506 | DISCRIMINATION ONLY | keep it for what it does, stop expecting DE identity from it |

Artifacts: `reports/stage10_celleval_K562_essential_k100_base_*.json`,
`reports/stage10_celleval_K562_essential_k100_ens_knn10_self.json`,
`reports/stage14_honest_cv_k{10,100}.json`.

## Stage 15 — the challenge is zero-shot in the LINE, not in the gene (2026-09-19)

`src/stage15_bulk_profiles.py`. The Stage 14 review ended with kNN over
measured profiles beating the model. The obvious next question turned out to
have been unasked for the whole project: is the target gene *itself* already
measured somewhere public?

| pool (Replogle bulk file) | perturbed genes | covers the 300 challenge targets |
|---|---|---|
| **K562 gwps (genome-wide)** | 9,787 | **269** |
| K562 essential | 2,021 | **0** |
| RPE1 essential | 2,203 | **0** |

Zero from either essential screen, 269 from the genome-wide one. The challenge
picked targets that the essential screens do not contain — and this track has
spent its entire length training on 2,057 essential genes in order to predict
300 mostly non-essential ones. That is a population mismatch, not a modelling
one, and it explains more than any of the modelling findings do.

### Cross-line test, the one that matches the challenge

Predict **RPE1** from **K562 gwps** — a different cell line, the same gene,
which is exactly the challenge's setting — and score with the official scorer
on RPE1's real cells (1,560 perturbations, 150 cells each):

| predictor | overlap_at_N ↑ | mae ↓ | discrimination_l1 ↑ |
|---|---|---|---|
| target gene knocked down, nothing else | 0.0322 | 0.0698 | 0.5031 |
| kNN-10 over the gwps pool, gene excluded | 0.0525 | **0.0697** | 0.5096 |
| **the gene's own gwps profile** | **0.0779** | 0.0709 | **0.5446** |
| the same, rescaled x0.6 | 0.0527 | 0.0695 | 0.5233 |
| the same, rescaled x0.333 | 0.0404 | **0.0693** | 0.5146 |

Two things worth keeping. **Neighbourhood generalisation barely survives the
line change** — kNN lands at 0.510, against 0.500 for chance, while within
K562 it reached 0.611. And **the lookup nearly doubles kNN's DE overlap**.

The rescale row is the honest complication. Fitted least-squares on the 2,186
perturbations shared between K562 gwps and RPE1, the optimal global factor is
**0.333** — shrinkage, despite RPE1's responses being *larger* (RMS 0.40 vs
0.235), because the cross-line profile correlation is only **0.121** and
regression to the mean dominates. Shrinking duly improves MAE (0.0709 →
0.0693) and wrecks everything else. Since four of the six scored metrics are
DE- or discrimination-flavoured and only two are amplitude errors, full scale
is the right choice for the aggregate, and it is a choice, not a free lunch.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 15 | are the challenge targets in public screens? | 269/300 in K562 gwps, 0/300 in either essential screen | **YES** | look the gene up rather than generalise to it |
| Stage 15 | does the lookup beat kNN cross-line? | overlap 0.0779 vs 0.0525, discrimination 0.545 vs 0.510 | **YES** | lookup becomes the backbone |
| Stage 15 | should the transferred profile be shrunk? | optimal factor 0.333, cross-line profile correlation 0.121 | **NOT FOR THIS SCORE** | full scale; shrinkage helps only the two amplitude metrics |
| Stage 15 | was the training population right? | essential screens cover 0/300 targets | **NO** | the model trained on the wrong gene population throughout |

### Stage 15b — what to do with the looked-up profile, measured on RPE1

| variant (cross-line, gwps → RPE1) | overlap_at_N ↑ | mae ↓ | discrimination ↑ |
|---|---|---|---|
| **lookup, untouched** | **0.0801** | 0.0709 | 0.5419 |
| lookup + the −1.71 self-knockdown written over it | 0.0779 | 0.0709 | **0.5446** |
| lookup + self, zeroing \|log2FC\| < 0.1 (keeps 45%) | 0.0787 | 0.0708 | 0.5440 |
| lookup + self, zeroing < 0.25 (keeps 17%) | 0.0765 | 0.0706 | 0.5368 |

Both ideas from the roadmap fail here, for the same reason: a looked-up profile
**already contains** the gene's measured self-knockdown and its own sparsity.
Overwriting the self entry with a constant costs overlap, and thresholding
removes real signal. Both remain right for the *model* path (Stage 13 measured
+0.010 overlap from inserting the self gene there), so the rule is now: insert
it only for targets the pool does not cover.

## Stage 16 — the arrest direction, and the contexts that will need it

0b.4 found a third of RPE1's response is cells leaving the cycle, and K562 has
almost none of it — so every profile transferred from K562 is missing that
third for a checkpoint-competent target. H2 found the largest improvable piece
of the cross-line difference is a per-gene offset applied to every perturbation,
which is what a generic arrest programme looks like. Stage 16 fits it on half
of RPE1's perturbations and tests on the other half:

| model of RPE1 from the K562 profile | R² on held-out perturbations |
|---|---|
| scaled lookup alone (scale 0.346) | 0.0355 |
| **+ a constant per-gene offset** | **0.1947** |
| **+ the same direction modulated by DepMap essentiality** | **0.2192** |

The offset and the essentiality modulation correlate at **0.987** — they are
one direction whose amplitude scales with how essential the knocked-down gene
is. That is the arrest programme, recovered without ever labelling it.
Supporting it: |Δw| from 0b.1 against DepMap mean effect gives Spearman
**−0.52** in RPE1 and −0.36 in K562.

### The three challenge contexts, read from their control cells alone

| context | TP53 (CP10k) | p53 targets | proliferation markers |
|---|---|---|---|
| **A** | **0.22** | 0.36 | **8.54** |
| **B** | **4.18** | 0.84 | 3.79 |
| **C** | 2.38 | 0.65 | 3.36 |

Context A is p53-low and fast-cycling, the K562 pattern. B and C carry 10–20×
the TP53 message, more p53 target expression and half the proliferation — the
RPE1 pattern. So **two of the three validation contexts are the kind of line
where the transferred K562 profile is missing its largest component**, and the
composition term that Stage 3 was written for is not optional there.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 15b | does inserting the self-knockdown help a looked-up profile? | overlap 0.0801 → 0.0779 | **NO** | insert only on the model-fallback path |
| Stage 15b | does sparsifying help? | 0.0801 → 0.0787 (t=0.1), 0.0765 (t=0.25) | **NO** | dropped |
| Stage 16 | is the cross-line gap one essentiality-scaled direction? | R² 0.036 → 0.195 → 0.219; offset/modulation correlate 0.987 | **YES** | arrest direction extracted and saved |
| Stage 16 | do the challenge contexts need it? | TP53 0.22 (A) vs 4.18 (B), 2.38 (C) | **B AND C DO** | apply it per context, scaled by the p53 readout |

Caveat kept in front: the arrest direction generalises across *perturbations*
(that is what the split tests) but its transfer to a *new* line is untested —
there is no third line to check it with, and RPE1 is where it was fitted.

Artifacts: `reports/stage15_bulk_profiles.json`, `reports/stage16_arrest.json`,
`reports/stage16_context_signatures.json`, `data/proc/bulk_profiles_*.npz`,
`data/proc/arrest_direction.npz`.

### Stage 16b — the arrest term, swept and validated as biology

Cross-line on RPE1 (direction refitted inside each run on the perturbations not
being scored, so the test set never shapes it):

| variant | overlap_at_N ↑ | mae ↓ | discrimination ↑ |
|---|---|---|---|
| lookup only | 0.0801 | 0.0709 | 0.5419 |
| + arrest × 0.5 | 0.1055 | 0.0686 | 0.5750 |
| + arrest × 1.0 | 0.1449 | 0.0679 | 0.6333 |
| + arrest × 1.25 | 0.1618 | 0.0685 | 0.6519 |
| **+ arrest × 1.5** | 0.1626 | 0.0692 | **0.6601** |
| + arrest × 2.0 | **0.1750** | 0.0724 | 0.6524 |
| ½ lookup + arrest × 1.0 | 0.1295 | **0.0660** | 0.6043 |

The arrest term roughly **doubles DE overlap** (0.080 → 0.163) and takes
discrimination from 0.542 to 0.660, with MAE improving up to scale ~1 and
degrading past it. Halving the lookup gives the best MAE and costs the rest —
the same amplitude trade-off as everywhere in this project.

**Is it biology or a batch effect?** The same construction between two K562
screens — gwps vs essential, same cell line, different experiment — is the
control:

| residual | ‖mean offset‖ | RMS |
|---|---|---|
| gwps → RPE1 (different line) | **12.42** | 0.424 |
| gwps → K562 essential (same line) | **2.44** | 0.275 |

The same-line offset is five times smaller and points somewhere else entirely:
the two offsets correlate at **+0.003**, and the same-line one explains **R²
0.000** of the cross-line one. What the arrest term adds is a property of the
line, not of the experiment.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 16b | does the arrest term help cross-line? | overlap 0.080 → 0.163, discrimination 0.542 → 0.660 at scale 1.5 | **PASS** | adopted, scale 1.25–1.5 |
| Stage 16b | is it a between-experiment artefact? | same-line control: norm 2.44 vs 12.42, correlation +0.003, R² 0.000 | **NO** | it is line biology |

### Stage 16c — what the arrest term costs on a line that does not need it

The control for the per-context scaling: apply the RPE1-derived direction to
**K562**, whose own p53 pathway is dead, predicting K562 essential from the
K562 gwps lookup.

| variant | overlap_at_N ↑ | mae ↓ | discrimination ↑ |
|---|---|---|---|
| lookup only | **0.0879** | **0.0551** | **0.7202** |
| + arrest × 1.0 | 0.0846 | 0.0638 | 0.7073 |

On a line that does not need it the term costs 4% of overlap, 2% of
discrimination and 16% of MAE — real, but far smaller than the 2× it gains on a
line that does. That asymmetry is what makes scaling by each context's own p53
readout worth doing rather than applying it flat or not at all.

Worth noting separately: the same-line lookup (K562 gwps → K562 essential)
scores **0.720** discrimination against **0.542** cross-line on RPE1. That is
the price of the line change, measured on the same predictor, and it is the
gap the whole challenge is about.

Submission scales chosen from this: base 1.35 × each context's p53-target level
relative to the mean, giving **A 0.78, B 1.85, C 1.42** — A, the most K562-like
of the three, gets the least.

### Stage 16d — the validation population was wrong, and it changes the decision

The arrest sweep was run on RPE1's perturbations. The challenge's are a
different population entirely:

| gene set | DepMap mean effect, median | q25 … q75 | fraction below −0.5 |
|---|---|---|---|
| **challenge targets (300)** | **+0.099** | −0.003 … +0.165 | **0.00** |
| RPE1 screen (2,393) | −0.637 | −1.141 … −0.280 | 0.58 |
| gwps pool (9,787) | +0.072 | −0.135 … +0.163 | 0.14 |

**Not one of the 300 challenge targets is an essential gene.** RPE1's screen is
58% essential. So the headline arrest result — DE overlap doubling — was
measured on genes whose knockdown kills the cell, which is exactly the
condition the arrest programme responds to.

Re-run on the least-essential 40% of RPE1 (still more essential than the
challenge's median):

| variant | overlap_at_N ↑ | mae ↓ | discrimination ↑ |
|---|---|---|---|
| lookup only | 0.0522 | **0.0627** | 0.5518 |
| + arrest × 1.35 | **0.0570** | 0.0643 | **0.5547** |

The gain collapses from +103% to **+9%** on overlap and from +22% to **+0.5%**
on discrimination, and MAE gets worse. The essentiality modulation is doing
exactly what it was built to do — non-essential knockdowns barely arrest — and
the constant part is not enough to pay for itself.

**Decision.** The arrest term stops being an obvious win and becomes an open
question that only the real target population can settle. Both variants are
submitted, differing in exactly this one factor, so the leaderboard answers it:

| slot | file | difference |
|---|---|---|
| 1 | `val_lookup_v3.vcc` | lookup, self-knockdown only on the 31 model fallbacks |
| 2 | `val_arrest135.vcc` | the same plus the arrest term (A 0.78, B 1.85, C 1.42) |

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 16d | is the arrest validation population representative? | challenge targets 0% essential, RPE1 58% | **NO** | headline result does not transfer |
| Stage 16d | does arrest help on non-essential targets? | overlap +9%, discrimination +0.5%, MAE worse | **MARGINAL** | settle it on the leaderboard, one factor apart |

### Stage 16e — at the non-essential tail, the lookup is what carries the result

Least-essential **20%** of RPE1 (DepMap effect ≥ −0.245; the challenge's median
target is +0.099, so this is the closest available match):

| variant | overlap_at_N ↑ | mae ↓ | discrimination ↑ |
|---|---|---|---|
| lookup only | 0.0535 | 0.0625 | 0.5512 |
| + arrest × 1.35 | **0.0554** | 0.0627 | **0.5554** |
| kNN over the same pool, gene excluded | 0.0184 | **0.0610** | 0.5142 |

Two conclusions for the submission. The arrest term is **neutral** here
(+3.6% overlap, +0.8% discrimination) — consistent with 16d and worth an A/B,
not a claim. And **kNN collapses on non-essential targets**: 0.018 overlap
against the lookup's 0.054, barely above chance on discrimination. Essential
genes have functional neighbours whose profiles resemble theirs; non-essential
ones do not. Whatever else changes, the direct lookup is what carries this.

### Stage 16f — on the challenge's population, amplitude beats the arrest direction

Amplitude sweep of the transferred profile, least-essential 20% of RPE1:

| lookup scale | overlap_at_N ↑ | mae ↓ | discrimination ↑ |
|---|---|---|---|
| 0.7 | 0.0353 | **0.0616** | 0.5323 |
| 1.0 | 0.0535 | 0.0625 | 0.5512 |
| 1.3 | 0.0649 | 0.0645 | 0.5672 |
| 1.6 | 0.0728 | 0.0671 | 0.5887 |
| **2.2** | **0.0755** | 0.0724 | **0.6183** |

Discrimination rises monotonically to 0.618 (+12% over unit scale) and overlap
by 41%, while MAE degrades 16% — the same trade this project keeps meeting,
now measured on the population the challenge actually uses.

The comparison that matters for the submission, on the same tail:

| variant | overlap | discrimination |
|---|---|---|
| lookup × 1.0 + arrest × 1.35 | 0.0554 | 0.5554 |
| **lookup × 2.2, no arrest** | **0.0755** | **0.6183** |

**Amplifying the transferred profile is worth more than the arrest direction
on non-essential targets**, and it needs no second line to fit. On the full
RPE1 set the ordering reverses (arrest 0.162/0.652 against ×2.2's 0.134/0.607),
which is consistent: the arrest direction is real and essentiality-gated, so it
earns its keep only where knockdowns actually arrest cells.

**Slot 2 switched** from the arrest variant to `val_lookup_x2.vcc` — the same
lookup at double amplitude — because the A/B it answers is the one with the
larger measured effect on the right population.

### Stage 16g — the amplitude/MAE frontier on the non-essential tail

| variant (least-essential 20% of RPE1) | overlap_at_N ↑ | mae ↓ | discrimination ↑ |
|---|---|---|---|
| lookup × 1.0 | 0.0535 | **0.0625** | 0.5512 |
| lookup × 2.2 | 0.0755 | 0.0724 | 0.6183 |
| lookup × 3.0 | 0.0944 | 0.0818 | **0.6515** |
| **lookup × 2.2 + arrest × 0.7** | **0.0978** | 0.0719 | 0.6155 |

Discrimination keeps rising to ×3 and MAE keeps falling apart with it. The
mixed variant is the efficient point — nearly ×3's overlap at ×2.2's MAE — so
the arrest direction does carry information the plain gain does not, even where
it is too weak to pay for itself alone.

**What tonight's two slots are for.** Every local metric here is raw; the
leaderboard's are reference-normalised, and our earlier submissions scored
`mse` at *exactly* 0.0000, i.e. indistinguishable from the reference. Nothing
local can say what the aggregate pays for trading MSE against discrimination.
So the two slots go to the same predictor at ×1 and ×2 amplitude — one factor
apart — and the answer decides tomorrow's variant:

- if amplitude is rewarded → ×3 or the ×2.2 + arrest mix;
- if punished → stay at ×1 and spend effort elsewhere.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 16g | does amplitude keep paying past ×2? | discrimination 0.618 → 0.652 at ×3; MAE 0.072 → 0.082 | LOCALLY YES | the aggregate has to arbitrate; that is the A/B |
| Stage 16g | is the arrest term redundant with gain? | ×2.2+arrest 0.0978 overlap at MAE 0.0719 vs ×3's 0.0944 at 0.0818 | **NO** | it is the efficient addition once amplitude is set |

## Stage 17 — the lookup, scored on the leaderboard (2026-09-20)

Entry `nkrlKJzvYUjJuAatU5Gw`, model `gwps-lookup`.

| metric | yesterday: model + calibration | **today: lookup** |
|---|---|---|
| **Overall** | 0.0175 | **0.0948** |
| **Rank** | 590 | **390** |
| Perturbation discrimination `pds` | +0.0908 | **+0.3942** |
| Expression accuracy `mse` | 0.0000 | 0.0000 |
| DE log-FC accuracy `nmae` | +0.0039 | **+0.0630** |
| DE direction fidelity `fid` | −0.0350 | **−0.0211** |
| DE direction reach `reach` | +0.0620 | **+0.1446** |
| DE significance overlap `jac` | −0.0169 | **−0.0118** |

Overall up **5.4×**, discrimination up **4.3×**, every metric better or equal.
Two hundred places on the leaderboard for a change that deleted the model from
the path rather than improving it: 269 of the 300 targets are measured in the
public genome-wide screen and were being predicted instead of looked up.

`mse` remains exactly the reference. `fid` and `jac` are still negative, so
naming the right genes with the right sign is still the weak axis — but at a
third of yesterday's deficit.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 17 | does the lookup beat the model on the real contexts? | overall 0.0175 → 0.0948, rank 590 → 390 | **PASS, decisively** | the lookup is the backbone; the model covers only the 31 uncovered targets |

### Stage 17b — the amplitude A/B, answered

Entry `7utiBHdWLexyajsTDVMQ`, `gwps-lookup-x2`: the same predictor with every
transferred log2FC doubled.

| metric | ×1 | ×2 | change |
|---|---|---|---|
| **Overall** | **0.0948** | 0.0705 | **−0.024** |
| **Rank** | **390** | 474 | −84 |
| `pds` | +0.3942 | **+0.4416** | +0.047 |
| `mse` | 0.0000 | 0.0000 | — |
| `nmae` | **+0.0630** | **−0.1422** | **−0.205** |
| `fid` | −0.0211 | **−0.0183** | +0.003 |
| `reach` | +0.1446 | **+0.1492** | +0.005 |
| `jac` | −0.0118 | **−0.0073** | +0.005 |

Doubling improves **four** of the six metrics — discrimination most of all —
and loses on one, `nmae`, by more than all the gains together. The aggregate
punishes fold-change error far harder than the local MAE proxy suggested: a
16% local MAE cost showed up as a 0.205 swing in the reference-normalised
score.

This is precisely what the slot was spent on, and nothing local could have
answered it. **Amplitude stays at ×1.**

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 17b | does amplifying the transferred profile pay on the aggregate? | overall 0.0948 → 0.0705; nmae +0.063 → −0.142 against +0.047 on pds | **NO** | ×1; and `nmae` is the binding constraint on any amplitude change |

## Stage 18 — the three validation contexts have names (2026-09-20)

Prompted by "think again" about other data sources. The decisive one was not a
perturbation dataset at all: **CCLE expression** (DepMap 24Q4,
`OmicsExpressionProteinCodingGenesTPMLogp1.csv`, 1,673 lines × 19,193 genes).
Each context's control pseudobulk (log2 TPM+1, 15,176 variable genes) was
correlated against every CCLE line. This uses only the inputs the challenge
provides plus public references, exactly as DepMap essentiality already does.

| context | best match | r | runner-up | gap | lineage of the whole top-5 |
|---|---|---|---|---|---|
| **A** | **JURKAT** (ACH-000995) | 0.882 | PF382 0.842 | 0.040 | all T-ALL lymphoid |
| **B** | **HELA** (ACH-001086) | 0.814 | SIHA 0.756 | 0.058 | cervix |
| **C** | **CAL-33** (ACH-000518) | 0.839 | CAL-27 0.817 | 0.022 | head & neck SCC |

Independent confirmation from the p53 readouts measured in Stage 16 against
the DepMap hotspot-mutation matrix:

| context | line | TP53 hotspot mutations | our control readout |
|---|---|---|---|
| A | Jurkat | **1** | TP53 0.22, p53 targets 0.36, proliferation 8.5 — mutant, fast |
| B | HeLa | 0 | TP53 mRNA **4.18**, targets 0.84 — HPV18 E6 degrades the protein while the message is high; exactly HeLa |
| C | CAL-33 | **2** | TP53 2.38, targets 0.65 — typical mutant HNSCC |

A and B are confident; C is confidently HNSCC and probably CAL-33.

### What this changes

**None of the three contexts is a p53-competent line like RPE1.** The arrest
term was built from RPE1 on the reading that B and C were checkpoint-competent
because their p53 message is high. HeLa's is high *because* E6 removes the
protein; CAL-33 is TP53-mutant. Tested directly on Jurkat, the actual line of
context A, using the 2,252 perturbations it shares with the K562 gwps pool:

| model of Jurkat from the K562 gwps profile (held-out perturbations) | R² vs zero |
|---|---|
| raw lookup (what is on the leaderboard) | **−0.431** |
| scaled by the least-squares factor **0.189** | +0.026 |
| + Jurkat's own per-gene offset | +0.065 |
| + essentiality modulation | +0.066 |
| **+ the RPE1-derived arrest offset instead** | **−0.211** |

The RPE1 direction correlates +0.41 with Jurkat's own offset but is **2.7×
too large** (norm 13.0 vs 4.8), so applying it is worse than applying nothing.
`val_arrest135.vcc` would have hurt context A and is withdrawn. The A/B design
— never shipping an unvalidated factor in the main entry — is what kept it off
the leaderboard.

Two further facts for the transfer question. Jurkat's line-specific offset is
small (norm 4.8), consistent with a p53-mutant fast-cycling line having little
arrest programme; the cross-line profile correlation is 0.116, the same as for
RPE1 (0.121), so **~0.12 looks like the general K562→other-line figure**, and
the raw transferred profile is far worse than zero on squared error — the
leaderboard's `nmae` verdict, now reproduced on the real line.

### The other sources, measured rather than dismissed

| source | what it has | covers of the 300 | of the 31 |
|---|---|---|---|
| LINCS L1000 (GSE92742 sig_info) | 191,713 knockdown signatures, 4,371 genes, 978 measured + inferred readout | **122** | **12** (DLAT EPHB2 KIF21B MAPK7 MLKL PDK3 PHF11 PHF19 PSMB9 SOCS5 TESK2 TTBK2) |
| — in our lines | Jurkat 118 genes; HeLa, CAL-33 absent | 2 | 0 |
| ENCODE knockdown RNA-seq | 1,165 experiments, 568 genes, K562 + HepG2, full transcriptome | 27 | 0 |
| Tahoe-100M (HF metadata + pseudobulk DE parquets) | 102 lines × 379 drugs, DESeq2 log2FC per drug×line | drugs, not knockdowns; 3 of the 31 are drug targets (EPHB2 NG25, MAPK7 ERK5-IN-2, PARP3 rucaparib) | — |
| — our lines in Tahoe | none of Jurkat, HeLa, CAL-33 | | |
| Nadig 2024 Jurkat (scPerturb) | 262,956 cells, 2,270 perturbations, 8,882 genes | 0 | 0 — but **same line as context A** |
| Nadig 2024 HepG2 | 145,473 cells, 2,393 perturbations, 9,624 genes | 0 | 0 |

The 31 uncovered targets are not in the gwps *readout* either (5 of 31): they
are silent in K562, expressed in all three contexts (median 0.26 CP10k). No
K562-derived resource can speak to them; L1000 can for 12, from other lines, at
lower quality.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 18 | can the contexts be identified from controls? | Jurkat 0.882 (gap 0.040), HeLa 0.814 (0.058), CAL-33 0.839 (0.022); p53 readouts consistent | **YES** | per-context DepMap essentiality and same-line transfer fits now possible |
| Stage 18 | does the RPE1 arrest direction transfer to a real context line? | R² −0.211 on Jurkat vs +0.065 with Jurkat's own | **NO** | arrest submission withdrawn; fit transfer per identified line |
| Stage 18 | is Jurkat Perturb-seq useful for context A? | same line, 2,270 perturbations, 0/300 targets | AS A TRANSFER FIT | scale 0.189 and offset fitted on the actual line |

### Stage 18b — per-gene transfer slopes (roadmap B6), now testable across lines

With RPE1, Jurkat and HepG2 all measured against the same K562 gwps pool, a
per-gene transfer slope can be fitted on two lines and tested on the third:

| held-out line | global scale R² | per-gene slopes from the other two | own-line slopes (oracle) | slope-vector correlation, 2 lines vs own |
|---|---|---|---|---|
| RPE1 | 0.040 | **0.050** | 0.070 | 0.74 |
| Jurkat | 0.029 | 0.013 | 0.048 | 0.53 |
| HepG2 | 0.025 | **0.040** | 0.049 | 0.83 |

Per-gene slopes are a real signal (median 0.19, none above 1) but **line-type
dependent**: the two p53-wild-type lines predict each other's slopes at
0.74–0.83 and help; Jurkat, TP53-mutant, is predicted at 0.53 and the transfer
*hurts* it. All three challenge contexts are p53-inactive, Jurkat is the only
such line we hold, so the relevant slopes cannot be validated. Recorded, not
adopted; gains are on squared error, which the ×2 result showed is not the
aggregate's currency anyway.

### Stage 18c — the targets are non-essential in their own lines too, and the allowance

DepMap gene effect for the identified lines (HeLa has no DepMap CRISPR screen):
on the 300 targets, Jurkat median +0.097 (2.3% below −0.5), CAL-33 +0.092
(0.7%), K562 +0.094 (2.3%). So the non-essential verdict holds in the actual
target lines, not just pan-cancer. Per-line effects saved for the fallback
model and any per-context modulation.

Today's allowance (20 Sep UTC) was consumed by the 00:08 and 00:48 UTC entries;
`gwps-lookup-x0.7` and `x0.5` are scheduled for after 00:05 UTC on 21 Sep as a
one-factor probe downward on amplitude.

## Stage 19 — scoring on the real line of context A (2026-09-20)

`src/stage10_submission.py --line jurkat`: the Nadig 2024 Jurkat cells
(262,956; 12,013 NTC) as ground truth, the K562 gwps lookup as predictor,
official `cell-eval`, 300 perturbations × 150 cells. This is the most faithful
local proxy for context A that exists — same line, real cells — with the one
caveat that Jurkat's screen is essential genes and the contexts' targets are
not.

### Amplitude, pre-registered before tomorrow's ×0.7 / ×0.5 slots

| lookup scale | overlap_at_N ↑ | mae ↓ | discrimination ↑ |
|---|---|---|---|
| **×1.0** | **0.0625** | 0.0703 | **0.5992** |
| ×0.7 | 0.0570 | 0.0689 | 0.5646 |
| ×0.5 | 0.0339 | **0.0688** | 0.5447 |

Locally, shrinking below ×1 costs discrimination and DE overlap steadily and
buys almost nothing on MAE (0.0703 → 0.0688). Same shape as on RPE1. The
leaderboard's `nmae` is the metric the local MAE failed to predict at ×2, so
tomorrow's two entries settle the downward side on the real aggregate; the
local prior is that ×1 stays best.

Cross-line discrimination of the same predictor: **0.599 on Jurkat** against
0.542 on RPE1 — Jurkat is the more K562-like line (both haematopoietic, both
p53-inactive), which is good news for context A specifically.

### L1000, first look

GSE70138 (Phase 2) turns out to hold only **53 knockdown genes** (3,882
signatures; the rest are compounds) — the 4,371-gene knockdown coverage and
the 12 uncovered targets live in **Phase 1 (GSE92742, 21 GB)**. Phase 2 still
gives the usability test (44 targets shared with gwps) and, notably, includes
**HeLa** among its lines. Verdict pending the correlation run.

### L1000: closed

On the 44 knockdown targets measured by both L1000 Phase 2 and the K562 gwps
screen, consensus landmark signatures against Perturb-seq profiles:

| | median r |
|---|---|
| L1000 signature vs gwps profile of the **same** gene | **0.009** |
| gwps profiles of two **unrelated** genes (null) | 0.011 |
| targets above r = 0.2 | 13.6% |

Indistinguishable from the null. An shRNA bead-array signature carries no
usable information about the CRISPRi transcriptome response of the same gene,
so the 12 uncovered targets that L1000 covers stay uncovered; the 21 GB Phase 1
download is not worth making. Caveat kept: Phase 2 has few signatures per
target, so the consensus is noisier than Phase 1's would be — re-test only if a
specific need appears.

### Context-A offset from Jurkat itself; control baseline

Same harness, lookup ×1.0 plus an additive term fitted **inside Jurkat** on the
2,093 perturbations not being evaluated (`--arrest 1.0`: mean residual of
Jurkat-minus-lookup, plus a DepMap-essentiality slope; ||offset|| 5.64,
RMS 0.068 added). Control = predict the NTC mean for every target.

| predictor | overlap_at_N ↑ | mae ↓ | discrimination ↑ |
|---|---|---|---|
| control (NTC mean) | 0.0143 | 0.0695 | 0.5042 |
| lookup ×1.0 | 0.0625 | 0.0703 | 0.5992 |
| **lookup ×1.0 + Jurkat's own offset** | **0.0652** | **0.0698** | **0.6082** |

The own-line offset helps on all three metrics, but modestly (+0.009
discrimination, +0.003 overlap) and with a caveat that matters for the
challenge: both the fit and the evaluation here are on **essential-gene
knockdowns**, so part of the offset is Jurkat's arrest signature, which the
non-essential challenge targets will not show. Two follow-up runs restrict the
evaluation to the least-essential 30% of Jurkat's targets (with and without the
offset) to see whether the gain survives where the challenge lives. Adoption
for context A only if it does.

**It does not.** Restricted to the least-essential 30% of Jurkat's targets
(687 perturbations with DepMap effect ≥ −0.34; 300 evaluated):

| predictor, least-essential 30% | overlap_at_N ↑ | mae ↓ | discrimination ↑ |
|---|---|---|---|
| lookup ×1.0 | **0.0468** | 0.0648 | **0.5743** |
| lookup ×1.0 + Jurkat's own offset | 0.0397 | 0.0647 | 0.5735 |

The offset's whole gain was the essential-gene arrest signature; on the
targets that resemble the challenge's it costs DE overlap and leaves
discrimination and MAE unchanged. Not adopted for context A — same verdict as
the RPE1 arrest direction (Stage 16/18), now from Jurkat itself.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 19 | can L1000 stand in for Perturb-seq profiles? | median r 0.009 vs null 0.011 on 44 shared targets | **NO** | closed; the 31 uncovered targets stay on the model fallback |
| Stage 19 | does an offset fitted inside Jurkat help the lookup on Jurkat? | disc 0.599 → 0.608, overlap 0.0625 → 0.0652, mae 0.0703 → 0.0698 (essential targets) | yes on essential targets, **NO** on the least-essential 30% (overlap 0.0468 → 0.0397) | not adopted; the gain was the arrest signature |

## Stage 20 — the 43 lookup targets whose own gene is silent in K562 (2026-09-20)

Of the 269 challenge targets served by the K562 gwps lookup, **43 are absent
from the K562 readout** (the gene is too lowly expressed in K562 to be among
its 8,246 measured genes), so their transferred profile carries **no
self-knockdown at all** — the predicted cells express the target at control
level. All 43 are expressed in the identified lines (log2(TPM+1) median 3.6
Jurkat, 2.8 HeLa, 3.2 CAL-33; K562 3.1), and the self-knockdown is the one DE
gene CRISPRi guarantees (96.9% of gwps targets in the readout show self
log2FC < −0.5; median −1.63). Stage 15b's rule — never overwrite a measured
self value — is untouched: here there is nothing to overwrite.

Local test on the same situation: perturbations in the Jurkat / HepG2 screens
whose gene is in gwps's perturbation space but outside its readout, and
measured on the test line (49 on Jurkat, 62 on HepG2; expression comparable
to the 43, median log2(TPM+1) 4.1 / 3.4). Lookup ×1.0, with and without a
self entry (`--self-gene --self-missing-only`):

| line, only these targets | self entry | overlap_at_N ↑ | mae ↓ | discrimination ↑ |
|---|---|---|---|---|
| Jurkat (49) | none | 0.0322 | 0.0681 | 0.5964 |
| Jurkat | −0.9 | 0.0334 | 0.0681 | 0.5956 |
| Jurkat | −1.3 | 0.0279 | 0.0688 | 0.5998 |
| Jurkat | −1.7 | 0.0282 | 0.0688 | 0.5998 |
| HepG2 (62) | none | 0.0355 | 0.0676 | 0.5468 |
| HepG2 | −1.3 | **0.0529** | 0.0677 | 0.5476 |

Measured self log2FC on exactly these genes is weaker than usual (median −0.90
Jurkat, −0.82 HepG2 — low-expression shrinkage), which is why −1.3/−1.7
overshoot slightly on Jurkat's MAE. HepG2 gains half again on DE overlap;
Jurkat is flat within noise (49 perturbations). One clear win, one null, no
loss on discrimination anywhere, and a strong prior.

**Decision (superseded within the hour):** the plan was to insert −1.1 for the
43 targets as a bundled change. Then the official metric specification
(cell-eval2, `docs/vcc2026_metrics/vcc2026-metrics.md`, found via the
evaluation page) settled it: **"The perturbed gene's own row is excluded from
all six metrics"**, and perturbation discrimination removes all 300 panel
target genes. The self entry is worth exactly nothing on the leaderboard —
which also explains why Stage 15b/20 moved the local scorer so little. Not
adopted; the half-built `val_lookup_self43` package was stopped. The
`--self-missing-log2fc` option stays in the builder, inert.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 20 | does a self entry help lookup targets that lack one? | HepG2 overlap 0.0355 → 0.0529; Jurkat flat (0.032 → 0.033 at −0.9) | yes / neutral locally — **irrelevant**: the target's own row is excluded from every official metric | not adopted |

## Stage 21 — the official metric specification, and the scorer itself (2026-09-20)

The evaluation page is a Next.js shell that WebFetch reads as "Loading…"; its
text lives in the page's JavaScript chunk. Pulling
`/_next/static/chunks/app/(public)/evaluation/page-*.js` and reading the string
literals gives the metric descriptions **and** a link to the public repository
**`ArcInstitute/cell-eval2`** — the same code that scores the leaderboard,
with the full written specification in
`docs/vcc2026_metrics/vcc2026-metrics.md`. Cloned to `external/cell-eval2`
(0.16.0), installed into `external/ce2env` with `pdex` as the CPU DE backend.

### What the six members actually are

| member | definition, in one line | baseline b | replicate r |
|---|---|---|---|
| `pds_cosine` | 1 − rank of the true match among 300, by **cosine** distance on log1p profiles summed to TS = 5e4 | 0.500 | 0.927–0.984 |
| `expr_mse_unbiased_capped_norm` | jackknife-corrected ‖pred − real‖² over ‖real − control‖², one ratio for the panel | 0.986–0.992 | 0.028–0.045 |
| `de_wilcoxon_direction_fidelity_yield_raw` | k / max(n_pred, n_real): right directions, penalised for calling fewer genes than the reference | 0.505–0.522 | 0.795–0.832 |
| `de_wilcoxon_direction_reach_raw` | deepest prefix of the reference's significant genes, ranked by **our** confidence, that stays ≥90% correct in sign, over n_real | 0.047–0.097 | 0.958–0.978 |
| `de_wilcoxon_sig_jaccard` | Jaccard of the two significant-gene sets | 0.021–0.037 | 0.375–0.423 |
| `de_wilcoxon_lfc_nmae` | Σ\|pred lfc − real lfc\| / Σ\|real lfc\| over the reference's significant genes | 1.0009–1.0017 | 0.369–0.431 |

Each is scaled `s = (u − b) / (r − b)`; the overall score is the unweighted
mean over six members and three contexts. `mse` is clamped to [0, 1], `nmae`
floored at −6, the other four unclamped.

**The DE test**, which all four DE members share: two-sided Wilcoxon rank-sum
per gene, on counts normalised per cell to 1e6, predicted cells against the
**real** control cells; genes filtered to mean > 5 CPM **in the control**;
Benjamini–Hochberg **within each perturbation**; significant at p_adj < 0.05.
Fold changes are log2 of arithmetic means with ε = 1e-9.

### Three consequences that change what we do

1. **The target gene is excluded from all six metrics**, and `pds_cosine`
   removes all 300 panel targets from the feature space. Every self-knockdown
   experiment (Stage 15b, Stage 20) was measuring something the leaderboard
   does not score. Closed.
2. **We can now compute the competition score locally, exactly.**
   `cell-eval2 baseline` builds the 0 end, `prep-real-bundle` the 1 end (five
   split-half replicates), `run --preset vcc2026` + `score --real-bundle` the
   scaled members. On the real Jurkat and HepG2 cells this is the leaderboard's
   own arithmetic on a different line — no more proxy metrics.
3. **The emitted cells are a free parameter that two members read directly.**
   `fid` divides by max(n_pred, n_real) and `jac` by the union, so how many
   genes the scorer's rank test calls significant *for our prediction* is part
   of the score — and that count depends on the dispersion of the 400 cells we
   emit, which is ours to choose. `--dispersion` (shrink each emitted cell
   towards the control mean at its own library size) and `--no-poisson` now
   expose it. This is the largest untested lever: `jac` and `fid` are the two
   members where the submission is still **negative**, and `jac`'s span is
   0.34–0.39 with headroom to 2.48–2.85.

## Stage 22 — the competition score, measured locally on real Jurkat cells (2026-09-20)

`cell-eval2 baseline --save-pred` + `prep-real-bundle` build the two ends of the
scale from the Jurkat reference itself (`--baseline` wants the baseline
*prediction matrix*, not the baseline run's directory — one hour lost to that);
`run --preset vcc2026` + `score --real-bundle` then report exactly what the
leaderboard reports. 300 perturbations × 400 cells, 8,882 genes, the K562 gwps
lookup as predictor. `from_replicate` is the competition column.

### Amplitude

| member | ×1.5 | ×1.0 | ×0.7 | ×0.5 | control |
|---|---|---|---|---|---|
| pds | 0.7708 | 0.7410 | 0.7133 | 0.6396 | −0.0030 |
| mse | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| nmae | −0.0166 | **0.0811** | −0.0215 | −0.1433 | −0.4539 |
| fid | **0.8111** | 0.7192 | 0.6574 | 0.5726 | 0.4468 |
| reach | **0.3378** | 0.2773 | 0.2127 | 0.1490 | −0.0826 |
| jac | −0.2156 | −0.2487 | −0.2432 | −0.2060 | −0.2809 |
| **overall** | **0.2813** | 0.2617 | 0.2198 | 0.1686 | −0.0623 |

Shrinking the amplitude loses on every member. The two day-2 slots were booked
for ×0.7 and ×0.5; on this evidence that is two slots spent to confirm a loss.

The arithmetic reproduces the leaderboard's: there, ×1 → ×2 moved pds +0.047,
nmae −0.205, fid +0.003, reach +0.005, jac +0.005, summing to −0.145, i.e.
−0.024 on the six-member average — exactly the observed 0.0948 → 0.0705. What
differs is the *strength of the signal*: this proxy scores 0.26 where the real
contexts score 0.095, because Jurkat's screen perturbs essential genes and the
challenge's targets are not. A stronger signal moves the amplitude optimum up,
which is why ×1.5 wins here and ×2 lost there. The honest version of this
sweep runs on the least-essential 30% of Jurkat's targets, with its own scale.

### Emission: the dispersion of the cells we submit

The predicted cells are ours to shape. `--dispersion α` keeps a fraction α of
each control cell's own deviation from the control mean (at that cell's library
size) before the fold change and the Poisson draw; α = 1 is the old behaviour,
α = 0 emits the control mean, so the cells differ only by Poisson noise.

| member | α=1.0 | α=0.8 | α=0.5 | α=0.0 | α=0, no Poisson |
|---|---|---|---|---|---|
| pds | 0.7410 | 0.7610 | 0.7496 | **0.8165** | 0.3489 |
| mse | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| nmae | 0.0811 | 0.1401 | 0.2075 | **0.2528** | −6.0000 |
| fid | 0.7192 | 0.6498 | 0.6859 | **0.7661** | 0.7241 |
| reach | 0.2773 | **0.3110** | 0.3042 | 0.2794 | 0.0493 |
| jac | −0.2487 | **−0.1010** | −0.1680 | −0.1815 | −0.3233 |
| **overall** | 0.2617 | 0.2935 | 0.2965 | **0.3222** | −0.8668 |

**+0.060 for a change that touches no biology** — three times what the best
amplitude buys. Every member improves or holds except `reach`, which is flat.
The mechanism is variance reduction: with the cell-to-cell scatter removed, the
group profile and the fold changes we are scored on are estimates of our own
prediction with far less noise around them.

Dropping the Poisson draw as well is a disaster (−0.87): with a deterministic
round, every lowly expressed gene rounds to zero in every cell, the predicted
mean is exactly zero, and `nmae` hits its −6 floor. The Poisson draw is what
keeps the emitted mean unbiased, and it has to stay.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 22 | does shrinking the amplitude help? | overall 0.2617 (×1) vs 0.2198 (×0.7), 0.1686 (×0.5) | **NO** | the ×0.7/×0.5 day-2 slots are withdrawn |
| Stage 22 | does the emitted cells' dispersion matter? | overall 0.2617 (α=1) → 0.3222 (α=0) | **YES, +0.060** | adopt α=0 with the Poisson draw kept; confirm on the least-essential proxy |
| Stage 22 | can the Poisson draw be dropped too? | overall −0.8668, nmae at its −6 floor | **NO** | rounding zeroes low-expression genes and destroys nmae |

## Stage 23 — the same two questions on an honest proxy and a second line (2026-09-20)

**Least-essential 30% of Jurkat's targets** (687 perturbations, 300 evaluated),
with a scale built on that subset — the proxy that resembles the challenge's
non-essential panel:

| member | ×1.5 | ×1.0 | ×0.7 | ×1.0, dispersion 0 |
|---|---|---|---|---|
| pds | 0.7150 | 0.7113 | 0.7135 | **0.8009** |
| nmae | 0.3320 | 0.3051 | 0.2243 | **0.3481** |
| fid | 0.8176 | 0.8040 | 0.7577 | **0.8400** |
| reach | **0.4695** | 0.4017 | 0.3525 | 0.3939 |
| jac | −0.6996 | −0.6791 | −0.6775 | **−0.6369** |
| **overall** | 0.2724 | 0.2571 | 0.2284 | **0.2910** |

**HepG2**, a second line, amplitude only:

| member | ×1.0 | ×0.7 | ×0.5 | control |
|---|---|---|---|---|
| pds | **0.7035** | 0.5390 | 0.5346 | −0.0644 |
| nmae | **−0.1902** | −0.4677 | −0.3080 | −0.6549 |
| fid | **0.6828** | 0.5425 | 0.4061 | 0.2721 |
| reach | **0.1355** | 0.0572 | 0.0436 | −0.1368 |
| jac | −0.2117 | −0.1966 | −0.1249 | −0.1174 |
| **overall** | **0.1867** | 0.0791 | 0.0919 | −0.1169 |

Three independent measurements — full Jurkat, least-essential Jurkat, HepG2 —
agree that shrinking the amplitude loses, and two of the three put the
emission change ahead of any amplitude change. The honest proxy's gain from
dispersion 0 is +0.034 (against +0.060 on the full panel), and `jac` is far
worse on non-essential targets (−0.64 against −0.18): on the kind of target the
challenge actually asks about, our significant-gene set barely overlaps the
reference's at all.

### Why the emission change works, measured rather than argued

Genes called significant per perturbation, predicted against reference:

| emission | n_pred (median / mean) | n_real (median / mean) | yield ratio |
|---|---|---|---|
| dispersion 1.0 | 730 / 1309 | 46 / 351 | **3.73×** |
| dispersion 0.8 | 147 / 456 | 52 / 358 | 1.28× |
| dispersion 0.0 | 135 / 406 | 46 / 351 | **1.16×** |

The old emission over-called significance nearly fourfold, which `jac` charges
through the union and `fid` through precision. Removing the control cell's own
scatter brings the yield to the reference's own scale.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 23 | does the amplitude verdict hold on non-essential targets and a second line? | ×0.7 loses on both; ×1.5 still ahead of ×1 by 0.015 on the honest proxy | **HOLDS** | the ×0.7/×0.5 submissions are cancelled; the chain was killed before it fired |
| Stage 23 | does dispersion 0 hold on the honest proxy? | overall 0.2571 → 0.2910 | **YES, +0.034** | it is the change the next slot carries |

### Stage 23b — the two levers combined, and a third that fails

Full Jurkat panel, all against the same scale:

| member | ×1 | ×1.25 | ×1.5 | ×2 | disp 0 | disp 0.25 | **disp 0 ×1.25** | disp 0 ×1.5 | disp 0, depth ×5 |
|---|---|---|---|---|---|---|---|---|---|
| pds | 0.7410 | 0.7629 | 0.7708 | 0.7935 | 0.8165 | 0.8046 | 0.8039 | 0.8139 | 0.8121 |
| nmae | 0.0811 | −0.0592 | −0.0166 | −0.1307 | 0.2528 | 0.2132 | **0.2794** | 0.2266 | 0.3042 |
| fid | 0.7192 | 0.7643 | 0.8111 | 0.8278 | 0.7661 | 0.7310 | 0.8325 | **0.8643** | 0.7932 |
| reach | 0.2773 | 0.3256 | 0.3378 | **0.3822** | 0.2794 | 0.3002 | 0.3440 | 0.3587 | 0.1544 |
| jac | −0.2487 | −0.2256 | −0.2156 | −0.2479 | **−0.1815** | −0.1955 | −0.1860 | −0.2071 | −0.3425 |
| **overall** | 0.2617 | 0.2613 | 0.2813 | 0.2708 | 0.3222 | 0.3089 | **0.3456** | 0.3427 | 0.2869 |

The two levers compose: dispersion 0 at ×1.25 is **+0.084** over the submitted
configuration, and the amplitude penalty on `nmae` that sank ×2 on the
leaderboard is gone at dispersion 0 — with the cell-to-cell scatter removed,
more amplitude *improves* `nmae` (0.2528 → 0.2794) instead of destroying it.

**Emitting deeper cells does not work.** `--lib-scale 5` (five times the
library size before the Poisson draw, which the 1e6-per-cell cap still allows)
scores 0.2869 against dispersion 0's 0.3222: `reach` collapses to 0.1544 and
`jac` to −0.3425. Less Poisson noise means still more genes cross the
significance threshold, and the yield ratio moves the wrong way again. The
lever is the *shape* of the emitted population, not its depth.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 23b | do dispersion and amplitude compose? | 0.2617 → 0.3222 (disp) → 0.3456 (disp + ×1.25) | **YES** | the second slot carries dispersion 0 at the amplitude the honest proxy prefers |
| Stage 23b | does emitting deeper cells help? | 0.3222 → 0.2869, jac −0.18 → −0.34 | **NO** | dropped |

### Stage 23c — sparsify, once more, under the real metrics

At dispersion 0, zeroing fold changes below a threshold:

| member | disp 0 | +sparsify 0.05 | +0.1 | +0.25 |
|---|---|---|---|---|
| pds | 0.8165 | **0.8464** | 0.8211 | 0.8080 |
| nmae | **0.2528** | 0.2249 | 0.2235 | 0.0647 |
| fid | 0.7661 | 0.7726 | **0.7726** | 0.7414 |
| reach | **0.2794** | 0.2784 | 0.2709 | 0.1625 |
| jac | **−0.1815** | −0.1983 | −0.1753 | −0.2119 |
| **overall** | **0.3222** | 0.3207 | 0.3188 | 0.2608 |

No gain, and the reason is the useful part. Sparsify 0.25 brings the predicted
significant set almost exactly onto the reference's size — n_pred median 81
against n_real 76 — and `jac` gets **worse** (−0.1815 → −0.2119). Once the
emission is fixed, our Jaccard deficit is no longer a question of calling too
many genes; it is that the genes we call are the wrong ones, which is a
statement about the cross-line transfer and not about the sampler. Dropped
again, now for a better-measured reason than in Stage 15b.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 23c | does sparsifying help once the emission is fixed? | 0.3222 → 0.3207 / 0.3188 / 0.2608 | **NO** | dropped; `jac` is a gene-identity problem, not a set-size one |

## Stage 24 — the configuration the day-2 slots carry (2026-09-20)

The deciding measurement, run on all three panels: the amplitude derivative
**at dispersion 0**, where the `nmae` penalty that sank ×2 on the leaderboard
no longer applies.

| overall score | ×1, disp 1 (submitted) | disp 0, ×1 | **disp 0, ×1.25** | disp 0, ×1.5 |
|---|---|---|---|---|
| Jurkat, full panel | 0.2617 | 0.3222 | **0.3456** | 0.3427 |
| Jurkat, least-essential 30% | 0.2571 | 0.2910 | **0.3235** | 0.3175 |
| HepG2 | 0.1867 | 0.2422 | **0.2583** | — |

Three panels, one ordering: **dispersion 0 at ×1.25**, ahead of the submitted
configuration by +0.066 to +0.084. The honest proxy's detail matters — there
`nmae` rises from 0.348 to 0.433 as the amplitude goes up, the opposite of what
the noisy emission did.

**The two slots** therefore go to `val_disp0_x125.vcc` (the best configuration)
and `val_disp0.vcc` (the same emission at ×1). The pair brackets the amplitude
optimum on the real contexts, whose signal is weaker than any proxy's and whose
optimum should therefore sit lower, and it separates the emission change from
the amplitude change on the leaderboard itself.

### What `jac` is actually short of

Of the 97,626 (perturbation, gene) pairs the Jurkat reference calls
significant, **87.7%** are genes the K562 gwps readout carries a value for
(median 90% per perturbation). The gene space is not the binding constraint:
if we named the predictable ones perfectly, `jac` would reach 0.90. The
deficit is the transfer itself — K562's responding genes for a target are
largely not the line's responding genes for that target. That is the remaining
modelling problem, and no sampler change touches it.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 24 | which configuration goes up? | disp 0 ×1.25 best on all three panels, +0.066…+0.084 | **DECIDED** | slots carry disp 0 ×1.25 and disp 0 ×1 |
| Stage 24 | is the gene space the ceiling on `jac`? | 87.7% of reference-significant pairs are in the gwps readout | **NO** | the deficit is transfer quality, not coverage |

## Stage 26 — the emission change on the real leaderboard (2026-09-21)

Two entries, both the gwps lookup with the dispersion-0 emission:

| member | `nkrlKJz…` ×1, old emission | `XERNsV6gICUwlhvYMtki` disp 0 ×1.0 | `XZ8d94W3Jq9a9kmaXmJS` disp 0 ×1.25 |
|---|---|---|---|
| **Overall** | **0.0948** | **0.0954** | 0.0907 |
| **Rank** | **390** | 406 | 423 |
| pds | +0.3942 | **+0.4968** | +0.4933 |
| mse | 0.0000 | 0.0000 | 0.0000 |
| nmae | **+0.0630** | +0.0602 | +0.0269 |
| fid | **−0.0211** | −0.0506 | −0.0431 |
| reach | **+0.1446** | +0.0634 | +0.0650 |
| jac | −0.0118 | **+0.0029** | +0.0020 |

**A wash: +0.0006 where three local panels predicted +0.034 to +0.084.** The
prediction was right about two members and wrong about two others:

- `pds` **+0.103**, the largest single-member move the project has made, and
  exactly the predicted mechanism — a less noisy group profile matches its own
  measured effect more closely.
- `jac` crosses into positive territory for the first time (−0.0118 → +0.0029).
- `reach` **collapses**, 0.1446 → 0.0634, and `fid` falls 0.021 → 0.051.

The two losses are one mechanism, and it is the thing the local panels could
not show. `reach` walks the reference's significant genes ordered by *our*
confidence: our significant calls first, then ascending predicted p-value. The
old emission called 7,042 genes significant per target, nearly all of them
phantoms — but a phantom still carries a p-value, and that p-value gave the
whole list a fine-grained ordering. Cutting the calls to 3,107 removed the
ordering along with the phantoms, and `reach` is paid for ordering, not for
restraint.

The amplitude question also answers differently here than on every proxy:
×1.25 is **worse** than ×1.0 (0.0907 vs 0.0954), driven by `nmae`
(0.0602 → 0.0269). Three local panels ranked ×1.25 first. That is the third
time a local verdict has failed to transfer — after the ×2 amplitude and now
the size of the emission gain — and the pattern is consistent: the proxies run
on essential-gene screens at half the sequencing depth, so both the signal and
the noise sit at different scales.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 26 | does the emission change move the leaderboard? | 0.0948 → 0.0954 | **NO, a wash** | keep it for `pds`, but the phantom cut is not free |
| Stage 26 | does the amplitude rise transfer? | ×1.25 scores 0.0907 against ×1.0's 0.0954 | **NO** | amplitude stays at ×1 |
| Stage 26 | do the local panels predict the leaderboard? | three panels said +0.034…+0.084, the board said +0.0006 | **NO** | local numbers rank mechanisms, they do not size them |

## Stage 27–31 — transfer through modules, and the operator that works (2026-09-21)

The hypothesis under test, from the user: break the expression graph into many
small subgraphs and combine them by alignment. Three forms, all scored as sign
accuracy on the genes the Jurkat reference calls significant (152
perturbations, ~85k pairs).

| basis | raw lookup | through the basis | + realigned to the line | aligned + raw |
|---|---|---|---|---|
| SVD of the K562 response matrix, k=100 | 0.7566 | 0.7538 | 0.7312 | **0.7688** |
| 10,867 curated modules (Reactome, GO, C2.CP, WikiPathways, Hallmark) | 0.7566 | 0.7130 | 0.6679 | 0.7476 |
| module consensus as a denoiser (sizes 30 / 60 / 150) | 0.7566 | — | — | 0.653 at pure consensus, monotone in between |

**Curated modules lose.** Averaging a gene's transferred value over its
annotated partners destroys information rather than noise: the per-gene K562
value is not noise-dominated, and the gene-specific part is what transfers.
Only the *realigned* component — programmes re-expressed with loadings fitted
on the target line's own control cells — added anything, and only in
combination with the raw value.

### The learned transfer operator (Stage 30/31)

Every correction tried before this was diagonal — one scale, one shared
offset, one slope per gene — and a diagonal map cannot move signal between
genes, which is exactly what "the same programme is carried by different genes
here" requires. The data for a non-diagonal map exists: 2,252 perturbations
measured in both K562 gwps and the Jurkat screen, 2,143 in both K562 and
HepG2.

    lfc_line ~ lfc_K562 . T,   T = X'(XX' + lam I)^-1 Y truncated to rank r

| fitted on | applied to | raw | operator alone | operator + raw |
|---|---|---|---|---|
| K562→HepG2 | **Jurkat** | 0.7616 | 0.7149 | **0.7941** |
| K562→Jurkat | **HepG2** | 0.7344 | 0.7321 | **0.7761** |
| K562→Jurkat | Jurkat, same line | 0.7566 | 0.8488 | **0.8644** |

Rank 32–64 is the optimum; 512 and 1024 are worse across lines, so what
transfers is the low-rank, programme-level part of the map. The operator alone
is worse than the lookup and the sum is better than either — they carry
complementary information.

### Under the official metrics, with the evaluated perturbations held out

First measurement had the 295 evaluated perturbations inside the fit and read
0.4768 with `pds` 1.15. That was leakage; refitted on 1,959 perturbations:

| honest proxy | overall | vs baseline |
|---|---|---|
| lookup ×1 | 0.2571 | — |
| + pooled cross-line operator | 0.2838 | +0.027 |
| + same-line operator | 0.2994 | +0.042 |
| stochastic-rounding emission | 0.3580 | +0.101 |
| **both** | **0.3670** | **+0.110** |
| (leaked same-line operator) | 0.4768 | invalid |

The challenge itself cannot leak this way: none of the 300 targets appears in
the Jurkat or HepG2 screens, so "fitted on 1,959 other perturbations, applied
to 300 unseen ones" is precisely the real setting.

### How local deltas map to the leaderboard, member by member

From Stage 26's pair, the only configuration measured both ways:

| member | local Δ (honest proxy) | leaderboard Δ |
|---|---|---|
| pds | +0.090 | **+0.103** |
| jac | +0.042 | +0.015 |
| nmae | +0.043 | −0.003 |
| fid | +0.036 | **−0.030** |
| reach | −0.008 | **−0.081** |

`pds` transfers almost exactly. The four DE members do not — they depend on
the significance calls, and the proxy runs at half the sequencing depth on
essential-gene targets, so both `n_pred` and `n_real` sit at different scales.
Local numbers are trustworthy for `pds` and directional at best for the rest.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 28 | do curated modules denoise the transfer? | 0.757 → 0.713 projected, 0.653 at pure consensus | **NO** | annotation does not know which genes carry a programme in this line |
| Stage 30 | does a low-rank operator transfer across lines? | +0.033 Jurkat from HepG2's fit, +0.042 HepG2 from Jurkat's | **YES**, both directions | adopt, rank 64 |
| Stage 31 | what does it buy under the official metrics, held out? | 0.2571 → 0.2994 same-line, 0.2838 cross-line | **YES, +0.03–0.04** | context A gets the Jurkat operator, B and C the pooled one |

## Stage 34–36 — selection: what `fid` will and will not pay for (2026-09-21)

The arithmetic that motivated this: our raw `fid` on the leaderboard is 0.498,
a coin flip, and `fid = k / max(n_pred, n_real)`. If we called about as many
genes as the reference does and chose the ones we are right about, the member
would move from −0.05 to well above +0.5.

**The first version of the idea is refuted by the metric's own definition.**
Precision measured on the genes the reference calls significant is 0.89–0.91
in the top 20 — but `fid` counts over the genes *we* call, against the
reference's fold change whether or not the reference called it significant.
Measured that way on the full DE table:

| K (top by \|predicted lfc\|) | sign precision | share in the reference's significant set | `fid` scaled |
|---|---|---|---|
| 20 | 0.656 | 0.203 | −0.555 |
| 50 | 0.633 | 0.149 | −0.412 |
| 400 | 0.600 | 0.090 | +0.024 |

Small K loses twice: precision falls to 0.60 because a gene with no real
effect is a coin flip, and the coverage term `min(1, K/n_real)` punishes it —
`n_real` has a median of 44 but a **mean of 351**. The calculation reproduces
the leaderboard's own `fid` of 0.498 almost exactly, so the model of the
metric is right and the idea is wrong.

**The same calculation shows where the gain is.** A gene is called significant
when its effect is large *and* it is expressed enough to be powered; we rank
on the effect alone. Ranking by `|lfc| * expr^gamma`:

| gamma | K | in the reference's significant set | precision | `fid` scaled |
|---|---|---|---|---|
| 0 | 1500 | 0.099 | 0.612 | +0.272 |
| **2** | **1500** | **0.137** | **0.631** | **+0.334** |
| 2 | 400 | 0.239 | 0.700 | +0.153 |
| 2 | 3000 | 0.098 | 0.593 | +0.260 |

### And what the scorer says about the assembled version

Selection by `|lfc| * expr^2`, magnitudes left raw, emitted by stochastic
rounding so that a zeroed gene cannot be called:

| member | lookup ×1 | srand, no selection | K=3000 | K=1500 | K=1500, gamma 0 | K=800 |
|---|---|---|---|---|---|---|
| pds | 0.7113 | **0.7227** | 0.6988 | 0.6699 | 0.7032 | 0.6378 |
| nmae | 0.3051 | **0.4456** | 0.3939 | 0.3614 | 0.3032 | 0.3200 |
| fid | 0.8040 | 0.7556 | 0.5842 | 0.5886 | 0.5868 | 0.6063 |
| reach | 0.4017 | **0.5154** | 0.4885 | 0.4620 | 0.3977 | 0.4383 |
| jac | −0.6791 | −0.2912 | −0.0658 | −0.0626 | **−0.0124** | −0.0696 |
| **overall** | 0.2571 | **0.3580** | 0.3499 | 0.3365 | 0.3298 | 0.3221 |

Selection buys `jac` — −0.291 to −0.012, the largest move that member has ever
made here — and pays for it in `fid`, because the hand calculation assumed
`n_pred = K` while the scorer calls only the selected genes that actually
reach significance, so coverage falls faster than precision rises. Net, it is
slightly behind stochastic rounding alone on this proxy.

The proxy's `fid` is also the member whose leaderboard delta had the **wrong
sign** in Stage 26, so it cannot arbitrate this. The first-principles argument
does: on the real contexts our calls were 7,042 per target and almost all
phantoms, which is precisely why the leaderboard's `fid` raw sits at 0.498.
Stochastic rounding removes the phantoms without reducing coverage, so it
should lift precision toward the 0.63–0.70 measured for genes we actually
predict. Selection reduces coverage on top of that, and `n_real` in the real
contexts is unknown. Tonight therefore carries stochastic rounding without
selection; `K=3000, gamma=2` is the candidate to test after it, since it holds
most of the `jac` gain at the smallest cost.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 35 | does calling few genes well raise `fid`? | −0.555 at K=20, +0.024 at K=400 | **NO** | the coverage term dominates; `n_real` mean is 351 |
| Stage 36 | does ranking by effect × expression find the reference's genes? | hit rate 0.099 → 0.137, precision 0.612 → 0.631 at K=1500 | **YES** | keep as the selection rule when selection is used |
| Stage 36 | does selection beat plain stochastic rounding? | 0.3499 (K=3000) vs 0.3580 | **NO on this proxy** | not tonight; `jac` gain kept in reserve |

## Stage 37 — stochastic rounding and the operator, on the board (2026-09-22)

| member | `XERNsV6g` disp 0 ×1 (best) | `2f2CxSzkY5KuqiQiITpf` srand ×1 | `eZhlCywda8ZjVJmGPNUH` srand + operator |
|---|---|---|---|
| **Overall** | **0.0954** | 0.0771 | 0.0606 |
| **Rank** | **406** | 473 | 527 |
| pds | **+0.4968** | +0.4127 | +0.3141 |
| mse | 0.0000 | 0.0000 | 0.0000 |
| nmae | **+0.0602** | +0.0525 | −0.0288 |
| fid | −0.0506 | −0.0747 | **−0.0061** |
| reach | +0.0634 | **+0.0917** | +0.0913 |
| jac | **+0.0029** | −0.0197 | −0.0069 |

Both lost. The zero-phantom argument — measured directly on context A's own
control cells, where the old emission produced 7,196 spurious DE genes and
stochastic rounding produces none — did **not** buy `fid` or `jac`. What it
did buy is `reach`, +0.028, exactly as the ordering argument predicted.

What sank it is `pds`, −0.084. Stochastic rounding keeps each emitted cell's
own biological variance, so the group profile it sums to is noisier than the
one dispersion 0 produces from the control mean. `pds` compares group
profiles, and `pds` is 87% of our score. The local proxy said the same thing
and we read past it: on the honest proxy dispersion 0 scores `pds` 0.801
against stochastic rounding's 0.723.

The operator cost a further 0.099 of `pds` and 0.081 of `nmae`, which matches
the cross-line measurement made the same evening: an operator that has never
seen the target line hurts (0.3259 against 0.3580 with the same emission), and
two of the three contexts were given exactly that.

**The calibration that survives three rounds.** `pds` transfers from the local
proxy, directionally and roughly in magnitude, every time it has been checked.
The four DE members do not transfer at all — `fid` has now had the wrong sign
twice. Since `pds` carries 87% of the score, the practical rule is: optimise
`pds` locally, keep the others from collapsing, and do not spend a slot on a
change whose local case rests on the DE members.

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| Stage 37 | does removing phantom DE calls help `fid`/`jac`? | −0.051 → −0.075, +0.003 → −0.020 | **NO** | the phantom argument is closed |
| Stage 37 | does it help `reach`? | +0.063 → +0.092 | **YES** | the ordering argument holds |
| Stage 37 | does the emission's group-profile noise matter for `pds`? | 0.497 → 0.413 | **YES, decisively** | dispersion 0 stays the emission |
| Stage 37 | does a cross-line operator help on the board? | pds 0.413 → 0.314 with it on B and C | **NO** | operator only where the target line's own data exists |


## Stage 68 — knockdown validity (guide-RNA readout artifact), 2026-10-04

68.0 `src/stage68_guides.py`: 41,056 guides of the dual-sgRNA CRISPRi library
1+2 (the library of Replogle K562/RPE1 and of VCC 2025 H1). In a mature
transcript: 40.0 % sense, 37.4 % antisense (complementary to the mRNA), almost
all within 300 nt of a 5′ end; 52 % of targets carry ≥1 antisense guide.
Overlap with the target's own 10x Flex probe site ≥15 nt: 0.7 % of guides;
0 of the 317 H1 constructs, 3 of the 310 2026 library rows. The Flex
probe-occlusion route is therefore close to empty for the challenge.

68.1 first pass `src/stage68_check.py` → `reports/stage68_check.txt`
(K562 gwps 3′, n = 5,346 expressed targets, DepMap essentiality as covariate):

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| 68.1 | antisense guides deepen apparent KD beyond sense guides (3′) | antisense − sense = +0.002 log2 (±0.026) | **NO** | deeper KD is a position effect (both strands −0.14) |
| 68.1 | antisense guides respond less at equal KD (3′) | logit antisense − sense = −0.113 (p = 0.024) | weak yes | not the artifact's full signature (no KD gap) |
| 68.1 | guide class explains ≥5 % of response variance | pseudo-R² 0.1495 → 0.1521 | **NO** | artifact branch below the gate |
| 68.1 | class-specific gwps − H1 self-KD gap | −0.05 / −0.20 (ns, n = 209) | **NO** | — |
| 68.1 | H1 (Flex) response by class | −0.09 / −0.03 (ns) | NO | negative control behaves |

Pending before closing: per-cell KD–response coupling (needs K562 essential
single-cell; the local gwps single-cell file is truncated at 39 of 65.8 GB).
Real failure is large regardless: 36–45 % of K562 targets with fold < 0.5 show
no response at p < 0.05, mostly explained by essentiality — that is M1's input.

68.1 per-cell, `src/stage68_cells.py` → `reports/stage68_cells.csv` (K562
essential, 924 perturbations with a readable target, 798 with a response;
response direction from half the cells, coupling scored on the other half):

| Stage | Gate criterion | Measured | Result | Decision |
|---|---|---|---|---|
| 68.1 | per-cell coupling of target level to response weaker for antisense guides | median ρ −0.304 / −0.298 / −0.288 (0/1/2 antisense); antisense − sense +0.007 ± 0.009 (p 0.42) | **NO** | the response follows the counted transcript equally on both strands |

**Stage 68 artifact branch closed.** Every test that separates strand from
position is null; the one nominal signal (response at equal KD, p 0.024) is not
backed by the knockdown-depth or per-cell signatures it would need. M1 (real
non-response) is deprioritised for the board: `pds` is cosine on pseudobulk,
so a per-target amplitude factor cannot change it, and the amplitude members
are already served by the agreement shrink (Stage 65).
