# PVR review: chipsim-transport-poc

The /define page for `chipsim-transport-poc`: 1 questions, 1 decided, 0 not decided. The ledger is [questions.jsonl](https://github.com/supmo668/bioFM/blob/main/workstreams/chipsim-transport-poc/define/questions.jsonl).

## Readback

- Vision: A rugged proof-of-concept simulation sandbox — drug-in + barrier parameters → transport outcome — with a large biological model supplying occupancy/affinity and a named non-LBM fallback, its transport leg trained on public Caco-2 interaction data; it earns a meaningful publication or states a defensible null finding.
- For: matthew-mo (board), the ChipSim programme (pivot from the landed negative-result pre-print, HACA-158).
- In: a trained/evaluated transport surrogate on citable Caco-2 data; the LBM arm vs its named fallback (the delta); a honest verdict including "null"; publishable PoC evidence.
- Out: wet-lab work; lung chip-record curation (none exists); any agent-written biological number; production-scale dynamics.
- Found by: experiment (learning) — the brief asks to "train the in-silico large biological model based 'transport'", so a learned model is the likely route.
- Could not read: none.

## Decision flow

```mermaid
flowchart TD
  classDef df-decided fill:#dcfce7,stroke:#16a34a,color:#14532d
  q1["decided: Q1 Which framing<br/>should the<br/>chipsim-transport-poc<br/>proof-of-concept take? — …"]:::df-decided
  r_R1["R1"]
  r_R2["R2"]
  r_R3["R3"]
  q1 -->|blocks| r_R1
  q1 -->|blocks| r_R2
  q1 -->|blocks| r_R3
```
*Legend:* green **decided** · plain box: a requirement id of the PVR. Arrows mean "recommends", "blocks" or "follows", as each is labelled.
<!-- diagram-inspected: yes -->

## Questions

### Q1. Which framing should the chipsim-transport-poc proof-of-concept take?

- What happened: A dataset survey (researcher, 2026-12-18) found the pivot feasible-with-caveats: TDC Caco2_Wang (~906 drugs, single scalar permeability) and TDC Pgp (~1,212, binary efflux flag) are directly ingestible and citable; the paired bidirectional permeability and efflux ratios a literal dynamic model wants live in ChEMBL and supplementary tables and need human curation; and all of it is intestinal Caco-2, not the lung barrier the parent programme targets.
- Step: Stage A — divergent framings
- Background: The clean public data (passive scalar permeability + an efflux flag) underdetermines a literal time-resolved transport model. The richer directional/kinetic data reintroduces the human-curation-of-biological-numbers blocker that deferred this target in the first place. 'Multi-molecular dynamic simulation' is itself ambiguous: it could mean literal molecular-dynamics of multiple molecules, or a dynamic (time-evolving) transport sandbox over a learned surrogate. The parent ChipSim programme points to the latter; we must not assume.
- Why asked: The framing fixes the data corpus, the feasibility, the spend, and whether a null finding counts as the deliverable — everything downstream in the PVR, the experiment record and the build depends on it, and the choice is the board's to make.
- Choices:
  - a) A: passive-permeability surrogate (buildable now): Train/evaluate an LBM-driven surrogate on TDC Caco2_Wang + TDC Pgp; a dynamic transport sandbox runs over the learned surrogate; Boltz-2 is the LBM arm, a physicochemical model the named non-LBM fallback; report the LBM-vs-fallback delta with the intestinal->lung gap stated as a limit. Buildable now, no agent-written biological numbers, publishable whether positive or null. Does NOT deliver literal multi-body molecular dynamics.
  - b) B: bidirectional/kinetic model (curation-heavy): Pursue directional Papp (A->B / B->A) and efflux ratios from ChEMBL + supplementary tables to match the literal 'dynamic simulation'. Needs human curation and a principal to ratify biological numbers, reintroducing the deferral blocker; slower, higher spend, gated on human data work.
  - c) C: null-validation-first: Run A strictly as a method-validation study whose primary deliverable is the verdict 'does an LBM-driven transport surrogate beat its fallback on Caco-2 - yes/no/inconclusive', framed so a null is the contribution. Lowest over-claim risk; the sandbox is a means to the verdict, not the headline.
- Suggested: A: passive-permeability surrogate (buildable now)
- Risk: If by 'multi-molecular dynamic simulation' the board means literal molecular dynamics, option A under-delivers and only B (or a different scope) fits; the board should correct the interpretation on this card if so. A also carries the off-tissue (intestinal->lung) transfer risk, which must be stated as a limitation, not claimed away.
- Status: decided, A: passive-permeability surrogate (buildable now) (By: matthew-mo (board) · paperclip interaction 9e135715 on HACA-593)

Source: [questions.jsonl#Q1](https://github.com/supmo668/bioFM/blob/main/workstreams/chipsim-transport-poc/define/questions.jsonl#Q1)

## PVR

Pivot of the ChipSim programme after the rejected second delivery review of HACA-158
(the landed negative-result pre-print, Zenodo DOI 10.5281/zenodo.25265659). New scope
under approvals row 211: this ticket carries the pivot, not a widening of HACA-158.

### Human input

- Requested by: matthew-mo
- Engineering owner: matthew-mo
- 2026-12-18 — Board pivot directive (rejected HACA-158 re-ask, card a3ca9230, verbatim):
  "a rugged POC for multi-molecular dynamic 'simulation' sandbox driven by large
  biological models is required for a meaningful publication. Abstain from acceptance or
  provide 'null' finding if that's the deadend conclusion here. Explore dataset available
  to pivot potentially to intestinal caco-2 cells available interaction data for training
  the in-silico large biological model based 'transport' which is the goal here. re-run
  /define if needed to pivot & adjust alignment from failure."
- 2026-12-18 — Framing decision (Q1, paperclip interaction `9e135715` on HACA-593): board
  chose **A — passive-permeability surrogate (buildable now)** over B (bidirectional/kinetic,
  curation-heavy) and C (null-validation-first). The board did not invoke the
  custom-answer escape, so the "time-evolving transport sandbox over a learned surrogate"
  reading of "multi-molecular dynamic simulation" stands (not literal molecular dynamics).

### Agent assumptions

- The engineering owner line names matthew-mo because no separate build lead is set; the
  board may reject and name another. (Assumption — CTO.)
- "Multi-molecular dynamic simulation" means a time-evolving transport sandbox over a
  learned surrogate, not literal multi-body molecular dynamics. Grounded in the board's
  choice of A without the interpretation-correction escape; still listed here because it is
  an interpretation, not a stated fact. (Assumption — CTO.)
- The Modal GPU dollar figures for the Boltz-2 arm below are **agent estimates**, not
  measured. Experiment item 1 measures the real per-compound cost on the sanity case before
  any full-corpus pass; the board approves the ceiling, not the estimate. (Assumption — CTO.)
- The named non-LBM fallback is an RDKit physicochemical-descriptor model (a cheap, no-spend
  baseline). (Assumption — CTO; a modelling choice, confirmable at /design.)

### Vision

A rugged proof-of-concept simulation sandbox — drug-in + barrier parameters → transport
outcome — with a large biological model (Boltz-2) supplying occupancy/affinity and a named
non-LBM fallback, its transport leg trained and evaluated on public, citable intestinal
Caco-2 interaction data (TDC `Caco2_Wang` passive permeability + TDC `Pgp` efflux flag). It
reports the LBM-vs-fallback delta on a held-out scaffold split and earns a meaningful
publication, or states a defensible null finding, with the intestinal→lung tissue gap stated
as an explicit limitation.

### Experiment record

`Found by: experiment (learning)`. This POC is **supervised** (permeability regression +
efflux classification), not reinforcement learning; the `ml` lens applies, but its
RL-policy checks (M1–M5: action-head spread, stored/scored/executed, entropy, action std,
reward/termination) do not — only M6–M8 carry over, cited below.

#### 1. Decompose

- **What has to be found, and how judged.** Whether an LBM-driven (Boltz-2) feature arm
  predicts Caco-2 passive permeability / efflux better than a cheap physicochemical fallback,
  on a scaffold-based held-out split — judged by the sign and size of the held-out metric
  delta (regression: RMSE / Spearman ρ on log Papp; efflux: ROC-AUC) with a pre-registered
  null bar and seed-variance reporting.
- **Given.** TDC `Caco2_Wang` (~906 compounds, scalar permeability, SMILES, CC BY 4.0) and
  TDC `Pgp` (~1,212 compounds, binary efflux-inhibition flag). Boltz-2 reachable via Modal
  GPU. RDKit for descriptors. No agent may write a biological number.
- **Free to change.** Feature representation from each arm; the surrogate model class; the
  split; how the dynamic sandbox steps over the surrogate; the spend split between arms.
- **Parts that could make an attempt fail.** (a) Boltz-2 arm cost/throughput on Modal; (b)
  the surrogate under-fitting a ~900-row set; (c) leakage across the scaffold split; (d) the
  LBM arm carrying no signal the fallback lacks (a null); (e) the intestinal→lung gap making
  any transfer claim unsafe.
- **Smallest version a correct approach must solve in seconds (sanity case).** 5 compounds
  through the whole pipeline (ingest → both feature arms → surrogate fit → sandbox step →
  metric), end to end, in seconds on CPU for the fallback arm and one short Modal call for
  the LBM arm. This is the sanity case for everything downstream.

#### 2. The trial loop and its bottleneck

- **One trial** = change one choice (feature arm, model class, split, sandbox step) → fit →
  score on the held-out split → know whether it helped.
- **Cost, end to end.** The fallback arm + surrogate fit + scoring is CPU-minutes (measured
  at item 1). The **Boltz-2 feature arm is the bottleneck**: GPU inference per compound ×
  corpus size, billed on Modal. Per-compound GPU time is **guessed** until item 1 measures it.
- **Trials in the POC size.** Low tens (see §4).
- **The bottleneck: the Boltz-2 feature pass.** Decision deferred to experiment item 2, made
  on the measured figure: shrink it (cache Boltz-2 features once per compound and reuse across
  all surrogate trials — the feature pass is one-shot, surrogate trials are cheap), which is
  the expected path and the reason the ceiling is a one-time corpus-pass cost, not per-trial.

#### 3. Formulation as hypotheses

- **Inputs & scaling.** SMILES → (LBM) Boltz-2 occupancy/affinity features; (fallback) RDKit
  descriptors, standard-scaled. *Fails if* Boltz-2 features are uninformative for permeability;
  *seen as* the LBM arm not beating the fallback. *Cheapest test:* correlate each arm's
  features with the target on the sanity case (minutes).
- **Output & range.** Permeability as log Papp regression; efflux as binary. *Fails if* units/
  log-transform are mis-handled (TDC task page does not state them — research open question).
  *Cheapest test:* a unit/log sanity assertion on the loaded column (seconds).
- **Objective.** Regression loss + classification loss; held-out RMSE/ρ and ROC-AUC the
  reported metrics. *Fails if* the metric rewards memorisation; *seen as* train≫held-out gap.
- **Difficulty order.** Fallback arm first (cheap, establishes the pipeline and a baseline),
  then the LBM arm (the spend). *Fails if* the LBM arm is wired before the pipeline is known
  good; *seen as* spend burned on a broken pipeline. The sanity case gates this.
- **Held-out.** A scaffold split (Bemis–Murcko), not random. *Fails if* scaffolds leak across
  the split; covered by M7.
- **ml-lens checks that apply (M6–M8; M1–M5 are RL-policy, do not apply):**
  - **M6 — Normalization.** Feature standardisation fit on train only, applied to held-out.
    *Cheapest test:* assert the scaler is never fit on held-out rows (I-style unit test, seconds).
  - **M7 — Leakage between train and held-out.** No scaffold, and no Boltz-2 feature cache key,
    reachable from both sides; no model selection on the held-out score. *Cheapest test:*
    scaffold-disjointness assertion + a selection-on-validation-not-test check (seconds).
  - **M8 — Seeds and variance.** Every reported delta is over ≥5 seeds with spread (SD or CI),
    never one seed. *Cheapest test:* the eval harness refuses a single-seed delta (seconds).

#### 4. Size, budget and trip-wire

- **Size.** POC scale: a corpus of ~2,100 compounds across the two TDC sets, low-tens of
  surrogate trials. Source: the dataset survey (researcher, 2026-12-18); marked as an
  assumption here, not a brief figure.
- **Budget, in experiments.** 20 trials (one Boltz-2 corpus feature-pass, cached, then ≤20
  surrogate/sandbox configurations scored).
- **Trip-wire.** 2× the budget = 40 trials, **and** a money ceiling on irreversible Modal
  spend (below). Passing either stops the work for a fresh §1–§3 diagnosis before any further
  experiment. These set no default; the board approves them with this PVR.
- **Irreversible-spend ceiling (board-approved on this PVR).** Modal GPU spend for the
  Boltz-2 arm, capped at **$300 USD** (agent estimate of one full corpus pass + reruns + the
  sanity probe; the real per-compound cost is measured at item 1 before the full pass).
  Enforced by wiring `spend.enabled` + `spend.default_cap_usd: 300` in `agency.yaml` and
  `tools/spend check --cap 300` around the Modal leg before build. No other irreversible
  spend is authorised by this PVR.

#### 5. Envelope and ledger

- **Envelope (no further ask needed).** Any §3 choice — feature representation, surrogate
  class, split mechanics, sandbox stepping, the spend split between arms — up to the 20-trial
  budget and under the $300 Modal ceiling.
- **Outside the envelope (stops and asks).** Any paid data source; any curation of biological
  numbers (framing B); Modal spend past $300; corpus expansion beyond the two TDC sets;
  any lung/clinical claim beyond "intestinal source domain".
- **Ledger.** `ledger.md` beside this PVR, one row per finished experiment
  (`| # | hypothesis | change | cost | result | rules out | running cost |`), cost in trials
  so the running cost holds against the 40-trial trip-wire.

### Goals & success metrics

1. A reproducible, cited Caco-2 corpus (TDC `Caco2_Wang` + `Pgp`) ingested with per-source
   provenance and a scaffold-based held-out split, no agent-written biological number (R1).
2. Both arms — Boltz-2 LBM and the RDKit physicochemical fallback — produce features for every
   corpus compound within the approved $300 Modal ceiling, the per-compound cost measured on
   the sanity case first (R2, R3).
3. A trained transport surrogate and a runnable time-evolving transport sandbox over it,
   passing the 5-compound sanity case end to end (R4).
4. A held-out LBM-vs-fallback delta reported with ≥5 seeds, its spread, and a pre-registered
   null bar, leakage-free across the scaffold split (R5, covers ml-lens M6–M8).
5. Publishable PoC evidence in which the intestinal→lung transfer risk is stated as an
   explicit limitation and a null finding is an accepted, publishable outcome (R6).

### Out of scope

- Wet-lab work; any lung chip-record curation (none exists).
- Any agent-written biological number; any DrugBank record content (ruling #120).
- Bidirectional/kinetic directional Papp or efflux-ratio curation (framing B).
- Production-scale dynamics or a production lung model; any clinical or lung efficacy claim.
- Paid data; corpus expansion beyond the two named TDC sets.

### Constraints

- **Data integrity (project standing constraints).** No coding agent writes a biological
  number; every filled row declares `cited`/`derived`/`assumed`; DrugBank record content
  banned (ruling #120); hash-covered evidence under `qgr/` and `paper/` untouched;
  `configs/theta_priors.yaml` and `configs/assumptions.yaml` must not exist.
- **Spend.** Irreversible Modal spend capped at $300 (above); no spend before item 1 measures
  the per-compound cost on the sanity case.
- **ml lens.** reviewer-ml on the roster (M6–M8 apply); test-author writes the applicable
  learning-validity invariants against the sealed interface.
- **Licensing.** TDC sets CC BY 4.0 (attribution); any future ChEMBL use is CC BY-SA 3.0
  (share-alike) — out of scope here, flagged for /design if framing ever widens.
- **Transfer risk.** Caco-2 is an intestinal source domain, not the lung target; no claim
  may erase that gap.

### Inputs held / missing

| Input | Kind | Named in | Status | Where held / gate | Needed by |
|---|---|---|---|---|---|
| TDC `Caco2_Wang` dataset | data | research/caco2-dataset-landscape.md; board directive | held | public, PyTDC loader `ADME(name='Caco2_Wang')`, CC BY 4.0 | R1 |
| TDC `Pgp` dataset | data | research/caco2-dataset-landscape.md | held | public, PyTDC loader `ADME(name='Pgp')`, CC BY 4.0 | R1 |
| Boltz-2 (LBM arm) | api | board directive ("large biological model") | held | open-source model; prior ChipSim use in `projects/lung-on-chipsim/chipsim/audit/` | R2 |
| Modal GPU compute | environment | — (infra for the LBM arm) | held | Modal; `MODAL_TOKEN_ID` in env; `MODAL_TOKEN_SECRETS` in Infisical `/dev/hackathon` (bindable by CTO) | R2 |
| RDKit | cli | PVR (fallback arm) | held | pip (project extra) | R3 |
| Modal spend ceiling ($300) | quota | this PVR §4 | waived→gated | board-approved on this PVR's approval card (approval-log row at approval) | R2 |

No input is `missing` or `owner-only`: the data is public, the Modal credential is bindable
by the CTO, and the only owner decision is the spend ceiling, gated on this PVR's approval.

### Requirements

#### R1: Cited Caco-2 corpus with a scaffold split
Story: As the ChipSim programme, I want the two public TDC Caco-2 sets ingested with
per-source provenance and a scaffold-based held-out split, so that the surrogate trains on
citable data with no agent-written biological number and no leakage.
Acceptance:
- Given the PyTDC loaders, when the corpus is built, then every record carries its source
  (`Caco2_Wang` or `Pgp`), its SMILES, and a `cited` provenance tag to the TDC source.
- Given the built corpus, when the split is computed, then train and held-out share no
  Bemis–Murcko scaffold.
- Given the pipeline, when it runs, then it writes no biological number of its own and no
  DrugBank record content.

#### R2: Boltz-2 LBM feature arm within the spend ceiling
Story: As the experimenter, I want Boltz-2 occupancy/affinity features per compound produced
within the approved Modal ceiling, so that the LBM arm exists at a known, bounded cost.
Acceptance:
- Given the sanity case (5 compounds), when the Boltz-2 arm runs, then the measured
  per-compound GPU cost is recorded before any full-corpus pass.
- Given the full corpus, when the Boltz-2 feature pass runs, then total Modal spend stays
  ≤ $300 and features are cached once per compound for reuse across surrogate trials.
- Given a spend that would exceed $300, when the cap check runs, then the pass halts and asks.

#### R3: Named non-LBM fallback arm
Story: As the experimenter, I want a cheap RDKit physicochemical-descriptor arm, so that the
LBM-vs-fallback delta has a no-spend baseline.
Acceptance:
- Given a compound's SMILES, when the fallback arm runs, then it produces descriptor features
  on CPU with no external spend.
- Given both arms, when features are built, then each compound has an LBM feature vector and a
  fallback feature vector over the same corpus and split.

#### R4: Transport surrogate and dynamic sandbox
Story: As the ChipSim programme, I want a trained transport surrogate and a time-evolving
transport sandbox over it, so that the POC delivers a runnable drug-in→transport-outcome
simulation, not just a regression score.
Acceptance:
- Given either feature arm, when the surrogate is trained, then it maps features to the
  permeability/efflux targets and reports held-out metrics.
- Given a drug and barrier parameters, when the sandbox steps, then it produces a
  time-evolving transport outcome over the learned surrogate.
- Given the 5-compound sanity case, when the full pipeline runs, then it completes end to end
  within seconds (fallback arm) and one short Modal call (LBM arm).

#### R5: Held-out delta, leakage-free, with seeds and a null bar
Story: As a reviewer, I want the LBM-vs-fallback delta reported leakage-free with seed
variance and a pre-registered null bar, so that the verdict is honest and reproducible.
Acceptance:
- Given the scaffold split, when the delta is computed, then feature scaling is fit on train
  only and no model is selected on the held-out score (M6, M7).
- Given a reported delta, when it is produced, then it is averaged over ≥5 seeds with its
  spread stated, never one seed (M8).
- Given the pre-registered null bar, when the delta falls inside it, then the result is
  reported as a null, not as a positive finding.

#### R6: Publishable evidence with the transfer-risk limit stated
Story: As the board, I want publishable PoC evidence that states the intestinal→lung transfer
risk as a limitation and accepts a null as a contribution, so that the deliverable is
defensible whether positive or null.
Acceptance:
- Given the results, when the evidence is written, then it states the intestinal-source /
  lung-target gap as an explicit limitation and makes no lung or clinical claim.
- Given a null outcome, when it is written up, then it is framed as a valid method-validation
  contribution, not a failure to hide.
- Given any unratified finding, when it reaches the trunk, then it is labelled unratified in
  place (project standing constraint, lung approvals rows 104/110).

### Open questions

Carried from the dataset survey, to resolve at /design or in experiment item 1 (none block
the PVR):
- Exact units / log-transform of the TDC `Caco2_Wang` permeability target (test at item 1).
- TDC `Caco2_Wang` (906/910) vs Wang 2016 original (1,272): subset vs re-curation.
- Per-compound Boltz-2 GPU cost on Modal (measured at experiment item 1, gates the full pass).
- The exact Boltz-2 output used as the occupancy/affinity feature (a /design modelling choice).

### First five things (experiment output)

1. **Measure the loop.** Run the 5-compound sanity case end to end and time each stage;
   measure the Boltz-2 per-compound GPU cost on Modal. (Fixed item 1 — executes and measures
   the bottleneck before any method is chosen.)
2. **Decide the bottleneck.** With that figure, confirm the cache-once-per-compound shrink and
   project the full-corpus Modal cost against the $300 ceiling. (Fixed item 2.)
3. **Unit/log sanity on the target column** (cheapest §3 test; seconds) — resolves the TDC
   units open question before any training.
4. **Feature-signal probe on the sanity case** — correlate each arm's features with the target
   (minutes) — cheapest test of the "Boltz-2 features are informative" hypothesis.
5. **Scaffold-split + leakage assertions** (M6/M7 tests; seconds) before the first scored trial.

## Decisions

| Id | Decision | By |
|---|---|---|
| [Q1](https://github.com/supmo668/bioFM/blob/main/workstreams/chipsim-transport-poc/define/questions.jsonl#Q1) | Which framing should the chipsim-transport-poc proof-of-concept take? → A: passive-permeability surrogate (buildable now) | matthew-mo (board) · paperclip interaction 9e135715 on HACA-593 |
| [row 1](https://github.com/supmo668/bioFM/blob/main/workstreams/chipsim-transport-poc/approvals.md) | Framing A: passive-permeability surrogate (TDC Caco2_Wang + Pgp; Boltz-2 LBM arm vs RDKit physicochemical fallback; dynamic sandbox over the learned surrogate) | Human |
| [row 2](https://github.com/supmo668/bioFM/blob/main/workstreams/chipsim-transport-poc/approvals.md) | define run in experiment mode (Found by: experiment/learning); ml lens applies (M6-M8); PVR body is the experiment record | Agent · delegated |

## Open questions

none
