# PVR — chipsim-transport-poc

Pivot of the ChipSim programme after the rejected second delivery review of HACA-158
(the landed negative-result pre-print, Zenodo DOI 10.5281/zenodo.25265659). New scope
under approvals row 211: this ticket carries the pivot, not a widening of HACA-158.

## Human input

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
- 2026-12-18 — Board redirect at the PVR approval gate (paperclip interaction `30d9ceb4` on
  master HACA-158, **Reject with a run directive**, verbatim): *"Run (with save progression
  checkpoint, and weave logging at wildcard-ml (a new project) using molab as presentative &
  illustrative 32Gb GPU runner first … [marimo pair launch command + token] … ( /feedback
  always use molab notebook as presentative as well for education or walkthrough of ML
  projects for owner to follow along, document this as stack use case)"*. Folded into R7–R9
  below. The marimo-pair launch token in the directive is a credential and is **not** copied
  into this tracked file; it resolves from Infisical (`/dev/molab`). The /feedback is filed
  as a stack use case (AIR-4618).
- 2026-12-18 — Board redirect at the re-asked PVR approval gate (paperclip interaction
  `6a500ac3` on master HACA-158, **Request changes**, verbatim): *"Do not use modal which is
  exhausted or has a $30 free tier. Use Google services (like vertex for AI & finetuning)."*
  Folded into this revision: **Modal is removed entirely**; the heavy full-corpus Boltz-2
  feature pass **and any fine-tuning** run on **Google Cloud Vertex AI** (custom jobs on a
  GPU machine) in the connected GCP project. molab stays the presentative/illustrative first
  runner (R9); Weave→`wildcard-ml` (R7) and checkpointing (R8) are unchanged. The spend
  ceiling is restated against Vertex GPU pricing (§4).
- 2026-12-18 — Board redirect at the Vertex PVR approval gate (paperclip interaction
  `f790c395` on HACA-593, **Request changes**, verbatim): *"Do GPU work on 32GB molab where
  possible to reduce cost, and authorize Vertex AI when it's insufficient."* Folded into this
  revision: the GPU policy inverts to **molab-first**. The molab 32 GB GPU runner is the
  **default** runner for every GPU leg it can carry; **Vertex AI is the escalation path**,
  reached only on a recorded insufficiency finding, and the $300 ceiling becomes a cap on
  that escalation rather than the expected spend (R2, R9, §4). This corrects the earlier CTO
  assumption that molab was presentative-only and sequential to Vertex — the board means
  substitution where molab is capable. The directive also carried a live molab sandbox URL,
  notebook id and launch token: **no part of it is copied into this or any tracked file**;
  molab credentials resolve from Infisical (`/dev/molab`: `MOLAB_M8_TOKEN`, `MOLAB_M8_URL`,
  both present and self-bindable by the CTO). Secret *values* are redacted to agents by the
  gateway, so the CTO cannot verify whether the stored pair matches the board's newly-issued
  sandbox; if it is stale, the board refreshes it in Infisical and the build picks it up with
  no change here.
- 2026-12-18 — **PVR APPROVED** by the board (paperclip interaction `fa9fb0c1` on HACA-593,
  **Accept**, 23:09Z). This is the single human gate named in the plan: it authorizes
  `/design` → plan → sealed TDD → build on branch `chipsim-transport-poc` under the envelope
  fixed in this document — molab-first GPU (R2, R9), Vertex AI only on a recorded
  insufficiency finding under the $300 escalation cap (§4), Weave→`wildcard-ml` (R7),
  save-progression checkpoints (R8), the 40-trial trip-wire, and a null finding as an
  accepted publishable outcome. The board did not move the CTO's insufficiency thresholds
  (>32 GB VRAM at batch size 1; >12 h projected wall clock), so they stand as written.
  Approval log row 6. Scope is now closed under approvals row 211: new scope arriving after
  this point opens a new ticket rather than widening this one.

## Agent assumptions

- The engineering owner line names matthew-mo because no separate build lead is set; the
  board may reject and name another. (Assumption — CTO.)
- "Multi-molecular dynamic simulation" means a time-evolving transport sandbox over a
  learned surrogate, not literal multi-body molecular dynamics. Grounded in the board's
  choice of A without the interpretation-correction escape; still listed here because it is
  an interpretation, not a stated fact. (Assumption — CTO.)
- The Vertex AI dollar figures for the Boltz-2 arm and fine-tuning below are **agent
  estimates**, grounded in Vertex A100 (`a2-highgpu-1g`) on-demand pricing (~$3.7–4.4/GPU-hr,
  Google Cloud pricing read 2026-12-18) but **not measured**. Experiment item 1 measures the
  real per-compound cost on the sanity case before any full-corpus pass; the board approves
  the ceiling, not the estimate. (Assumption — CTO.)
- The named non-LBM fallback is an RDKit physicochemical-descriptor model (a cheap, no-spend
  baseline). (Assumption — CTO; a modelling choice, confirmable at /design.)
- `wildcard-ml` is read as a **W&B Weave project namespace** (where traces land), not a GCP
  or Paperclip project — "weave logging at wildcard-ml" reads as the Weave project name. The
  `WANDB_API_KEY` to write it is in Infisical (`/dev/AI`, bindable by the CTO). The connected
  **GCP** project for Vertex is `wildcard-tasks` (the Google Cloud connection), a separate
  thing. (Assumption — CTO; flagged on the re-ask for the board to correct if `wildcard-ml`
  means a GCP or Paperclip project.)
- ~~Vertex replaces Modal as the heavy-compute and fine-tuning runner; molab is the
  presentative/illustrative first runner, not a replacement for Vertex.~~ **Corrected by the
  board 2026-12-18** (interaction `f790c395`): molab *is* the substitute wherever it is
  capable. The standing reading is now **molab-first** — every GPU leg runs on the molab
  32 GB GPU runner unless a recorded insufficiency finding (below) says it cannot, and only
  then does that leg escalate to Vertex AI. molab remains the owner-followable surface as
  well; that is now a side effect of it being the default runner, not its only purpose.
- **"Insufficient" is defined, not judged ad hoc.** A molab leg is insufficient only when one
  of these is measured and recorded: (a) it does not fit — the model or batch exceeds 32 GB
  VRAM at batch size 1 after the standard memory reductions; (b) it does not finish — the
  projected wall-clock for the leg on molab exceeds 12 h, or the sandbox's session/idle limit
  truncates it and checkpoint-resume (R8) cannot carry it; (c) it is not available —
  the runner is down or the quota is refused. Cost alone is never a reason to escalate: molab
  is the cheap path. (Assumption — CTO; a threshold the board can move on the card.)

## Vision

A rugged proof-of-concept simulation sandbox — drug-in + barrier parameters → transport
outcome — with a large biological model (Boltz-2) supplying occupancy/affinity and a named
non-LBM fallback, its transport leg trained and evaluated on public, citable intestinal
Caco-2 interaction data (TDC `Caco2_Wang` passive permeability + TDC `Pgp` efflux flag). It
reports the LBM-vs-fallback delta on a held-out scaffold split and earns a meaningful
publication, or states a defensible null finding, with the intestinal→lung tissue gap stated
as an explicit limitation.

## Experiment record

`Found by: experiment (learning)`. This POC is **supervised** (permeability regression +
efflux classification), not reinforcement learning; the `ml` lens applies, but its
RL-policy checks (M1–M5: action-head spread, stored/scored/executed, entropy, action std,
reward/termination) do not — only M6–M8 carry over, cited below.

### 1. Decompose

- **What has to be found, and how judged.** Whether an LBM-driven (Boltz-2) feature arm
  predicts Caco-2 passive permeability / efflux better than a cheap physicochemical fallback,
  on a scaffold-based held-out split — judged by the sign and size of the held-out metric
  delta (regression: RMSE / Spearman ρ on log Papp; efflux: ROC-AUC) with a pre-registered
  null bar and seed-variance reporting.
- **Given.** TDC `Caco2_Wang` (~906 compounds, scalar permeability, SMILES, CC BY 4.0) and
  TDC `Pgp` (~1,212 compounds, binary efflux-inhibition flag). Boltz-2 reachable via a Vertex
  AI custom GPU job. RDKit for descriptors. No agent may write a biological number.
- **Free to change.** Feature representation from each arm; the surrogate model class; the
  split; how the dynamic sandbox steps over the surrogate; the spend split between arms.
- **Parts that could make an attempt fail.** (a) Boltz-2 arm cost/throughput on Vertex; (b)
  the surrogate under-fitting a ~900-row set; (c) leakage across the scaffold split; (d) the
  LBM arm carrying no signal the fallback lacks (a null); (e) the intestinal→lung gap making
  any transfer claim unsafe.
- **Smallest version a correct approach must solve in seconds (sanity case).** 5 compounds
  through the whole pipeline (ingest → both feature arms → surrogate fit → sandbox step →
  metric), end to end, in seconds on CPU for the fallback arm and one short Vertex GPU call
  for the LBM arm. This is the sanity case for everything downstream.

### 2. The trial loop and its bottleneck

- **One trial** = change one choice (feature arm, model class, split, sandbox step) → fit →
  score on the held-out split → know whether it helped.
- **Cost, end to end.** The fallback arm + surrogate fit + scoring is CPU-minutes (measured
  at item 1). The **Boltz-2 feature arm is the bottleneck**: GPU inference per compound ×
  corpus size, run on the molab 32 GB GPU runner (no cloud bill) and billed as Vertex AI
custom-job GPU time only on an escalated leg. Item 1's measurement is also what decides
whether molab is sufficient for the full pass. Per-compound GPU time is **guessed**
  until item 1 measures it.
- **Trials in the POC size.** Low tens (see §4).
- **The bottleneck: the Boltz-2 feature pass.** Decision deferred to experiment item 2, made
  on the measured figure: shrink it (cache Boltz-2 features once per compound and reuse across
  all surrogate trials — the feature pass is one-shot, surrogate trials are cheap), which is
  the expected path and the reason the ceiling is a one-time corpus-pass cost, not per-trial.

### 3. Formulation as hypotheses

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

### 4. Size, budget and trip-wire

- **Size.** POC scale: a corpus of ~2,100 compounds across the two TDC sets, low-tens of
  surrogate trials. Source: the dataset survey (researcher, 2026-12-18); marked as an
  assumption here, not a brief figure.
- **Budget, in experiments.** 20 trials (one Boltz-2 corpus feature-pass, cached, then ≤20
  surrogate/sandbox configurations scored).
- **Trip-wire.** 2× the budget = 40 trials, **and** a money ceiling on irreversible Vertex AI
  spend (below). Passing either stops the work for a fresh §1–§3 diagnosis before any further
  experiment. These set no default; the board approves them with this PVR.
- **GPU policy: molab-first, Vertex on escalation (board, 2026-12-18).** Every GPU leg — the
  sanity probe, the full-corpus Boltz-2 feature pass, and any fine-tuning — is attempted on
  the **molab 32 GB GPU runner** first, at no irreversible cloud spend. A leg moves to Vertex
  AI only after an insufficiency finding (a), (b) or (c) above is measured and written to the
  ledger with the evidence. The expected spend on the planned path is therefore **$0**;
  Vertex is the contingency, not the plan.
- **Irreversible-spend ceiling (board-approved on this PVR) — a cap on escalation.** Google
  Cloud **Vertex AI** GPU spend, for whichever legs escalate off molab, capped at **$300 USD**
  in total. This is a ceiling, not a budget: it is spent only to the extent molab cannot carry
  a leg. (The $300 figure remains the earlier agent estimate for a full corpus pass +
  fine-tune + reruns at Vertex A100 `a2-highgpu-1g` on-demand ~$3.7–4.4/GPU-hr; the real
  per-compound cost is measured at item 1 on the sanity case before any full pass.) Enforced
  by wiring `spend.enabled` + `spend.default_cap_usd: 300` in `agency.yaml` and
  `tools/spend check --cap 300` around any Vertex leg before build; passing it halts and asks.
  No other irreversible spend is authorised by this PVR. Modal is not used.

### 5. Envelope and ledger

- **Envelope (no further ask needed).** Any §3 choice — feature representation, surrogate
  class, split mechanics, sandbox stepping, the spend split between arms — up to the 20-trial
  budget and under the $300 Vertex AI ceiling.
- **Outside the envelope (stops and asks).** Any paid data source; any curation of biological
  numbers (framing B); Vertex AI spend past $300; escalating a leg to Vertex without a
  recorded insufficiency finding; corpus expansion beyond the two TDC sets;
  any lung/clinical claim beyond "intestinal source domain"; any return to Modal.
- **Ledger.** `ledger.md` beside this PVR, one row per finished experiment
  (`| # | hypothesis | change | cost | result | rules out | running cost |`), cost in trials
  so the running cost holds against the 40-trial trip-wire.

## Goals & success metrics

1. A reproducible, cited Caco-2 corpus (TDC `Caco2_Wang` + `Pgp`) ingested with per-source
   provenance and a scaffold-based held-out split, no agent-written biological number (R1).
2. Both arms — Boltz-2 LBM and the RDKit physicochemical fallback — produce features for every
   corpus compound, run on the molab 32 GB GPU runner wherever it is sufficient and within
   the approved $300 Vertex AI escalation ceiling where it is not, the per-compound cost
   measured on the sanity case first (R2, R3).
3. A trained transport surrogate and a runnable time-evolving transport sandbox over it,
   passing the 5-compound sanity case end to end (R4).
4. A held-out LBM-vs-fallback delta reported with ≥5 seeds, its spread, and a pre-registered
   null bar, leakage-free across the scaffold split (R5, covers ml-lens M6–M8).
5. Publishable PoC evidence in which the intestinal→lung transfer risk is stated as an
   explicit limitation and a null finding is an accepted, publishable outcome (R6).
6. The ML run is observable and resumable and the owner can follow it along: W&B Weave traces
   to project `wildcard-ml`, save-progression checkpoints, and the molab 32 GB GPU marimo
   notebook as the **default** runner the owner watches, with Vertex AI reached only on a
   recorded insufficiency finding (R7, R8, R9 — board redirects).

## Out of scope

- Wet-lab work; any lung chip-record curation (none exists).
- Any agent-written biological number; any DrugBank record content (ruling #120).
- Bidirectional/kinetic directional Papp or efflux-ratio curation (framing B).
- Production-scale dynamics or a production lung model; any clinical or lung efficacy claim.
- Paid data; corpus expansion beyond the two named TDC sets.
- Modal (board Request-changes 2026-12-18) and any other paid compute runner than Vertex AI.

## Constraints

- **Data integrity (project standing constraints).** No coding agent writes a biological
  number; every filled row declares `cited`/`derived`/`assumed`; DrugBank record content
  banned (ruling #120); hash-covered evidence under `qgr/` and `paper/` untouched;
  `configs/theta_priors.yaml` and `configs/assumptions.yaml` must not exist.
- **Spend.** molab-first: no irreversible cloud spend on any leg molab can carry. Vertex AI
  GPU spend is an escalation only, capped at $300 in total (above), never before a recorded
  insufficiency finding and never before item 1 measures the per-compound cost on the sanity
  case. Modal not used.
- **ml lens.** reviewer-ml on the roster (M6–M8 apply); test-author writes the applicable
  learning-validity invariants against the sealed interface.
- **Licensing.** TDC sets CC BY 4.0 (attribution); any future ChEMBL use is CC BY-SA 3.0
  (share-alike) — out of scope here, flagged for /design if framing ever widens.
- **Transfer risk.** Caco-2 is an intestinal source domain, not the lung target; no claim
  may erase that gap.
- **Observability & resumability (board redirects).** Every ML run traces to W&B Weave project
  `wildcard-ml` and checkpoints its progress; a presentative molab 32 GB GPU marimo notebook is
  the illustrative first runner for the owner to follow along (R7–R9); the heavy full-corpus
  Boltz-2 pass and fine-tuning run on Vertex AI. Credential values (`WANDB_API_KEY`,
  `MOLAB_M8_TOKEN`, the directive's marimo-pair token, GCP credentials) are bound from
  Infisical / the Google Cloud connection and never written into a tracked file.

## Inputs held / missing

| Input | Kind | Named in | Status | Where held / gate | Needed by |
|---|---|---|---|---|---|
| TDC `Caco2_Wang` dataset | data | research/caco2-dataset-landscape.md; board directive | held | public, PyTDC loader `ADME(name='Caco2_Wang')`, CC BY 4.0 | R1 |
| TDC `Pgp` dataset | data | research/caco2-dataset-landscape.md | held | public, PyTDC loader `ADME(name='Pgp')`, CC BY 4.0 | R1 |
| Boltz-2 (LBM arm) | api | board directive ("large biological model") | held | open-source model; prior ChipSim use in `projects/lung-on-chipsim/chipsim/audit/` | R2 |
| Vertex AI GPU compute (escalation only) | environment | board Request-changes 2026-12-18 | held | Google Cloud connection, GCP project `wildcard-tasks`; Vertex AI custom GPU job; credentials via the connection / Infisical, bindable by CTO/Worktree Agent; used only on a recorded insufficiency finding | R2 |
| Vertex AI escalation ceiling ($300) | quota | this PVR §4 | waived→gated | board-approved on this PVR's approval card (approval-log row at approval); expected draw on the planned path is $0 | R2 |
| RDKit | cli | PVR (fallback arm) | held | pip (project extra) | R3 |
| W&B Weave (`WANDB_API_KEY`) | api | board redirect 2026-12-18 | held | Infisical `/dev/AI/WANDB_API_KEY` (companySecretId `91be8aa2…`), bindable by CTO/Worktree Agent; `weave-integration` skill | R7 |
| Weave project `wildcard-ml` | config | board redirect 2026-12-18 | held | created on first trace under the W&B account; name per directive | R7 |
| molab 32 GB GPU runner (default runner) | environment | board redirect 2026-12-18, reinforced 2026-12-18 (`f790c395`) | held | Infisical `/dev/molab` `MOLAB_M8_TOKEN` + `MOLAB_M8_URL` (both present, self-bindable by the CTO); `marimo-pair` skill. Values are gateway-redacted to agents, so freshness against the board's newly-issued sandbox cannot be verified by the CTO | R2, R9 |

No input is `missing` or `owner-only`: the data is public; Vertex AI (Google Cloud
connection, project `wildcard-tasks`), W&B/Weave and molab credentials are all reachable via
the connection / Infisical and bindable by the CTO/Worktree Agent (no human credential ask).
The only owner decisions are the Vertex escalation ceiling and the board redirects, gated on
this PVR's (re-asked) approval card.

## Requirements

### R1: Cited Caco-2 corpus with a scaffold split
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

### R2: Boltz-2 LBM feature arm and fine-tuning — molab-first, Vertex AI on escalation
Story: As the experimenter, I want Boltz-2 occupancy/affinity features per compound and any
surrogate fine-tuning produced on the molab 32 GB GPU runner wherever it is sufficient, and on
Vertex AI only where it is not, so that the LBM arm exists at the lowest cost that works, with
every escalation justified in writing and no Modal used.
Acceptance:
- Given any GPU leg, when a runner is chosen, then molab is attempted first; Vertex AI is used
  only after an insufficiency finding (fit / finish / availability, §Agent assumptions) is
  measured and written to the ledger with its evidence.
- Given the sanity case (5 compounds), when the Boltz-2 arm runs, then the measured
  per-compound GPU time and cost are recorded on the runner actually used, before any
  full-corpus pass.
- Given the full corpus, when the Boltz-2 feature pass and any fine-tune job run, then features
  are cached once per compound for reuse across surrogate trials, and total Vertex AI spend
  across all escalated legs stays ≤ $300.
- Given a leg that completes on molab, when the run is accounted, then Vertex AI spend for that
  leg is $0 and no Vertex job was created.
- Given a spend that would exceed $300, when the cap check runs, then the pass halts and asks.
- Given the build, when the compute runner is chosen, then it is molab or Vertex AI (Google
  Cloud), never Modal.

### R3: Named non-LBM fallback arm
Story: As the experimenter, I want a cheap RDKit physicochemical-descriptor arm, so that the
LBM-vs-fallback delta has a no-spend baseline.
Acceptance:
- Given a compound's SMILES, when the fallback arm runs, then it produces descriptor features
  on CPU with no external spend.
- Given both arms, when features are built, then each compound has an LBM feature vector and a
  fallback feature vector over the same corpus and split.

### R4: Transport surrogate and dynamic sandbox
Story: As the ChipSim programme, I want a trained transport surrogate and a time-evolving
transport sandbox over it, so that the POC delivers a runnable drug-in→transport-outcome
simulation, not just a regression score.
Acceptance:
- Given either feature arm, when the surrogate is trained, then it maps features to the
  permeability/efflux targets and reports held-out metrics.
- Given a drug and barrier parameters, when the sandbox steps, then it produces a
  time-evolving transport outcome over the learned surrogate.
- Given the 5-compound sanity case, when the full pipeline runs, then it completes end to end
  within seconds (fallback arm) and one short Vertex GPU call (LBM arm).

### R5: Held-out delta, leakage-free, with seeds and a null bar
Story: As a reviewer, I want the LBM-vs-fallback delta reported leakage-free with seed
variance and a pre-registered null bar, so that the verdict is honest and reproducible.
Acceptance:
- Given the scaffold split, when the delta is computed, then feature scaling is fit on train
  only and no model is selected on the held-out score (M6, M7).
- Given a reported delta, when it is produced, then it is averaged over ≥5 seeds with its
  spread stated, never one seed (M8).
- Given the pre-registered null bar, when the delta falls inside it, then the result is
  reported as a null, not as a positive finding.

### R6: Publishable evidence with the transfer-risk limit stated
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

### R7: W&B Weave observability into project `wildcard-ml` (board redirect)
Story: As the owner, I want every ML run traced to W&B Weave project `wildcard-ml`, so that
token/latency/cost and the run's steps are visible and auditable while it happens.
Acceptance:
- Given a training/evaluation, fine-tune, or Boltz-2 feature run, when it executes, then its
  calls and metrics are traced to Weave project `wildcard-ml` using `WANDB_API_KEY` (Infisical
  `/dev/AI`).
- Given a run with no reachable Weave backend, when it starts, then it fails loud (never
  silently drops traces) and no biological number and no credential value is written to a
  tracked file.

### R8: Save-progression checkpointing (board redirect)
Story: As the experimenter, I want each run to checkpoint its progress, so that an
interrupted or capped run resumes without repeating finished work or re-spending.
Acceptance:
- Given a multi-step run (corpus feature pass, surrogate fit/fine-tune, sandbox sweep), when a
  step completes, then its state is checkpointed to a resumable location.
- Given a resumed run, when it restarts, then it continues from the last checkpoint and does
  not re-issue a paid Boltz-2/Vertex AI call for a compound already cached.

### R9: molab marimo notebook as the default GPU runner and the owner-followable surface
Story: As the owner, I want the GPU work to run on the molab 32 GB GPU marimo notebook I can
follow along, so that the POC costs nothing to run wherever molab is capable and I can watch
it happen, with Vertex AI reached only when molab demonstrably cannot carry a leg.
Acceptance:
- Given any GPU leg (sanity case, full-corpus feature pass, or fine-tuning), when it runs,
  then it runs on the molab 32 GB GPU marimo notebook (`MOLAB_M8_URL` / `MOLAB_M8_TOKEN` from
  Infisical `/dev/molab`) unless an insufficiency finding for that leg is recorded first.
- Given the molab notebook, when a leg runs on it, then it is a readable, owner-followable
  surface — cells, intermediate output and figures — not only a batch job.
- Given a recorded insufficiency finding for a leg, when that leg escalates, then it runs on
  Vertex AI under the $300 escalation ceiling, and the ledger row names the finding, the
  evidence and the Vertex cost actually incurred.
- Given the molab notebook, when it is referenced from a tracked file, then only the Infisical
  ref is written — never the literal marimo-pair token, sandbox URL or notebook id from the
  directive.

## Open questions

Carried from the dataset survey, to resolve at /design or in experiment item 1 (none block
the PVR):
- Exact units / log-transform of the TDC `Caco2_Wang` permeability target (test at item 1).
- TDC `Caco2_Wang` (906/910) vs Wang 2016 original (1,272): subset vs re-curation.
- Per-compound Boltz-2 GPU cost on Vertex AI (measured at experiment item 1, gates the full
  pass).
- The exact Boltz-2 output used as the occupancy/affinity feature (a /design modelling choice).
- Vertex AI machine type for the Boltz-2 job (A100 `a2-highgpu-1g` vs a smaller L4 machine —
  a /design cost/throughput choice, bounded by item 1's measured per-compound cost).

## First five things (experiment output)

1. **Measure the loop.** Run the 5-compound sanity case end to end and time each stage;
   measure the Boltz-2 per-compound GPU cost on Vertex AI. (Fixed item 1 — executes and
   measures the bottleneck before any method is chosen.)
2. **Decide the bottleneck.** With that figure, confirm the cache-once-per-compound shrink and
   project the full-corpus Vertex AI cost against the $300 ceiling. (Fixed item 2.)
3. **Unit/log sanity on the target column** (cheapest §3 test; seconds) — resolves the TDC
   units open question before any training.
4. **Feature-signal probe on the sanity case** — correlate each arm's features with the target
   (minutes) — cheapest test of the "Boltz-2 features are informative" hypothesis.
5. **Scaffold-split + leakage assertions** (M6/M7 tests; seconds) before the first scored trial.
