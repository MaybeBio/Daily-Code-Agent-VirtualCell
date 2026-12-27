# PVR — organ-chip-sim: "From Vision to Environment" (full initiative)

This is the **initiative-level PVR** for CONA-231 "From Vision to Environment" (ws CONA-232),
restated at the principal's direction (matthew-mo, CONA-232, 2026-12-24: *"straighten out the PVR
first on the full initiative that was defined, including my original input"*). It supersedes the
narrower *first-environment* PVR approved 2026-12-22 (card 04d5cc6e), which had scoped itself to one
environment and treated the feed-forward generator, the async self-improvement loop and the sandbox
developer interface as out-of-scope / deferred tickets.

**What changed in this revision (framing only — no feasibility fact is reversed):**
- The whole initiative the principal defined is in view: the **environment-construction
  methodology**, the **feed-forward generator**, the **async self-improvement (RSI) loop**, the
  **collaboration of biological language models (BLMs)**, and the **end-to-end sandbox developer
  interface** are part of *this* PVR as the defined program, not out-of-scope add-ons.
- The program is organised as three phases (A → B → C). **Phase A — the first runnable transport
  environment — remains the first buildable piece** and the only one with a committed build plan
  today; Phases B and C are defined here and are **spike-gated** (each proves its riskiest claim
  before it earns a build plan), each opening its own build ticket when gated (approvals row 211 is
  honored at the *build* boundary: one build per ticket; the *definition* spans the initiative).
- "Minimally anchored data" is presented as the **feasibility condition that makes the fully
  autonomous self-improvement loop publishable rather than collapse-prone**, not as a weaker
  substitute for the vision (see Experiment record §2b and `research/blm-env-construction-feasibility.md`).

## Human input

- Requested by: matthew-mo
- Engineering owner: matthew-mo
- 2026-12-22 — **Vision stated by matthew-mo (CONA-231, original input, quoted exactly as written;
  only the leading `/create` command link and link markup are left out):**
  > This is a large initiative & task which the first comprehensive stage is to launch multiple feasibility studies driven by deep data collection & research feasibility analysis on in silico method inspired by biomimic system engineering of the concept "Lab-on-a-chip" where mock, simplified physical systems are built. Carry it out within the lung-chip-sim project (renamed into organ-chip-sim)
  >
  > vision: Now seeking to do the same by creating a viable drug transport model based on synthetic data, & biological simulation models . Start with available data as reference, but derive methodology to build the environment (or world model later, as multi-environment framing) without  data constraints, to be a fully autonomously improve method that ride on the capabilities of BLM (biological language models) of appropriate modalities , such as text-based reasoning model to confine candidates and simulation 3D models for molecular interaction statistics.
  >
  > tools: GXL dataset search & curation, undermind paper research, all publicly available datasets and can be obtained through my institutional email mangyinm@alumni.cmu.edu
  >
  > Success criteria: a strong feasible direction or feed-forward system to create and generate an in-silico environment of a biologically inspired constructed physical environment (such as various Organ-on-chip devices).
  >
  > Why now: strongly leverage available biologically models as tools for environment construction. text-based models such as Bioreason2. Simulation or 3D model such as Boltz in synthesizing affinity data . models that can fit realistically both locally or in freely available GPU compute
  >
  > The packaging vision: create an end-to-end sandbox developer interface for generating an environment from scratch , and ability to carry out async self-improvement through background simulations and use of biological models
  >
  > Constraints: as a solo research project , free tier compute via molab (32GB GPU), modal should be leveraged first by not incurring high bills. Before Vertex GCP is required to complete within feasible timeline . No immediate urgency.

  *Reading notes (CTO, not the principal's words):* "Bioreason2" is read as the BioReason model
  family; "Before Vertex GCP is required to complete within feasible timeline" is read as "molab and
  Modal first; Vertex GCP only if required to complete within a feasible timeline". Both readings are
  assumptions the principal may correct.
- 2026-12-22 — **Principal ruling (CONA-232, PVR card 7ec45195):** *"molab is a 'session' like
  token. Never save to infisical, prompt when stale for renewed credential. All runs should be
  traced & checkpointed (Weave)."* (Approval-log row 3.)
- 2026-12-23 — **Principal reframe (CONA-232, 17:04 UTC, folded into blueprint card b6289b54):**
  evaluate the **EnvOpt** framework (*Closed-Loop Environment Optimization for Agent Post-Training*)
  as a possible foundation for a recursively self-improving environment driven by the collaborative
  use of multiple large biological models; establish the feasibility of **RSI with minimally
  anchored data**; treat organ-on-chip as an **application domain** (continue lung-chip, or pivot to
  another well-documented physical-barrier drug-delivery challenge). Reconciled in
  `workstreams/organ-chip-sim/REFRAME-RSI.md`.
- 2026-12-24 — **Principal direction (CONA-232, 09:15 UTC):** *"Before approving the design (AND),
  straighten out the PVR first on the full initiative that was defined, including my original
  input."* This revision is the response. (Approval-log row 13.)
- Carried forward from chipsim-transport-poc (the direct predecessor, same programme): the board's
  standing envelope — molab-first GPU, Vertex only on a recorded insufficiency finding under a $300
  cap, "a null finding is an accepted publishable outcome."

## Agent assumptions

All tiered per approvals row 31 (T1 outcome-changing, T2 approach, T3 implementation). Each is an
Open question until the principal confirms it at this PVR gate. This revision **surfaces** the
earlier narrowing assumptions (A2, A3) rather than applying them silently, so the principal rules on
them explicitly.

- A1. Found by: experiment (learning) — the brief leaves the method open and the transport leg is a
  trained model; the `ml` lens applies. **T1.** (route: assumed)
- A2. **"Minimally anchored data" is the feasibility condition of the autonomous loop, not a
  replacement of the vision.** Fully-synthetic retraining with no external anchor is proven to
  collapse (Shumailov et al., *Nature* s41586-024-07566-y; Seddik). A small frozen, never-trained-on
  real-data set keeps any self-improvement loop honest. The "fully autonomous / without data
  constraints" vision is **retained as the Phase C objective**, pursued under the minimal-anchor
  discipline. **T1.** Outcome: how the autonomous loop is made feasible, not whether it is pursued.
  (route: assumed — principal confirms at this gate)
- A3. **The initiative is delivered as a phased program (A → B → C), not a single environment.**
  Phase A builds now; Phases B (generator) and C (self-improvement loop) are defined here and are
  spike-gated, each opening its own build ticket when its riskiest claim is proven. This replaces
  the prior PVR's "generator + loop are out of scope." **T1.** Outcome: scope boundary — the whole
  initiative is defined; the build sequence is staged. (route: assumed — principal confirms here)
- A4. "Environment of a biologically-inspired constructed physical system" is realized (Phase A) as
  the five-verb Environment contract (configure/reset/step/observe/score) made to compute a
  transport outcome over the learned surrogate — not literal multi-body molecular dynamics. **T2.**
  (route: assumed)
- A5. "From scratch" means assemble existing open engines/models (surrogate + Boltz-2 + RDKit for
  Phase A; EnvOpt-style builder + the same engines for Phase B), not invent a new simulator. **T2.**
  (route: assumed)
- A6. "GXL dataset search" is read as Google Dataset Search (GXL alone is a graph file format). **T3.**
  (route: assumed)
- A7. Engineering owner is matthew-mo (no separate build lead set). **T3.** (route: assumed)
- A8. The non-LBM baseline is an RDKit physicochemical-descriptor model (cheap, $0). **T2.** (route: assumed)
- A9. **Continue the intestinal-anchored barrier (TDC Caco2_Wang + Pgp), not pivot the domain.** It
  is the best-documented barrier with a clean, frozen, citable real-data anchor — the external
  signal the RSI framing needs; a pivot swaps one anchored surrogate for another of the same
  architecture for no feasibility gain. The intestinal→lung gap is carried as a stated limitation.
  **T1.** (route: assumed — principal may name a pivot domain here instead)
- A10. Vertex dollar figures are agent estimates; the gate approves the ceiling, not the estimate. **T2.**

## Vision

**The initiative.** A methodology and a working toolchain that **construct in-silico environments of
biologically-inspired physical systems** ("lab-on-a-chip" / organ-on-chip devices) and improve them
autonomously, riding on biological language models — text-reasoning BLMs to confine candidates and
3D/affinity simulation models (Boltz-2) for molecular-interaction statistics. The end state the
principal named is an **end-to-end sandbox developer interface**: describe a target barrier/device,
get a runnable environment, and let background simulation + BLM collaboration **self-improve** it,
with a real-data anchor keeping the loop honest. Organ-on-chip is the application domain; drug
transport across a physical barrier is the first concrete system.

**The program (how the full vision is delivered).**

- **Phase A — the first runnable environment (substrate + external anchor; builds now).** A hardened
  five-verb transport Environment: feed it a compound (SMILES) plus barrier/device parameters, and
  it computes a transport outcome (passive permeability, with an efflux signal) over a learned
  surrogate whose feature arms are a cheap RDKit model and the Boltz-2 affinity arm. It reports
  honest within-ensemble uncertainty and is judged every run against a **frozen, never-trained-on
  real-data anchor** (TDC Caco2_Wang + Pgp). It converts the lung pre-print's lesson ("nothing was
  run") into a measured environment, and it is the substrate and the external anchor the later phases
  stand on. A defensible null finding (the biological-model arm does not beat the cheap baseline) is
  an accepted, publishable outcome. **Requirements R1–R7.**
- **Phase B — the feed-forward environment generator (spike-gated follow-on).** From a natural-language
  / target specification, generate a runnable mechanistic environment (an EnvOpt-style Env-Builder +
  an independent acceptance gate proposing new (compound, barrier, panel) specs), reusing the Phase A
  engines. **Requirements R8–R9.** Riskiest claim to falsify first (its spike): a BLM can select
  mechanisms/parameters that compose into a runnable environment matching a held-out reference better
  than a fixed baseline.
- **Phase C — the async self-improvement (RSI) loop (spike-gated follow-on).** A background loop over
  the generator + surrogate (EnvOpt's DataAgent → TrainEval → UpdateContext shape) that optimises the
  **frozen-anchor LBM-vs-baseline delta** — the external metric that keeps it honest — under
  **minimally anchored data**: the frozen anchor is never removed from the loop; synthetic generation
  expands coverage, the anchor bounds drift. **Requirements R10–R11.** Riskiest claim to falsify
  first (its spike): the loop improves a held-out real-data metric across rounds *without* collapse,
  with a learned (not physics) oracle.
- **The packaging surface (developer interface).** The sandbox developer interface the principal
  named is the human surface over Phases A–C: a local marimo-style presentative/control surface in
  the near term (R12, built incrementally as each phase emits numbers), a hosted multi-user UI only
  if and when the program reaches that need (out of scope now).

GRPO policy training from EnvOpt (its element E6) never applies — this program trains no agent
policy; only EnvOpt's traceability + verifier-integrity discipline (E7/E8, already embodied in Phase
A) and its closed-loop *shape* (E1/E3/E4, mapped onto Phases B/C) transfer (see
`research/envopt-adoptable-elements.md`).

## Experiment record

*(Phase A is the experiment this PVR commits to building; the record below is Phase A's. Phases B and
C each get their own experiment record at their spike, written from their riskiest-claim test.)*

### 1. Decompose
- **What must be found & how judged:** whether the environment can emit a transport outcome whose
  held-out accuracy on the frozen anchor (TDC Caco2_Wang scaffold split; Pgp as a binary efflux
  sanity signal) is measurable and honest, and whether the Boltz-2 biological-model arm beats the
  RDKit baseline on that anchor. Judged by held-out regression error (Spearman/RMSE on logPapp) and
  calibration of the reported uncertainty — not by any lung claim.
- **Given:** the chipsim-transport surrogate + feature-arm protocol + frozen eval harness + @stage
  trace/checkpoint seam; the open anchor datasets; the 32 GB molab runner (one Boltz-2 co-fold proven
  to fit at 29.9 GiB / ~230 s). **Free to change:** the surrogate head, the feature representation,
  the env's step/observe/score wiring, the ensemble/uncertainty method, the split.
- **Parts that could cause failure:** (a) the prewired env never emits numbers; (b) the Boltz-2
  affinity *value* ranks close analogues poorly (only its binary binder probability is trustworthy),
  so the LBM arm may not beat the baseline; (c) throughput (~hundreds of co-folds/day/GPU) caps
  affordable Boltz-2 coverage; (d) the anchor is intestinal, so any lung reading is invalid.
- **Smallest sanity case (seconds):** score one held-out compound through configure→reset→step→
  observe→score with the RDKit arm only (no GPU), asserting a finite logPapp and a finite uncertainty
  come back.

### 2. The trial loop and its bottleneck
- **One trial, end to end:** featurize a compound set (RDKit arm: ms/compound; Boltz-2 arm: ~230 s/
  compound, measured on molab), train/refit the surrogate head (seconds–minutes), score the frozen
  anchor (seconds). **The Boltz-2 feature pass is the bottleneck**, by two-to-three orders of
  magnitude.
- **Decision on the bottleneck (made on a measured figure — plan item 2):** default is to **shrink**
  it — cache Boltz-2 features once per compound (content-addressed via the @stage checkpoint seam),
  so the co-fold cost is paid once and every surrogate/ensemble trial reuses it. Dropping the LBM arm
  is the null-result fallback.

### 2b. Feasibility of the autonomous loop (Phase C) under minimal anchoring
A self-improving loop is feasible **only if an external validation anchor stays in the loop**. A loop
trained purely on its own model-generated data has no external truth signal and robustly degrades
(model collapse: Shumailov et al.). The frozen real-data anchor (TDC Caco2_Wang + Pgp) is precisely
that external signal, and EnvOpt itself keeps its signal external (a fixed trainer + held-out private
test). So **"minimally anchored data" is the feasibility condition that makes the recursive loop
publishable rather than collapse-prone** — the principal's "without data constraints / fully
autonomous" goal is reached by keeping a *minimal* frozen anchor in the loop, not by removing all
anchoring. (Sources: `research/envopt-adoptable-elements.md` §5, `research/blm-env-construction-feasibility.md`.)

### 3. Formulation as hypotheses (Phase A)
- **Input & scaling:** SMILES → RDKit descriptors and/or Boltz-2 affinity/binder features.
  *Hypothesis:* these features carry enough signal for passive permeability. *Fails if:* held-out
  error is no better than a mean predictor. *Cheapest test:* RDKit-arm-only surrogate on the anchor
  scaffold split (minutes, no GPU).
- **Output & range:** logPapp (continuous) + a binary efflux signal. *Hypothesis:* a regression head
  + a classifier head suffice. *Cheapest test:* residual + calibration plots.
- **Objective:** regression loss on logPapp with an ensemble for uncertainty. *Hypothesis:* a small
  bagged ensemble gives honest within-ensemble uncertainty (never cross-tissue). *Test:* ensemble
  spread vs held-out error.
- **Difficulty order / held-out:** scaffold split (not random) is "held-out." *Test:* random vs
  scaffold split error.
- **Candidate methods:** RDKit-descriptor regressor (baseline); Boltz-2-feature-augmented regressor
  (LBM arm). Reasoning BLMs (BioReason etc.) are an auxiliary role (biology reasoning/labels, not
  transport values) in Phase A and a candidate generator component in Phase B.
- **Domain reference:** `reference/REFERENCE-LENS-ML.md` (M1–M8) applies, cited by id in the A&D.

### 4. Size, budget and trip-wire (Phase A)
- **Budget: 20 trials. Trip-wire: 40.** When the ledger's running cost passes the trip-wire, work
  stops for a written §1–§3 re-diagnosis before any further experiment. The principal approves these
  at this gate.

### 5. Envelope and ledger
- **Envelope (no ruling):** any §3 choice up to the budget on the molab-first path; expected
  irreversible cloud spend $0. **Outside the envelope (needs a ruling):** escalating a GPU leg off
  molab (requires a measured, ledger-recorded insufficiency finding), any Vertex spend (under the
  $300 cap with halt-and-ask), or starting a Phase B/C build before its spike gates.
- **Ledger:** `workstreams/organ-chip-sim/ledger.md`, one row per finished experiment, unit = trials;
  also the record of record for insufficiency findings.

### First five work items (Phase A; top two fixed)
1. **Measure the loop** on the machine we have (RDKit featurize rate, surrogate refit time, anchor
   score time; confirm the ~230 s Boltz-2 co-fold). 2. **Decide the bottleneck** on that figure
   (confirm shrink-by-caching, re-measure warm). 3. RDKit-arm-only surrogate on the anchor scaffold
   split. 4. Calibration + ensemble-uncertainty check. 5. Boltz-2-feature-augmented surrogate; the
   LBM-vs-baseline delta.

## Goals & success metrics

The initiative is reviewed against these metrics; later scope beyond this program opens a new ticket
(approvals row 211).

1. **Phase A — a runnable environment exists.** The environment emits a transport outcome end-to-end
   through all five verbs on a held-out compound, with a finite prediction and a finite uncertainty (R1, R2).
2. **Phase A — the biological-model arm is measured honestly.** The LBM-vs-baseline delta on the
   frozen anchor's scaffold split is reported with its uncertainty; a positive, null, or negative
   result is each an accepted, recorded outcome (R3, R4).
3. **Phase A — the anchor stays honest.** The frozen held-out set is never trained on, and a leakage
   check proves it (R4, R5).
4. **Phase A — compute stays within the free-tier envelope.** The measured run executes on the
   molab-first path at $0 irreversible spend, Vertex reached only on a ledger-recorded insufficiency
   finding under the $300 cap, molab treated as a session token (R6).
5. **Phase A — no overclaim.** Uncertainty is within-ensemble only and the intestinal→lung gap is
   stated wherever a result is reported (R2, R7).
6. **Phase B — the generator is feasibility-proven before it is built.** A spike shows (or falsifies)
   that a BLM-driven generator produces a runnable environment matching a held-out reference better
   than a fixed baseline; only on a passing spike does Phase B earn a build ticket (R8, R9).
7. **Phase C — the self-improvement loop is feasibility-proven before it is built.** A spike shows
   (or falsifies) that the loop improves the held-out frozen-anchor metric across rounds without
   collapse under minimal anchoring; only on a passing spike does Phase C earn a build ticket (R10, R11).
8. **The developer surface shows the work.** Each phase's inputs, outputs, parameters and the
   anchor metric are inspectable on a local presentative surface as the phase emits numbers (R12).

## Out of scope (YAGNI)

- Wet-lab work or new primary data collection.
- Literal multi-body molecular dynamics as the transport engine.
- Any lung-tissue fidelity claim (the anchor is intestinal; carried as a stated limitation, not a claim).
- A hosted, multi-user, production-grade UI (the near-term surface is a local presentative one; a
  hosted UI opens its own ticket if the program reaches that need).
- Building Phase B or Phase C **before** its spike gate passes (the definition is in scope; the build
  is gated).
- The reasoning-BLM (BioReason) arm as a transport-*value* source in Phase A (it is auxiliary there;
  a generator component in Phase B).

## Constraints

- Solo project; molab 32 GB GPU is the default runner; Modal/Vertex only on a recorded insufficiency
  finding; $300 Vertex cap with halt-and-ask; expected irreversible spend $0.
- Open, citable data only (TDC CC BY 4.0; BindingDB CC BY 4.0 / CC BY-SA 3.0); Boltz-2 is MIT; the
  reasoning-BLM licences (BioReason CC BY-NC-SA, ESM3 restricted) are respected when those models
  enter Phase B.
- A null finding is a publishable outcome; honesty (no fabricated rows, within-ensemble uncertainty
  only) is a hard constraint carried from the predecessor's sealed suite.
- molab is a session-like token (principal ruling): never stored in Infisical; a stale/expired
  session (410) pauses the GPU leg and prompts the owner to renew; all runs are Weave-traced and
  checkpointed (fail-closed with no backend).

## Inputs held / missing

| Input | Kind | Named in | Status | Where held / gate | Needed by |
|---|---|---|---|---|---|
| TDC `Caco2_Wang` (passive permeability) | data | CONA-231 vision; dataset-feasibility.md | held | public, TDC (PyTDC), CC BY 4.0 | R1, R3, R4 |
| TDC `Pgp` efflux flag | data | dataset-feasibility.md | held | public, TDC, CC BY 4.0 | R3, R4 |
| Boltz-2 weights/runtime (affinity arm) | data | CONA-231 ("Boltz"); blm-feasibility.md | held | public, MIT (jwohlwend/boltz) | R3, R8 |
| molab 32 GB GPU runner | environment (session token) | CONA-231 constraints; predecessor PoC | owner-supplied at runtime | session-like token — never in Infisical; owner supplies `MOLAB_M8_TOKEN`/`MOLAB_M8_URL` per run, renews on 410 | R1, R3, R6 |
| W&B `WANDB_API_KEY` (Weave observability) | credential | predecessor R7 | held | Infisical `/dev/AI`, CTO-bindable | R6, R7 |
| Reasoning BLM (BioReason etc.) weights/runtime | data | CONA-231 ("text-based reasoning model") | deferred to Phase B | public; licence respected at Phase B spike | R8 |
| BindingDB (richer affinity, optional) | data | dataset-feasibility.md | held | public, CC BY 4.0 / BY-SA 3.0 | — |

The molab credential is a **session-like token, not a stored secret** (principal ruling, 2026-12-22):
the owner supplies a fresh token per GPU run; a stale/expired session (410) pauses the leg and prompts
for renewal. It is the only input gate, and it is an operational prompt at run time, not a PVR-approval
blocker. No depended-on row is `missing` or `owner-only` without a gate.

## Requirements

### R1: Environment computes a transport outcome
Story: As a researcher, I want to configure the environment with a compound and barrier parameters and get a transport prediction back, so that I have a runnable in-silico chip environment rather than a prewired stub.
Acceptance:
- Given a compound SMILES and a valid barrier/device config, when I call configure then reset then step then observe, then the environment returns a finite passive-permeability prediction (logPapp).
- Given the same call, when I call observe, then a finite within-ensemble uncertainty accompanies the prediction.
- Given a malformed SMILES, when I configure, then the environment raises a typed error and emits no prediction.

### R2: Honest, bounded uncertainty and stated tissue gap
Story: As a reviewer, I want every reported outcome to carry within-ensemble uncertainty and an explicit intestinal→lung limitation, so that no result overclaims fidelity.
Acceptance:
- Given a scored prediction, when I read score output, then it reports an uncertainty derived only from the ensemble spread, never a cross-tissue term.
- Given any result surface (score output, report, figure), when it is produced, then it carries the stated limitation that the anchor is intestinal and does not transfer to lung except as a passive-permeability prior.

### R3: LBM-vs-baseline delta on the frozen anchor
Story: As a researcher, I want the Boltz-2 affinity arm compared against the RDKit baseline on a held-out scaffold split, so that I learn whether the biological model adds transport signal.
Acceptance:
- Given the frozen anchor scaffold split, when both arms are scored, then the environment reports each arm's held-out error and the delta with its uncertainty.
- Given a run where the LBM arm does not beat the baseline, when the result is recorded, then it is accepted as a valid null/negative finding (no failure state, no fabrication).

### R4: Frozen never-trained-on anchor
Story: As a reviewer, I want the held-out anchor to be frozen and provably never trained on, so that the reported accuracy is honest.
Acceptance:
- Given the sealed allocation, when training runs, then no record in the frozen anchor appears in any training or calibration bucket.
- Given a completed run, when a leakage check runs, then it passes (the frozen anchor's records are disjoint from all trained-on records) or the run is rejected.

### R5: Deterministic replay
Story: As a reviewer, I want the same config and seed to reproduce the same scores, so that results are auditable.
Acceptance:
- Given a fixed config and seed, when the scoring run is repeated, then it reproduces the same scores exactly.

### R6: molab-first, $0-expected compute with recorded escalation; session-token at runtime
Story: As the owner, I want every GPU leg to run on the free molab runner by default and escalate only on a measured insufficiency, so that I incur no surprise bills — and the molab token treated as a session credential I supply and renew, never a stored secret.
Acceptance:
- Given a GPU leg that fits molab, when it runs, then it runs on molab and records $0 irreversible spend.
- Given a GPU leg that does not fit/finish/avail on molab, when it escalates, then a ledger insufficiency row exists before any Vertex spend, and spend halts and asks at the $300 cap.
- Given the molab token is absent, stale or expired (a 410), when a GPU leg starts or fails on it, then the run pauses and prompts the owner for a renewed token; the token is never written to or read from Infisical.

### R7: Observability and checkpointed runs
Story: As the owner, I want every run traced and checkpointed so I can follow along and resume, so that no run is unobserved and a long feature pass is not lost.
Acceptance:
- Given any run (scoring, training/refit, or feature-arm pass), when it executes, then each pipeline stage emits a W&B Weave trace and a content-addressed checkpoint that a re-run reuses.
- Given a run with no reachable Weave backend, when it starts, then it fails closed rather than proceeding untraced.

### R8: Feed-forward generator — feasibility proven before build (Phase B, spike-gated)
Story: As the principal, I want the environment generator's riskiest claim falsified or confirmed by a bounded spike before it earns a build plan, so that I commit build effort only to a feasible generator.
Acceptance:
- Given a target/NL specification and a held-out reference environment, when the spike runs, then it reports whether a BLM-driven generator composes a runnable environment matching the reference better than a fixed baseline, with the metric and its uncertainty.
- Given the spike result, when it is recorded, then a passing spike opens a Phase B build ticket with its own A&D, and a failing spike is an accepted recorded outcome that does not open a build (no fabrication).

### R9: Generator reuses the Phase A engines and anchor (Phase B)
Story: As a researcher, I want the generator to produce environments of the same five-verb, anchor-judged shape as Phase A, so that generated environments are honest and comparable by construction.
Acceptance:
- Given a generated environment, when it is instantiated, then it exposes the five verbs and is scored against a frozen never-trained-on anchor with within-ensemble uncertainty, exactly as R1–R5 require.

### R10: Async self-improvement loop — feasibility proven before build (Phase C, spike-gated)
Story: As the principal, I want the self-improvement loop's riskiest claim falsified or confirmed by a bounded spike before it earns a build plan, so that I commit build effort only to a loop that improves without collapse.
Acceptance:
- Given the generator + surrogate and a frozen anchor kept in the loop, when the spike runs rounds of synthetic expansion, then it reports whether the held-out frozen-anchor metric improves across rounds without collapse, with a learned (not physics) oracle.
- Given the spike result, when it is recorded, then a passing spike opens a Phase C build ticket with its own A&D, and a failing/collapsing spike is an accepted recorded outcome that does not open a build.

### R11: Minimal anchoring is enforced in the loop (Phase C)
Story: As a reviewer, I want the frozen anchor to remain in the loop and bound drift, so that the autonomous loop stays honest rather than collapsing on its own output.
Acceptance:
- Given any loop round, when it trains or evaluates, then the frozen anchor is never removed from the evaluation signal and never entered into any training/calibration bucket, and a leakage + drift check runs each round or the round is rejected.

### R12: The developer surface shows the work
Story: As the principal, I want each phase's inputs, outputs, parameters and the anchor metric inspectable on a local surface, so that the sandbox developer interface grows with the program and the work is demonstrable.
Acceptance:
- Given a completed Phase A run, when I open the local presentative surface, then it shows the environment's inputs, the prediction with its uncertainty, and the LBM-vs-baseline anchor metric.
- Given a later phase emits numbers, when the surface is updated, then it adds that phase's inputs/outputs/parameters without requiring a hosted multi-user deployment.

## Open questions

- Q1 (confirm A2 + A9, **T1**): accept the full-initiative framing — the autonomous/"without data
  constraints" vision retained as the Phase C objective pursued under *minimal anchoring*, on the
  intestinal-anchored barrier (continue, not pivot)? Recommended: **accept** (fully data-free RSI is
  proven to collapse; the barrier is the best-documented clean anchor). To pivot, name the domain.
- Q2 (confirm A3, **T1**): accept delivering the initiative as the phased program A → B → C, with
  Phase A building now and Phases B/C defined-here-but-spike-gated (each opening its own build
  ticket)? Recommended: **accept**.
- Q3 (confirm A4/A5, **T2**): accept Phase A realized as the five-verb environment over the
  assembled surrogate + Boltz-2 + RDKit engines (not literal MD, not a new simulator)? Recommended: **accept**.
- Q4 (confirm A6, **T3**): "GXL dataset search" = Google Dataset Search? Recommended: **yes**.
- Q5 (confirm A7): engineering owner matthew-mo? Recommended: **yes**.
- Q6 (input gate — resolved by principal ruling 2026-12-22): molab is a session-like token; no vault
  gate at PVR time. No PVR-blocking answer needed.
