# A&D — organ-chip-sim (first environment): Architecture & Design

Built from the **re-approved full-initiative PVR** (`PVR.md`, "From Vision to Environment",
approval log rows 13 and 14 — reopened at principal direction and re-approved 2026-12-24,
interaction `1b6972bb` on CONA-232) and the principal ruling on molab/Weave (approval log row 3).
It supersedes the narrower first-environment PVR (row 4, card `04d5cc6e`, 2026-12-22) that this
document originally cited.

**This A&D designs Phase A only** — the first runnable transport Environment, **R1–R7**. The
re-approved PVR frames the initiative as a three-phase program: Phase B (feed-forward generator,
R8–R9) and Phase C (async self-improvement loop, R10–R11) are **defined** program phases, each
spike-gated with its own build ticket and its own A&D on a passing spike (no design here); R12 (the
developer surface) is built incrementally and its Phase A slice is the local surface of §9. This is
the *how* for the PVR's *what/why* for Phase A; it does not renegotiate the envelope or R1–R7. Scope
is closed under approvals row 211: a build per ticket, so Phases B/C open their own build tickets at
their spikes.

**Class: refine.** `FOUND BY: experiment (learning)` (`SELECTION.md`); the `ml` lens is set
(`.claude/workstreams/organ-chip-sim/context.json`, approval rows 1–2). This workstream refines
the **landed, tested** `chipsim-transport` engine (predecessor `chipsim-transport-poc`,
`workstreams/chipsim-transport-poc/A-and-D.md`) into the first **runnable five-verb
Environment**. Where this document reuses the predecessor's design it cites the seam by id
(S1–S9, `research/internal-seams.md`) rather than re-specifying it.

**Status:** drafted by the Worktree Agent at `/design`, CONA-240. Plan-valid against R1–R7 (the
coverage table §0.3 is the check). Where this document *decides* a PVR open question or refines a
PVR assumption it says so and shows the measurement behind the decision.

**Revision (2026-12-23, board change-request).** The blueprint board returned the CONA-240 card
(b6289b54 on CONA-232) asking to check the **EnvOpt** framework for elements the first environment
can adopt as a foundation. The Researcher answered it (`research/envopt-adoptable-elements.md`,
CONA-261). This revision records the answer as **§A6** and **D-6**, and adopts the one cheap new
EnvOpt element — a do-nothing/known-good verifier-sanity pair (§6) — leaving R1–R7 and the build
plan otherwise unchanged. EnvOpt corroborates the existing integrity spine and reopens no scope.

**Program framing (2026-12-23 reframe, accepted blueprint).** This first environment is the
**Phase-A substrate and external anchor** of a self-improving *("minimally anchored data")*
program. The frozen real-data anchor (TDC `Caco2_Wang` passive permeability + Pgp efflux) **stays
in the loop**: a self-improving loop with no real-data anchor is ruled out on feasibility (model
collapse), so the frozen anchor is the external truth signal that keeps a later loop honest rather
than collapse-prone. The **environment generator** and the **async self-improvement loop** are the
program's **Phase B (generator, R8–R9) and Phase C (self-improvement loop, R10–R11)** respectively —
each a **defined** program phase in the re-approved PVR (PVR assumption A3), **spike-gated, its build
not started**, each opening its own build ticket and A&D on a passing spike. **Nothing in this design
builds them**; this framing adds context only and changes no Phase-A requirement, task or success
criterion, and reopens no scope (approvals row 211). Source: the re-approved full-initiative PVR
(`PVR.md`; approval-log rows 13–14) and the CTO reconciliation
`workstreams/organ-chip-sim/REFRAME-RSI.md`; the RSI reframe and the reframed-blueprint acceptance are
approval-log rows 11 and 12.

---

## §0 — What this document settles

### 0.1 Measurements taken before designing (code-state, not assumptions)

`/design` opened by measuring the state of the code the PVR names, because two of those readings
change the design. Each was read in this session against the landed sources
(`projects/chipsim-transport/`, `projects/lung-on-chipsim/chipsim/sandbox/env.py`).

| # | Question (from the PVR / its open items) | Measured result | Consequence for the design |
|---|---|---|---|
| N-1 | Does `projects/lung-on-chipsim/chipsim/sandbox/env.py` (the prewired env the *prior* first-environment PVR named) already draft the five verbs `configure/reset/step/observe/score` over the surrogate? | **No.** The file is `LungMembraneEnv(Environment[...])` written to the **aviary** contract (`reset`/`step`/`export_frame` + four tool methods), has **no `score` verb** (reward is hardwired `0.0`, by design), its outcome tool `predict_exposure` **raises `NotImplementedError`** in the ready branch, it carries `ENV_VERSION="0.1.0-prewired"`, and it **does not import `chipsim_transport`** (zero grep hits). Its "Wire `chipsim.transport` here" refers to lung's *own* ODE package, not the surrogate pipeline. | The re-approved PVR A4 states the Phase-A realization as the five-verb contract over the learned surrogate directly — so this design **implements** A4; the prewired stub N-1 measured is not that contract. The five-verb Environment is **net-new** and built as a thin façade over the landed `chipsim-transport` pipeline, **not** by resurrecting the aviary stub. Decision D-1, §0.2. |
| N-2 | Does the surrogate emit a within-ensemble uncertainty today (R2)? | **No.** `SurrogatePrediction` is two scalars (`log_papp`, `efflux_propensity`); `TrainedSurrogate.predict` returns one point estimate per head. The only spread that exists is the eval harness's **across-seed** SD (`ArmScore.spread`, `np.std(ddof=1)`), which resamples the scaffold split per seed — a different quantity, used for the R3 delta. | Within-ensemble predictive uncertainty is net-new (D-2). Two distinct uncertainties are kept separate throughout: **(U1)** per-prediction within-ensemble SD at a fixed fold (R2), **(U2)** the existing across-seed delta spread (R3). |
| N-3 | Does `runners/molab.py` already treat a stale session as the principal's ruling (row 3) requires? | **Partly.** `probe()` classifies `410 → TERMINATED` ("credential problem, do not escalate"), `>=500 → DOWN` (the only finding-justifying state), and never leaks the token (`test_probe_never_leaks_the_token`). But `run()` on a terminated runner **raises `RunnerError`**; there is no owner-renewal-prompt path, and the predecessor sourced the token from Infisical `/dev/molab`. | The 410-is-not-a-finding mechanism is reused unchanged. The refine adds a **pause-and-prompt-owner** seam (D-3) and removes the Infisical source: the token is an owner-supplied **session** credential (row 3), never stored. |
| N-4 | Is the `@stage` trace+checkpoint seam fail-closed without a Weave backend (R7)? | **Yes.** `obs/weave.py:init_tracing` raises `TracingError` if `WANDB_API_KEY` is unset, if `weave` is unimportable, or if `weave.init` throws ("Refusing to run untraced"); it never degrades to an untraced run (`test_missing_credential_fails_loud`, `test_unreachable_backend_fails_loud`). | R7's fail-closed behaviour is inherited. The refine's only R7 work is to put **every** verb that does real work under `@stage` so *every run* — scoring included — traces and checkpoints, and to target a new Weave project `organ-chip-sim` (§8). |

The things the PVR deliberately left to **experiment time** — the per-compound Boltz-2 GPU
cost/VRAM and the machine type if a leg escalates — are **not** measured here: they need a live
GPU and are the plan's experiment items 1–2 (Phase 5), exactly as the PVR directs. Design-time
measurement is of the code state (N-1…N-4). The data/stack measurements (`Caco2_Wang` is
already log10 Papp; `pgp_broccatelli` is the efflux loader; the pinned `rdkit==2023.9.6`
scaffold counts) are inherited from the predecessor A&D (M-1…M-6) and are encoded in the landed
`corpus/units.py`, `configs/`, and `pyproject.toml` pins; this refine does not disturb them.

### 0.2 Modelling decisions this A&D makes (the PVR delegated the *how* to `/design`)

- **D-1 — The Environment is a five-verb façade over the landed pipeline** (§2, §3). A new
  `chipsim_transport.env` subpackage exposes `configure / reset / step / observe / score`,
  each delegating to the existing `pipeline`, `TransportSurrogate`, `sandbox.simulate` and
  `EvalHarness`. It is built **in the `chipsim-transport` module**, not a new module and not the
  aviary `LungMembraneEnv`. **By: Agent · assumed. Tier: T2 (approach).** **Outcome:** which code
  the environment is realized in; R1's behaviour (a transport outcome through the five verbs) is
  unchanged. **Rationale:** the engine is clean, tested and landed; the aviary stub has no
  `score`, no surrogate wiring, and carries an unrelated RL/0.0-reward framing and a cross-project
  dependency (N-1). The re-approved PVR A4 states this five-verb-over-surrogate realization; D-1
  additionally chooses to build it **net-new** over the landed pipeline rather than resurrect the
  prewired stub → carried as **Q1** for the blueprint gate.
- **D-2 — Within-ensemble uncertainty is a K-member *bagged* surrogate ensemble** (§5.1). `observe()`
  and `score()` report the mean prediction and the **between-member SD** over `K` surrogates, where
  each member is fit on an **independent bootstrap resample of the train fold** and the GBT members
  additionally set `subsample < 1.0` (and random `max_features`) so the per-member seed is
  load-bearing. Reported strictly as *within-ensemble structural variance*, never "the epistemic
  uncertainty" (`internal-seams.md` limitation 4; lung A&D §2D). **By: Agent · assumed. Tier: T2.**
  **Outcome:** the form of the honest uncertainty R2 requires. **Rationale:** a *bagged* deep ensemble
  is the simplest honest reading of "within-ensemble spread" that actually produces non-zero spread
  on these estimators. **A plain seed-only ensemble over the inherited estimators produces
  identically-zero SD** (both reviewers confirmed empirically: `GradientBoosting*` at sklearn
  defaults `subsample=1.0`/`max_features=None`, and `Ridge`/`LogisticRegression`, are deterministic
  in `random_state`), so the seed must perturb the training *data* (bootstrap) and/or the GBT's
  stochastic hyperparameters — this is a deliberate refinement of D-5 for the ensemble members only.
  Alternatives (quantile/NGBoost, conformal) rejected in §5.1.
- **D-3 — The molab session token pauses-and-prompts on staleness** (§7). A 410/stale session
  pauses the GPU leg and emits an **owner-renewal prompt** (a typed outcome, surfaced on the run
  issue), never a Vertex escalation and never an Infisical read/write. **By: Human** (principal
  ruling, approval row 3). **No tier** (a person decided it). The LBM arm then reports
  `UNAVAILABLE` and the environment still runs on the RDKit arm (CPU).
- **D-4 — Every verb that does work runs under `@stage`** (§8). So R7's trace and its
  checkpoint/resume cover *every* run including a pure-CPU `score()`, fail-closed. **By: Agent ·
  delegated** (authority: PVR R7 "any run … each pipeline stage emits a Weave trace"). **Tier: T3.**
- **D-5 — The transporter panel, surrogate class, and sandbox physics are inherited from the
  predecessor** (D-1/D-2/D-3 there: ABCB1-anchored panel `configs/panel.yaml`; GBT primary + linear
  control; two-compartment Transwell ODE). **By: Agent · delegated** (authority: the landed, tested
  engine). **Tier: T3.** *Exception:* the ensemble members (D-2) add bootstrap resampling and GBT
  `subsample`/`max_features`, which `TransportSurrogate.fit` / `_new_estimator` must accept as
  parameters — the only change to the inherited surrogate.
- **D-6 — EnvOpt's foundation for the first environment is its traceability + verifier-integrity
  discipline, already embodied; its loop machinery is the PVR's Phases B and C (defined, spike-gated, build not started)** (§A6, from
  the CONA-261 research `research/envopt-adoptable-elements.md`, answering the board's change-request
  on the blueprint card). The only *new* adoption is EnvOpt's cheapest verifier check — a
  do-nothing/known-good output-range sanity pair sealed in §6 — at ~nil cost and with no agent-written
  biological number (§A3). **By: Agent · assumed** (a design reading of the unratified research (CONA-261), carried
  to the blueprint review). **Tier: T2 (approach).** **Outcome:** what, if anything, EnvOpt adds to the
  first environment. **Rationale:** EnvOpt is an RL agent-post-training system; its "environment" (an
  executable task+verifier) is a different object from this project's scientific world model, so only
  its discipline elements transfer, and those are already the design's integrity spine (§6, §8,
  §A3–§A5). The generator/self-improvement loop (EnvOpt E1/E3-builder/E4/E2) maps onto the PVR's
  Phases B and C (defined, spike-gated, build not started); EnvOpt E5 (learnable-task ratio) and E3-acceptance-gate
  are spirit-already-present (§A6), not Phase B/C machinery; GRPO policy training (E6) never applies. Reopens no scope
  (approvals row 211).

### 0.3 Requirement coverage (the plan-validity check)

| Req | Where it is designed | How it is proven |
|---|---|---|
| R1 env computes a transport outcome through the five verbs; typed error on malformed SMILES | §2, §3 | sealed: 5-verb end-to-end sanity case returns a finite logPapp + finite uncertainty; a malformed SMILES raises a typed error and emits no prediction |
| R2 honest within-ensemble uncertainty; stated intestinal→lung gap on every result surface | §5.1 (U1), §2, §10 | sealed: `observe`/`score` carry a finite between-member SD derived only from the ensemble; the limitation string is present on every result surface or the renderer raises |
| R3 LBM-vs-baseline delta on the frozen anchor scaffold split, with uncertainty; null is valid | §6 (reused S4) | sealed: `EvalHarness` emits a `Delta` with spread and a `positive\|null\|negative` verdict; a null renders as a result |
| R4 frozen never-trained-on anchor + leakage check | §5, §6, §A5 (M6/M7), §A6 | sealed: `Scaler.fit` has no held-out path; scaffold disjointness asserted at split and re-asserted at score time; a corrupted split raises; the EnvOpt-style do-nothing floor + known-good output-range band bound the result (§6) |
| R5 deterministic replay (same config+seed → same scores exactly) | §2.3, §5.1 | sealed: a repeated `configure→…→score` at a fixed config+seed reproduces the scores exactly |
| R6 molab-first, $0-expected, recorded escalation; session token at runtime, never Infisical | §7 (reused S2 + D-3) | sealed: policy default is molab for every leg; `VertexRunner` unconstructible without a ledger finding; a 410 pauses and prompts, writes no finding, reads no Infisical; spend guard halts at the cap |
| R7 every run Weave-traced + checkpointed; fail-closed with no backend | §8, §A4 (reused S1) | sealed: each verb is a `@stage`; an unreachable/credential-less backend raises; a resumed run reuses checkpoints and re-issues no paid call |
| R8 feed-forward generator — feasibility proven before build (**PVR Phase B, spike-gated**) | **no design here** — a defined program phase; opens its own build ticket and its own A&D on a passing spike | the Phase B feasibility spike **PLAN B1.1** (no design in this A&D); the riskiest-claim test is written there |
| R9 generator reuses the Phase A engines + anchor (**PVR Phase B**) | **no design here** (Phase B) — Phase A **leaves in place** the five-verb Environment contract (§2, §3) and the frozen-anchor-judged scoring (§6) a generated environment must reuse by construction | **PLAN B1.1** (the spike's generated env exposes the five verbs and is anchor-judged); fully in the Phase B build/A&D |
| R10 async self-improvement loop — feasibility proven before build (**PVR Phase C, spike-gated**) | **no design here** — a defined program phase; opens its own build ticket and its own A&D on a passing spike | the Phase C feasibility spike **PLAN C1.1** (no design in this A&D); the riskiest-claim test is written there |
| R11 minimal anchoring enforced in the loop (**PVR Phase C**) | **no design here** (Phase C) — Phase A **leaves in place** the §A6 **anchor fence** (the frozen anchor is a *reported* external check only, never a feedback or selection target the loop optimizes against) the loop must honor | **PLAN C1.1** (the spike enforces the §A6 fence + a per-round leakage/drift check); fully in the Phase C build/A&D |
| R12 the developer surface shows the work (**Phase A slice**) | §9 — the local marimo surface shows the environment's **inputs** (compound, barrier/dose), the **prediction with its within-ensemble uncertainty** (U1), and the **LBM-vs-baseline anchor metric** (the anchor `Delta`, recorded `UNAVAILABLE` until the Phase-5 GPU pass) | P4.1 (plan): the notebook renders inputs + U1 + the on-demand anchor-delta surface end-to-end on the fallback arm; a module test asserts it is a scoring-free view of the library (S7) |

R1–R7 are Phase A's requirements and each maps to at least one sealed invariant written from §2;
§0.3 is the coverage contract `/to-issue` and `test-author` build against. R8–R11 are **not designed
or sealed in this A&D** — they are the re-approved PVR's Phases B and C, each spike-gated with its own
A&D and sealed suite on a passing spike; this table records only what Phase A **leaves in place** for
them (R9: the five-verb shape + anchor-judged scoring; R11: the §A6 anchor fence). R12's **Phase A
slice** is met by §9 and proven by the plan's P4.1 notebook test (not a sealed invariant); R12's later
slices grow with Phases B/C.

---

## Part I — Architecture (Spec)

### §A1 · The environment is a verb-shaped view of the landed DAG

The predecessor's spine (S1, S6) is a checkpointed, traced DAG
`ingest → split → features → surrogate → sandbox → eval → report`. The first Environment does
**not** replace that DAG; it exposes a **verb-shaped view** of it for one compound at a time:

```
configure(θ)         -> builds EnvConfig (barrier, panel, surrogate, seed, K)      [no compute]
reset(smiles, dose)  -> validate SMILES; featurize (arms); fit/load K-ensemble;    @stage
                        emit mean Papp + efflux + within-ensemble SD (U1)
step(dt)             -> advance the two-compartment ODE one dt over the surrogate   @stage
observe()            -> current concentrations + prediction + U1 + limitation       [pure read]
score()              -> transport-outcome summary (+ U1) and, when asked for the     @stage
                        anchor delta, the frozen-anchor held-out result (U2) (S4)
```

`configure` and `observe` are pure (no trace, no spend). `reset`, `step` and `score` do real
work and are each a `@stage` (D-4), so every run that computes anything is traced and
checkpointed, fail-closed (§8). The DAG's content-addressed keys (S1) make R7's "resume reuses
only genuinely-unchanged work, and a paid call is never re-issued" true by construction; the
environment inherits that unchanged.

### §A2 · Two uncertainties, never conflated

R2 and R3 ask for different uncertainties and the design keeps them structurally separate:

- **U1 — within-ensemble, per prediction (R2).** The SD across `K` surrogate members, each fit on
  an **independent bootstrap resample of the train fold** with stochastic GBT hyperparameters (D-2),
  so the spread is genuinely non-zero. It answers "how much do equally-valid models of this corpus
  disagree about *this* compound?" It is reported by `observe`/`score` and is labelled
  *within-ensemble structural variance*, never "the epistemic uncertainty".
- **U2 — across-seed delta spread (R3).** The existing `ArmScore.spread` / `Delta.spread`, where
  **each seed resamples the scaffold split** (predecessor §6.2/AM-6). It answers "is the LBM-vs-
  baseline improvement larger than the sampling noise of the whole pipeline?" It calibrates the
  pre-registered null bar (S4) and is **unchanged** by this refine.

Substituting one for the other is a methodology defect; the sealed suite asserts that `observe`'s
uncertainty comes from the ensemble members (U1) and that the `Delta` spread comes from the seeds
(U2).

### §A3 · The integrity spine is inherited, and the refine adds no new hazard

The standing constraints (no agent-written biological number; `cited`/`derived`/`assumed` on every
filled row, S8; no DrugBank record content, ruling #120) are inherited unchanged from the
predecessor §A3. The predecessor's one new hazard — synthetic LBM features reaching a result — is
already closed in the landed code: `FeatureBlock` carries an immutable `synthetic: bool`,
`EvalHarness.score()` raises on it, the report writer raises on it, and the LBM arm returns
`UNAVAILABLE` (never fabricates) with no runner. **This refine creates no new biological-number
path:** the environment produces numbers only by calling the trained surrogate over real or
`UNAVAILABLE` feature blocks; `reset`/`score` raise on a synthetic block exactly as `score()`
does. Panel sequences remain fetched-with-provenance, never typed (S8, `configs/panel.yaml`).

### §A4 · Observability and resumability are one decorator (reused S1)

R7 (trace) and checkpoint/resume are one seam, `@stage` (`obs/stage.py`). Fail-loud is the rule:
a run that cannot trace stops (N-4), because a silent-drop makes the owner's live view quietly
wrong. The refine's only addition is scope: `score()` (pure CPU) is also a `@stage`, so an anchor
scoring run is traced like a feature pass — the PVR's "any run (scoring, training/refit, or
feature-arm pass)" (R7).

### §A5 · The ml lens (M6–M8) as executable invariants (reused §A5)

M1–M5 are RL-policy checks and do not apply (this is supervised; `reviewer-ml` prints "no learning
code in scope" for them, `REFERENCE-LENS-ML.md`). M6–M8 apply and are inherited as the landed
harness's self-checks, extended to the ensemble:

- **M6 normalization** — the scaler is fit inside the training fold only; `Scaler.fit(train)`
  returns a `FittedScaler` with no `fit` path. **Every ensemble member (D-2) uses a `FittedScaler`
  fit on the train fold only** — K members cannot smuggle a held-out fit.
- **M7 leakage** — scaffold disjointness asserted at split time *and* re-asserted at score time;
  the Boltz-2 cache key is the compound, never the fold (S3/S4). Model selection reads validation
  only (`TrainedSurrogate.select_on` raises off-val).
- **M8 seeds** — `EvalHarness.score()` raises below 5 seeds (`MIN_SEEDS=5`); every emitted delta
  (U2) carries mean and spread. (U1's ensemble size `K` is independent of the eval seed count and
  is config, §5.1.)

### §A6 · EnvOpt framework — what the first environment adopts (board change-request, CONA-261)

The blueprint board returned the CONA-240 card (b6289b54 on CONA-232, 2026-12-23) with one
change-request: check the **EnvOpt** framework (*Closed-Loop Environment Optimization for Agent
Post-Training*, arXiv 2611.41901) for elements the first environment can adopt as a foundation. The
Researcher answered it in `research/envopt-adoptable-elements.md` (CONA-261, an **unratified**
knowledge doc). This is the A&D's reading of that answer (D-6).

**EnvOpt's two durable, domain-transferable ideas are traceability and verifier-integrity — and
this design already embodies both.** EnvOpt is an *RL agent-post-training* system whose
"environment" is an executable task+verifier producing a GRPO reward for a tool-using LLM;
organ-chip-sim's "environment" is a hand-built scientific **world model** — a five-verb transport
simulator. They are different kinds of object, so only EnvOpt's *discipline* elements transfer, and
those are the integrity spine this design already carries (§6, §8, §A3–§A5). EnvOpt therefore
**corroborates and sharpens the existing design; it adds no new first-environment scope.**

| EnvOpt element | organ-chip-sim verdict |
|---|---|
| **E7** verifier integrity (leaky-verifier checks; the test split is never fed back; replay must not move the reward) | **adopt now — already built.** Frozen never-trained-on anchor + leakage re-assertion at split *and* score (R4, §A5 M6/M7), hash-stamped pre-registered null bar refusing a moved bar (§6), exact deterministic replay (R5), synthetic-feature refusal (§A3). *New this revision:* an EnvOpt-style do-nothing/known-good sanity pair (§6). |
| **E8** traceability (every environment tied to the outcome it produced) | **adopt now — already built.** Every work-doing verb is a fail-closed `@stage`, content-addressed over `(stage, code, config, input)`, every outcome carrying `seed`+`config_digest` (R7, §8). |
| **E3**-acceptance-gate (independent reviewer accepts/freezes an environment) · **E5** learnable-task ratio (the environment must produce a discriminating, non-degenerate signal) | **spirit already present — no new build.** The acceptance-gate discipline is the existing quality gate: the sealed challenge suite authored independently of the implementation (§1 `tests/sealed/organ-chip-sim/`) with `reviewer-ml` on the roster, and "freeze once accepted" = the frozen anchor (R4). E5's "discriminating signal" is already enforced by the `log_papp_sd > 0` non-degeneracy seal (§2.4, K-3b) and the null-bar delta that must discriminate (§6). No RL reward, so no literal LTR. |
| **E1** closed loop · **E3-builder** (Env Builder / automated generator) · **E4** target-conditioned refinement · **E2** behavioral map | **Phases B and C (defined, spike-gated) — not built here.** These are the machinery of a closed self-improvement loop that *generates and evolves* environments; they map onto the re-approved PVR's Phase B environment generator (R8–R9) + Phase C async self-improvement loop (R10–R11), each a defined, spike-gated program phase (§12 Phase-5 is single-pass execution, not a loop). E2 only becomes meaningful once that loop produces trajectories to map. Out of this Phase-A A&D's scope. |
| **E6** GRPO policy training / reward-from-verifier trainer | **n/a.** organ-chip-sim trains no agent or policy; it is a supervised surrogate + two-compartment ODE simulator (§5). |

**The one element adopted new** is EnvOpt's cheapest verifier check (E7): the do-nothing/known-good
output-range sanity pair sealed in §6. It is a Phase-0 sealed invariant at ~nil cost, introduces no
agent-written biological number (§A3: the floor is structural; the band is the existing
`corpus/units.py` `assert_log_papp_units` range, `cited`), and is the only part of EnvOpt not
already present. The honest statement for the blueprint: organ-chip-sim adopts EnvOpt's
**traceability and verifier-integrity principles** (already embodied, now with one extra cheap
sanity check), and EnvOpt's **closed-loop generator/self-improvement machinery maps onto the PVR's
Phases B and C (defined, spike-gated, build not started)** — so the board's EnvOpt question is
answered without reopening scope. A genuine EnvOpt-style self-improvement *showcase* (a round that
measurably improves the held-out frozen-anchor metric under traceability) stays feasible only with the
frozen anchor kept in the loop as the external truth signal (`research/blm-env-construction-feasibility.md`),
and is the content of Phase C (R10–R11), spike-gated. **Fence (Phase C, R11) — what Phase A leaves in
place for that loop:** the frozen anchor may be a *reported*
external check only — never a feedback or selection target the loop optimizes against. Concretely,
each round's change must be **proposed and accepted by a criterion independent of the anchor** (e.g.
a validation split), and the anchor read **once per round as a held-out report**, never used to
rank, accept or reject rounds — otherwise "a round that improved the held-out metric" is itself
selection-on-held-out. Selecting or tuning against the held-out anchor (including using it to choose
which round to keep) is M7 selection-on-held-out and would burn its never-trained-on status (R4,
§A5 M7), which is the very integrity the showcase relies on.

---

## Part II — Construction (Design)

### §1 · Repository layout (what this refine adds)

New code lives under the existing module `projects/chipsim-transport/chipsim_transport/`:

```
chipsim_transport/
  env/
    __init__.py
    config.py        # EnvConfig (barrier, panel, surrogate, seed, K) — provenance-tagged
    environment.py   # TransportEnv: configure/reset/step/observe/score
    state.py         # EpisodeState (compound, dose, trajectory, prediction, U1)
    outcome.py       # TransportOutcome, EnsemblePrediction, TokenRenewalRequired (typed)
  surrogate/
    ensemble.py      # SurrogateEnsemble: K TransportSurrogate, mean + between-member SD (U1)
configs/
  env.yaml           # K, dose default, duration/dt defaults, limitation string, weave project
tests/               # module unit tests (non-sealed), per task
```

The sealed challenge suite lives at the repo root, one dir per workstream (CONA-171):
`tests/sealed/organ-chip-sim/`, authored by `test-author` from the A&D spec (§2 plus the sealed
invariants of §2.4/§5.2/§6/§A6/§A3/§A5), never the implementation. The surrogate, feature,
eval, runner, obs, provenance and report modules are **reused unchanged**; only `surrogate/
ensemble.py` and the `env/` subpackage are added, plus the molab pause-prompt seam (§7).

### §2 · The interface contract (what test-author writes against)

> This section is the normative interface contract; together with the sealed invariants named in
> §2.4/§5.2/§6/§A6/§A3/§A5 it is complete enough to author the sealed suite from, with no access to the
> implementation. Types reuse the
> landed engine's types by name (`CompoundRecord`, `FeatureBlock`, `Split`, `BarrierParams`,
> `Panel`, `SurrogatePrediction`, `Delta`, `EvalReport`, `RunnerHealth`) — see the predecessor
> A&D §2 and the module for their shapes; only the *new* surfaces are specified here.

**2.1 `env/outcome.py`**
- `@dataclass(frozen=True) class EnsemblePrediction`: `log_papp_mean: float`,
  `log_papp_sd: float` (U1, between-member SD ≥ 0), `papp_cm_s_mean: float` (`10**log_papp_mean`),
  `efflux_propensity_mean: float`, `efflux_propensity_sd: float`, `n_members: int` (= K),
  `uncertainty_kind: str` (the fixed literal `"within_ensemble"`).
- `@dataclass(frozen=True) class TransportOutcome`: `prediction: EnsemblePrediction`,
  `equilibrium_fraction: float`, `basolateral_exposure: float`, `limitation: str` (non-empty),
  `seed: int`, `config_digest: str`. Carries the anchor delta only when `score(include_anchor=…)`
  computed it: `anchor_delta: Delta | None`.
- `class TokenRenewalRequired(RuntimeError)`: raised/returned when a GPU leg meets a stale molab
  session; carries `host` (netloc only, never the token) and `leg: GpuLeg`. (§7)
- `class EnvError(RuntimeError)`, `class MalformedCompoundError(EnvError)` (R1 typed error).

**2.2 `env/config.py`**
- `@dataclass(frozen=True) class EnvConfig`: `barrier: BarrierParams`, `panel: Panel`,
  `surrogate_model: str` (`"gbt"`/`"linear"`), `seed: int`, `ensemble_size: int` (K ≥ 2),
  `subsample: float` (< 1.0 for the GBT members, D-2), `anchor_seeds: tuple[int, ...]` (the eval
  seed set for the anchor delta — length ≥ 5, M8; a fixed, pinned sequence so R5 replay is exact,
  **not** derived at call time), `dose_uM: float`, `duration_s: float`, `dt_s: float`,
  `limitation: str`, `weave_project: str`. `build(cls, *, module_root, overrides) -> EnvConfig` loads
  `configs/env.yaml`, `configs/barrier.yaml` (S6) and `configs/panel.yaml` (D-5); every numeric
  field keeps its provenance (S8). `key(self) -> dict` supplies the `@stage` checkpoint config
  view (so a config change changes every downstream key, S1).
- Validation: `ensemble_size >= 2` else `EnvError`; `dt_s` stable for the sandbox
  (`sandbox.simulate` already refuses `rate*dt_s > 1`); `limitation` non-empty.

**2.3 `env/environment.py` — `class TransportEnv`**
- `configure(cls, config: EnvConfig) -> TransportEnv` — pure; holds config; no compute, no trace.
  Two `TransportEnv` built from an equal `EnvConfig` have equal `config_digest` (R5). `configure`
  sets `CHIPSIM_WANDB_PROJECT` from `config.weave_project` **before any `@stage` runs**, so every
  trace targets `wildcard-ml/organ-chip-sim` (§8) without changing the inherited `obs/` seam (whose
  `init_tracing` reads the project from that env var / `TracingConfig.from_env`).
- `reset(self, *, smiles: str, dose_uM: float | None = None) -> EpisodeState` — **@stage**.
  1. canonicalise SMILES (`corpus.ingest.canonical_id`, which raises `CorpusError`); `reset`
     **catches `CorpusError` and re-raises `MalformedCompoundError`** (§2.1) and emits no prediction
     (R1), so the sealed suite asserts the env's own typed error, not the engine's.
  2. featurize the one compound through the configured arms (S3); the LBM arm may be
     `UNAVAILABLE` (§7) — the env continues on the fallback arm and records the arm status.
  3. fit the `SurrogateEnsemble` (§5.1) **on `split.train` only** (never val/held-out/anchor) and
     predict the episode compound → `EnsemblePrediction` (U1). A `synthetic` block raises (§A3).
     `reset` records the episode compound's **fold status** (`train`/`val`/`held_out`/`novel`) on
     the `EpisodeState`, so an in-sample read is never silently presented as an out-of-sample
     prediction (the normal use is a `novel` candidate).
  4. initialise the two-compartment state (apical dose, zero basolateral) and an empty trajectory.
  Returns `EpisodeState`. `reset` before `configure` is impossible (constructed via `configure`).
- `step(self, *, dt_s: float | None = None) -> EpisodeState` — **@stage**. Advances the ODE one
  `dt` over the ensemble-mean `papp_cm_s`/efflux (reusing `sandbox.simulate` semantics; mass
  conserved to tolerance, concentrations never negative); appends to the trajectory. `step` before
  `reset` raises `EnvError`.
- `observe(self) -> EpisodeState` — pure read; returns the current state including the
  `EnsemblePrediction` (U1) and the `limitation` string. Never recomputes, never traces.
- `score(self, *, include_anchor: bool = False) -> TransportOutcome` — **@stage**. Summarises the
  trajectory into `equilibrium_fraction` + `basolateral_exposure`, attaches U1 and the
  `limitation`. When `include_anchor=True`, runs the frozen-anchor held-out evaluation (S4,
  `EvalHarness.score(..., seeds=config.anchor_seeds)` — the **pinned** seed set, length ≥ 5, M7
  re-checked). It attaches the `Delta` (U2) + its `positive|null|negative` verdict **only when both
  arms scored**; while the LBM arm is `UNAVAILABLE` (pre-Phase-5) the harness emits no `Delta`, so
  `anchor_delta` is `None` and the LBM arm is recorded `UNAVAILABLE` (honest, never fabricated). A
  null delta is a valid, recorded outcome (R3). Deterministic: because `anchor_seeds` is pinned in
  the config, the same `EnvConfig` + the same call sequence reproduces the `TransportOutcome` — the
  summary **and** the `anchor_delta` value/spread/verdict — exactly (R5).

**2.4 `surrogate/ensemble.py` — `class SurrogateEnsemble`** (§5.1): `fit(cls, block, records,
split, *, model, seed, k, subsample, max_features) -> SurrogateEnsemble` — fits K
`TransportSurrogate`, **each on an independent bootstrap resample of `split.train`** (resample
index `seed_i = f(seed, i)`), the GBT members passing `subsample`/`max_features` through to
`_new_estimator` so the fit is genuinely seed-sensitive; `predict(block, compound_ids) ->
list[EnsemblePrediction]` (mean + between-member SD, ddof=1 for k≥2). `select_on` is **not**
exposed (selection stays single-model on val, M7). `TransportSurrogate.fit`/`_new_estimator` gain
optional `subsample`/`max_features` parameters (D-5 exception); their default preserves the
predecessor's deterministic single-model behaviour. **Invariant to seal:** on a fixture whose train
rows do not collapse to one value, the returned `log_papp_sd` is **strictly > 0** (not merely
`≥ 0`), so a zero-spread degeneration fails the suite.

**2.5 molab pause-prompt (§7, `runners/molab.py` refine):** a new
`MolabRunner.run` path (or a thin wrapper the env calls) that, on `probe()` →
`TERMINATED`/`UNAUTHORISED`, returns a `TokenRenewalRequired` outcome (host netloc + leg) instead
of only raising; the env turns it into (a) an owner-renewal prompt on the run issue and (b) an
`UNAVAILABLE` LBM block, and **never** constructs a `VertexRunner` from it (R6). No Infisical
read. The existing `410 ≠ finding` and token-never-leaked invariants are preserved. **The
operator-facing probe/docstring strings in `molab.py` that still name "Infisical /dev/molab"
(predecessor framing) are scrubbed to the owner-renewal framing** (approval row 3), so a
410/unauthorised message never points the owner at a vault the design does not use.

**2.6 `configs/env.yaml`:** `ensemble_size: 5`, `subsample` (< 1.0), `anchor_seeds` (a pinned
list of ≥ 5 ints), `dose_uM`, `duration_s`, `dt_s`, `limitation` (the intestinal→lung statement),
`weave_project: "organ-chip-sim"`. All numeric fields carry `provenance` (assumed with a width,
S8), like `configs/barrier.yaml`.

### §3 · The five verbs over the pipeline (R1, R5)

`configure` composes `EnvConfig` from the three landed config files (D-5). `reset` is the only
verb that touches the arms and the ensemble; `step` is pure ODE arithmetic over the frozen
prediction; `observe` is a read; `score` summarises and, on request, runs the anchor evaluation.
Because `step` reuses the prediction fixed at `reset` (the surrogate is not re-queried per step),
a trajectory is a deterministic function of (config, smiles, dose, dt, n_steps) — this is what
makes R5's exact replay hold and what keeps `step` free of any paid call.

### §4 · The two arms (reused S3, unchanged)

Fallback (RDKit descriptors, CPU, no spend) and LBM (Boltz-2 over the ABCB1-anchored panel, or
`UNAVAILABLE`) are inherited verbatim (`features/`). The env featurizes **one compound** per
episode via the same `FeatureArm.featurize`; the per-compound cache (S3) means a compound
featurized for the anchor pass is free to re-use in an episode.

### §5 · Surrogate, ensemble and sandbox (R2, R4)

#### §5.1 Ensemble (D-2, U1) — net-new
`SurrogateEnsemble` holds `K` `TransportSurrogate` (D-5 exception), each fit on an **independent
bootstrap resample of `split.train`** (sampled with replacement, resample index
`seed_i = f(config.seed, i)` deterministic), with the GBT members configured `subsample < 1.0`
(and random `max_features`) so `random_state` is load-bearing. `predict` returns, per compound, the
mean over members and the between-member SD (`ddof=1`, k≥2) for both heads → `EnsemblePrediction`
(U1). **Why not seed-only:** the inherited estimators at default hyperparameters are deterministic
in `random_state` (GBT `subsample=1.0`/`max_features=None`; Ridge/LogReg), so members that differ
only by seed are byte-identical and U1 would be identically 0 — a vacuous uncertainty (confirmed
empirically by both reviewers). Bootstrap + stochastic GBT is the minimal change that makes the
spread real while keeping the frozen anchor untouched. The ensemble is fit on **`split.train`
only** — never val, never held-out, never the frozen anchor (M6/M7); it exposes no `select_on`.
`K` is config (`ensemble_size`, fixed at **K=5** in `configs/env.yaml`, ≥ 2); it is **not** the
eval seed count (U2). Rejected alternatives: quantile/NGBoost (a new single-model method — more
tuning, less transparent than a model-set spread); conformal prediction (needs a held-out
calibration fold, which collides with the frozen-anchor discipline and would complicate R4). A
bagged deep ensemble is the most honest literal reading of "within-ensemble uncertainty" that
actually produces spread on these estimators.

#### §5.2 Sandbox (D-5, reused S6)
The two-compartment apical→basolateral Transwell ODE (`sandbox/transport.py`, `sandbox/
barrier.py`) is reused unchanged: `Papp`/efflux come from the ensemble mean; geometry from
`configs/barrier.yaml` (provenance-tagged). Invariants the sealed suite asserts without the
implementation: mass conserved to tolerance; relaxes toward equilibrium; higher `Papp`
equilibrates sooner; zero `Papp` ⇒ no transport; concentrations never negative; an unstable `dt`
is refused.

### §6 · Evaluation and the frozen anchor (R3, R4) — reused S4

The frozen anchor is the predecessor's held-out scaffold split over the union of TDC
`Caco2_Wang` + `pgp_broccatelli` (S4). `score(include_anchor=True)` runs `EvalHarness.score` with
the **pinned** `config.anchor_seeds` (length ≥ 5, split resampled per seed, M7 re-checked,
synthetic refused) and, **when both arms scored**, attaches the `Delta`
(U2) read against the hash-stamped pre-registered null bar (`configs/nullbar.yaml`,
`load_null_bar` refuses a moved bar). A delta inside the band is reported **null**; positive,
null and negative are each accepted, recorded outcomes (R3). The anchor is never trained on; the
leakage check is the structural M7 re-assertion (R4).

**EnvOpt-style do-nothing/known-good sanity pair (R2/R4; adopted from EnvOpt's cheapest verifier
check, §A6/D-6).** Two output bounds, neither an agent-written biological number: **(a) a do-nothing
floor** — sealed at the **sandbox seam** (`sandbox.simulate` with `papp_cm_s=0` and a dose present), the
structural "zero `Papp` ⇒ no transport" of §5.2 made an explicit sealed bound, **not** a five-verb
`score()` episode: at the env layer `Papp` is a predicted ensemble output with no verb knob that
forces it to zero, so the floor is authored as a direct `sandbox.simulate` assertion like the rest
of §5.2. A zero-`Papp` run with a dose present produces **zero basolateral exposure and a zero
equilibrium fraction** (nothing crosses, so the system sits at 0 % of equilibrium). The floor is this
zero-`Papp` case, **not** a zero-*dose* empty system — the landed `equilibrium_fraction` returns
`1.0` on the `equilibrium == 0` branch when there is no mass to cross, which would make a zero-dose
"floor" both vacuous (zero basolateral exposure regardless of the barrier) and unable to assert the
equilibrium-fraction half. Both halves are sealed at the sandbox seam; P0.1 names the same
zero-`Papp` setup.
**(b) a known-good band** — `observe`/`score`'s `log_papp_mean` for an in-corpus compound lies within
`[LOG_PAPP_MIN, LOG_PAPP_MAX]` = `[-10, -2]` already encoded in `corpus/units.py`
(`assert_log_papp_units`, `cited`), so a prediction outside the physically-admissible band fails the
suite. That band is the module's deliberately-wide **log10-units tripwire** (it separates "already
log10" from a linear column), **not** the measured corpus range (`[-7.76, -3.51]`, M-1): it must stay
that wide and must **never** be tightened to a held-out-derived range, which would be M7
selection-on-held-out. This mirrors EnvOpt's "do-nothing scores the floor / known-good scores in the
expected range" leaky-verifier check while respecting §A3: the floor is structural and the band is a
cited landed constant, not a number an agent invented.

### §7 · Runners, spend and the molab session token (R6) — reused S2 + D-3

`RunnerPolicy.select(leg)` defaults to `MolabRunner` for every leg and reaches `VertexRunner`
only via a ledger `InsufficiencyFinding` for that leg plus a `SpendGuard` pass (S2, unchanged).
The refine (D-3, §2.5): a stale session (`410 TERMINATED` / `UNAUTHORISED`) **pauses** the GPU
leg and surfaces a `TokenRenewalRequired` → an owner-renewal prompt on the run issue; it writes
no ledger finding (410 ≠ availability outage), reads/writes no Infisical, and never escalates to
Vertex. The token is owner-supplied at runtime via `MOLAB_M8_URL`/`MOLAB_M8_TOKEN` (environment,
never a tracked file, never Infisical — approval row 3). Expected irreversible spend on the
molab-first path is $0; `SpendGuard` shells `tools/spend check --cap 300` and halts on refusal.

### §8 · Weave and checkpoints (R7) — reused S1, D-4

Traces target `wildcard-ml/organ-chip-sim` (entity `wildcard-ml` confirmed resolvable, predecessor
M-5; new project `organ-chip-sim`). The inherited `obs/` seam is **not modified**: `init_tracing`
reads the project from `CHIPSIM_WANDB_PROJECT` (else the `chipsim-transport-poc` default), so
`configure()` sets `CHIPSIM_WANDB_PROJECT=config.weave_project` before any `@stage` runs (§2.3) —
without that step a run would trace to the predecessor's project. The sealed suite asserts the
resolved target is `organ-chip-sim`. Every work-doing verb (`reset`, `step`, `score`) is a
`@stage`, so every run traces and checkpoints; no backend / no `WANDB_API_KEY` ⇒ raise at startup
(fail-closed, N-4). Checkpoints are content-addressed over `(stage, code version, config, input
digest)` (S1); a resumed run reuses them and the Boltz-2 cache (keyed by compound) re-issues no
paid call (R7). No credential value or biological number is ever written to a tracked file.

### §9 · The owner-followable surface (marimo) — R12 Phase A slice

This is the Phase A slice of the PVR's **developer surface (R12)**. A marimo notebook
`notebooks/organ_chip_sim_env.py` drives the five verbs interactively and, per R12's Phase A
acceptance, shows the environment's **inputs** (pick a compound, set the barrier/dose), the
**prediction with its within-ensemble uncertainty** (read U1), and the **LBM-vs-baseline anchor
metric** (on demand, the anchor `Delta` — `UNAVAILABLE` until the Phase-5 GPU pass, shown honestly,
never fabricated), stepping the trajectory in between. It imports the same `env` library, so it
cannot drift from the pipeline (S7). It is kept runnable from the first iteration. (A hosted
multi-user UI is explicitly out of scope, PVR YAGNI; the local presentative surface is R12's
near-term form, and it grows as Phases B/C emit numbers.)

### §10 · Report (R6, R2)

`report.py` is reused: a **mandatory** limitations section (the renderer raises if absent), the
intestinal→lung gap stated on every result surface, no lung/clinical claim, a null framed as a
method-validation contribution, unratified findings labelled in place. The env's `TransportOutcome`
and `observe()` carry the `limitation` string (R2) so a result surface cannot render without it.

### §11 · Risk register

| # | Risk | Likelihood | Mitigation |
|---|---|---|---|
| K-1 | molab session stale when the GPU leg runs | **high** (recurs) | D-3 pause-and-prompt; the env runs fully on the RDKit arm with the LBM arm `UNAVAILABLE`; renewal is an owner prompt, not an escalation |
| K-2 | Boltz-2 per-compound cost makes the corpus pass infeasible on 32 GB | medium | experiment item 1 measures it on 5 compounds before any full pass; cache-once shrink (S3); a measured fit/finish failure is a legitimate finding |
| K-3 | Within-ensemble SD read as "the" uncertainty | medium | U1/U2 kept structurally separate (§A2); `uncertainty_kind="within_ensemble"` on the type; the limitation string states it; reviewer-ml on the roster |
| K-3b | The ensemble produces zero/vacuous spread (seed inert on the inherited estimators) | **confirmed, mitigated** | D-2 bagging + GBT `subsample<1.0`/`max_features`; the sealed suite asserts `log_papp_sd > 0` on a non-degenerate fixture (§2.4), not merely `≥ 0`, so a zero-spread regression fails the gate |
| K-4 | Null result read as failure | medium | pre-registered null bar (S4); R6 framing; null is a recorded `TransportOutcome` |
| K-5 | The five-verb façade silently diverges from the DAG's guarantees | medium | the verbs delegate to the landed pipeline/surrogate/sandbox; no second implementation; the notebook is a view (S7); sealed invariants assert delegation (synthetic refused, M7 re-checked) |
| K-6 | PyTDC/rdkit pin drift repartitions the split | medium | pins + comments in `pyproject.toml` (inherited); CI is the record |

### §12 · Build order (feeds the ordered plan)

Front-loads everything that needs no GPU, so the environment runs and reports on the RDKit arm
before any spend (the PVR's "cheapest §3 test first"):

- **Phase 0 — Seal.** `test-author` writes `tests/sealed/organ-chip-sim/` from the A&D spec (§2 +
  the named sealed invariants), never the implementation.
- **Phase 1 — Ensemble + env config (no GPU).** `surrogate/ensemble.py` (U1); `env/config.py`,
  `env/state.py`, `env/outcome.py`; `configs/env.yaml`.
- **Phase 2 — The five verbs over the fallback arm (no GPU).** `env/environment.py`
  (`configure/reset/step/observe/score`), each `@stage`; the 5-verb sanity case end-to-end on the
  RDKit arm (R1, R2, R5); malformed-SMILES typed error. At the end of Phase 2 the environment runs
  and reports with the LBM arm honestly `UNAVAILABLE`.
- **Phase 3 — Anchor delta + molab session seam (no GPU to build).** wire
  `score(include_anchor=True)` to `EvalHarness` (R3/R4); the molab pause-prompt seam (D-3, R6);
  Vertex/spend reused.
- **Phase 4 — marimo notebook + report (no GPU).** §9, §10; kept runnable from Phase 2.
- **Phase 5 — Execution, once a fresh molab session is supplied.** experiment item 1 (measure the
  loop on 5 compounds), item 2 (project the corpus pass + confirm cache-once), the corpus Boltz-2
  pass, and ≤20 scored trials against the null bar (trip-wire 40), ledger row per experiment.

Phases 0–4 are the branch's deliverable and need no GPU and no spend. Phase 5 is gated on the
owner supplying a fresh molab session token (D-3) and is where the trial budget (20, trip-wire 40)
is consumed.

---

## Resource requirements

| ID | What | Kind | Check | First phase | Owner | Due |
|---|---|---|---|---|---|---|
| rr-1 | W&B API key for Weave tracing (fail-closed, R7) | credential | secret:WANDB_API_KEY | 2 | matthew-mo | 2026-12-26 |
| rr-2 | molab 32 GB GPU session URL (owner-supplied, never Infisical — R6/D-3) | environment | env:MOLAB_M8_URL | 5 | matthew-mo | 2026-12-31 |
| rr-3 | molab session token (owner-supplied at runtime; renewed on 410) | environment | env:MOLAB_M8_TOKEN | 5 | matthew-mo | 2026-12-31 |
| rr-4 | TDC `Caco2_Wang` + `pgp_broccatelli` (public, CC BY 4.0; the frozen anchor) | data | manual | 3 | matthew-mo | 2026-12-28 |
| rr-5 | Boltz-2 weights/runtime (MIT; LBM arm) | data | manual | 5 | matthew-mo | 2026-12-31 |

`rr-2`/`rr-3` are needed only at Phase 5 (the GPU execution) and are **not** PVR-approval or
blueprint blockers: the molab token is a runtime session credential, prompted-for when stale
(D-3), not a vault gate. `rr-1` is the only credential the build needs before Phase 5 and is
CTO-bindable from Infisical `/dev/AI` (PVR "Inputs held"). `rr-4`/`rr-5` are public, citable data
reached by the landed loaders; `manual` because they are fetched by the pipeline, not gated by a
secret.

## Open questions

- Q1. Realize the first Environment as a new five-verb façade over the landed `chipsim-transport`
  pipeline (D-1), rather than resurrecting the aviary `LungMembraneEnv` prewired stub — the
  re-approved PVR A4 states the five-verb-over-surrogate realization, and the measured state (N-1)
  shows that prewired file is not a five-verb contract, has no `score`, and does not wire the
  surrogate · Options: new façade over the pipeline / resurrect & rewire the aviary stub ·
  Recommended: new façade (D-1) · Blocks: build start · Due: 2026-12-24
- Q2. Confirm the within-ensemble uncertainty mechanism (D-2, refined after review): a **bagged**
  K=5 ensemble (bootstrap-resampled train fold + GBT `subsample<1.0`), because a seed-only ensemble
  over the inherited estimators yields identically-zero spread (confirmed empirically) · Options:
  bagged ensemble (K=5) / seed-only ensemble / single-model quantile or conformal · Recommended:
  bagged ensemble K=5 (the minimal change that makes U1 a real, non-zero within-ensemble spread
  while leaving the frozen anchor untouched) · Blocks: Phase 1 · Due: 2026-12-24

Both are **assumed agent decisions** recorded in the approval log (route assumed) and carried to
the blueprint review; neither blocks plan-validity — each has a specified, testable behaviour.
