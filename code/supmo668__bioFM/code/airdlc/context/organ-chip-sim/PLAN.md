# Build plan — organ-chip-sim (first environment)

Ordered from the A&D (`AND.md`, §12) under the **re-approved full-initiative PVR** envelope
(approval rows 13–14, re-approved 2026-12-24) and the molab/Weave ruling (row 3). This plan builds
**Phase A only** (the first runnable transport Environment, R1–R7) plus the R12 Phase-A surface
slice (P4.1). The PVR's Phase B (generator, R8–R9) and Phase C (self-improvement loop, R10–R11) are
defined and spike-gated: this plan carries only their **feasibility-spike gates** (B1.1, C1.1, after
Phase 5), which design and build no generator or loop — a passing spike opens that phase's own build
ticket with its own A&D. Task ids are `[A-Z]?<phase>.<task>`; each names the files it
touches, starts from a failing test, lands the minimal implementation that makes it pass,
verifies and commits — **no placeholders, no TODO stubs**. GPU is needed only in Phase 5.

**The ordering principle.** The molab session is intermittent (A&D K-1), so the plan front-loads
every requirement that needs no GPU. Phases 1–4 deliver a running, reporting Environment with the
LBM arm honestly `UNAVAILABLE`; Phase 5 consumes the trial budget once the owner supplies a fresh
molab session. Within that, the PVR's difficulty order holds: the cheap RDKit-arm pipeline is
known-good before any spend.

**Sealed TDD.** `test-author` writes `tests/sealed/organ-chip-sim/` from the A&D spec — §2 (the
interface contract) plus the sealed invariants it names (§2.4, §5.2, §6/§A6, §A3, §A5) — and
**never the implementation**, before it exists; the implementer never reads the suite. The tasks
below are implementation tasks; the sealed suite is authored once, at P0.1, against that spec. The
reused engine (`chipsim_transport` surrogate/features/eval/obs/runners/report) is **not**
re-tested here — only the new `env/` subpackage, `surrogate/ensemble.py`, and the molab
pause-prompt seam.

| Phase | Tasks | GPU? | Spend | Resource preconditions |
|---|---|---|---|---|
| 0 Seal | P0.1 | no | $0 | none |
| 1 Ensemble + env config | P1.1–P1.4 | no | $0 | none |
| 2 Five verbs (fallback arm) | P2.1–P2.5 | no | $0 | rr-1 |
| 3 Anchor delta + molab session seam | P3.1–P3.3 | no | $0 | rr-4 |
| 4 Notebook + report | P4.1–P4.2 | no | $0 | none |
| 5 Execution | P5.1–P5.4 | **yes** | $0 expected; ≤$300 cap only on a recorded finding | rr-2, rr-3, rr-5 |

---

## Phase 0 — Seal the challenge suite

**P0.1 Sealed suite authored from the interface contract**
- Closes: all (the referee target) · Blocked by: none · GPU: no
- `test-author` reads the A&D spec — §2 (the interface contract) and the sealed invariants it names
  (§2.4, §5.2, §6/§A6, §A3, the §A5 ml-lens checks) — and **never the implementation** (it does not
  exist yet). Writes
  `tests/sealed/organ-chip-sim/` (repo-root sealed dir, `tests.sealed_dir`, CONA-171). Must include
  the ml-lens invariants that apply to a supervised ensemble (M6 fit-on-train-only across every
  member; M7 leakage re-checked at score; M8 ≥5 seeds for the U2 delta), the §A3 integrity
  invariants (synthetic refused; no agent-written number), and the **EnvOpt-style do-nothing/known-good
  output-range sanity pair** (§6/§A6: a zero-`Papp` `sandbox.simulate` run with a dose present scores
  the floor — zero basolateral exposure **and** a zero equilibrium fraction, sealed at the sandbox seam
  like the rest of §5.2, **not** through the five verbs; and an in-corpus `log_papp_mean` from the
  ensemble `predict`/`score` stays within the `corpus/units.py` `[LOG_PAPP_MIN, LOG_PAPP_MAX]` band,
  a prediction outside it fails). Registers
  `tests.referee_command_organ-chip-sim` (or confirms the `chipsim-transport` module referee covers
  the new paths — a DevOps wiring note, below) and pushes `test/organ-chip-sim-sealed`.
- Verify: the referee runs the suite and emits `PLAN <n>` + a `RESULT` line; every test fails or
  errors against the empty `env/`/`ensemble.py` modules.

> **DevOps wiring note (not a worktree task).** The new env lives in the `chipsim-transport`
> module, so CI must run `tests/sealed/organ-chip-sim/` under that module's referee env (weave
> extra present). If `referee_command_organ-chip-sim` is a new key, its registration + the
> sealed-suite CI path filter is a DevOps follow-on (as CONA-170/184/210 were for the predecessor).

---

## Phase 1 — Ensemble and env config (no GPU)

**P1.1 Within-ensemble (bagged) surrogate**
- Closes: R2 (U1) · Blocked by: P0.1 · GPU: no
- Files: `chipsim_transport/surrogate/ensemble.py`, `chipsim_transport/surrogate/model.py`
  (`TransportSurrogate.fit`/`_new_estimator` gain optional `subsample`/`max_features`, defaulting
  to the predecessor's deterministic behaviour — D-5 exception). `SurrogateEnsemble.fit(block,
  records, split, *, model, seed, k, subsample, max_features)` fits K `TransportSurrogate`, **each
  on an independent bootstrap resample of `split.train`** (resample index `seed_i = f(seed, i)`),
  GBT members with `subsample<1.0` so `random_state` is load-bearing; **every member on the train
  fold only** (M6, no val/held-out/anchor path); `predict` returns `EnsemblePrediction` (mean +
  between-member SD, ddof=1, k≥2). No `select_on` exposed.
- Verify (unit): K members all fit on train only (a held-out fit has no path); `predict` returns a
  finite mean and a finite SD; **on a fixture whose train rows genuinely vary, `log_papp_sd` is
  strictly `> 0`** (a seed-only / `subsample=1.0` ensemble that collapses to SD≈0 fails this
  assertion — the review's CRITICAL finding); the ensemble is deterministic given `seed`.

**P1.2 Outcome and state types**
- Closes: R1, R2 · Blocked by: P0.1 · GPU: no
- Files: `chipsim_transport/env/outcome.py`, `env/state.py`. `EnsemblePrediction`,
  `TransportOutcome` (non-empty `limitation`), `EpisodeState`, `TokenRenewalRequired` (host netloc
  only), `EnvError`, `MalformedCompoundError`.
- Verify (unit): `TransportOutcome` with an empty `limitation` raises; `EnsemblePrediction`
  exposes `uncertainty_kind == "within_ensemble"`; `TokenRenewalRequired` carries no token.

**P1.3 Env config**
- Closes: R1, R5, R7 · Blocked by: P1.2 · GPU: no
- Files: `chipsim_transport/env/config.py`, `configs/env.yaml`. `EnvConfig.build` loads
  `env.yaml` + `barrier.yaml` + `panel.yaml`; fields include `ensemble_size: 5`, `subsample` (<1.0),
  a pinned `anchor_seeds` list (≥5 ints), `weave_project: "organ-chip-sim"`; every numeric field
  provenance-tagged (assumed + width); `key()` supplies the `@stage` config view; `ensemble_size >=
  2` else `EnvError`; `len(anchor_seeds) >= 5` else `EnvError`.
- Verify (unit): two `EnvConfig` from equal inputs have equal `config_digest`; a change to any
  field (incl. `anchor_seeds`/`subsample`) changes it; `ensemble_size < 2` and `len(anchor_seeds)
  < 5` each raise; a bare numeric with no provenance raises.

**P1.4 Config sanity (first-five item 3 analogue)**
- Closes: R5 · Blocked by: P1.3 · GPU: no
- Files: `tests/` (module). A test pinning that the shipped `env.yaml` loads, its `limitation`
  names the intestinal→lung gap, and its `dt_s` is stable for `sandbox.simulate` **against a stated
  worst-case `papp`/barrier geometry** (the stability guard `rate*dt_s ≤ 1` depends on the
  predicted `papp`, which does not exist at config-load — so the check is against a documented
  maximum-plausible `papp`, not the live prediction).
- Verify: passes on the shipped config at the worst-case `papp`; fails if the limitation is empty
  or `dt_s` is unstable at that `papp`.

---

## Phase 2 — The five verbs over the fallback arm (no GPU)

**P2.1 `configure` + `reset` (fallback arm)**
- Closes: R1, R2 · Blocked by: P1.1, P1.3 · GPU: no
- Files: `chipsim_transport/env/environment.py`. `configure(config) -> TransportEnv` (pure);
  `reset(smiles, dose)` → canonicalise SMILES, featurize via the fallback arm, fit/predict the
  K-ensemble → `EnsemblePrediction`, initialise the two-compartment state. `reset` is a `@stage`.
- Verify (unit, no GPU): a valid SMILES returns an `EpisodeState` with a finite logPapp mean and a
  finite within-ensemble SD; a malformed SMILES raises `MalformedCompoundError` and emits no
  prediction (R1); a synthetic feature block raises (§A3).

**P2.2 `step`**
- Closes: R1 · Blocked by: P2.1 · GPU: no
- Files: `env/environment.py`. `step(dt)` advances the two-compartment ODE one `dt` over the
  ensemble-mean Papp/efflux (reusing `sandbox.simulate` semantics); appends to the trajectory;
  `step` before `reset` raises `EnvError`. `step` is a `@stage`.
- Verify (unit): mass conserved to tolerance; concentrations never negative; higher Papp
  equilibrates sooner; `step` before `reset` raises.

**P2.3 `observe`**
- Closes: R2 · Blocked by: P2.2 · GPU: no
- Files: `env/environment.py`. `observe()` is a pure read returning the state, the
  `EnsemblePrediction` (U1) and the `limitation`; never recomputes, never traces.
- Verify (unit): `observe` returns the current concentrations + U1 + a non-empty limitation;
  calling it twice with no `step` returns identical state.

**P2.4 `score` (summary only)**
- Closes: R1, R2, R5 · Blocked by: P2.2 · GPU: no
- Files: `env/environment.py`. `score(include_anchor=False)` summarises the trajectory into
  `equilibrium_fraction` + `basolateral_exposure`, attaches U1 + the limitation →
  `TransportOutcome`. `score` is a `@stage`.
- Verify (unit): returns a finite outcome carrying U1 and the limitation; a repeated
  `configure→reset→step*→score` at a fixed config+seed reproduces the `TransportOutcome` **exactly**
  (R5).

**P2.5 Five-verb sanity case (first-five item 1 analogue) + Weave scope**
- Closes: R1, R2, R5, R7 · Blocked by: P2.4 · GPU: no · Resource: rr-1
- Files: `env/environment.py`, `tests/`. The 5-compound sanity case runs
  `configure→reset→step→observe→score` end-to-end on the fallback arm in seconds on CPU; assert all
  three work-doing verbs are `@stage` (traced + checkpointed), that `configure()` sets
  `CHIPSIM_WANDB_PROJECT` so the resolved trace target is `wildcard-ml/organ-chip-sim` (not the
  predecessor default), and that an unreachable Weave backend raises (R7 fail-closed, reusing
  `obs/weave.py` unchanged).
- Verify: the sanity case passes on CPU with the LBM arm `UNAVAILABLE`; the resolved Weave project
  is `organ-chip-sim`; the no-backend case raises. **Phase boundary:** the Environment runs and
  reports without a GPU.

---

## Phase 3 — Anchor delta and the molab session seam (no GPU to build)

**P3.1 `score(include_anchor=True)` over the frozen anchor (no-GPU-reachable)**
- Closes: R4 (and R3's harness wiring; the real two-arm delta lands in P5.4) · Blocked by: P2.4 ·
  GPU: no · Resource: rr-4
- Files: `env/environment.py`. Wire `score(include_anchor=True)` to `EvalHarness.score` with the
  pinned `config.anchor_seeds` (≥5, split resampled per seed, M7 re-checked, synthetic refused),
  loading and hash-checking the null bar. **Without a GPU the LBM arm is `UNAVAILABLE`, so
  `EvalHarness` emits no `Delta`** (it requires both arms, `harness.py:331`): the honest outcome is
  the fallback `ArmScore` + `anchor_delta=None` + the LBM arm recorded `UNAVAILABLE`.
- Verify (unit, no GPU): the fallback `ArmScore` is computed over ≥5 seeds; the null bar loads and
  a moved bar is refused; the M7 scaffold-disjoint check is re-asserted and a corrupted split
  raises; `score` refuses a <5-seed anchor run; with the LBM arm `UNAVAILABLE`, `anchor_delta` is
  `None` and the arm is recorded (not fabricated). The `positive|null|negative` **verdict logic** is
  unit-tested via `EvalHarness.delta()` on two fabricated `ArmScore`s (exercises already-landed
  code). The real two-arm `Delta` is a Phase-5 deliverable (P5.4).

**P3.2 molab pause-and-prompt seam**
- Closes: R6 · Blocked by: P1.2 · GPU: no
- Files: `chipsim_transport/runners/molab.py` (refine) + `env/environment.py`. On `probe()` →
  `TERMINATED`/`UNAUTHORISED`, surface `TokenRenewalRequired` (host netloc + leg); the env turns it
  into an owner-renewal prompt and an `UNAVAILABLE` LBM block, writes no ledger finding, reads no
  Infisical, and never constructs a `VertexRunner` from it. Preserve the token-never-leaked and
  `410 ≠ finding` invariants. **Scrub the operator-facing probe/docstring strings that still name
  "Infisical /dev/molab"** to the owner-renewal framing (approval row 3).
- Verify (unit): a simulated 410 yields `TokenRenewalRequired` (no token in it), no ledger finding,
  no Vertex construction; a simulated 5xx still classifies `DOWN` (unchanged); the env continues on
  the fallback arm; no probe/error string names Infisical.

**P3.3 Escalation + spend reused**
- Closes: R6 · Blocked by: P3.2 · GPU: no
- Files: (reuse `runners/policy.py`, `runners/spend.py`, `runners/vertex.py`). A test confirming
  the env's runner path defaults to molab for every leg, cannot reach Vertex without a ledger
  finding for that leg, and halts on a spend-guard refusal.
- Verify (unit): empty ledger → molab everywhere; `VertexRunner` unconstructible without a finding;
  a spend refusal halts.

---

## Phase 4 — Owner surface and report (no GPU)

**P4.1 marimo notebook (R12 Phase A surface)**
- Closes: R2, R6, **R12 (Phase A slice)** · Blocked by: P2.5 · GPU: no
- Files: `notebooks/organ_chip_sim_env.py`. Drives the five verbs interactively over the `env`
  library and, per R12's Phase A acceptance, shows the environment's **inputs** (compound picker,
  barrier/dose sliders), the **prediction with its within-ensemble uncertainty** (U1 readout), and
  the **LBM-vs-baseline anchor metric** (on-demand anchor delta, `UNAVAILABLE` pre-Phase-5, shown
  honestly), with the trajectory in between; imports the library, defines no second implementation (S7).
- Verify: the notebook compiles and runs end-to-end on the fallback arm with the LBM arm
  `UNAVAILABLE`; a test asserts all three R12 display elements are present (inputs, U1, the anchor-metric
  surface) and that it is a scoring-free view of the library (no scoring defined in the notebook).

**P4.2 Report carries the limitation and U1**
- Closes: R2, R6 · Blocked by: P3.1 · GPU: no
- Files: (reuse `report.py`) + a thin env-outcome renderer. A result surface renders the
  `TransportOutcome` with its U1 and the mandatory intestinal→lung limitation; absent limitation
  raises; a null renders as a method-validation contribution; no lung/clinical claim.
- Verify: a report without the limitation section raises; the null path renders a complete report;
  U1 is labelled within-ensemble.

---

## Phase 5 — Execution (gated on a fresh molab session)

> **Gate.** P5.1–P5.4 need a live 32 GB molab session (rr-2/rr-3). On a stale session a GPU leg
> **pauses and prompts the owner to renew** (D-3); it does **not** escalate to Vertex to get around
> a stale token. This phase does not start until the owner supplies a fresh session token.

**P5.1 Experiment item 1 — measure the loop**
- Closes: R6 (PVR first-five item 1) · Blocked by: P2.5, P3.2 · GPU: yes · Resource: rr-2, rr-3, rr-5
- Run the 5-compound sanity case through **both** arms on the live session; time each stage; record
  measured per-compound Boltz-2 GPU time + VRAM on the runner actually used. Ledger row.
- Verify: the ledger carries the measured per-compound figure; no full-corpus pass has run.

**P5.2 Experiment item 2 — decide the bottleneck**
- Closes: R6 (PVR first-five item 2) · Blocked by: P5.1 · GPU: no
- Project the full-corpus pass from P5.1's figure; confirm the cache-once shrink (S3); decide
  fit/finish against the 32 GB / 12 h thresholds. If insufficient, write the finding **with its
  measurement** and only then escalate that leg. Ledger row.
- Verify: the projection is recorded; any escalation names its finding + evidence.

**P5.3 Full-corpus Boltz-2 feature pass**
- Closes: R6 · Blocked by: P5.2 · GPU: yes · Resource: rr-2, rr-3, rr-5
- Cached once per compound, checkpointed, resumable, Weave-traced (S1).
- Verify: every anchor compound has an LBM feature vector; a resumed run re-pays for nothing.

**P5.4 Scored trials and the verdict**
- Closes: R3, R6 · Blocked by: P5.3 · GPU: no (features cached)
- ≤20 ensemble/sandbox configurations, ≥5 seeds each, scored against the pre-registered null bar;
  ledger row per experiment; trip-wire at 40 trials stops for a fresh PVR §1–§3 diagnosis.
- Verify: the LBM-vs-baseline delta (U2) is reported with spread + a `positive|null|negative`
  verdict; the report states the transfer limitation; a null renders as a contribution.

---

## Phases B and C — spike gates (defined by the re-approved PVR; no build here)

> These are the PVR's Phase B (feed-forward generator, R8–R9) and Phase C (async self-improvement
> loop, R10–R11). Each is **spike-gated**: the task below is the **bounded feasibility spike only**,
> reusing the Phase A engines (§2/§3 five-verb shape, §6 frozen-anchor scoring). **No generator and
> no loop is designed or built here.** A passing spike opens that phase's own build ticket **with its
> own A&D and sealed suite**; a failing/collapsing spike is an accepted recorded outcome that opens
> no build (no fabrication). They are listed so the plan accounts for every PVR requirement; they are
> not part of the Phase A build order (Phases 0–5) and consume no Phase A budget.

**B1.1 Phase B feasibility spike — feed-forward environment generator**
- Closes: R8, R9 · Blocked by: P5.4 · GPU: maybe (spike-scoped) · Spend: $0 expected (molab-first, D-3)
- The riskiest-claim spike (PVR goal 6): from a target/NL specification, does a BLM-driven generator
  compose a runnable environment — of the Phase A five-verb, frozen-anchor-judged shape (R9) — that
  matches a held-out reference **better than a fixed baseline**? Reuses the Phase A engines and anchor
  unchanged; writes no generator design. On a pass, open the Phase B build ticket with its own A&D;
  on a fail, record the null and open no build.
- Verify: the spike reports the match metric + its uncertainty against the held-out reference; the
  generated environment exposes the five verbs and is scored against the frozen never-trained-on
  anchor (R9); a passing spike opens the Phase B build ticket + A&D, a failing one opens no build.

**C1.1 Phase C feasibility spike — async self-improvement loop**
- Closes: R10, R11 · Blocked by: B1.1 · GPU: maybe (spike-scoped) · Spend: $0 expected (molab-first, D-3)
- The riskiest-claim spike (PVR goal 7): over the generator + surrogate with the frozen anchor kept
  in the loop, do rounds of synthetic expansion **improve the held-out frozen-anchor metric without
  collapse** under minimal anchoring, with a learned (not physics) oracle? Enforces the §A6 anchor
  fence (R11): the frozen anchor is a *reported* external check only — never entered into any
  training/calibration bucket and never a selection target; a leakage + drift check runs each round
  or the round is rejected. Writes no loop design.
- Verify: the spike reports whether the held-out frozen-anchor metric improves across rounds without
  collapse; each round's anchor read is a held-out report (never a selection target) with a per-round
  leakage + drift check (R11); a passing spike opens the Phase C build ticket + A&D, a
  failing/collapsing one opens no build.

---

## Quality gates

- `/iteration-complete` at each task boundary; `/phase-complete` at each phase end
  (`tools/autonomy gate phase` currently prints `block`, so a phase commit needs approval).
- `reviewer-ml` is on the roster for every quality gate (ml lens; `review.lenses: ["ml"]`).
- `/pr-prep` at the end with a signed QGR receipt, then hand the branch to the CTO with
  `ready @ <sha>`. **This branch is never landed by the Worktree Agent.**

## Budget

- Trials: 20, trip-wire 40. Consumed only in Phase 5 (P5.4).
- Irreversible cloud spend on the planned molab-first path: **$0**. The $300 is an escalation cap,
  drawn only after a recorded insufficiency finding, guarded by `tools/spend check --cap 300`. A
  stale molab session pauses and prompts for renewal (D-3) — never a billed escalation.
