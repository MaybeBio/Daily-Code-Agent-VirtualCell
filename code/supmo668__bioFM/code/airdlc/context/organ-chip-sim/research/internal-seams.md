# Internal seams for a general in-silico environment generator

> Researcher knowledge doc for the organ-chip-sim feasibility study (CONA-231).
> **Knowledge, not requirements/architecture/code.** Every claim is traceable to a
> repo file in **Sources**. Unratified research finding — not a principal-ratified decision.

## Overview

**Question.** What does the existing bioFM codebase already make nearly free to extend
toward a general "in-silico environment generator," and what was built but
abandoned / worked-around / high-support? This frames build cost (where the cheap seams
are) and refinement candidates (what already exists and could be hardened rather than
rebuilt).

**Answer in brief.** The `chipsim-transport` PoC is the richer seam bank: it ships a
small (~4.7k LOC) but deliberately **interface-first** architecture — a content-addressed
traced+checkpointed stage DAG, a pluggable feature-arm protocol, a ledger-driven runner
escalation policy, a frozen leakage/seed/synthetic-refusing eval harness with a
hash-stamped null bar, and a marimo presentative surface — nearly all of which are
runner- and domain-agnostic and extend by adding a new implementation behind an existing
Protocol. `lung-on-chipsim` is the larger (~12k LOC) but **mostly-unrun** system: its
five-verb environment contract (`configure/reset/step/observe/score`) and its
frozen-evaluator / sealed-allocation / θ-prior / barrier-panel concepts are the closest
thing to a general "environment" abstraction, but the shipped artifact is a *readiness
instrument* that refuses to emit numbers, and its null-result pre-print concluded
"nothing was run." The two clearest refinement candidates are (1) the lung
five-verb environment contract, already re-expressed as an aviary `Environment`, and
(2) the runner-escalation ladder whose documented middle rung (Modal) was never wired in.

## Key Concepts

- **Seam.** An interface (`Protocol`, dataclass contract, decorator, or config schema)
  that a new environment can extend by supplying an implementation, without touching the
  mechanism. Cheap seams are the ones already proven by two implementations behind them
  (e.g. two feature arms, two runners) or by being pure plumbing (the stage decorator).
- **Runner ladder / escalation policy.** molab-first → (Modal) → Vertex, escalated only on
  a measured, ledger-recorded insufficiency finding (fit / finish / availability); cost is
  never a trigger. Encoded as mechanism, not prose.
- **Frozen evaluator / sealed-referee TDD.** The evaluator *is* the deliverable, so it is
  immutable and outside the agent's write scope; the challenge test suite is authored from a
  normative interface contract alone (sealed-referee), by a different agent than the
  implementer.
- **Integrity spine.** No coding agent writes a biological number; every value is
  `cited`/`derived`/`assumed`; synthetic/unavailable feature states block scoring and
  reporting rather than fabricating.
- **Presentative surface.** A marimo notebook that imports the same library the CLI does —
  a *view*, never a second implementation — so the owner can follow a run along.
- **Within-ensemble structural variance.** The only uncertainty an ensemble of binding
  models yields; never "the epistemic uncertainty" (M-open, ensemble-of-opportunity, shared
  training-corpus bias).

## Implementation

### 1. Reusable architectural seams (cheap to extend)

**S1 — The `@stage` decorator: trace + checkpoint in one seam.**
`projects/chipsim-transport/chipsim_transport/obs/stage.py`. A single decorator wraps any
pure-function stage with W&B Weave tracing (R7) and content-addressed checkpoint/resume
(R8). The checkpoint key is `(stage, code version, config, input digest)` so resume reuses
only genuinely-unchanged work, and a paid call is never re-issued for an already-cached
input *by construction*. A new environment's pipeline stages inherit observability and
resumability for free simply by decorating; nothing is domain-specific here. Supporting
pieces: `obs/checkpoint.py` (CheckpointStore, `CHIPSIM_CHECKPOINTS=off`), `obs/weave.py`
(fail-loud tracing, `CHIPSIM_TRACING=off`, entity `wildcard-ml`). **Cheapest seam.**

**S2 — The runner policy / escalation mechanism.**
`projects/chipsim-transport/chipsim_transport/runners/` — `base.py` (the `Runner` Protocol:
`probe() -> RunnerHealth`, `run(GpuJob) -> GpuResult`; `GpuLeg`, `RunnerState`),
`policy.py` (`RunnerPolicy.select(leg)` — takes a leg and *nothing else*, so neither cost
nor a transient probe can escalate), `insufficiency.py` (ledger parse/append of
`InsufficiencyFinding`), `spend.py` (`SpendGuard` shelling `tools/spend check --cap 300`,
absent-tool = refusal). A general generator adds new compute backends by implementing the
`Runner` Protocol; the escalation/spend/ledger machinery is backend-agnostic. **Cheap
seam, two implementations already behind it (`molab.py`, `vertex.py`).**

**S3 — The feature-arm protocol.**
`projects/chipsim-transport/chipsim_transport/features/base.py` — `FeatureArm(Protocol)`
with one method `featurize(records) -> FeatureBlock`, and `FeatureBlock` carrying
`status` (`OK`/`UNAVAILABLE`), an immutable `synthetic: bool`, and per-compound rows.
Two arms already implement it: `fallback.py` (RDKit descriptors, CPU, no spend) and
`lbm.py` (Boltz-2 over a transporter panel, or `UNAVAILABLE`, never fabricated). A general
generator plugs in new model backends (other LBMs, other descriptor sets) behind this one
Protocol. **Cheap seam.**

**S4 — The frozen eval harness + pre-registered null bar.**
`projects/chipsim-transport/chipsim_transport/eval/harness.py` and `eval/nullbar.py`. The
harness is the only code that touches the held-out fold and makes four refusals
*structural* (not advisory): `SeedError` (<5 seeds has no code path), `SyntheticDataError`,
`LeakageError` (scaffold disjointness re-asserted at score time, per-seed), and
`ArmUnavailableError`. `score()` on an unavailable arm *completes and reports the gap*
rather than raising or fabricating — the honest-null behaviour. `nullbar.py` hash-stamps
the pre-registered bar (`content_hash`) so it cannot move after stamping. This is a
reusable "frozen evaluator" the generator can retarget by swapping metrics/null bar.

**S5 — Sealed-referee TDD harness.** The interface contract is authored normatively and
completely (A&D §2, `workstreams/chipsim-transport-poc/A-and-D.md`), the sealed suite lives
at repo root `tests/sealed/chipsim-transport-poc/` (not under the module — CONA-171
convention enforced by `tools/git-push`), and the referee reports in a constrained dialect
via `projects/lung-on-chipsim/scripts/referee_plugin.py` + `scripts/sealed_suite_results.sh`
(category-per-item, no assertion text leaked to the implementer). The seal is enforced by a
`test-seal` hook that refuses a sealed-tree write from a `worktree-agent` child (A&D AM-3).
A general generator reuses the referee plugin and seal convention directly; only a new §2
contract is written.

**S6 — The surrogate + time-evolving sandbox over it.**
`projects/chipsim-transport/chipsim_transport/surrogate/model.py` (two heads over a shared
feature block; `scaler.py`'s `Scaler.fit(train) -> FittedScaler` makes fit-on-held-out
*not writable*, M6) and `sandbox/transport.py` (two-compartment Transwell ODE stepping over
the learned surrogate's `Papp`/efflux, with `assert_mass_conserved` on *amount*).
`sandbox/barrier.py` carries provenance per numeric field. This is the "drug-in →
time-evolving outcome over a learned surrogate" pattern the generator generalizes.

**S7 — The marimo presentative surface.**
`projects/chipsim-transport/chipsim_transport/../notebooks/chipsim_transport_poc.py`
(~11 KB, R9) imports the same library the CLI does, so it cannot drift from the pipeline.
Reusable as the owner-followable surface for any new environment.

**S8 — The provenance / integrity spine.**
`projects/chipsim-transport/chipsim_transport/provenance.py` (`Kind` cited/derived/assumed,
`Provenance.validate`, the no-agent-number guard) and the `report.py` `FORBIDDEN_CLAIMS` /
required-section renderer. Domain-agnostic integrity plumbing.

**S9 — The five-verb environment contract (the closest existing "environment" abstraction).**
`lung-on-chipsim` A&D §2B defines `configure(θ) / reset(drug,schedule) / step(dt) /
observe() / score()` with a hard write-scope boundary (the agent may edit mechanisms,
priors, panels; never the frozen evaluator, splits, controls, locked test, or assumption
register). This is re-expressed in code as an aviary `Environment`:
`projects/lung-on-chipsim/chipsim/sandbox/env.py` (`LungMembraneEnv`, written to the same
contract as `BioSimEnv` in the Aviary-BioSim submodule). For a *general environment
generator* this five-verb contract is the natural top-level seam — but see Caveats: it is
shipped "prewired" and does not yet compute.

### 2. Built but abandoned / worked-around / high-support

**A1 — The Modal middle rung is documented policy but not wired into `select`.**
`workstreams/chipsim-transport-poc/ledger.md` (lines ~33–38): the canonical ladder is
molab → Modal hackathon free tier ($30 cap) → Vertex, but "the production runner policy
code (`runners/policy.select`, `runners/vertex`) on this branch implements the
molab → Vertex path only; the Modal middle rung is recorded here as policy but is **not yet
wired into `select`**." It was never reachable (the one GPU leg fit molab). Wiring it is a
reserved follow-up. **Refinement candidate: a half-built rung with a clear slot.**

**A2 — Modal removed from chipsim-transport entirely; the lung n8n+Modal substrate is
superseded.** The board directed "Do not use modal which is exhausted or has a $30 free
tier. Use Google services (vertex)" (PVR.md). But the entire `lung-on-chipsim` orchestration
substrate is "**n8n drives, Modal runs**" (A&D §2A/§4.5): n8n workflows dispatch/poll Modal
GPU functions and call a frozen-evaluator HTTP service. That substrate is high-support
(self-hosted n8n CE, Modal free-tier starvation is a named risk) and is effectively
abandoned by the transport pivot's molab-first/Vertex policy. A general generator should
reuse the *escalation abstraction* (S2), not the n8n/Modal wiring.

**A3 — The molab GPU runner is blocked on an externally-refreshed credential.**
A&D M-4: authenticated GET returns HTTP 410 `sandbox terminated`; the GPU leg "cannot run
until the board refreshes `/dev/molab`." Deliberately *not* treated as an availability
finding (it is a stale credential, not an outage), so the shipped LBM arm reports
`UNAVAILABLE` and the POC runs end-to-end without it. High-support dependency: the default
runner only works when a human keeps a sandbox token live.

**A4 — `lung-on-chipsim` is largely built-and-unrun.**
Paper limitations (`projects/lung-on-chipsim/paper/sections/limitations.tex`): "Nothing was
run. ... The transport simulator is built and unrun; no parameter was fitted and no model
was evaluated." The env is versioned `0.1.0-prewired` and `predict_exposure` returns an
artifact-by-artifact *readiness refusal* instead of a number (`sandbox/env.py`). ~12k LOC of
machinery (encoders, heads, occupancy, uncertainty, acquire, eval) exists but much of it was
never exercised — a large refinement surface, but also a warning about how much can be built
before anything runs.

**A5 — The v3 exploration loop and the four-way sealed allocation were deferred / collapsed.**
A&D AM-6 (RESOLVED): the active-learning pool bucket was removed for the PoC (v3 exploration
loop deferred), collapsing the sealed allocation from four-way to three-way
(δ-calibration / conformal / locked test). Run-record fields `diff` and `veto state` are v3
artifacts and are *not* recorded in the PoC (§4.4a-ii) — "key present, value meaningless."
So the exploration-loop / ratchet machinery is spec'd but structurally dormant.

**A6 — `aviary-biosim` is stalled.** `workstreams/aviary-biosim/qa/_adhoc/
aviary-biosim-status-2026-09-28.md`: "the white paper's objectives are not met and its
results are not ready"; the science numbers are "reported, not measured"; the `whitepaper`
branch is not on the remote. The project directory `projects/aviary-biosim/` is an empty
submodule mount locally. Its one lasting asset is the `BioSimEnv` aviary `Environment`
contract that `LungMembraneEnv` was written against (a cross-project seam, S9).

**A7 — Load-bearing dependency pins (high-support fragility).** A&D M-6: `PyTDC==0.4.17`
needs `setuptools<81` (84 removed `pkg_resources`) and caps rdkit at `<2024.3.1` (silently
downgrading rdkit 2026.09.3 → 2023.09.6); PyTDC 1.x fails on aarch64 (no `tiledb` wheel).
Three pins each with a comment-justification in `pyproject.toml`; the measured scaffold
counts are valid only under the pinned rdkit.

**A8 — `perturb-seq-eval` is a published, finished neighbour, not an environment.** It is a
pre-registered study of multi-agent LLM confidence as a task-difficulty signal on Perturb-seq
response prediction (README). Relevant as prior art for pre-registration / sealed-evaluation
discipline, not as reusable environment code.

### 3. What the lung null-result pre-print concluded, and the limitations a next stage must address

Conclusions (`projects/lung-on-chipsim/paper/sections/results.tex`, `limitations.tex`):

- **Nothing was run.** Simulator built and unrun; no parameter fitted, no model evaluated;
  the paper reports what the literature / FDA review documents support, not a model result.
- **The pre-registered grouping variable could not be populated from literature alone.**
  P-gp substrate status yielded P-gp-yes and -unknown but *no* non-substrate, leaving one
  contrast group empty; both groups populate only after adding FDA review documents. The
  variable was reported as it came out, not swapped.
- **The populated grouping is off-tissue.** Every regulatory P-gp determination is Caco-2 or
  transfected-cell (intestinal or engineered efflux), off-tissue for a lung question — a
  statement about the documents, not a measurement of P-gp in lung epithelium.
- **Reading depth / identity caveats.** Abstract-level reads, per-row verdicts drafted not
  ratified; source row count ≠ count of distinct canonical identities.

Limitations a next-stage environment generator must address:

1. **Close the loop — actually run it.** The dominant finding is non-execution. A generator
   must reach a measured result (even a null), not a readiness instrument. S1 (checkpoint),
   S2 (runner), and the molab credential (A3) are the pickup-path dependencies.
2. **The intestinal → lung transfer gap.** All citable data (TDC Caco2_Wang, Pgp) is
   intestinal; the target is a lung barrier (Calu-3 / NHBE / alveolar), with different TEER,
   paracellular permeability, mucus/surfactant and transporter complement
   (`research/caco2-dataset-landscape.md`). A Caco-2-trained surrogate is a transfer *source*,
   not a lung model; no claim may erase the gap.
3. **Curation is the critical path, not compute.** Lung A&D AM-6: an honest two-group
   coverage claim needed ~200–240 curated chip records (2–4× the M0 target); it was kept only
   by collapsing to a *conditional* claim at ~20/group reported with CIs. The physically
   complete signal (paired bidirectional Papp A→B/B→A, efflux ratios) lives in ChEMBL
   (CC BY-SA 3.0, share-alike) and primary supp tables, not in the zero-curation TDC sets.
4. **Honest uncertainty.** Report only *within-ensemble structural variance / model-set-
   conditional epistemic uncertainty* (lung A&D §2D) — never "the epistemic uncertainty"; the
   ensemble sees only between-model variance and shared training-corpus bias contributes zero
   to it.
5. **Keep the integrity spine.** No agent-written biological number; DrugBank record content
   banned (ruling #120); unratified findings labelled in place.

## Examples

- Escalation-as-mechanism, verbatim intent: `runners/policy.py` docstring — "A rule in prose
  is a rule someone forgets at the wrong moment. This module is that rule as code" — and
  `select(leg)` takes the leg and nothing else (no cost, no health).
- Honest-null contract: `eval/harness.py` — `score()` on an `UNAVAILABLE` arm "scores the
  arms that ran, emits no delta for the missing pair, and records the reason. It does *not*
  raise."
- Fit-on-held-out made unwritable: `surrogate/scaler.py` — `FittedScaler` "deliberately has
  NO fit method: fitting on held-out is not an error to catch at runtime, it is a call that
  cannot be written" (M6).
- The readiness-instrument thesis made executable: `chipsim/sandbox/env.py` — "This
  environment **cannot measure yet**, and its first duty is to say so precisely ... An agent
  exploring this environment learns which six quotes and which signature stand between it and
  a prediction."
- Measured runner fit (the one GPU leg that ran): `ledger.md` experiment 1 — one ABCB1
  Boltz-2 co-fold peaked at 29.9 GiB (< 32 GiB molab), 229.5 s/compound mean; FIT PASS, no
  escalation.

## Caveats

- **The `@stage`/checkpoint/eval seams are proven only at PoC scale and only on the fallback
  arm.** The LBM arm shipped `UNAVAILABLE` (A3), so the trace+checkpoint path across a real
  paid GPU leg at corpus scale is unexercised. Open: does the content-addressed key hold up
  across a full corpus pass and a resumed run? (A&D K-2.)
- **The five-verb environment contract (S9) is shipped prewired, not running.** How much of
  the lung `configure/reset/step/observe/score` surface actually computes vs. refuses is not
  established here file-by-file; the generator should audit which verbs are live before
  treating it as a reusable base. (A4.)
- **"General environment generator" scope is undefined by these sources.** Whether the target
  generalizes across *tissues* (lung, gut, …), across *endpoints* (transport, toxicity,
  readouts), or across *compute backends* is a `/define` question. The seams above are
  backend- and largely domain-agnostic, but S6's sandbox physics (two-compartment Transwell)
  is transport-specific.
- **Modal rung wiring (A1) and n8n/Modal substrate (A2) are policy/architecture that no
  longer match the shipped code.** A generator that reuses the ledger/escalation abstraction
  must decide afresh which middle rungs exist; do not assume the documented ladder is wired.
- **The lung→transport relationship is a pivot, not a continuation.** chipsim-transport is a
  board-directed pivot after the rejected lung delivery review (PVR.md); the two share
  concepts (frozen evaluator, scaffold split, integrity spine, Boltz-2) but not a codebase.
  Which lung modules are worth carrying forward vs. rebuilding behind the transport seams is
  an open `/define` decision.
- **Data-licensing compatibility is unresolved.** Mixing CC BY 4.0 TDC data with CC BY-SA 3.0
  ChEMBL-derived directionality data in one published corpus is flagged but not settled
  (`research/caco2-dataset-landscape.md` open questions).
- Not independently verified in this pass: the exact live/dead status of each lung `chipsim/`
  submodule's compute path, and whether `tests/sealed/chipsim-transport-poc/` is populated on
  the current branch (the convention and referee tooling are confirmed; the suite contents
  were not read).

## Sources

Repo files read this pass (path — what it contains):

- `workstreams/chipsim-transport-poc/PVR.md` — pivot scope, molab-first/Vertex envelope,
  R1–R9, board directives removing Modal, spend ceiling, null-finding acceptance.
- `workstreams/chipsim-transport-poc/A-and-D.md` — the architecture: stage DAG, runner
  mechanism §A2, integrity spine §A3, the normative §2 interface contract and its AM-1/AM-4
  sealed-suite amendments, M-1…M-6 measurements (incl. M-4 terminated molab, M-6 pins).
- `workstreams/chipsim-transport-poc/ledger.md` — the molab→Modal→Vertex ladder and the
  explicit note that the Modal rung is "not yet wired into `select`"; experiment 1 fit pass.
- `workstreams/chipsim-transport-poc/research/caco2-dataset-landscape.md` — dataset landscape,
  TDC vs ChEMBL, the intestinal→lung transfer gap, DrugBank restriction, licence questions.
- `projects/chipsim-transport/chipsim_transport/obs/stage.py` — the `@stage` trace+checkpoint
  decorator (S1); `obs/weave.py` — fail-loud Weave tracing to `wildcard-ml`.
- `projects/chipsim-transport/chipsim_transport/runners/policy.py` — `RunnerPolicy.select`
  escalation mechanism (S2).
- `projects/chipsim-transport/chipsim_transport/eval/harness.py` — frozen eval harness, the
  four structural refusals, honest-null `score()` (S4).
- Repo layout (A&D §1) naming `features/base.py` (S3), `surrogate/model.py`+`scaler.py`,
  `sandbox/transport.py`+`barrier.py` (S6), `notebooks/chipsim_transport_poc.py` (S7),
  `provenance.py`+`report.py` (S8); module sizes measured (~4.7k / ~12k LOC).
- `projects/lung-on-chipsim/A-and-D.md` — five-verb environment contract §2B (S9), n8n+Modal
  substrate §2A/§4.5 (A2), uncertainty stack §2D, AM-6 sealed-allocation collapse (A5),
  run-record spec §4.4a.
- `projects/lung-on-chipsim/chipsim/sandbox/env.py` — `LungMembraneEnv` built to the
  Aviary-BioSim `BioSimEnv` contract; `0.1.0-prewired`, readiness-refusal behaviour (A4, S9).
- `projects/lung-on-chipsim/paper/sections/results.tex`, `limitations.tex` — the null-result
  conclusions and flagged limitations.
- `projects/lung-on-chipsim/scripts/referee_plugin.py`, `scripts/sealed_suite_results.sh` —
  the sealed-referee reporting tooling (S5).
- `workstreams/aviary-biosim/qa/_adhoc/aviary-biosim-status-2026-09-28.md` — aviary stalled
  status (A6); `projects/aviary-biosim/` empty submodule mount.
- `projects/perturb-seq-eval/README.md` — the published multi-agent-confidence Perturb-seq
  study (A8).
- `workstreams/lung-on-chipsim/KNOWLEDGE.md` — confirmed empty (template only); no seam
  content.
