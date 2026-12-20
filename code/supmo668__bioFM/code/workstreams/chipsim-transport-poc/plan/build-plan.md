# Build plan — chipsim-transport-poc

Ordered from the A&D (`../A-and-D.md`, §12) under the board-approved PVR envelope (approval row 6).
Task ids are `T<n>`; each names its requirement, its acceptance and whether it needs a GPU.

**The ordering principle.** The molab sandbox is terminated (A&D M-4), so the plan front-loads every
requirement that does not need a GPU. Phases 1–4 deliver a running, reporting POC with the LBM arm
honestly `UNAVAILABLE`; Phase 5 consumes the trial budget once the board refreshes `/dev/molab`.
Within that, the PVR's "difficulty order" holds: the cheap pipeline is known-good before any spend.

**Sealed TDD.** `test-author` writes `tests/sealed/chipsim-transport-poc/` from A&D §2 (the interface
contract) **only**, before the implementation exists. The implementer never reads it. The tasks below
are implementation tasks; the sealed suite is authored once, at T0, against §2.

| Phase | Tasks | GPU? | Spend |
|---|---|---|---|
| 0 Seal | T0 | no | $0 |
| 1 Spine + corpus | T1–T6 | no | $0 |
| 2 Fallback → eval | T7–T12 | no | $0 |
| 3 Runners + LBM arm | T13–T18 | no (to build) | $0 |
| 4 Notebook + report | T19–T21 | no | $0 |
| 5 Execution | T22–T25 | **yes** | $0 expected; ≤$300 cap only on a recorded finding |

---

## Phase 0 — Seal the challenge suite

### T0 · Sealed suite authored from the interface contract
- **Req:** all (the referee's target) · **GPU:** no
- `test-author` reads A&D §2 and *nothing else* — not the implementation, which does not exist yet.
- Writes `tests/sealed/chipsim-transport-poc/` (repo-root sealed dir, `tests.sealed_dir`, CONA-171).
- Must include the learning-validity invariants (M6/M7/M8) and the §A3 integrity invariants, as the
  PVR's ml-lens constraint requires.
- Registers `tests.referee_command_chipsim-transport` in `agency.yaml` and pushes the sealed branch
  `test/chipsim-transport-poc-sealed`.
- **Acceptance:** the referee runs the suite and emits `PLAN <n>` and a `RESULT` line; every test
  fails or errors against the empty module (nothing is implemented yet).

---

## Phase 1 — Spine and corpus (no GPU)

### T1 · Module skeleton and pins
- **Req:** housekeeping · **GPU:** no
- `projects/chipsim-transport/` with `pyproject.toml`, `uv.lock`, package `chipsim_transport`.
- Pins carrying the A&D M-6 reason in a comment: `PyTDC==0.4.17` (1.x pulls `tiledbsoma`→`tiledb`,
  no aarch64 wheel), `setuptools<81` (84 removed `pkg_resources`, which PyTDC imports), `rdkit`,
  `scikit-learn`, `numpy`, `pandas`.
- Dev group: `pytest`, `ruff`, `ty`. Module loop (`ruff format`/`check`, `ty check`, `pytest -q`) green.
- **Acceptance:** `uv sync --all-extras` then the module loop passes on a clean checkout.

### T2 · Provenance types and the no-agent-number guard
- **Req:** R1, standing constraints · **GPU:** no
- `provenance.py`: `Kind`, `Provenance`, `validate()`. `cited`/`derived` require source + verbatim
  quote; `assumed` requires a stated width and **forbids** a quote.
- **Acceptance:** a `cited` row with no quote raises; an `assumed` row with a quote raises.

### T3 · Corpus ingest
- **Req:** R1 · **GPU:** no
- `corpus/ingest.py`: `load_corpus` over `Caco2_Wang` and `pgp_broccatelli` → `CompoundRecord`,
  each `cited` to its TDC source with retrieval date. **No transform applied to `Y`** (A&D M-1).
- **Acceptance:** 910 + 1218 records; every record carries source, SMILES, task and a valid `cited`
  provenance; no record carries an agent-written number.

### T4 · Unit/log sanity assertion
- **Req:** R1; PVR first-five item 3 · **GPU:** no
- A test asserting the loaded `Caco2_Wang` target lies in the log10-Papp band (negative, order
  −8…−3), so a future TDC change that silently switches units fails loudly here rather than in a
  result.
- **Acceptance:** passes on today's data; fails if the column is linear-scaled.

### T5 · Scaffold assignment and split
- **Req:** R1, M7 · **GPU:** no
- `corpus/scaffold.py` (Bemis–Murcko via RDKit) and `corpus/split.py` (`scaffold_split`, `Split`,
  `assert_scaffold_disjoint`), computed over the **union** of both sets.
- **Acceptance:** train/val/held-out share no scaffold; the assertion raises on a deliberately
  corrupted split; the split is deterministic given a seed.

### T6 · The `@stage` seam — Weave + checkpoints
- **Req:** R7, R8 · **GPU:** no
- `obs/stage.py`, `obs/weave.py` (`wildcard-ml/chipsim-transport-poc`, entity confirmed A&D M-5),
  `obs/checkpoint.py` (content-addressed over stage + code version + config + input digest).
- Fail-loud: no reachable Weave backend ⇒ raise at startup.
- **Acceptance:** a decorated stage traces and checkpoints; re-running skips the completed stage;
  changing the config changes the key and re-runs; an unreachable backend raises rather than
  silently dropping traces.

---

## Phase 2 — Fallback arm through evaluation (no GPU)

### T7 · Fallback feature arm
- **Req:** R3 · **GPU:** no
- `features/fallback.py`: fixed named RDKit descriptor list, deterministic, no network, no GPU.
- **Acceptance:** features for every corpus compound; identical output across two runs; makes no
  network or GPU call.

### T8 · Split-safe scaler
- **Req:** R5 / M6 · **GPU:** no
- `surrogate/scaler.py`: `Scaler.fit(train) -> FittedScaler`; `FittedScaler` has no `fit`.
- **Acceptance:** fitting on held-out has no code path; the type check rejects an attempt.

### T9 · Surrogate
- **Req:** R4 · **GPU:** no
- `surrogate/model.py`, `train.py`: regression head (log10 Papp) + efflux classification head;
  boosted trees primary, ridge/logistic linear control. Selection on the validation fold only.
- **Acceptance:** trains on either arm's block; reports held-out RMSE/ρ and ROC-AUC; a selection
  call that touches held-out raises.

### T10 · Transport sandbox
- **Req:** R4 · **GPU:** no
- `sandbox/transport.py` + `sandbox/barrier.py`: two-compartment Transwell integration over the
  surrogate's Papp with the efflux head modulating flux; `BarrierParams` provenance-tagged per field.
- **Acceptance:** mass conserved to tolerance; relaxes toward equilibrium; higher Papp equilibrates
  sooner; zero Papp ⇒ no transport; an untagged barrier parameter raises.

### T11 · Pre-registered null bar
- **Req:** R5 · **GPU:** no
- `eval/nullbar.py` + `configs/nullbar.yaml`, hash-stamped **before** the first scored trial:
  beat-the-fallback requires |Δ| > 2·SD_pooled with the right sign; inside the band ⇒ **null**.
- **Acceptance:** the harness refuses to score if the file's hash changed after stamping.

### T12 · Eval harness
- **Req:** R5, M6–M8, §A3 · **GPU:** no
- `eval/harness.py`, `eval/leakage.py`: `score()` raises `SeedError` below 5 seeds,
  `SyntheticDataError` on any synthetic block, `LeakageError` on scaffold overlap; emits `Delta`
  with mean, spread and a `positive|null|negative` verdict against the null bar.
- **Acceptance:** each of the three refusals is exercised; a 5-seed run emits a `Delta` with spread.
- **Boundary:** at the end of T12 the POC runs end to end on the fallback arm — the 5-compound sanity
  case (PVR first-five item 1, fallback half) and the feature-signal probe (item 4, fallback half).

---

## Phase 3 — Runner layer and the LBM arm (no GPU required to build)

### T13 · Runner protocol and insufficiency findings
- **Req:** R2 · **GPU:** no
- `runners/base.py`, `runners/insufficiency.py`: `Runner`, `GpuLeg`, `InsufficiencyFinding`,
  `parse_findings`/`append_finding` over `ledger.md`.
- **Acceptance:** findings round-trip through the ledger table; a malformed row raises rather than
  being silently skipped (a skipped row would read as "no finding", which is the safe direction, but
  silence would hide a corrupted ledger).

### T14 · Runner policy
- **Req:** R2, R9 · **GPU:** no
- `runners/policy.py`: molab for every leg unless a finding **for that leg** exists; `select` is not
  given a cost.
- **Acceptance:** with an empty ledger, all three legs select molab; a `CORPUS_PASS` finding does not
  authorise `FINE_TUNE`; constructing `VertexRunner` without a finding raises.

### T15 · Spend guard
- **Req:** R2 · **GPU:** no
- `runners/spend.py`: shells `tools/spend check --cap 300`; non-zero exit raises and halts.
- **Acceptance:** a refusal halts the leg; there is no "proceed anyway" path.

### T16 · molab runner
- **Req:** R9 · **GPU:** no to build
- `runners/molab.py`: drives the marimo sandbox from `MOLAB_M8_URL`/`MOLAB_M8_TOKEN`. `probe()`
  distinguishes **terminated** (410 ⇒ credential problem, report, *not* a finding) from **down**
  (5xx/timeout ⇒ candidate finding (c)). No credential value reaches a tracked file.
- **Acceptance:** `probe()` returns `terminated` against today's stored pair (A&D M-4) and does not
  emit a finding; a simulated 503 is classified `down`.

### T17 · Transporter panel
- **Req:** R2, D-1, §A3 · **GPU:** no
- `features/panel.py` + `configs/panel.yaml`: gene symbols only; sequences fetched from UniProt with
  accession + retrieval date + checksum as `cited`. A fetch failure is an error.
- **Acceptance:** no protein sequence is present in any tracked file; a fetch failure raises rather
  than falling back to a remembered sequence.

### T18 · Boltz-2 LBM arm and the feature cache
- **Req:** R2, R8 · **GPU:** no to build
- `features/lbm.py` + `features/cache.py`: affinity + confidence scalars per panel member,
  concatenated; cached per compound. With no runner available returns
  `FeatureBlock(status=UNAVAILABLE)` — **never fabricates**.
- **Acceptance:** with a terminated runner the arm returns `UNAVAILABLE` with a reason and the
  pipeline still completes and reports; a cached compound issues no second paid call; a block from
  this arm is never `synthetic`.

---

## Phase 4 — Owner surface and report

> **Status: done** (commits `384a3a90`, `83bf949f`). The 5-compound sanity case runs end to end on
> CPU in seconds and exits 2 because the LBM arm is unavailable — the honest outcome while the
> molab pair is terminated. The notebook runs end to end at 50 compounds.

### T19 · marimo notebook
- **Req:** R9 · **GPU:** no
- `notebooks/chipsim_transport_poc.py`: ingest → split → both arms → surrogate → sandbox → delta,
  with intermediate tables, figures and an interactive sandbox cell. Imports the library the CLI
  uses — a view, never a second implementation.
- **Acceptance:** runs top to bottom on the fallback arm with the LBM arm `UNAVAILABLE`; shows the
  arm's status honestly rather than hiding it.

### T20 · Report
- **Req:** R6 · **GPU:** no
- `report.py`: renders results; **raises** if the limitations section is absent; states the
  intestinal→lung gap; frames a null as a method-validation contribution; labels unratified findings
  in place.
- **Acceptance:** a report without the limitation section raises; the null path renders a complete
  report; no lung or clinical claim appears.

### T21 · CLI
- **Req:** R4, R8 · **GPU:** no
- `cli.py`: `chipsim-transport ingest|split|features|train|sandbox|eval|report`, resumable.
- **Acceptance:** the 5-compound sanity case runs end to end from the CLI in seconds on CPU.

---

## Phase 5 — Execution (gated on a refreshed molab)

> **Gate.** T22–T25 need a live 32 GB molab sandbox. Today's stored pair is terminated (A&D M-4),
> reported on HACA-648. This phase does not start until the board refreshes `/dev/molab`. It does
> **not** escalate to Vertex to get around a credential refresh (A&D §A2.4).

### T22 · Experiment item 1 — measure the loop
- **Req:** R2, PVR first-five item 1 · **GPU:** yes
- Run the 5-compound sanity case through **both** arms; time each stage; record measured
  per-compound Boltz-2 GPU time and VRAM on the runner actually used. Ledger row.
- **Acceptance:** the ledger carries the measured per-compound figure; no full-corpus pass has run.

### T23 · Experiment item 2 — decide the bottleneck
- **Req:** R2, PVR first-five item 2 · **GPU:** no
- Project the full-corpus pass from T22's figure; confirm the cache-once shrink; decide fit/finish
  against the 32 GB and 12 h thresholds. If insufficient, write the finding **with its measurement**
  and only then escalate that leg. Ledger row.
- **Acceptance:** the projection is recorded; any escalation names its finding and evidence.

### T24 · Full-corpus Boltz-2 feature pass
- **Req:** R2 · **GPU:** yes
- Cached once per compound, checkpointed, resumable, Weave-traced.
- **Acceptance:** every corpus compound has an LBM feature vector; a resumed run re-pays for nothing.

### T25 · Scored trials and the verdict
- **Req:** R5, R6 · **GPU:** no (features cached)
- ≤20 surrogate/sandbox configurations, ≥5 seeds each, scored against the pre-registered null bar;
  ledger row per experiment; trip-wire at 40 trials stops for a fresh PVR §1–§3 diagnosis.
- **Acceptance:** the delta is reported with spread and a `positive|null|negative` verdict; the
  report states the transfer limitation; a null is rendered as a contribution.

---

## Quality gates

- `/iteration-complete` at each task boundary; `/phase-complete` at each phase end
  (`tools/autonomy gate phase` currently prints `block`, so a phase commit needs approval).
- `reviewer-ml` is on the roster for every quality gate (PVR ml-lens constraint).
- `/pr-prep` at the end with a signed QGR receipt, then hand the branch to the CTO with
  `ready @ <sha>`. **This branch is never landed by the Worktree Agent.**

## Budget

- Trials: 20, trip-wire 40. Consumed only in Phase 5 (T25).
- Irreversible cloud spend on the planned path: **$0**. The $300 is an escalation cap, drawn only
  after a recorded insufficiency finding, guarded by `tools/spend check --cap 300`.
