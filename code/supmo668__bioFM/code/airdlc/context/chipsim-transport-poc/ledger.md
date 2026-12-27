# Experiment ledger — chipsim-transport-poc

Unit of cost: trials. Budget 20, trip-wire 40. The money ceiling is the $300 **Vertex AI
escalation cap** (§4 of the PVR), not a budget: expected irreversible cloud spend on the
planned molab-first path is $0. A row is added when an experiment finishes. Passing either
trip-wire stops the work for a fresh §1–§3 diagnosis before any further experiment.

This ledger is also the record of record for **insufficiency findings**. No GPU leg moves
off molab without a row here naming the leg, which test it failed (fit: >32 GB VRAM at
batch size 1 after standard memory reductions; finish: >12 h projected wall clock or a
session limit that checkpoint-resume cannot carry; availability: runner down or quota
refused), and the measurement behind it. Cost alone is never a reason.

## GPU runner ladder (escalation order)

Updated per the principal directive on HACA-158 (2026-12-19): a free-tier middle rung was
added between molab and Vertex. A recorded insufficiency finding escalates **one rung at a
time**, in this order:

1. **molab 32 GB** — the default runner for every GPU leg it can carry. No row needed; $0.
2. **Modal hackathon free tier** — tried **only after** a recorded insufficiency finding
   against molab, **before** Vertex. Credentials in Infisical `dev` `/hackathon`
   (`MODAL_TOKEN_ID2` / `MODAL_TOKEN_SECRET2`). **$30 is a hard cap** (free tier); $0 real
   spend. Each escalation to this rung records its own ledger row.
3. **Vertex AI** — only if the Modal rung is *also* insufficient. `$300` cap, `tools/spend
   check --cap 300` halts and asks; `VertexRunner` cannot be constructed without an
   `InsufficiencyFinding` parsed from this file (A&D §4.2).

Cost ordering is molab (free) → Modal hackathon (free, $30 cap) → Vertex ($300 cap, paid).
Cost is never the trigger to leave a rung; only a measured fit / finish / availability
insufficiency escalates.

*Build note:* the production runner policy code (`runners/policy.select`, `runners/vertex`)
on this branch implements the molab → Vertex path only; the Modal middle rung is recorded
here as policy but is **not yet wired into `select`**. It was never reachable in this
ticket — the only GPU leg run (the sanity case below) fit molab, so nothing escalated.
Wiring the Modal rung into the runner surface is a runner-code change the CTO reserved
(HACA-662 close); it rides a follow-up or the CTO's next A&D touch, not this POC branch.

## Experiments

| # | hypothesis | change | cost | result | rules out | running cost |
|---|---|---|---|---|---|---|
| 1 | Does one Boltz-2 affinity co-fold of the worst-case panel protein (ABCB1, 1280 aa) fit the 32 GB molab runner and finish in a workable time? | 5-compound sanity case (PVR acceptance item 3): 1 warm-up + 5 ABCB1 co-folds on the live PAIR molab sandbox (RTX PRO 6000 Blackwell), Boltz-2 2.2.1, batch 1, `--no_kernels` pure-PyTorch triangle path (conservative upper bound on VRAM **and** wall clock). `measured`. | 1 trial | **FIT PASS.** Peak VRAM 30 573 MiB ≈ **29.9 GiB at peak** (mean 30 402 MiB), i.e. ~2.1 GiB under the 32 GiB runner on the conservative path. Per-compound wall **229.5 s mean** (221.8–232.7 s, sd 4.4 s, ddof 1); warm-up 65.2 s / 3 035 MiB. MSA via `--use_msa_server`; first compound tagged MSAGEN vs cached were indistinguishable in wall time at this scale (all ~230 s). All 6 runs `rc=0` with populated affinity + confidence (real co-folds, not triangle-layer crashes). Evidence: `evidence/boltz_sanity_results.jsonl`, `evidence/boltz_sanity_measure.log`, `evidence/boltz_sanity_run_measure.py`. | A fit-insufficiency escalation for a single worst-case co-fold: none is justified (30.0 GiB < 32 GiB on the worst-case memory path). Does **not** rule out a *finish* finding for a full-corpus pass (that pass is gated behind this sanity case and not run in this POC). | 1 |

## Insufficiency findings

None. The one GPU leg run (experiment 1) passed the fit test on molab; no finish or
availability failure was measured, so no finding is recorded and no leg escalates to the
Modal or Vertex rungs. A future full-corpus pass must re-evaluate the finish test against
its own projected wall clock before it runs.
