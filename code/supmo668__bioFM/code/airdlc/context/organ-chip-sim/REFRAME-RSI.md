# CTO reframe reconciliation — RSI with minimally anchored data (CONA-231)

> CTO synthesis for the board, folding the EnvOpt evaluation (CONA-261) and the principal's
> 2026-12-23 17:04 UTC reframe into the organ-chip-sim blueprint decision. This is a CTO
> engineering position and recommendation; it is **not** a ratified decision. The one open
> choice (continue the domain vs pivot) goes to the principal on CONA-232. Gate unchanged:
> PR #117 stays unmerged and no build starts until the board answers.

## 1 · What the principal asked (2026-12-23 17:04)

Verbatim intent: *before acceptance*, evaluate the **EnvOpt** paper (*Closed-Loop Environment
Optimization for Agent Post-Training*) as the foundation of a **recursively self-improving
environment** driven by the collaborative use of **multiple large biological models**; in the new
framing, establish the feasibility of that collaboration leading to "synthetic intelligence" in
modelling more complex environments under **RSI with minimally anchored data**; and treat
organ-on-chip as an **application domain** — continue the lung-chip direction, or pivot to another
well-documented physical-barrier drug-delivery challenge.

## 2 · The two inputs agree

**(a) EnvOpt evaluation — CONA-261 (`research/envopt-adoptable-elements.md`).** EnvOpt's durable,
domain-transferable contribution is **traceability + verifier integrity** (its elements E7/E8).
The first environment **already embodies both**: the frozen never-trained-on anchor + leakage
re-assertion + pre-registered null bar + deterministic replay (R3/R4/R5) are EnvOpt's
"test split never used for feedback / replay must not change the reward" checks, and Weave tracing
+ content-addressed checkpoints over `(stage, code, config, input)` (R7) are its traceability
spine. EnvOpt's **closed loop** (DataAgent → TrainEval → UpdateContext; the behavioral map, the
iterative environment construction, the target-conditioned refinement — E1/E2/E3/E4) is an
**RL-agent-post-training** machine; it maps almost exactly onto the **environment generator + async
self-improvement loop the PVR already defers to spike-gated follow-on tickets** (A3). Its GRPO
trainer (E6) never applies — organ-chip-sim trains no policy.

**(b) Feasibility of RSI with minimally anchored data — CONA-261 §5 + `blm-env-construction-feasibility.md`.**
A self-improving loop is feasible as a prototype **only if an external validation anchor stays in
the loop**. A loop trained purely on its own model-generated data has no external truth signal and
robustly degrades (model collapse: Shumailov et al., *Nature*). The frozen real-data anchor
(TDC Caco2_Wang + Pgp) is precisely that external signal. So **"minimally anchored data" is not a
weaker version of the vision — it is the feasibility condition that makes the recursive loop
publishable rather than collapse-prone.** EnvOpt itself keeps its signal external (a fixed trainer +
held-out private test); the organ-chip analogue is the frozen anchor delta.

**Conclusion.** The principal's reframe and the EnvOpt evaluation point the same way. The approved
PVR already carries the minimal-anchor reframe (A2) and the env-only scope with the generator and
self-improvement loop deferred (A3). Nothing in the reframe invalidates the current blueprint; the
reframe **re-contextualizes** it: organ-on-chip is the application domain, and this first
transport environment is the **substrate and the external anchor** the later RSI loop will need.

## 3 · The program spine (what the reframe makes explicit)

1. **Phase A — first environment (now, PR #117 / CONA-240).** One runnable five-verb transport
   environment over the RDKit + Boltz-2 surrogate, judged against the frozen anchor; honest
   within-ensemble uncertainty; a null finding is a valid recorded outcome. This is the publishable
   method artifact on its own terms, and it is the substrate the loop builds on.
2. **Phase B — environment generator (spike-gated follow-on).** EnvOpt's Env-Builder + independent
   acceptance gate (E3), proposing new (compound, barrier, panel) specs. Net-new; out of Phase A.
3. **Phase C — async self-improvement loop (spike-gated follow-on).** EnvOpt's loop shape (E1/E4),
   optimising the **frozen-anchor LBM-vs-baseline delta** — the external metric that keeps it
   honest. **Governing principle: minimally anchored data** — the frozen anchor is never removed
   from the loop; synthetic generation expands coverage, the anchor bounds drift.

Phases B and C are the PVR's already-deferred, spike-gated tickets. The reframe names them the
program's spine rather than optional add-ons; it does not pull them into Phase A's scope
(approvals row 211 — new scope opens a new ticket).

## 4 · Continue vs pivot (the one open choice → principal)

The honest engineering recommendation is **continue**, not pivot:

- The current anchor (TDC Caco2_Wang passive permeability + Pgp efflux, intestinal) is the
  **best-documented barrier with a clean, frozen, citable real-data anchor** — the exact external
  signal the RSI framing requires. The "lung-chip" direction is carried as the stated
  intestinal→lung limitation (A&D §10, R2/R6), not a fidelity claim.
- A pivot to another barrier (e.g. BBB / MDCK-MDR1, skin / PAMPA) swaps one anchored surrogate for
  another of the **same architecture** — it discards the built PoC, the design (PR #117) and the
  chosen anchor for **no feasibility gain**. Every well-documented barrier has the identical
  anchored-surrogate shape; the method is domain-portable by construction.
- Pursuing **fully data-free RSI now** is the one path ruled out on feasibility (model collapse,
  §2b); it is the deferred Phase C research risk, not a Phase A option.

The choice is the principal's because the reframe is vision-level and the principal explicitly left
continue-vs-pivot open. It is put on CONA-232 as the blueprint-acceptance decision: **Approve &
continue** (recommended) or **Adjust** (name the pivot domain or the change).

## 5 · Sources

- `research/envopt-adoptable-elements.md` (CONA-261, EnvOpt element → A&D mapping, feasibility §5).
- `research/blm-env-construction-feasibility.md` (model collapse / external-anchor requirement).
- `PVR.md` A2 (minimal-anchor reframe), A3 (env-only scope, loop deferred), R3/R4/R5/R7.
- A&D + build plan on PR #117 (`worktree-agent/cona-240-organ-chip-sim-design`), EnvOpt fold at `d48be270`.
