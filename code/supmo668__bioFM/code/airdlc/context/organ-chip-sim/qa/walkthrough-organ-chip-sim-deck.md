# organ-chip-sim — From Vision to Environment

*Walkthrough deck · CONA-231 · presenter: matthew-mo · audience: review board · ~12 min · 2026-12-24*

> Status of the work shown (2026-12-24, 06:30 UTC): design complete, reviewed and merged to `main` (PR #117, merged 06:09 UTC). Build **not** started, nothing spent or deployed. The blueprint was accepted by a stop-clock deadline default, not by a person.

---

## Slide 1 — Terms (open these first)

| Term | One line |
|---|---|
| **Environment** | a runnable in-silico chip: feed a compound, it computes a transport outcome |
| **Frozen anchor** | real measured data, held out and never trained on, read only to score honesty |
| **LBM arm** | the biological-model (Boltz-2) feature path, compared against a cheap chemistry baseline (RDKit) |
| **Minimally anchored data** | mostly-synthetic generation that always keeps one frozen real-data anchor as the truth signal |

**Why "lung-chip"?** The program's name is lung-on-chip; the first environment's real-data anchor is *intestinal* permeability — the closest clean, citable public dataset. The intestinal→lung gap is a stated limitation, not a claim (slide 11).

---

## Slide 2 — The outcome, and where the decision stands

- **Built:** the design for the first runnable drug-transport Environment, reviewed, gated and merged.
- **Decision:** continue the intestinal-anchored first environment — applied by deadline default; no person has confirmed it. No ask is open.
- **Not yet done:** no code built, nothing run on GPU, nothing spent.

---

## Slide 3 — The problem, in the owner's words

> "a viable drug transport model based on synthetic data, & biological simulation models … derive methodology to build the environment … without data constraints, to be a fully autonomously improve method that ride on the capabilities of BLM (biological language models)"

*Verbatim from the CONA-231 description; "…" marks omitted words.*

The question underneath: **can biological models build an environment that keeps improving itself — on little real data?**

---

## Slide 4 — Where this sits

```mermaid
flowchart LR
  V["Vision<br/>self-improving env"] --> A["Phase A<br/>first environment<br/>(now)"]
  A --> B["Phase B<br/>generator<br/>(spike-gated)"]
  B --> C["Phase C<br/>self-improve loop<br/>(spike-gated)"]
  A -.frozen anchor.-> C
```

Phase A is the base the later loop stands on; its frozen anchor is the external truth signal Phase C needs. *Spike-gated* = a follow-on only starts after a small feasibility probe clears it.

---

## Slide 5 — What was built, and what has run

| Piece | State |
|---|---|
| Five-verb Environment design (configure/reset/step/observe/score) | designed, reviewed |
| Frozen real-data anchor + leakage check | designed (reuses landed engine) |
| molab GPU sandbox (renewed session) | **live** — 96 GB GPU, far above the 32 GB planned-for |
| Build (the five build phases) | **not started** |

The design refines a landed, tested transport engine — not a blank page. The renewed GPU confirms the compute path works and relaxes the memory risk; no model was run.

---

## Slide 6 — Decision: reframe to minimally anchored data

- **Chosen:** keep a small frozen real-data anchor in the loop.
- **Over:** fully data-free self-improvement (the literal vision).
- **Why:** fully-synthetic retraining is proven to collapse (Shumailov, *Nature*).
- **By:** Human (owner reframe) + Agent · delegated reconciliation.

---

## Slide 7 — Decision: scope is the first environment only

- **Chosen:** build one runnable environment now.
- **Over:** building the generator and the self-improvement loop in this ticket.
- **Why:** both scored below the creation-confidence floor → spike-gated follow-ons.
- **By:** Human (PVR accepted, 2026-12-22).

---

## Slide 8 — Decision: how EnvOpt is adopted

- **Board asked:** build the first environment on the EnvOpt framework.
- **Decided:** adopt its transferable discipline (traceability + verifier integrity) — already embodied — and add one cheap verifier check.
- **Deferred:** its closed-loop machinery maps onto Phases B/C, not this ticket.
- **By:** Agent · assumed, from the EnvOpt evaluation (CONA-261).

---

## Slide 9 — Decision: continue, not pivot

- **Chosen:** continue the intestinal-anchored transport environment.
- **Over:** pivot to another barrier (BBB, skin).
- **Why:** a pivot swaps one anchored surrogate for an identical one, discarding built work.
- **By:** Agent · assumed — accepted by **deadline default, not a person**.

---

## Slide 10 — Decision: honest uncertainty needs a bagged ensemble

- **Chosen:** a bagged K=5 surrogate ensemble.
- **Over:** a seed-only ensemble (first specified).
- **Why:** seed-only gives identically-zero spread — a vacuous uncertainty.
- **By:** Agent · assumed; caught as the review's one CRITICAL defect, fixed in design.

---

## Slide 11 — What this does not claim

- No lung-tissue fidelity — the anchor is intestinal; stated as a limitation on every result.
- No positive result yet — a null finding is an accepted, publishable outcome.
- The continue-vs-pivot direction and the design/uncertainty calls are **agent-assumed**; no person has confirmed them.

---

## Slide 12 — Next, and where the decision stands

- **Next:** build the four no-GPU phases, then the GPU execution phase on the renewed molab session.
- **Design landed:** PR #117 was merged to `main` on 2026-12-24 at 06:09 UTC, after the deadline default. The build has not started.
- **No open ask:** the decision card on CONA-232 closed by deadline default (01:19 UTC). The owner can still change the direction on CONA-232; nothing is built against it.

*(The build's five phases sit inside program Phase A of slide 4; Phases B/C are separate tickets.)*

---

## Slide 13 — References

**Published**
- EnvOpt — *Closed-Loop Environment Optimization for Agent Post-Training* (arXiv 2611.41901 per the project record; id not re-verified here).
- Shumailov et al., *Nature* s41586-024-07566-y — model collapse without an anchor.
- TDC Caco2_Wang + Pgp (CC BY 4.0); Boltz-2 (MIT).

**Internal record**
- PVR (CONA-233) · A&D + plan (PR #117, merged / CONA-240) · EnvOpt eval (CONA-261) · REFRAME-RSI.md.
