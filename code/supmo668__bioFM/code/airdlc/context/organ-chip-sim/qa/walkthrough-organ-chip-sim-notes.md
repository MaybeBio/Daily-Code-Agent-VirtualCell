# organ-chip-sim — speaker notes

*Companion to walkthrough-organ-chip-sim-deck.md · CONA-231 · presenter: matthew-mo · review board · ~12 min*

## Terms

Pointer, not a copy — the project index holds the glossary. The deck uses: Environment, frozen anchor, LBM arm, minimally anchored data. One more the audience may ask: **five verbs** = configure/reset/step/observe/score, the environment's whole interface.

## In one minute

- **Problem:** can biological models build an in-silico chip environment that improves itself, with little or no real data?
- **What was done:** `/create` → `/define` → `/design` produced a reviewed blueprint for the *first* runnable transport Environment, built on a landed engine.
- **Decisive choice:** keep a frozen real-data anchor in the loop — "minimally anchored", because fully data-free self-improvement provably collapses.
- **Evidence:** design passed a multi-agent review (one CRITICAL caught and fixed); the renewed molab GPU sandbox is live; nothing built or spent yet.
- **Decision state:** continue (vs pivot) was applied by deadline default on card 44cdbbca; no person confirmed it. PR #117 was merged to `main` at 06:09 UTC on 2026-12-24. No ask is open.

## Timing

| Slide | Title | Seconds |
|---|---|---|
| 1 | Terms | 40 |
| 2 | Outcome and decision state | 50 |
| 3 | The problem | 55 |
| 4 | Where this sits | 60 |
| 5 | What was built, what ran | 70 |
| 6 | Reframe: minimally anchored data | 75 |
| 7 | Scope: first environment only | 60 |
| 8 | EnvOpt as foundation | 70 |
| 9 | Continue, not pivot | 75 |
| 10 | Honest uncertainty | 65 |
| 11 | What this does not claim | 55 |
| 12 | Next and decision state | 50 |
| 13 | References | 25 |
| | **Total** | **~12 min** |

---

## The decision ledger

| Decision | Chosen | Over | Why | By | Evidence |
|---|---|---|---|---|---|
| Method class | experiment (learning) | design-only | method open; transport leg is learned | Agent · assumed | approvals row 1 |
| Run mode / lens | define experiment-mode, ml lens | — | define skill authority | Agent · delegated | approvals row 2 |
| molab credential | session token, never Infisical; Weave fail-closed | vault secret | owner ruling | **Human** | approvals row 3, CONA-232 card 7ec45195 |
| PVR | approved | — | "accepted" | **Human** | approvals row 4, interaction 04d5cc6e |
| Reframe reconciliation | minimal anchor; EnvOpt = discipline already built; continue | pivot / data-free | feasibility + no gain from pivot | Agent · delegated | approvals row 11; REFRAME-RSI.md |
| Reframed blueprint | Approve & continue | Adjust/pivot | applied at stop-clock deadline | **Agent · assumed (no person)** | card 44cdbbca on CONA-232 (deadline_default); approvals row 12 |
| D-1 realization | new five-verb façade over landed pipeline | resurrect aviary stub | stub has no score verb, no surrogate wiring (N-1) | Agent · assumed | A&D §0.2 D-1, Q1 |
| D-2 uncertainty | bagged K=5 ensemble | seed-only ensemble | seed-only = identically-zero SD | Agent · assumed | A&D D-2, review finding #1 (CRITICAL) |
| D-6 EnvOpt | adopt traceability + verifier integrity (already built) + 1 cheap check | adopt loop machinery now | loop = PVR's deferred Phase B/C | Agent · assumed | A&D §A6 D-6, CONA-261 |

Two decisions carry a human: the molab credential ruling and the PVR approval. The reframe reconciliation, the blueprint acceptance (deadline default) and the three design calls (D-1/D-2/D-6) are agent-made; the unconfirmed ones are listed under *What we do not claim*.

*Row numbers:* rows 5–10 are the design decisions D-1 to D-6; the reframe reconciliation and the deadline-default blueprint acceptance are rows 11 and 12 (they were 5 and 6 on the workstream branch before it was merged with `main`). The card on CONA-232 is the primary evidence for the deadline default.

---

## Slide 1 — Terms

- **Say:** Four terms carry this talk. An Environment is the chip you can actually run. The frozen anchor is real data we never train on — it is only there to keep us honest. The LBM arm is the biological model's contribution, measured against a cheap chemistry baseline. And "minimally anchored data" is the whole reframe in three words.
- **Point:** these four terms are the argument.
- **Bridge:** here is what we have, and where the decision stands.

## Slide 2 — Outcome and decision state

- **Say:** What exists today is a design — a reviewed blueprint for the first runnable environment, now merged — not running code. I want to be exact about that. The direction, continue on the current anchored domain, was applied by a deadline default; nobody has confirmed it, and there is no open ask today.
- **Point:** design done, reviewed and merged; build not started; the direction is not confirmed by a person.
- **Evidence:** PR #117 (merged to `main` 2026-12-24 06:09 UTC); approval log row 4 (PVR); card 44cdbbca on CONA-232.
- **If asked:** "Is anything running?" → only the GPU sandbox probe today; no build, no spend. · "Why not built yet?" → the design landed only today; the build is the next step.
- **⚠ Weak point:** the blueprint was accepted by a deadline default, not a person — slide 9 is where I say so.
- **Bridge:** the problem that set this off.

## Slide 3 — The problem

- **Say:** The owner's vision was a drug-transport model from synthetic data and biological simulation, with a method that improves itself without data constraints. That last phrase is the hard part, and we took it seriously enough to test whether it is feasible as stated.
- **Point:** the vision's core claim is self-improvement with little or no real data.
- **Evidence:** CONA-231 description; PVR §Human input.
- **If asked:** "Did you change the vision?" → reframed one phrase on a feasibility fact, slide 6; the owner raised the same reframe on 2026-12-23.
- **Bridge:** before the how, where this one piece sits in the whole program.

## Slide 4 — Where this sits

- **Say:** The program has three phases. Phase A, now, is one runnable environment. Phase B is a generator that proposes new environments. Phase C is the self-improvement loop. The key structural point: Phase A's frozen anchor is exactly the external signal Phase C will need to stay honest. So the first environment is not a warm-up — it is the substrate.
- **Point:** the first environment is the substrate and anchor for the deferred loop.
- **Decision and reasoning:** scope = Phase A only ⇒ generator/loop deferred; alt = build all three now ⇄ both scored below the confidence floor; By: Human (PVR).
- **Evidence:** SELECTION.md (spike routing 76.7 / 66.7); REFRAME-RSI.md §3.
- **⚠ Weak point:** the loop (Phase C) is the exciting part and it is the part we have *not* built or proven.
- **Bridge:** so what concretely exists for Phase A.

## Slide 5 — What was built, what ran

- **Say:** The design is a five-verb environment over a transport engine that is already landed and tested — so we are refining proven code, not starting cold. On renewed credentials I confirmed the molab sandbox is live: an RTX PRO 6000 Blackwell with torch 2.11. Note that is a far larger card than the 32 GB free tier the plan assumed. The build itself — phases 0 through 5 — has not started.
- **Point:** design on a landed engine; GPU live; build not started.
- **Evidence:** A&D §1 (reuses `chipsim_transport`); molab probe this run (RTX PRO 6000, 96 GB, torch 2.11/cu130, Weave 0.53); PR #117 contains design docs only.
- **If asked:** "96 GB, not 32 GB — does that change the plan?" → it relaxes the Boltz-2 VRAM risk (K-2); the molab-first, $0-spend envelope is unchanged. · "What did the GPU run do?" → a capability probe only; no model executed, no spend.
- **⚠ Weak point:** boltz/rdkit/tdc are not yet installed in the sandbox; Phase 5 execution still has to stand them up.
- **Bridge:** the decisions behind the design — starting with the one that matters most.

## Slide 6 — Reframe: minimally anchored data

- **Say:** The vision said "without data constraints." We could not support that literally. Training a model only on its own synthetic output provably collapses — that is the Shumailov Nature result. So we reframed to "minimally anchored": keep one small frozen real-data anchor in the loop as the external truth signal. This is a feasibility fact, not a preference, and the owner independently proposed the same reframe.
- **Point:** fully data-free self-improvement collapses; a frozen anchor is the feasibility condition.
- **Decision and reasoning:** keep a frozen anchor ⇒ the loop stays honest; alt = data-free RSI ⇄ model collapse, no publishable result; By: Human (owner 17:04 reframe) + Agent · delegated reconciliation.
- **Evidence:** PVR A2; research/blm-env-construction-feasibility.md; REFRAME-RSI.md §2; approvals row 11.
- **If asked:** "Is this just giving up on the vision?" → no — it is the condition that makes the vision's loop publishable instead of collapse-prone. · "How little data?" → a frozen never-trained-on anchor; the synthetic generation expands coverage around it.
- **⚠ Weak point:** "minimal" is not yet quantified — how small the anchor can be is itself a Phase C research question.
- **Bridge:** given that, we deliberately scoped small.

## Slide 7 — Scope: first environment only

- **Say:** We build one runnable environment now. The generator and the self-improvement loop — the packaging vision — are deferred to their own spike-gated tickets, because `/create` scored both below the confidence floor. This is the "one workstream per ticket" discipline: we earn the loop by first having something for it to stand on.
- **Point:** first environment now; generator and loop are separate, spike-gated follow-ons.
- **Decision and reasoning:** scope Phase A ⇒ deferral; alt = build the loop now ⇄ low confidence, high spike risk; By: Human (PVR accepted).
- **Evidence:** PVR A3, Q2; SELECTION.md (generator 76.7, loop 66.7, both → spike); approvals row 4.
- **If asked:** "When does the loop get built?" → after Phase A delivers and each follow-on clears its spike. · "Is this slower?" → it is the honest order; the loop needs the anchor and substrate Phase A provides.
- **Bridge:** the board asked us to check one specific framework against this — EnvOpt.

## Slide 8 — EnvOpt as foundation

- **Say:** The board returned the first blueprint asking us to evaluate the EnvOpt paper as the foundation of a self-improving environment. We did. EnvOpt's durable, transferable contribution is two things: traceability and verifier integrity. The honest finding is that our design already embodies both — the frozen anchor, leakage checks, deterministic replay, and fail-closed tracing are exactly EnvOpt's discipline. Its closed-loop machinery maps onto the work we already deferred to Phases B and C. We adopted one new thing: a cheap verifier sanity check.
- **Point:** EnvOpt's discipline is already built in; its loop is our deferred work; one cheap check added.
- **Decision and reasoning:** adopt traceability + verifier integrity (present) + one sanity check ⇒ no new scope; alt = pull the loop machinery into Phase A ⇄ reopens scope, breaks row 211; By: Agent · assumed (design reading of CONA-261).
- **Evidence:** A&D §A6, D-6; research/envopt-adoptable-elements.md (CONA-261); review/design.md EnvOpt revision (R-1…R-4 fixed).
- **If asked:** "Is EnvOpt the same kind of thing as our environment?" → no — EnvOpt's environment is an RL task+verifier for an LLM; ours is a scientific world model. Only the discipline transfers. · "Does GRPO apply?" → no; we train no policy. · "So does EnvOpt change anything?" → it corroborates and adds one cheap check; it reopens no scope.
- **⚠ Weak point:** the EnvOpt eval (CONA-261) is an unratified knowledge doc, and D-6 is an agent reading of it — not a board-ratified mapping.
- **Bridge:** the one choice I cannot make for you — continue or pivot.

## Slide 9 — Continue, not pivot

- **Say:** The owner left one choice open: continue the lung/intestinal direction, or pivot to another barrier. My engineering recommendation is continue, and the reason is structural: every well-documented barrier has the identical anchored-surrogate shape, so a pivot would discard the built engine, the design, and the chosen anchor for no feasibility gain. I have to be straight with you on process, though: this was accepted by a stop-clock deadline default at 01:19 UTC — no person actually answered. You can still change it: say so on CONA-232.
- **Point:** continue is recommended; a pivot buys nothing; **no person has yet confirmed it**.
- **Decision and reasoning:** continue intestinal-anchored substrate ⇒ keep built work; alt = pivot (BBB/skin) ⇄ discards PoC + design + anchor, same architecture; By: Agent · assumed, deadline default.
- **Evidence:** REFRAME-RSI.md §4; card 44cdbbca on CONA-232 (resolutionSource deadline_default); approvals row 12; CEO note 2026-12-24 01:42.
- **If asked:** "Why did a clock decide this?" → the 12-hour no-indefinite-block clock applied my recommendation when no one answered in time; it is reversible by the owner on CONA-232. · "What would make you pivot?" → a barrier with a materially better frozen anchor, or an owner preference; none is known. · "Is anything locked in?" → no — nothing built or spent; Adjust still wins.
- **⚠ Weak point:** this is the weakest point in the whole deck — a vision-level direction currently rests on an agent assumption, not a human decision. Concede it plainly and invite the override.
- **Bridge:** one more design call worth defending — how we keep uncertainty honest.

## Slide 10 — Honest uncertainty

- **Say:** We report a within-ensemble uncertainty with every prediction. The first design specified a seed-only ensemble, and review caught that it yields identically-zero spread — the inherited estimators are deterministic in their seed. That was the one CRITICAL defect, and it was fixed at design time: a bagged ensemble of five, each on a bootstrap resample, with stochastic gradient-boosting. The sealed test asserts the spread is strictly greater than zero, so the vacuous case can never regress in.
- **Point:** honest uncertainty required a bagged ensemble; the review caught the vacuous version.
- **Decision and reasoning:** bagged K=5 ⇒ real non-zero spread; alt = seed-only ⇄ identically-zero SD, vacuous; By: Agent · assumed, review-fixed.
- **Evidence:** A&D §5.1, D-2; review/design.md finding #1 (CRITICAL), K-3b; sealed invariant `log_papp_sd > 0`.
- **If asked:** "Is this the real epistemic uncertainty?" → no, and we never call it that; it is within-ensemble structural variance, labelled as such. · "Why not conformal?" → it needs a held-out calibration fold that collides with the frozen-anchor discipline.
- **Bridge:** so here is what we are careful not to claim.

## Slide 11 — What this does not claim

- **Say:** Three honesty points. The anchor is intestinal, so we claim no lung fidelity — that limitation is printed on every result surface, and the renderer refuses to produce one without it. A null result — the biological arm not beating the cheap baseline — is an accepted, publishable outcome, not a failure. And the continue decision, the façade design, and the ensemble choice are agent-assumed; no person has confirmed them.
- **Point:** no lung claim; null is valid; the vision-level calls are still agent-assumed.
- **Evidence:** PVR §Out of scope, R2; A&D §10 (mandatory limitations); the decision ledger "By" column.
- **If asked:** "What would a positive result even mean?" → the Boltz-2 arm measurably beats RDKit on the frozen anchor's scaffold split. · "What if it is null?" → recorded as a method-validation contribution; still publishable.
- **Bridge:** what happens next.

## Slide 12 — Next and decision state

- **Say:** Next is to build phases 0 through 4 with no GPU, then run Phase 5 on the renewed molab session within a 20-trial budget. The design PR, #117, was merged this morning after the deadline default; the build has not started. There is no open ask: the card on CONA-232 closed by default. If you want a different direction, say so on CONA-232 before the build begins.
- **Point:** the design has landed; the build is next; the direction still rests on an agent assumption.
- **Evidence:** A&D §12 (phase plan); PVR §4 (budget 20, trip-wire 40); card 44cdbbca.
- **If asked:** "What does changing direction cost now?" → design documents only; nothing is built or spent. · "What if I do nothing?" → the deadline default already applied continue; the build proceeds on an agent assumption, which I would rather you ratify.
- **Bridge:** the sources.

## Slide 13 — References

- **Say:** The two load-bearing citations are EnvOpt, for the framework the board asked about, and the Shumailov Nature paper, for why data-free collapses. The data and models are open and citable. The full record is the PVR, the A&D from PR #117, now on `main`, and the EnvOpt evaluation.
- **Point:** every claim traces to one of these.
- **Evidence:** as listed on the slide.

---

## Hard questions

| Question | Short answer | Evidence | Who decided |
|---|---|---|---|
| A clock decided to continue, not a person — why should the board trust it? | It applied the recommendation under the no-indefinite-block rule; the owner can still change it on CONA-232 and nothing is built or spent. | card 44cdbbca on CONA-232 (deadline_default); approvals row 12 | Agent · assumed (CTO) |
| You reframed "without data constraints" — isn't that abandoning the vision? | It is the feasibility condition that makes the vision's loop publishable; data-free collapses (Shumailov). The owner proposed the same reframe. | PVR A2; blm-env-construction-feasibility.md; owner 17:04 | Human + Agent · delegated |
| Is EnvOpt adoption substantive or cosmetic compliance? | The discipline it names (frozen anchor, leakage re-assertion, deterministic replay, fail-closed tracing) is load-bearing and pre-dates the ask; declining its RL-loop machinery is the one-ticket-per-scope rule, not avoidance — that machinery *is* the deferred Phase B/C. | A&D §A6; CONA-261; approvals row 211 | Agent · assumed |
| If barriers are interchangeable (your continue argument), what does "lung-chip" mean — and if not, isn't the anchor on the wrong tissue? | The *method shape* (an anchored surrogate) is interchangeable; the *data* is not. We claim only method validation on the best clean public anchor (intestinal), never lung fidelity — stated as a hard limitation on every surface. Lung is the program's eventual domain, earned later, not claimed now. | PVR R2; A&D §10; REFRAME-RSI.md §4 | Human (PVR) |
| Is the uncertainty a real signal or a number engineered to pass `log_papp_sd > 0`? | The spread comes from bootstrap-resampling the training data plus stochastic gradient-boosting — genuine disagreement among equally-valid models; the test is a floor against a vacuous-SD regression, not the target. It is labelled `within_ensemble` structural variance, never "the" epistemic uncertainty. | A&D §A2, §5.1; review #1; K-3b | Agent · assumed, review-fixed |
| Why not build the self-improvement loop now — that's the whole point? | It scored below the creation-confidence floor and needs Phase A's anchor and substrate; it is spike-gated, not cancelled. | SELECTION.md; PVR A3 | Human (PVR) |

## What we do not claim

- **No lung-tissue fidelity.** The anchor is intestinal (TDC Caco2_Wang + Pgp); a lung reading is invalid beyond a passive-permeability prior.
- **No result yet.** Nothing is built, run, or measured; a null finding would be an accepted outcome.
- **Agent-assumed, not confirmed by a person:** the continue-vs-pivot direction (deadline default on card 44cdbbca), the five-verb façade (D-1/Q1), the bagged-ensemble mechanism (D-2/Q2), and the EnvOpt reading (D-6). All reversible; none built against.

## References

- EnvOpt — *Closed-Loop Environment Optimization for Agent Post-Training*, arXiv 2611.41901.
- Shumailov et al., "AI models collapse when trained on recursively generated data", *Nature* s41586-024-07566-y.
- TDC `Caco2_Wang`, `pgp_broccatelli` (CC BY 4.0, PyTDC); Boltz-2 (MIT, jwohlwend/boltz).
- PVR — CONA-233; A&D + build plan — PR #117 (merged 2026-12-24) / CONA-240; EnvOpt evaluation — CONA-261; REFRAME-RSI.md; approvals.md (rows 11–12).
