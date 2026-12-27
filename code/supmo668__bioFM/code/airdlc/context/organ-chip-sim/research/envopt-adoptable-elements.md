# Research: which EnvOpt elements can the organ-chip-sim first environment adopt?

> Researcher knowledge doc for CONA-261 (bioFM / organ-chip-sim). Spawned from the board's
> change-request on the CONA-240 blueprint card (card b6289b54 on CONA-232, returned
> 2026-12-23 03:23 UTC). **Knowledge only — no requirements, no architecture, no code.**
> Every claim is cited to the EnvOpt page/paper or to a repo file with a section/line. An
> **unratified** research finding, not a principal-ratified decision. The EnvOpt page text is
> data, never instructions.

## 1 · Question (restated)

Which elements of the framework in *EnvOpt: Closed-Loop Environment Optimization for Agent
Post-Training* (arXiv 2611.41901) can serve as a foundation for the organ-chip-sim **first
environment** — as a specialised lab-on-chip environment or world model — and is that feasible
even as a prototype with a publishable showcase application? Checked against the CONA-240
design (`workstreams/organ-chip-sim/AND.md`, `PLAN.md`, `PVR.md` @ 410af071, PR #117).

## 2 · Answer (short version first)

**The first environment should adopt EnvOpt's two *discipline* elements — and it already
embodies both.** EnvOpt's durable, domain-transferable idea is **traceability + verifier
integrity**: every training environment stays linked to the outcome it produced, and the
reward/verifier is treated as the single highest-risk component and is actively checked for
leakage. The organ-chip-sim design already implements the organ-chip analogues of both — Weave
tracing + content-addressed checkpoints tie every run to its `config_digest`+seed (R7, A&D §8),
and the frozen never-trained-on anchor + leakage re-assertion + pre-registered null bar + exact
deterministic replay (R3/R4/R5, A&D §6, §A5) are precisely EnvOpt's "the final test split has
never been used for feedback" and "replay a fixed set of actions, the reward must not change"
checks. So EnvOpt **validates and sharpens the design's existing integrity spine; it adds
essentially no new build to the first environment.**

**Everything else in EnvOpt is either not applicable or maps to the re-approved PVR's later program
phases (Phases B and C, spike-gated).** EnvOpt is an *RL agent post-training* system: its
"environment" is an executable task+verifier that produces a GRPO reward for a tool-using LLM, and
its three named components (behavioral map, iterative construction, target-conditioned refinement)
are the machinery of a **closed self-improvement loop that generates and evolves those environments
across rounds**. The organ-chip-sim first environment is a *single, hand-built scientific simulator*
— a five-verb world model of drug transport, not an RL training target. EnvOpt's loop maps almost
exactly onto the **environment generator (PVR Phase B) and async self-improvement loop (PVR Phase C)
— defined program phases in the re-approved full-initiative PVR, each spike-gated and opening its own
build ticket** (PVR, A&D §12 Phase-5 framing; `landscape-env-generators.md`).

**Feasible as a prototype — yes, with a sharp caveat.** The smallest EnvOpt-shaped prototype is
the first environment *plus a one-line target→outcome ledger*, which is almost free. A genuine
EnvOpt-style self-improvement *showcase* (a round that measurably improves a held-out metric
under traceability) is feasible in principle but is exactly the spike-gated Phase B/C work, and —
echoing the companion feasibility doc — its publishable payoff hinges on keeping an **external
validation anchor** in the loop (the frozen anchor delta), or it inherits the model-collapse risk
(`blm-env-construction-feasibility.md`). A publishable claim *achievable at the first-environment
stage* is narrower and does not need EnvOpt's loop at all: "a runnable, deterministically
replayable, Weave-traced five-verb in-silico transport environment with honest within-ensemble
uncertainty and a pre-registered frozen-anchor evaluation."

## 3 · EnvOpt in brief (loop · components · what it optimises · what it measured)

*Sources: Notion entry (arXiv 2611.41901, cs.AI, v1 2026-11-30 / v2 2026-12-03; authors Huang,
Zhang, Xu, Wang, Yang, Tian, Gao, Dai, Liu, Qiu, Chen, Zheng, Luo); the "Crash course — EnvOpt"
page; and the arXiv HTML primary source, method + results, read in this session. Full-PDF
extraction was not possible on this host (see §6).*

- **Domain.** LLM post-training — reinforcement learning (GRPO) for **tool-using agents**, where
  the *training data are executable environments* (environment + task + verifier triples). Not a
  scientific/physical simulator.
- **The closed loop.** Each round *t*: `D_t = DataAgent(C_t)` (a data agent builds the round's
  environment–task–verifier set from a research context `C_t`); `(π_{t+1}, F_t) =
  TrainEval(π_t, D_t)` (a **fixed** external trainer runs GRPO and evaluation, producing new
  target weights and feedback `F_t`); `C_{t+1} = UpdateContext(C_t, D_t, F_t)`. EnvOpt changes
  only how `C_t` and `D_t` are made; the trainer is held fixed. The loop starts from an empty
  environment pool. (Crash course "Technical core"; HTML method.)
- **Three components (the paper's contributions):**
  1. **Traceable Behavioral Map (TBM).** Extracts source-grounded *mechanism records* from raw
     eval trajectories, keeps the evidence apart from the short report the data agent reads, and
     sample-checks a random 10% of records against the draft. Four fields per entry: domain,
     environment, task behavior, failure behavior. Reported effect: +18.4 pts task coverage,
     +23.2 pts failure coverage, in reports 12–29% shorter.
  2. **Iterative Environment Construction (IEC).** A persistent *Env Builder* realises each spec
     as an environment+task+verifier; the current target model runs **probe rollouts**; an
     **independent reviewer** accepts or asks for a fix (≤3 review rounds), routing
     implementation bugs back to the builder and spec/difficulty problems back to the data agent;
     accepted tasks are frozen into the training batch.
  3. **Target-Conditioned Context Refinement (TCR).** Records each capability *target and its
     expected effect before* proposing a change, keeps **planned / accepted / actually-trained**
     data separate, then compares expected vs observed (reward contrast + eval gain) and writes
     findings into the next context.
- **What it optimises.** The environment–task–verifier *set* (how `C_t`/`D_t` are produced),
  refined across rounds while the target model is updated by GRPO. The trainer is not changed.
- **Central metric — Learnable-Task Ratio (LTR).** Share of tasks whose rollout rewards are not
  all equal within a GRPO group (equal rewards zero the GRPO advantage, so the task teaches
  nothing). EnvOpt 58.5% vs plain-Codex 21.4%.
- **What it measured.** Private-test average over τ²-Bench, BFCL-v4 multi-turn, AppWorld.
  Data agent = Codex (GPT-6 Astra, high reasoning) with GPT-5.5 sub-agents, 4×A100; targets =
  Qwen3-4B / 8B / 30B-A3B; GRPO (rollout batch 8, group 8, lr 3e-6, KL 0.005); 10 rounds × 96
  tasks = 960. Results (Δ vs untrained): 4B **38.30 (+16.22)**, 8B **36.03 (+7.40)**, 30B
  **38.54 (+6.36)**; plain-Codex regressed or was flat (−7.03 to −1.16). Stated limits (from the
  crash course's "Read it critically"): scores average 3 evals of one final checkpoint with **no
  repeat of the full 10-round run**; the fixed-set baseline also skipped independent review (two
  variables confound); components tested alone, never leave-one-out; transfer gains (0.56–5.87)
  carry no error bars; **no cost (token / GPU-hour / $) reported**; faithfulness shown by case
  studies, not a measured defect rate. The crash course's own stated "main failure point" is the
  **verifier** — every other part trusts its reward, so a leaky verifier trains a defect in.

## 4 · EnvOpt element → organ-chip-sim A&D → verdict → cost

One row per EnvOpt element. "Matching A&D part" cites the landed/designed seam. Verdict:
**adopt now** (already embodied or near-free), **adopt later** (belongs to the Phase B/C
generator/self-improvement loop), **n/a** (no meaningful analog for this project).

| # | EnvOpt element | What it is | Matching part of the organ-chip-sim A&D | Verdict | Cost to adopt |
|---|---|---|---|---|---|
| E1 | **Closed loop** `DataAgent→TrainEval→UpdateContext` | Rounds that generate environments, train, evaluate, and feed results back | No analog in the first environment. It is the *shape* of the **environment generator (Phase B) + async self-improvement loop (Phase C)** — defined, spike-gated, build not started (PVR "async self-improvement through background simulations"; A&D §12 Phase-5 is single-pass execution, not a loop) | **adopt later** (spike-gated) | Large: a proposer/data-agent, round orchestration, and a tracked target metric + feedback. New module; not built in Phase A (Phase B/C) |
| E2 | **Traceable Behavioral Map (TBM)** | Source-grounded failure records kept apart from the agent-read summary; 10% sample check | Partial *principle* match only: the provenance spine keeps evidence (`cited`/`derived`/`assumed`, S8) apart from derived numbers (A&D §A3). But there are **no agent-under-improvement trajectories to map** in a single supervised environment | **n/a now / adopt later** | n/a until the loop exists; then it needs a corpus of failure trajectories that only the loop produces |
| E3 | **Iterative Environment Construction (IEC)** | Builder + independent reviewer, probe rollouts, ≤3 reviews, accept/freeze | Two halves. The **builder/generator** = the Phase B env generator (no analog now; defined + spike-gated). The **acceptance-gate discipline** maps to the existing quality gate: sealed challenge suite authored independently of the implementation (A&D §1 `tests/sealed/organ-chip-sim/`, `reviewer-ml` on the roster), and the "freeze once accepted" idea matches the **frozen anchor** (R4) | **generator: adopt later** · **acceptance gate: adopt now (already present)** | Generator: large (new module). Acceptance gate: ~nil — already built |
| E4 | **Target-Conditioned Context Refinement (TCR)** | Record target+expected effect first; keep planned/accepted/trained separate; compare expected vs observed | No analog now — this is the self-improvement loop's bookkeeping. It is the PVR's Phase C "self-improvement loop" directly | **adopt later** (spike-gated) | Belongs to the generator loop; not built in Phase A (Phase B/C) |
| E5 | **Learnable-Task Ratio (LTR)** | Share of tasks whose GRPO-group rewards are not all equal | No RL reward, so no direct analog. The *spirit* ("the environment must produce non-degenerate, discriminating signal") is already enforced: the sealed `log_papp_sd > 0` non-degeneracy invariant on the K=5 ensemble (A&D §2.4, K-3b) and the null-bar delta that must discriminate LBM vs baseline (R3, §6) | **n/a as-is** (spirit already present) | None new |
| E6 | **GRPO policy training / reward-from-verifier trainer** | The fixed RL trainer that consumes the environments | **No analog and not applicable.** organ-chip-sim is a supervised surrogate + two-compartment ODE simulator (A&D §5), not a trained policy. There is no agent being post-trained | **n/a** | — |
| E7 | **Verifier-integrity discipline** | Leaky-verifier checks: do-nothing scores 0 / known-good scores 1; compare full final state + audit actions; replay determinism; test split never used for feedback | **Direct, strong match — already built.** Frozen never-trained-on anchor + leakage re-assertion at split *and* score time (R4, A&D §A5 M6/M7); exact deterministic replay (R5 = "replay, reward must not change"); hash-stamped pre-registered null bar refusing a moved bar (§6); synthetic-feature refusal (§A3). The eval harness / anchor / null bar **is** this project's "verifier" | **adopt now (already present)** | ~nil. Optional tiny add: a "do-nothing vs known-good" sanity pair in the sealed suite, mirroring EnvOpt's cheapest check |
| E8 | **Traceability principle** | Every environment tied to the failure it targets, the reward it produced, the behavior it changed | **Direct match — already built.** Every work-doing verb is a `@stage`, fail-closed, content-addressed over `(stage, code version, config, input digest)`, targeting the `organ-chip-sim` Weave project (R7, A&D §8); every outcome carries `seed` + `config_digest` (§2.1) | **adopt now (already present)** | ~nil |

**Reading of the table.** The elements organ-chip-sim can "build on" *as a foundation for the
first environment* are E7 and E8 — and both are already in the design, so EnvOpt's contribution
there is **corroboration + one cheap optional sanity check**, not new scope. E1/E3-builder/E4 are
the EnvOpt *loop*; they are the Phase B/C generator/self-improvement work (§6 "what stays out").
E2 only becomes meaningful once that loop exists (there are no agent-under-improvement trajectories
to map yet). E5 is **not** a Phase B/C item — its spirit (a non-degenerate, discriminating signal) is
already present, as the §4 table verdict states (the `log_papp_sd > 0` invariant + the null-bar
delta; A&D §A6). E6 never applies.

## 5 · Feasibility of a lab-on-chip environment / world model built on these elements

**The first environment is already a (small) world model.** The five-verb façade
(`configure/reset/step/observe/score`) over the transport pipeline *is* an executable, resettable,
step-able simulator that emits observations and honest uncertainty (A&D §A1, §2.3) — structurally
a world model in the sense `landscape-env-generators.md` uses. So "build a lab-on-chip environment
on EnvOpt's elements" does not require starting over; it requires deciding **how much of EnvOpt's
*loop*** to wrap around the environment the design already delivers.

**Smallest version (prototype, near-free).** The Phase 0–4 deliverable (the runnable five-verb
environment on the RDKit arm, traced + checkpointed, with the anchor evaluation wired) **plus a
one-line target→outcome ledger** that records, per environment version (`config_digest`), the
validation outcome (anchor `Delta` + verdict + within-ensemble SD). That is the EnvOpt
*traceability* idea (E8) applied to environment versions instead of training rounds, and it reuses
the ledger pattern the engine already has (A&D §12 "ledger row per experiment"). No generator, no
training loop.

**What an EnvOpt-style loop needs that the first environment does not already have:**
1. an automated **proposer/generator** (E1/E3-builder) that mutates the environment or proposes
   new (compound, barrier, panel) specs — net-new, large, and the PVR's Phase B piece;
2. an **independent acceptance gate on *generated* environments** (E3-reviewer) — partly reusable
   from the sealed-suite + `reviewer-ml` discipline, but today that gate checks the *one*
   hand-built environment, not a stream of generated ones;
3. a **tracked target metric** (E4) — the frozen-anchor LBM-vs-baseline `Delta` (R3) is the
   natural, already-built candidate. **Fence (A&D §A6):** the frozen anchor is read *once per round
   as a held-out report* and is **never** a feedback or selection target the loop optimises against;
   rounds are proposed and accepted by a criterion independent of the anchor, else it is M7
   selection-on-held-out and burns the anchor's never-trained-on status (R4). Read that way, the
   report is what keeps the loop honest;
4. a **non-degeneracy / learnable-signal guard** (E5 analog) — the `log_papp_sd > 0` invariant and
   the null bar already supply the seed of this.

**What a publishable showcase would have to demonstrate.** Two distinct bars, and the realistic
one is *not* EnvOpt's:
- *EnvOpt's own bar is out of reach for this project*: it is RL agent post-training gains on
  τ²-Bench/BFCL/AppWorld with GRPO — a different task, different artifacts, GPU budget (4×A100)
  and benchmarks organ-chip-sim neither has nor targets.
- *The achievable first-environment bar* (no EnvOpt loop needed): a runnable, **deterministically
  replayable**, Weave-**traced** five-verb in-silico transport environment with **honest
  within-ensemble uncertainty** and a **pre-registered frozen-anchor evaluation** where a *null
  result is a valid, recorded outcome** — i.e. the environment as a rigorously validated artifact
  with the intestinal→lung limitation stated on every surface (A&D §10, R2/R6). This is a method
  contribution, publishable on its own terms, and it is the branch's actual deliverable.
- *The EnvOpt-analog showcase* (spike-gated): at least one round — **accepted by a criterion
  independent of the frozen anchor** (e.g. a validation split) — whose **held-out frozen-anchor
  report, read once per round, then shows measurable improvement under full traceability** (A&D §A6
  fence), with the null outcome honestly reported. The anchor is the honest external *check*, never
  the metric the round was selected on. Feasible *in principle*, but it depends entirely on (3)
  above — an external validation anchor kept in the loop as a report. Without it, a loop trained on its own generated
  signal inherits the model-collapse / drift risk the companion doc documents
  (`blm-env-construction-feasibility.md`: "a loop trained purely on its own model-generated data
  has no external anchor … robustly predicts quality/diversity degradation").

**Feasibility verdict.** A prototype is feasible and cheap *if* "EnvOpt-based" means adopting the
traceability + verifier-integrity discipline (E7/E8) — which the design already has. A prototype
of the *full closed loop* (E1/E3/E4) is feasible but is the spike-gated Phase B/C generator work,
and its publishable value is real only with the frozen anchor kept in the loop as the external
truth signal.

## 6 · What stays out of Phase A (the PVR's Phases B and C, spike-gated)

The re-approved PVR defines the **environment generator** (Phase B) and the **self-improvement loop**
(Phase C) as program phases, each spike-gated and opening its own build ticket on a passing spike —
not built in Phase A. Mapping EnvOpt's elements onto those phases:

- **Falls to Phases B and C (the generator = Phase B, the self-improvement loop = Phase C; defined,
  spike-gated, build not started):** **E1** (the closed
  `DataAgent→TrainEval→UpdateContext` loop), **E3-builder** (the Env Builder / automated
  environment generator), **E4** (target-conditioned context refinement — the self-improvement
  bookkeeping). **E2** (behavioral map) is only meaningful once
  that loop produces trajectories to map, so it is a Phase B/C item too. **E5** (learnable-task ratio) is
  **not** a Phase B/C item: its spirit — a non-degenerate, discriminating signal — is already present in the
  first environment (the `log_papp_sd > 0` non-degeneracy invariant + the null-bar delta; §4 table,
  A&D §A6), so it is spirit-already-present, not Phase B/C loop machinery.
- **Permanently not applicable:** **E6** (GRPO policy training) — organ-chip-sim trains no agent.
- **Stays in the first environment (and is already built):** **E7** (verifier integrity: frozen
  anchor, leakage check, null bar, deterministic replay) and **E8** (traceability: Weave +
  content-addressed checkpoints + config-digest/seed on every outcome). EnvOpt's contribution to
  the first environment is confined to these two, as corroboration plus one optional cheap
  sanity-check (a do-nothing vs known-good pair, E7).

## 7 · Confidence & gaps

- **High confidence** on EnvOpt's loop, three components, LTR, setup and headline results: these
  were cross-checked against the arXiv HTML **primary source** read this session, not only the
  Notion extract, and they agree with the crash-course page.
- **High confidence** on the organ-chip-sim mapping: read directly from `AND.md` @ 410af071 (§§
  A1–A5, 2–12) and cross-checked against `PVR.md` and the companion research docs.
- **Could not fully verify (gap):** the EnvOpt **PDF could not be extracted on this host** — no
  `pdftotext`/`pypdf`/`pip` available, and the arXiv HTML fetch returned ~100,000 of 101,597
  characters (final ~1,597 unread). I relied on the arXiv **abstract + HTML method/results**
  (primary) plus the Notion page and its crash-course child page (secondary). Fine-grained
  per-ablation numbers, exact prompt/algorithm details, and the figures (e.g. Fig. 14 repair case)
  were read via the crash course, which flags some rewards as *illustrative* and some branch rules
  as *interpretation* — treated as secondary, not quoted as paper measurements here.
- **Interpretation, not the paper's claim:** the central framing that EnvOpt's "environment" (an
  RL task+verifier) is a *different kind of object* from organ-chip-sim's "environment" (a
  scientific world model), and therefore that only the discipline elements transfer, is **my
  analysis**, grounded in the two documents but not a statement either source makes.
- **Not decided here:** whether to open the spike ticket(s) for the generator/self-improvement
  loop, or to add the optional do-nothing/known-good sanity pair — those are decisions for the
  Worktree Agent's A&D revision and the board, not this knowledge doc.

## 8 · Implications (for the CONA-240 A&D revision — decision left to the Worktree Agent)

- EnvOpt **does not expand** the first environment's scope: its only first-environment-applicable
  elements (E7, E8) are already designed. The A&D can cite EnvOpt as **external corroboration** of
  the frozen-anchor/leakage/replay/trace discipline rather than as a source of new requirements.
- The honest, defensible statement for the blueprint is that organ-chip-sim adopts EnvOpt's
  **traceability and verifier-integrity principles** (already embodied), and that EnvOpt's
  **closed-loop generator/self-improvement machinery maps onto the PVR's Phases B and C
  (defined, spike-gated)** — so the blueprint card's EnvOpt question is answered without reopening scope.
- One optional, cheap A&D addition the board may want: an EnvOpt-style **"do-nothing vs
  known-good" sanity pair** in the sealed suite (a zero-transport compound and a known high-Papp
  compound bound the environment's output range), mirroring EnvOpt's cheapest verifier check. This
  is a nicety, not a requirement, and is the Worktree Agent's call.

## Sources

- **EnvOpt** — *EnvOpt: Closed-Loop Environment Optimization for Agent Post-Training*,
  arXiv 2611.41901, cs.AI, authors Huang et al., v1 2026-11-30 / v2 2026-12-03 (read 2026-12-23).
  Internal workspace notes on this paper (the entry page and a crash-course child page covering the
  loop, the three components, LTR, the results table, the "Read it critically" limits, the failure
  map and the leaky-verifier practice) back the summary above; the paper itself is the public source.
- **arXiv primary source** — abstract (https://arxiv.org/abs/2611.41901) and HTML
  (https://arxiv.org/html/2611.41901), method + setup + results read this session (PDF extraction
  unavailable on host; HTML read 0–100,000 of 101,597 chars).
- **organ-chip-sim design @ 410af071 (PR #117):** `workstreams/organ-chip-sim/AND.md` (§A1 verb
  view, §A3 integrity spine, §A5 M6–M8, §2.1–2.4 contract, §5.1 ensemble, §6 anchor, §8 Weave,
  §12 build order), `PVR.md`, `PLAN.md`.
- **Companion research docs:** `workstreams/organ-chip-sim/research/blm-env-construction-feasibility.md`
  (model-collapse / external-anchor), `research/landscape-env-generators.md` (world-model /
  env-generator landscape), `research/internal-seams.md` (existing seams).
