# A&D review record — organ-chip-sim (CONA-240)

Multi-agent review of `AND.md` + `PLAN.md` (the `/design` quality gate, adapted to the artifact),
run on branch `worktree-agent/cona-240-organ-chip-sim-design`. Roster: **reviewer-design**
(plan-validity + interface fidelity against the landed engine) and **reviewer-ml** (learning
validity, the `ml` lens — M6/M7/M8; M1–M5 N/A for supervised code). Both reviews are grounded in
`projects/chipsim-transport/chipsim_transport/` and quote file:line.

## Verdict

The design is sound and well-grounded; one **CRITICAL** defect was found and fixed at design time,
plus six lower findings, all resolved in the A&D/plan before hand-off.

## Findings and dispositions

| # | Sev | Finding | Disposition |
|---|---|---|---|
| 1 | CRITICAL (design) / HIGH (ml) | R2's within-ensemble uncertainty, as first specified (K members "differ only by seed" on the same fold), yields **identically-zero SD** — the inherited `GradientBoosting*` (defaults `subsample=1.0`/`max_features=None`), `Ridge`, `LogisticRegression` are deterministic in `random_state`. Both reviewers confirmed SD=0 empirically on sklearn 1.10.0. U1 would be a vacuous constant and P1.1's check would not catch it. | **Fixed.** D-2 refined to a **bagged** ensemble (bootstrap-resampled train fold + GBT `subsample<1.0`/random `max_features`; `TransportSurrogate.fit` gains those params — D-5 exception). §2.4/P1.1 seal **`log_papp_sd > 0`** on a non-degenerate fixture. Approval row 9 (corrects row 6). Risk K-3b. |
| 2 | MEDIUM (design) | `weave_project` was not plumbed: `@stage`→`init_tracing()` reads the project from `CHIPSIM_WANDB_PROJECT`/default `chipsim-transport-poc`, with no path from `EnvConfig`. Runs would trace to the predecessor's project. | **Fixed.** §2.3/§8: `configure()` sets `CHIPSIM_WANDB_PROJECT=config.weave_project` before any `@stage`; `obs/` stays unchanged; P2.5 seals the resolved target is `organ-chip-sim`. |
| 3 | MEDIUM (design) | The anchor-delta eval seed set was unspecified; `EnvConfig` carried only a scalar `seed`, leaving R5 exact-replay of the delta undefined. | **Fixed.** `EnvConfig.anchor_seeds` is a **pinned** list (≥5, M8); §2.3/§6 use it; R5 now reproduces the `anchor_delta` value/spread/verdict exactly. |
| 4 | MEDIUM (design) | P3.1 "verify a `Delta` with a verdict is attached" is **not reachable without a GPU** — a `Delta` needs both arms, and the LBM arm is `UNAVAILABLE` pre-Phase-5; a synthetic substitute is refused. | **Fixed.** P3.1's verify scoped to the no-GPU-reachable state (fallback `ArmScore` over ≥5 seeds, null bar hash-checked, M7 re-asserted, `anchor_delta=None` + LBM `UNAVAILABLE`); verdict logic unit-tested via `EvalHarness.delta()` on fabricated scores; the real two-arm delta stays P5.4. |
| 5 | LOW (design) | `canonical_id` raises `CorpusError`, not the `MalformedCompoundError` §2 promises. | **Fixed.** §2.1/§2.3: `reset` catches `CorpusError` and re-raises `MalformedCompoundError`, so the sealed suite asserts the env's own type. |
| 6 | LOW (design) | `molab.py` probe/docstring strings still name "Infisical /dev/molab", contradicting D-3's no-Infisical ruling. | **Fixed.** §2.5/§7 and P3.2 add scrubbing those operator-facing strings to the owner-renewal framing. |
| 7 | LOW (design) | P1.4 "`dt_s` stable for `sandbox.simulate`" is undefined at config load — the stability guard depends on the predicted `papp`, absent before `reset`. | **Fixed.** P1.4 asserts stability against a stated worst-case `papp`/geometry. |

## What both reviews confirmed sound (no change needed)

- **D-1** (new five-verb façade over the landed pipeline, not the aviary `LungMembraneEnv`) is the
  defensible call; the divergence from PVR A4 is surfaced honestly as **Q1** ("Blocks: build start").
- **Interface fidelity**: the reused engine types named in §2 (`SurrogatePrediction`+`papp_cm_s`,
  `FeatureBlock.synthetic`, `Scaler→FittedScaler` with no `fit`, `EvalHarness`/`MIN_SEEDS=5`,
  `Delta`/`ArmScore.spread` ddof=1, `RunnerState`/`RunnerHealth`, `@stage.stage_name`) match the code.
- **M6** (scaler fit train-only, enforced by type) and **M7** (held-out never trained on; scaffold
  disjointness asserted at split and re-asserted at score; selection val-only; cache keyed by
  compound) hold; the one spec gap (which fold `reset` fits on) was closed (§2.3: `split.train` only,
  fold status recorded).
- **M8** (≥5 seeds + spread for the U2 delta) holds and is untouched; the K (U1) vs eval-seed (U2)
  separation is correct and does not weaken M8.
- **R5 determinism**, **R7 fail-closed tracing**, **D-3 molab** consistency with approval row 3, and
  the build-order dependency edges are all confirmed against the code.

The headline for the blueprint review (Q1, Q2) is that the first Environment is realized as a new
façade over the landed engine, and R2's honest uncertainty required a bagged ensemble (not a
seed-only one) to be non-vacuous — both now specified and sealed.

---

## EnvOpt revision review (2026-12-23) — board change-request

The blueprint board returned the CONA-240 card (b6289b54 on CONA-232) asking to check the **EnvOpt**
framework for adoptable foundation elements. The Researcher answered it (CONA-261,
`research/envopt-adoptable-elements.md`); the Worktree Agent revised the A&D (§A6, D-6, the §6
sanity-pair, the §0.3 R4 row, approvals row 10) and PLAN P0.1. **reviewer-design** and
**reviewer-ml** re-reviewed the revision (scoped to the change, not the whole A&D), both grounded in
`projects/chipsim-transport/chipsim_transport/` with file:line.

### Verdict

The revision is sound and reopens no scope. Both reviewers confirmed the EnvOpt mapping (E7/E8
adopt-now already-built; the loop machinery E1/E3-builder/E4/E2 deferred to the PVR's spike-gated
work; E3-acceptance-gate/E5 spirit already present; E6 n/a) is accurate and honest, and that the new
sanity pair preserves M6/M7/M8 and the K-3b seed. **Four findings (1 MEDIUM, 3 LOW) were raised and
all fixed at design time** before hand-off.

### Findings and dispositions

| # | Sev | Finding | Disposition |
|---|---|---|---|
| R-1 | MEDIUM (design) | The §6 "do-nothing floor" said a *zero-dose* episode yields "zero equilibrium fraction", but the landed `equilibrium_fraction` returns **1.0** on the `equilibrium == 0` branch (`sandbox/transport.py:104-106`) — only the *zero-`Papp`* case is the floor. Sealing the wording literally would force a change to landed code; it also disagreed with PLAN P0.1 ("zero basolateral exposure"). | **Fixed.** §6 restated: the floor is the **zero-`Papp`** case (zero basolateral exposure in both cases; zero equilibrium fraction only for zero-`Papp`), explicitly excluding the zero-dose empty system; P0.1 wording ("zero basolateral exposure") confirmed correct. |
| R-2 | LOW (ml) | §6 called the `[-10, -2]` band "the data's own documented range"; it is the `corpus/units.py` deliberately-wide **log10-units tripwire**, not the measured `[-7.76, -3.51]`. Conflating them risks a later implementer tightening the band to a held-out-derived range. | **Fixed.** §6 now labels it the units tripwire (not the measured range) and adds "must never be tightened to a held-out-derived range (M7 selection-on-held-out)". |
| R-3 | LOW (design) | §A6's element table lumped **E5** and **E3-acceptance-gate** under "deferred", but the research classifies them as *spirit already present* (sealed suite + `reviewer-ml`; `log_papp_sd>0` non-degeneracy + null-bar discrimination). | **Fixed.** §A6 table split into a "spirit already present" row (E3-acceptance-gate, E5) and a "deferred loop machinery" row (E1, E3-builder, E4, E2). The D-6 (§0.2) and approvals-row-10 deferred enumerations, which had kept listing E5, are now corrected to `E1/E3-builder/E4/E2` with E5/E3-acceptance-gate noted as spirit-already-present (C-1, CONA-262 re-gate). |
| R-4 | LOW (ml) | The E4/showcase framing called the frozen-anchor Delta the loop's "truth signal" without fencing that optimizing against a held-out anchor is M7 selection-on-held-out. Deferred work, weakens nothing today, but needed an explicit fence. | **Fixed.** §A6 adds a Fence: the frozen anchor is a *reported* external check only, never a feedback/selection target; selecting against it would burn its never-trained-on status (R4/M7). |

### What both reviews confirmed sound (no change needed)

- **No scope reopened / no PVR contradiction** — D-6, §A6 and approvals row 10 agree, and all cite
  "reopens no scope (approvals row 211)". E6 (GRPO) correctly `n/a`; no policy/reward/trainer
  introduced, so RL checks M1–M5 stay out of scope.
- **E7/E8 "already built" verdicts are accurate** against the code: frozen anchor + M6/M7 leakage
  re-assertion (`eval/harness.py`), hash-stamped null bar (§6), R5 replay (pinned `anchor_seeds`),
  synthetic refusal (§A3), fail-closed `@stage` + content-addressed checkpoints (§8).
- **The known-good band rests on existing code and is §A3-safe** — `LOG_PAPP_MIN=-10.0`/
  `LOG_PAPP_MAX=-2.0` + `assert_log_papp_units` verified in `corpus/units.py`; no agent-written
  number; the floor is structural.
- **The sanity pair is sealable from §2 and needs no new implementation task** — it falls out of the
  Phase-1 ensemble `predict` and the Phase-2 `score`/sandbox; both are sealed assertions over existing
  behaviour. U1 (within-ensemble) vs U2 (across-seed) separation untouched; K-3b `log_papp_sd>0` seal
  not weakened.

## pr-prep quality gate (CONA-262, 2026-12-24)

The landing gate re-ran the full roster (reviewer-design, -ml, -code, -test, -security; reviewer-ux
skipped — not-user-facing) on the branch after `origin/main` was merged in for the `organ-chip-sim`
test command. It found that **two of the dispositions above were overstated for the one newly-adopted
element (the §6 sanity pair)**, and corrected the documents. No scope reopened; R1–R7 and the build
plan are otherwise unchanged. Fixes committed one finding per commit on this branch.

| # | Sev | Finding | Fix |
|---|---|---|---|
| QG-FLOOR | HIGH (design+ml+test) | **R-1 was only half-applied.** §6 was corrected to the zero-`Papp` floor, but `PLAN.md` P0.1 still set the floor as a *zero-dose* episode, and the R-1 row above claims "P0.1 wording confirmed correct." A zero-dose episode is vacuous (no mass ⇒ zero exposure regardless of the barrier) and cannot assert the zero-equilibrium-fraction half (`equilibrium_fraction` returns `1.0` on the zero-mass branch, `sandbox/transport.py:105-106`). The two normative docs contradicted each other on the floor. | `PLAN.md` P0.1 now names the **zero-`Papp`** setup matching §6. §6 clarifies the floor is **sealed at the sandbox seam** (`sandbox.simulate` with `papp_cm_s=0` and a dose present, the §5.2 invariant), not a five-verb `score()` episode — at the env layer `Papp` is a predicted output with no verb knob to force it to zero. **This supersedes the R-1 disposition's "P0.1 wording confirmed correct."** |
| QG-BOUNDARY | MEDIUM (design+test) | The authoring boundary was stated as "§2 only / nothing else" in `AND.md` §2 preamble, §1, §12 and `PLAN.md`, yet P0.1 requires sealing invariants that live only in §2.4/§5.2/§6/§A3/§A5 — so a test-author honouring "§2 only" literally could not author the sanity pair or several existing seals. | All boundary statements now read "§2 (the interface contract) plus the sealed invariants it names (§2.4/§5.2/§6/§A6/§A3/§A5), never the implementation." The real sealed-TDD discipline (test-author never reads the implementation) is unchanged. |
| QG-ML-FENCE | LOW (ml) | The deferred-showcase fence forbade optimising against the frozen anchor, but the showcase's own success wording ("a round that improved the held-out metric") is operationally selection-on-held-out unless rounds are accepted by an anchor-independent criterion. | §A6 fence tightened: each round proposed/accepted by a criterion **independent of the anchor**, the anchor read **once per round as a report**, never used to rank/accept/reject rounds. Forward-only; all this work is spike-gated and deferred. |
| QG-SEC | LOW (security) | `research/envopt-adoptable-elements.md` cited two internal `app.notion.com` page URLs (minor internal-topology disclosure to repo readers; no credential, auth-gated). | Replaced with the public arXiv citation (already present); the internal notes are referenced without their URLs. |

reviewer-code and reviewer-security raised no blocking findings; reviewer-code confirmed every cited
path/symbol/constant resolves and `context.json` is valid and consistent.

### Re-gate round 2 (CONA-262, 2026-12-24) — program-framing paragraph + C-1

After the §0.1 RSI program-framing paragraph was added (the reframed blueprint's promised text) and
the C-1 E5 reconciliation (below) was applied, the landing gate re-ran the full roster
(reviewer-design, -ml, -code, -test, -security; reviewer-ux skipped — not-user-facing). It
confirmed the §0.1 paragraph is consistent with the §A6 frozen-anchor fence (anchor as a *reported*
external check, not an optimization target) and reopens no scope, and it found that two of the first
round's dispositions above (QG-BOUNDARY, QG-ML-FENCE) had been only partially applied. All findings
below are doc-consistency corrections; no requirement, task or success criterion changes.

| # | Sev (scorer) | Finding | Fix |
|---|---|---|---|
| C-1 | LOW (code) | The §A6 table classifies EnvOpt **E5** as spirit-already-present, but D-6 (§0.2) and approvals row 10 still listed E5 in the *deferred* loop-machinery enumeration (`E1/E3-builder/E4/E2/E5`). | **Fixed (6feaf918).** Dropped E5 from the two deferred enumerations → `E1/E3-builder/E4/E2`; E5 + E3-acceptance-gate noted spirit-already-present. |
| QG-RATIFIED | passed (90) | D-6 ("a design reading of the *ratified* research") and approvals row 10 ("authority: *ratified-research* CONA-261") called the CONA-261 research ratified, but §A6 and the research doc header call it **unratified**. | **Fixed (99a1ebf3).** Both now say "unratified research (CONA-261)"; the decision route stays *Agent · assumed*. |
| QG-E5-RESEARCH | passed (83) | The cited research doc classified E5 both ways — its §4 table said spirit-already-present, but its "reading of the table" (line 122) and §6 "what stays out" listed E5 as deferred. | **Fixed (75a0d21f).** Research-doc §6 and the reading reconciled: E5 spirit-already-present (E2 stays deferred), matching the §4 table and A&D §A6. Completes the C-1 reconciliation in the cited authority. |
| QG-BOUNDARY-A6 | below (48) | The round-1 QG-BOUNDARY fix was only partly applied: PLAN.md lists `§2.4/§5.2/§6/§A6/§A3/§A5` but AND.md §1 and the §2 preamble still dropped §A6. | **Fixed (5144fe70).** §A6 added to both AND.md lists; the boundary statement is now uniform. §A6 is rationale, not implementation, so sealed-TDD is unchanged. |
| QG-ANCHOR-FENCE | below (66) | The round-1 QG-ML-FENCE tightened the fence in the A&D §A6 only; the cited research doc §5 still framed the frozen anchor as "a feedback signal the loop optimises (E4)" and the showcase as "improved the held-out frozen-anchor metric" — un-fenced selection-on-held-out. | **Fixed (46ddec9a).** The §A6 fence is carried into research-doc §5 item 3 and the showcase bar: anchor read once per round as a report, rounds accepted by an anchor-independent criterion; forward-only, deferred/spike-gated. |
| QG-FLOOR-KWARG | below (35) | AND.md §6 and the QG-FLOOR disposition wrote the floor as `sandbox.simulate(papp=0)`, but the landed kwarg is `papp_cm_s`; a literal copy raises `TypeError`. | **Fixed (d178d1f9).** Both now write `papp_cm_s=0`, matching the landed signature. |

reviewer-security: no findings (the round-1 internal-URL scrub holds, no secrets/PII re-introduced).
"approvals row 211" (reviewer-code INFO, score 22) was triaged **not a defect**: it is a standing
project-wide convention ("one workstream per ticket / new scope opens a new ticket"), used
consistently across PVR.md, SELECTION.md and the define docs, inherited and not introduced by this
change.
