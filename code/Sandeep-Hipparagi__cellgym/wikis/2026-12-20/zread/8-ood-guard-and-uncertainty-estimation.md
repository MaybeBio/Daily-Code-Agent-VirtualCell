

The OOD Guard is **Layer 4** of CellGym's five-layer Biological Fidelity Engine: a hallucination shield that decides, at every environment step, whether an intervention is biologically plausible and how much the agent should be penalized for epistemic uncertainty. Its module docstring states the mandate plainly — *"Epistemic Uncertainty & Out-of-Distribution (OOD) Hallucination Guard"* — and the guard's verdict flows into three downstream channels simultaneously: the RL **observation space**, the **reward function**, and the **audit `info` dict**. This page documents the dual-branch detection architecture (deterministic plausibility rules + stochastic ensemble disagreement), the exact score composition formulas, and the integration path through `BioLabEnv` into reward shaping.

Sources: [ood_guard.py](src/cellgym/biology/ood_guard.py#L1-L32), [biolab_env.py](src/cellgym/envs/biolab_env.py#L22-L30)

## Architectural Position: The Hallucination Gate

The guard sits at the boundary between the transition engine and the reward system. During each `BioLabEnv.step()`, the `CellGemmaTransition` engine runs N stochastic backend rollouts and applies physics to the *primary* prediction, while the `OODGuard` independently audits the *whole ensemble* against the pre-transition state. This separation is deliberate: state updates may proceed (the world is simulated), but the *policy's culpability* for choosing an implausible action is quantified separately. `CellPopulationState` supplies the two temporal inputs the guard needs — cumulative `stress_load` and the `target_repeat_counts` history dict — so OOD detection is stateful, not action-local.

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L96-L101), [kinetics.py](src/cellgym/biology/kinetics.py#L30-L55), [state.py](src/cellgym/biology/state.py#L157-L178)

```mermaid
flowchart TB
    subgraph transition["CellGemmaTransition (Layer 2)"]
        Q["PerturbationQuery"] --> ENS["predict_stochastic_ensemble<br/>N rollouts @ temp=0.7"]
    end
    subgraph guard["OODGuard.evaluate (Layer 4)"]
        R1["Branch A: Rule Score<br/>dosage · SMILES · CRISPR arity<br/>repeat saturation · stress load"]
        R2["Branch B: Ensemble Disagreement<br/>rollout_lfc_std · rank_disagreement"]
        R1 --> SCORE["ood_score = clip(rule + 0.45·unc, 0, 5)"]
        R2 --> UNC["epistemic_uncertainty<br/>= 0.75·lfc_std + 0.65·rank_dis"]
        UNC --> SCORE
        SCORE --> VERDICT["OODAssessment"]
    end
    ENS --> R2
    STATE["CellPopulationState<br/>stress_load · target_repeat_counts"] --> R1
    VERDICT --> OBS["obs['uncertainty'] (2,)"]
    VERDICT --> REW["reward: ood_penalty"]
    VERDICT --> INFO["info['ood_assessment']"]
```

Sources: [kinetics.py](src/cellgym/biology/kinetics.py#L138-L142), [ood_guard.py](src/cellgym/biology/ood_guard.py#L31-L43)

## The Verdict Object: `OODAssessment`

Every evaluation returns a frozen, slotted dataclass that acts as the single audit artifact for the step. Seven fields partition cleanly into *measurements* (`rollout_lfc_std`, `rank_disagreement`, `epistemic_uncertainty`, `ood_score`) and *decisions* (`is_ood`, `flags`, `reward_penalty`). Because it is frozen and hashable-by-value, it can be safely embedded into the environment's `info` dict for trajectory exporters and anti-reward-hacking audits without risk of downstream mutation.

| Field | Type | Semantics |
|---|---|---|
| `is_ood` | `bool` | Hard gate: score ≥ threshold **OR** any flag raised |
| `ood_score` | `float` | Composite plausibility violation score, clipped to [0, 5] |
| `epistemic_uncertainty` | `float` | Ensemble disagreement composite, clipped to [0, 5] |
| `rollout_lfc_std` | `float` | Mean per-gene std of log-fold-changes across rollouts |
| `rank_disagreement` | `float` | 1 − mean pairwise Jaccard of top-15 gene sets |
| `flags` | `tuple[str, ...]` | Named rule violations for interpretability |
| `reward_penalty` | `float` | Pre-scaled penalty component consumed by tasks |

Sources: [ood_guard.py](src/cellgym/biology/ood_guard.py#L18-L28), [biolab_env.py](src/cellgym/envs/biolab_env.py#L546-L565)

## Branch A: Deterministic Plausibility Rules

The rule branch accumulates a `rule_score` from seven named checks spanning three physiological categories. **Dosage physiology** flags negative doses (+1.0) and supraphysiological doses above 1.0, with the latter's penalty scaling linearly in the excess (`min(1.5, 0.55 + excess)`) so that a 10× overdose is not treated identically to a marginal overshoot. **Structural validity** applies chemistry and genetics syntax checks: small molecules must pass a SMILES character-class regex *plus* a balanced-parenthesis depth scan, while CRISPR actions must target 1–2 genes (empty target +0.8; more than 2 genes +0.9). **Regime guards** are stateful: repeating the same non-vehicle target ≥ 3 consecutive times accrues `0.35 × (repeats − 3 + 1)` per extra repetition (the DMSO vehicle is exempt because washout cycling is legitimate protocol), and any `stress_load > 4.0` adds a flat 0.45.

Sources: [ood_guard.py](src/cellgym/biology/ood_guard.py#L45-L100), [state.py](src/cellgym/biology/state.py#L171-L175)

| Flag | Trigger condition | rule_score contribution |
|---|---|---|
| `negative_dosage` | `dosage_normalized < 0.0` | +1.0 |
| `supraphysiological_dosage` | `dosage_normalized > 1.0` | +min(1.5, 0.55 + excess) |
| `malformed_smiles` | SMALL_MOLECULE with invalid SMILES | +1.0 |
| `empty_crispr_target` | CRISPR with 0 genes | +0.8 |
| `excessive_combinatorial_crispr` | CRISPR with > 2 genes | +0.9 |
| `repeated_treatment_saturation` | repeats ≥ 3 (non-DMSO) | +0.35 × (repeats − 3 + 1) |
| `extreme_cellular_stress` | `stress_load > 4.0` | +0.45 |

Sources: [ood_guard.py](src/cellgym/biology/ood_guard.py#L70-L100)

> [!TIP]
> The SMILES validator is intentionally two-stage: the regex only constrains the *character alphabet*, so a string like `C(C))` passes the regex but fails the paren-depth scan (depth goes negative mid-scan, or ends nonzero). This catches LLM-emitted hallucinated structures that look syntactically plausible token-by-token but are chemically nonsensical — precisely the failure mode of a generative foundation model proposing interventions.

## Branch B: Epistemic Uncertainty from Stochastic Rollouts

The uncertainty branch quantifies *how confidently the world model disagrees with itself*. `CellGemmaTransition` calls `backend.predict_stochastic_ensemble()`, which the abstract `CellGemmaBackend` implements by running `n_rollouts` calls to `predict()` with distinct seeds (`base_seed + i`) at the configured sampling temperature — 0.7 by default in `CellGemmaInferenceConfig`. Two disagreement statistics are computed over the resulting ensemble:

1. **`rollout_lfc_std`** — the per-gene standard deviation of decoded log-fold-change vectors, stacked across rollouts, then averaged. Critically, the average is restricted to an *active mask* of genes where the ensemble's max absolute LFC exceeds 0.05, so the ~20,000 zero-background genes cannot dilute the variance signal from the handful of perturbed genes. If no gene is active, the full-vector mean is used as a fallback.
2. **`rank_disagreement`** — for each rollout, the top-15 `ranked_residuals` gene names are extracted into a set, and the statistic is `1 − mean(pairwise Jaccard similarity)` across all rollout pairs. This captures *mechanism-level* disagreement: rollouts may agree on magnitudes but disagree on *which* genes are causal.

The two are fused as `epistemic_uncertainty = clip(0.75·rollout_lfc_std + 0.65·rank_disagreement, 0, 5)`, weighted to trust magnitude variance slightly more than rank churn. Ensembles of size 1 (e.g., the stub predictions for `DECLARE_RESISTANT` transitions) short-circuit both statistics to 0.0.

Sources: [ood_guard.py](src/cellgym/biology/ood_guard.py#L102-L131), [backends/base.py](src/cellgym/backends/base.py#L17-L31), [backends/base.py](src/cellgym/backends/base.py#L89-L104), [kinetics.py](src/cellgym/biology/kinetics.py#L138-L143)

| Statistic | Measures | Failure mode caught | Formula |
|---|---|---|---|
| `rollout_lfc_std` | Magnitude disagreement | Model unsure *how strong* the effect is | mean per-gene σ over active-masked LFC stack |
| `rank_disagreement` | Mechanism disagreement | Model unsure *which genes* respond | 1 − mean pairwise Jaccard(top-15 sets) |

> [!TIP]
> The active-gene mask (`max|lfc| > 0.05` across the ensemble) is the single most important implementation detail in Branch B. Without it, variance averaged over 20,000 mostly-zero genes would collapse toward ~0 for every action, making the uncertainty channel uninformative. Masking before averaging converts a genome-wide statistic into a perturbation-local one at zero extra inference cost.

## Score Composition and the Three Output Channels

Composition is a two-stage pipeline with asymmetric gates. First, `ood_score = clip(rule_score + 0.45·epistemic_uncertainty, 0, 5)` blends deterministic violations with a damped uncertainty contribution. Second, the OOD verdict is a **logical OR**: `is_ood = ood_score ≥ 0.65 or len(flags) > 0` — any single named violation forces OOD status regardless of how small the composite score is, which makes flags hard gates rather than soft evidence. The reward channel is decoupled from the verdict gate: `reward_penalty = 0.4·rule_score + 0.2·max(0, epistemic_uncertainty − 0.35)`, meaning pure uncertainty below 0.35 costs nothing (a deliberate dead zone so ordinary stochastic noise isn't punished) while rule violations always bleed into reward at 40% strength.

Sources: [ood_guard.py](src/cellgym/biology/ood_guard.py#L129-L144)

The assessment then fans out to consumers. In the **observation channel**, `BioLabEnv._build_observation` packs `[epistemic_uncertainty, ood_score]` into the `uncertainty: Box(0, 10, (2,))` space, giving the POMDP agent an explicit self-diagnostic signal to avoid its own hallucinated territories. In the **reward channel**, the concrete `SensitizationTask.compute_step_reward` computes `ood_penalty = config.ood_penalty_weight × ood_assessment.reward_penalty` (weight 0.8 by default) and subtracts it from the total reward, and the same field is exposed in the `RewardBreakdown` dataclass for auditability. In the **info channel**, the full `OODAssessment` object is placed in `info["ood_assessment"]` for post-hoc trajectory analysis.

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L210-L229), [biolab_env.py](src/cellgym/envs/biolab_env.py#L500-L544), [tasks/base.py](src/cellgym/envs/tasks/base.py#L19-L31), [sensitization.py](src/cellgym/envs/tasks/sensitization.py#L112-L130)

```mermaid
flowchart LR
    subgraph envstep["BioLabEnv.step()"]
        A["transition_engine.step()"] --> B["ood_guard.evaluate(<br/>prev_state, target, dose,<br/>ensemble_predictions)"]
        B --> C["_last_uncertainty cache"]
        B --> D["task.compute_step_reward(<br/>ood_assessment=...)"]
        D --> E["RewardBreakdown.ood_penalty"]
        B --> F["_build_observation(...)<br/>uncertainty Box(0,10,(2,))"]
        B --> G["info['ood_assessment']"]
    end
```

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L500-L565)

## Special Transition Paths: Stub Assessments

Two non-standard action paths bypass the real guard with synthesized `OODAssessment` stubs, and their polarity is instructive. The **protocol-violation path** (disallowed intervention class for the active task) fabricates `is_ood=True, ood_score=1.0, flags=("disallowed_intervention_type",), reward_penalty=2.0` and returns a fixed −2.0 reward — the environment treats out-of-protocol actions as maximally suspicious without spending inference budget on a rollout. The **`DECLARE_RESISTANT` path** does the opposite: a clear stub with `is_ood=False, reward_penalty=0.0`, because declaring resistance is a legitimate protocol termination, not a hallucination. On `reset()`, the uncertainty cache `_last_uncertainty` is zeroed so episodes start with clean diagnostics.

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L345-L393), [biolab_env.py](src/cellgym/envs/biolab_env.py#L420-L428), [biolab_env.py](src/cellgym/envs/biolab_env.py#L263)

## Configuration Surface

The guard itself is constructed with fixed defaults inside `BioLabEnv.__init__` (`self.ood_guard = OODGuard()`), but two of its three behavioral levers are externally configurable: the ensemble size is wired from `BackendConfig.n_rollouts_uncertainty` into `CellGemmaTransition` (which determines ensemble breadth, and hence uncertainty resolution), and the reward coupling is scaled per-task via `TaskConfig.ood_penalty_weight`.

| Parameter | Schema location | Default | Valid range | Effect |
|---|---|---|---|---|
| `ood_threshold` | `OODGuard.__init__` | 0.65 | — | Score gate for `is_ood` |
| `max_consecutive_repeats` | `OODGuard.__init__` | 3 | — | Saturation-spam threshold |
| `max_safe_stress` | `OODGuard.__init__` | 4.0 | — | Cellular stress gate |
| `n_rollouts_uncertainty` | `BackendConfig` | 3 | 1–16 | Stochastic ensemble size |
| `ood_penalty_weight` | `TaskConfig` | 0.8 | — | reward_penalty → reward scaling |
| `temperature` | `CellGemmaInferenceConfig` / `BackendConfig` | 0.7 | 0.0–2.0 | Rollout stochasticity source |

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L96-L101), [config.py](src/cellgym/config.py#L14-L24), [config.py](src/cellgym/config.py#L90-L91), [ood_guard.py](src/cellgym/biology/ood_guard.py#L34-L43)

## Verification: Behavioral Guarantees in the Test Suite

The guard's contract is pinned by `test_ood_guard_flags_unphysiological_actions_and_measures_uncertainty`, which establishes a four-point behavioral baseline. A known target (`trametinib`) at a physiological dose of 0.5 must yield `is_ood=False`; a novel hallucinated SMILES at a 1.8× overdose must yield `is_ood=True` with the `supraphysiological_dosage` flag *and* strictly greater `epistemic_uncertainty` and `reward_penalty` than the known-target baseline (the novel molecule makes the mock ensemble disagree more, so both branches fire coherently); and a triple-gene `CRISPR:MYC+STAT3+KRAS` action must raise `excessive_combinatorial_crispr`. The test also exercises the full plumbing: guard evaluations consume `res.ensemble_predictions` straight from `CellGemmaTransition.step()` with 4 rollouts, exactly as the environment does.

Sources: [tests/test_biological_fidelity.py](tests/test_biological_fidelity.py#L107-L133)

## Design Analysis: Why Dual-Branch Detection?

The architecture answers two orthogonal failure modes with two disjoint mechanisms, and neither alone would suffice:

| Dimension | Rule-based branch (A) | Ensemble branch (B) |
|---|---|---|
| Detects | *A priori* impossible actions | *A posteriori* model ignorance |
| Latency | Zero inference (pure arithmetic) | Requires N stochastic rollouts |
| Failure mode covered | Reward hacking via degenerate actions (dose spam, malformed inputs) | Confidently wrong predictions on novel targets |
| Auditability | Named flags, per-rule weights | Continuous statistics |
| Blind spot | Cannot judge *plausible-looking* novel actions | Cannot fire without inference variance |

The composite `ood_score` is intentionally conservative about uncertainty (damped by 0.45 and gated by an additional 0.35 dead zone in the penalty), because penalizing ordinary sampling noise would push the policy toward degenerate zero-dose actions; the hard-gate semantics of `flags` compensate by guaranteeing that *known-bad* actions are always visible. This division of labor is what lets the environment safely expose open-vocabulary SMILES actions to the agent without trivial reward hacking — a theme expanded in [Anti-Reward-Hacking Mechanisms](17-anti-reward-hacking-mechanisms).

Sources: [ood_guard.py](src/cellgym/biology/ood_guard.py#L129-L134), [sensitization.py](src/cellgym/envs/tasks/sensitization.py#L112-L130)

## Where to Go Next

The guard consumes ensemble predictions produced by the transition engine, whose Hill-kinetics scaling is documented in [Hill Kinetics & Transition Dynamics](6-hill-kinetics-and-transition-dynamics); the stochastic sampling machinery belongs to the backend layer described in [Backend Abstraction & Mock Backend](10-backend-abstraction-and-mock-backend). To see how the `ood_penalty` channel interacts with toxicity and cost penalties in full reward decomposition, continue to [Reward Registry & Task Design](15-reward-registry-and-task-design), and for the adversarial-testing perspective, [Anti-Reward-Hacking Mechanisms](17-anti-reward-hacking-mechanisms).