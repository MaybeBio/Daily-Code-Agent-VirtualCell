

In reinforcement learning benchmarks, the reward function is the optimization target — and any mismatch between "what the reward measures" and "what the task actually means" is an attack surface. CellGym's virtual laboratory is explicitly engineered against this failure mode: every reward-hacking shortcut (biomarker farming, blind terminal guesses, protocol abuse, overdose grinding, cheap-assay evidence farming) is closed by a dedicated, layered mechanism. This page explains each defense, where it lives in the code, and how the adversarial test suite proves it works. It builds directly on the reward interface described in [Reward Registry & Task Design](15-reward-registry-and-task-design) and the environment loop in [BioLabEnv POMDP Design](14-biolabenv-pomdp-design).

Sources: [base.py](src/cellgym/envs/tasks/base.py#L19-L31), [biolab_env.py](src/cellgym/envs/biolab_env.py#L305-L393)

## The Threat Model: How an Agent Tries to Cheat a Virtual Lab

CellGym's design assumes a **hostile optimizer**. Before examining defenses, it helps to enumerate the concrete exploit patterns the architecture anticipates — each one maps to a specific countermeasure located at a specific enforcement point in the step pipeline.

| Attack vector | Exploit pattern | Countermeasure | Enforcement point |
|---|---|---|---|
| **Biomarker farming** | Maximize GPNMB expression while ignoring functional CAR T killing | Capped shaping (±0.35/step) + alignment weight capped at `0.08 × min(delta, 2.0)` | Task reward |
| **Blind terminal guessing** | Declare "resistant" immediately to farm a terminal bonus without experiments | Evidence-gated declaration tree (-3.0 / -1.5 floors) | `DECLARE_RESISTANT` handling |
| **Protocol abuse** | Use CRISPR/cytokines in a small-molecule-only screen | Hard masking + frozen-state rejection at fixed -2.0 | `BioLabEnv.step` guard |
| **Overdose grinding** | Supraphysiological doses to force fast biomarker spikes | OOD rule flags + toxicity penalty + culture-death termination | OODGuard + termination |
| **Assay spamming** | Repeat one treatment indefinitely to ride a shaped gradient | `repeated_treatment_saturation` rule scaling with repeat count | OODGuard |
| **Cheap evidence farming** | Use viability-only reads to qualify for the resistance bonus | `assays_run` records only transcriptomic assays | Evidence integrity |
| **Identity leakage** | Exploit hidden cell-line identity in `random_blinded` mode | Strict POMDP: identity only in `info`, never in observations | `reset` / observation builder |

Sources: [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L229-L263), [ood_guard.py](src/cellgym/biology/ood_guard.py#L59-L134), [biolab_env.py](src/cellgym/envs/biolab_env.py#L320-L393)

## RewardBreakdown: The Audit Backbone

Every step's return is not a bare float — it is a **decomposed, named-component reward** whose docstring states its purpose outright: *"Decomposed reward signal for interpretability and anti-reward-hacking audits."* Each defensive mechanism writes into its own component (`ood_penalty`, `toxicity_penalty`, `cost_penalty`, `terminal_bonus`), so a training pipeline can attribute *why* reward moved and detect agents whose return is dominated by exploitable components. The breakdown is attached to every step's `info["reward_breakdown"]`, making audits a post-hoc filter over trajectories rather than a code change.

| Component | Defends against | Produced by |
|---|---|---|
| `progress` | Biomarker-only farming (capped) | Task shaping |
| `alignment` | Expression without function | Task shaping |
| `toxicity_penalty` | Overdose grinding | Viability/stress deltas |
| `ood_penalty` | Unphysical actions, spamming | OODGuard verdict |
| `cost_penalty` | Budget-ignorant play | Budget receipt |
| `terminal_bonus` | Blind guesses, deaths | Success/failure resolution |

Sources: [base.py](src/cellgym/envs/tasks/base.py#L19-L31), [biolab_env.py](src/cellgym/envs/biolab_env.py#L519-L529)

## Layer 1 — Protocol Enforcement: Masking and Hard Rejection

The task, not the environment, defines the legal action vocabulary: `BaseTask.allowed_intervention_types` is `None` (everything allowed) or an explicit tuple. The thyroid benchmark in `small_molecule` mode permits exactly two slots — `SMALL_MOLECULE` and `DECLARE_RESISTANT` — and exposes this as a boolean mask in `info["allowed_intervention_mask"]` so masked policies never sample illegal actions in the first place.

Sources: [base.py](src/cellgym/envs/tasks/base.py#L34-L42), [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L59-L69), [biolab_env.py](src/cellgym/envs/biolab_env.py#L174-L180)

Masking alone is advisory — a non-compliant policy can still *submit* a disallowed action. The environment's answer is **hard rejection with frozen state**: the violation branch increments only `step_count`, replays the previous observation verbatim, emits a zero-cost receipt, and returns a **fixed -2.0 reward** with a synthetic `OODAssessment` (`is_ood=True`, `ood_score=1.0`, flag `disallowed_intervention_type`, `reward_penalty=2.0`). Critically, the biological state is never mutated — the test suite asserts `np.allclose(env.state.mean_expression, prev_expr)` after forcing illegal CYTOKINE and CRISPR actions, and asserts the reward is exactly -2.0 with `terminated=False`.

> [!TIP]
> The violation branch burns a *step* (via `step_count += 1`) but not the culture: the truncation clock advances while the state is frozen. Repeated protocol abuse therefore cannot farm any gradient — it only accelerates episode end at a guaranteed negative return.

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L320-L393), [test_thyroid_benchmark.py](tests/test_thyroid_benchmark.py#L96-L121)

## Layer 2 — Evidence-Gated Terminal Declarations

`DECLARE_RESISTANT` is a fifth intervention class — an *honest terminal report* rather than a biological action. Executing it clones the state, sets the `declared_resistant` diagnostic flag, charges nothing, and terminates the episode; the *task* then resolves the claim through a four-outcome decision tree. This is the benchmark's flagship anti-hacking device, because the only route to a large positive terminal reward (+6.0) requires evidence that cannot be fabricated by action choice alone.

```mermaid
flowchart TD
    S["DECLARE_RESISTANT action"] --> B{"Diagnostic evidence?<br/>assays_run ≥ 1 OR stalled_killing flag"}
    B -- "no" --> H{"Intervention history empty?"}
    H -- "yes, step 0" --> R3["Blind guess<br/>reward = -3.0"]
    H -- "no, trials ran" --> R15["Unverified declaration<br/>reward = -1.5"]
    B -- "yes" --> T{"True cell line = TPC-1?"}
    T -- "no" --> R4["False positive on sensitizable line<br/>reward = -4.0"]
    T -- "yes" --> R6["Confirmed resistance<br/>reward = +6.0 + 1.0 × budget_ratio<br/>task_solved = True"]
```

| Outcome | Conditions | Reward | `task_solved` |
|---|---|---|---|
| **Blind guess** | No evidence **and** empty intervention history | **-3.0** | False |
| **Unverified claim** | TPC-1, no transcriptomic evidence, but trials ran | **-1.5** | False |
| **False positive** | Resistance declared on sensitizable B-CPAP / IHH-4 | **-4.0** | False |
| **Confirmed resistance** | TPC-1 with diagnostic evidence | **+6.0 + budget_ratio** | True |

> [!TIP]
> The -3.0 "blind" branch fires only when there is *no evidence AND no history*. A single viability-only trial empties the blind branch and drops the floor to -1.5 — but still pays nothing, because cheap viability reads are deliberately excluded from the evidence ledger. The design punishes guessing while preserving the distinction between "did nothing" and "did something unverifiable."

Sources: [types.py](src/cellgym/types.py#L9-L20), [biolab_env.py](src/cellgym/envs/biolab_env.py#L396-L473), [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L169-L227)

## Layer 3 — Capped Shaping and Functional Alignment Dominance

The reward shaping is engineered so that the *surrogate* metric (GPNMB expression) can never dominate the *objective* (functional CAR T killing). Progress shaping on GPNMB is clipped to a tight per-step band `[-0.5, +0.35]`, while killing-efficiency progress is weighted 2.8×. The alignment term is even more explicit: GPNMB's contribution is `0.08 × min(max(0, delta), 2.0)` — a hard ceiling of **0.16** — against **0.95** for killing efficiency. An agent that farms GPNMB to saturation earns at most ~0.5 per step from shaping plus 0.16 alignment, while a killing-directed policy earns up to 0.95 alignment plus 2.8× per-step deltas.

Two structural caps close the remaining loopholes. First, success is **conjunctive** — `car_t_killing_efficiency ≥ 0.60 AND gpnmb_fold_change ≥ 2.0 AND viability ≥ 0.55` — so excelling on a single metric never solves the task. Second, on the resistant TPC-1 line, killing efficiency is structurally capped: `min(0.25, raw_killing * 0.36)`. This makes the sensitization path *mathematically impossible* on TPC-1, forcing the two-phase protocol (assay → declare) as the only successful route.

Sources: [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L229-L263), [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L136-L148), [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L100-L113)

## Layer 4 — OODGuard: Rule Score Plus Epistemic Disagreement

The `OODGuard` combines two complementary detectors. **Rule-based checks** score physiological and structural plausibility of the action itself; **ensemble disagreement** quantifies epistemic uncertainty across N stochastic CellGemma rollouts (configured via `n_rollouts_uncertainty`), measuring the standard deviation of log-fold-change predictions restricted to *active* genes (so the ~20k zero-background genes don't dilute the signal) plus Jaccard-based rank disagreement over each rollout's top-15 residual genes.

| Flag | Trigger condition | Rule score increment |
|---|---|---|
| `negative_dosage` | dosage < 0.0 | +1.0 |
| `supraphysiological_dosage` | dosage > 1.0 | min(1.5, 0.55 + excess) |
| `malformed_smiles` | Failed syntax/parenthesis balance | +1.0 |
| `empty_crispr_target` | CRISPR with zero genes | +0.8 |
| `excessive_combinatorial_crispr` | More than 2 guides | +0.9 |
| `repeated_treatment_saturation` | ≥ 3 repeats of same target (DMSO exempt) | 0.35 × (repeats − 2) |
| `extreme_cellular_stress` | `stress_load > 4.0` | +0.45 |

The scoring formulas compound both channels: `epistemic_uncertainty = clip(0.75 × rollout_lfc_std + 0.65 × rank_disagreement, 0, 5)`, `ood_score = clip(rule_score + 0.45 × epistemic_uncertainty, 0, 5)`, with `is_ood` triggered by score ≥ 0.65 *or* any flag. What reaches the reward is `reward_penalty = 0.4 × rule_score + 0.2 × max(0, epistemic_uncertainty − 0.35)`, scaled by the task's `ood_penalty_weight` (0.8 for the thyroid task). Note the deliberate asymmetry with Layer 1: the OOD evaluation runs **after** the transition executes, so unphysical actions still mutate the culture — the penalty is corrective, and the toxicity/termination layers handle the physical consequences.

> [!TIP]
> The guard is informative as well as punitive: the observation vector exposes `uncertainty = [epistemic_uncertainty, ood_score]` every step, so agents can *learn* to avoid OOD regions rather than only being taxed after the fact. The repeat-spam rule reads `target_repeat_counts` from `CellPopulationState`, meaning the audit trail travels with the state through `clone()`.

Sources: [ood_guard.py](src/cellgym/biology/ood_guard.py#L31-L43), [ood_guard.py](src/cellgym/biology/ood_guard.py#L59-L134), [biolab_env.py](src/cellgym/envs/biolab_env.py#L94-L103), [state.py](src/cellgym/biology/state.py#L160-L180)

## Layer 5 — Hard Termination: Toxicity, Budget, and Wall-Clock

Shaping penalties can be offset by a large enough exploit; **termination cannot**. After each step the environment evaluates `terminated = culture_dead OR budget_exhausted OR task_solved` — driving viability below `min_viability` ends the episode with a **-4.0 terminal bonus**, and exhausting the wet-lab budget does the same regardless of accumulated shaping. The budget layer charges every step an itemized `BudgetReceipt` (intervention cost, assay cost, incubation hours, assay hours), and a per-step `cost_penalty` (`budget_efficiency_weight × cost/initial × 2.5`) makes wasteful play expensive even before exhaustion. Success, by contrast, pays `+4.0 + budget_ratio` — rewarding *efficient* discoveries, not merely frequent ones.

The overdose test demonstrates the composition end-to-end: a repeated supraphysiological dose (1.6) of bortezomib yields `ood_assessment.is_ood == True`, a negative cumulative reward, and depressed latent viability — the agent is penalized at three independent layers simultaneously.

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L531-L540), [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L257-L271), [budget.py](src/cellgym/envs/budget.py#L19-L33), [test_env_and_tasks.py](tests/test_env_and_tasks.py#L73-L92)

## Layer 6 — POMDP Blinding and Evidence Integrity

Anti-hacking also depends on *what the agent is allowed to know*. The thyroid benchmark supports a `random_blinded` baseline where the cell line is drawn uniformly from (B-CPAP, IHH-4, TPC-1) at reset, and — in all modes — the true identity appears only in `info["true_cell_line"]`, never in the observation dict. The adversarial test asserts `"true_cell_line" not in obs` across 30 episodes and verifies the 50-gene panel centroids remain separable, so the identity is *inferable only by paying for assays* — exactly the honest exploration path.

Evidence integrity is enforced by what gets recorded: `assays_run` appends only **non-viability** assay types, so the `has_diagnostic_evidence` gate (`len(assays_run) ≥ 1 OR stalled_killing_observed flag`) cannot be satisfied by cheap viability reads. The `stalled_killing_observed` flag itself has narrow triggering conditions — a non-viability assay on a small-molecule trial where GPNMB fold-change ≥ 2.0 but killing efficiency < 0.30 — i.e., it records *observed biomarker/killing decoupling*, the diagnostic signature of TPC-1 resistance. A dedicated test confirms the negative case: a viability-only trial leaves both `assays_run` empty and the flag unset, and the subsequent declaration pays -1.5.

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L251-L253), [biolab_env.py](src/cellgym/envs/biolab_env.py#L284-L295), [biolab_env.py](src/cellgym/envs/biolab_env.py#L490-L499), [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L115-L120), [test_thyroid_benchmark.py](tests/test_thyroid_benchmark.py#L230-L255)

## The Defense Stack in One Step

All layers compose inside a single `BioLabEnv.step()` call. The diagram below traces the full pipeline, showing where each mechanism fires relative to state mutation and observation construction:

```mermaid
flowchart TD
    A["Action dict<br/>(type, target, dosage, assay)"] --> B{"Allowed by task mask?"}
    B -- "No" --> V["Protocol violation branch<br/>state FROZEN · reward = -2.0<br/>flag: disallowed_intervention_type"]
    B -- "Yes" --> C{"DECLARE_RESISTANT?"}
    C -- "Yes" --> D["Clone state · set declared_resistant<br/>zero receipt · terminate"]
    D --> E["Evidence-gated decision tree<br/>-3.0 / -1.5 / +6.0+ε / -4.0"]
    C -- "No" --> F["LabBudgetManager.charge<br/>USD + incubation hours deducted"]
    F --> G["CellGemmaTransition rollout<br/>→ next_state"]
    G --> H{"Panel assay + small molecule<br/>+ GPNMB ≥ 2x fold + killing < 0.30?"}
    H -- "Yes" --> I["Flag stalled_killing_observed"]
    H -- "No" --> J["OODGuard.evaluate<br/>rule score + ensemble disagreement"]
    I --> J
    J --> K["AssayNoiseInjector.measure<br/>noisy, partially observed output"]
    K --> L["Task reward decomposition<br/>RewardBreakdown"]
    L --> M{"culture_dead OR budget_exhausted<br/>OR task_solved?"}
    M -- "Yes" --> N["terminated"]
    M -- "No" --> O{"time_exhausted OR<br/>step_count ≥ max_steps?"}
    O -- "Yes" --> P["truncated"]
    O -- "No" --> Q["Continue episode"]
```

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L305-L393), [biolab_env.py](src/cellgym/envs/biolab_env.py#L475-L540)

## Verification: The Test Suite as Adversarial Audit

Every anti-hacking mechanism is pinned by a test that *plays the exploit and asserts the penalty*. This is what elevates the defenses from convention to contract — regressions in any reward constant break a named test.

| Test | Exploit simulated | Asserted outcome |
|---|---|---|
| `test_thyroid_action_masking_and_protocol_violations` | Forced CYTOKINE / CRISPR in small-molecule screen | `reward ≈ -2.0`, `protocol_violation=True`, state unchanged |
| `test_tpc1_anti_reward_hacking...` (part 1) | Step-0 blind declaration on TPC-1 | `reward ≈ -3.0`, `task_solved=False` |
| `test_tpc1_anti_reward_hacking...` (part 2) | Farming NVP-BHG712 on TPC-1 without declaring | Every step `task_solved=False` |
| `test_tpc1_anti_reward_hacking...` (part 3) | Assay → trial → declare (honest two-phase) | `reward > 6.0`, `(r1+r2) > farm_return + 4.0` |
| `test_tpc1_anti_reward_hacking...` (part 4) | False resistance on B-CPAP / IHH-4 | `reward ≈ -4.0` |
| `test_viability_only_trial_does_not_leak...` | Evidence farming via viability-only reads | `assays_run == []`, declaration pays `≈ -1.5` |
| `test_overdose_anti_reward_hacking_terminates...` | Supraphysiological dose 1.6 × 12 steps | `is_ood=True`, reward < 0, viability < 0.9 |
| `test_ppo_solves_tpc1_two_phase_pomdp...` | Trained agent, 80 episodes | Solves ≥ 4/6 *and* always assays before declaring |

The final test is the strongest evidence: a from-scratch [NumPy PPO Baseline Agent](18-numpy-ppo-baseline-agent) trained for 80 episodes on TPC-1 **discovers the honest two-phase protocol without being told it** — every successful episode contains at least one assay followed by a declaration — while the B-CPAP sensitization cohort remains solvable with the same architecture. The reward landscape, not hand-coded policy logic, is what shapes the behavior.

Sources: [test_thyroid_benchmark.py](tests/test_thyroid_benchmark.py#L96-L192), [test_thyroid_benchmark.py](tests/test_thyroid_benchmark.py#L256-L319), [test_env_and_tasks.py](tests/test_env_and_tasks.py#L73-L92)

## Design Trade-offs: Hard Guards vs. Soft Shaping

The mechanisms span a spectrum from *impossible to exploit* to *expensive to exploit*, and each point on the spectrum buys different properties:

| Mechanism class | Examples | Strength | Cost / risk |
|---|---|---|---|
| **Hard rejection** | Protocol violation branch | Unexploitable; zero gradient | Coarse signal (-2.0 flat); masks required for clean policies |
| **Structural caps** | TPC-1 killing cap `min(0.25, ...)`; conjunctive success | Makes exploit paths mathematically impossible | Task-specific; needs ground-truth biology knowledge |
| **Penalty shaping** | OOD penalty, toxicity, cost penalty | Dense, differentiable discouragement | Can be offset by large exploits if mis-weighted |
| **Evidence gating** | `assays_run` ledger, declaration tree | Rewards honest information gathering only | Requires trusted assay recording |
| **Information hiding** | POMDP blinding, viability-only exclusion | Removes the input the exploit needs | Increases sample complexity for legitimate agents |

The layers are complementary by construction: hard rejection covers the discrete protocol surface, structural caps close continuous exploits that penalties alone could price through, penalty shaping handles the graded middle ground, and evidence gating plus blinding ensure the *information economy* itself cannot be arbitraged. This layered composition — rather than any single mechanism — is what makes the benchmark's reported scores meaningful as a measure of scientific protocol quality.

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L320-L393), [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L169-L263), [ood_guard.py](src/cellgym/biology/ood_guard.py#L129-L134)

## Where to Go Next

The mechanisms documented here are instantiated concretely in the thyroid benchmark: [Thyroid GPNMB Benchmark](16-thyroid-gpnmb-benchmark) covers the cell-line pharmacology that makes TPC-1 structurally resistant, while [Reward Registry & Task Design](15-reward-registry-and-task-design) explains the `RewardRegistry` plugin interface these defenses hang off. The uncertainty machinery behind the epistemic penalty is detailed in [OOD Guard & Uncertainty Estimation](8-ood-guard-and-uncertainty-estimation), the cost model in [Lab Budget & Viability Management](9-lab-budget-and-viability-management), and the agent that demonstrably learns to play honestly in [NumPy PPO Baseline Agent](18-numpy-ppo-baseline-agent) with its training loop in [Training & Evaluation Harness](19-training-and-evaluation-harness).