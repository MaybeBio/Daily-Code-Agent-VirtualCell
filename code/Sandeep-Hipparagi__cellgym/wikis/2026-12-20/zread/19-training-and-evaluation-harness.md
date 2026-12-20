

CellGym ships a compact, self-contained harness that closes the loop between **policy optimization** and **policy assessment** on biological experimentation tasks. The harness has three load-bearing pieces: the on-policy PPO training loop embedded in `BaselinePPOAgent.train()`, the backend-agnostic evaluator `evaluate_agent()` (with its `EvalSummary` metrics contract), and the `examples/train_and_eval_ppo.py` CLI that orchestrates a Random-vs-PPO comparison end to end. This page walks through each layer's mechanics, the hyperparameters that govern them, and the checkpointing API that makes trained policies portable. Network internals and action-head mathematics are covered in [NumPy PPO Baseline Agent](18-numpy-ppo-baseline-agent); this page treats the agent as a trainable component.

Sources: [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L466-L607), [eval_harness.py](/src/cellgym/agents/eval_harness.py#L50-L118), [train_and_eval_ppo.py](/examples/train_and_eval_ppo.py#L1-L42), [__init__.py](/src/cellgym/agents/__init__.py#L1-L17)

## Harness Architecture at a Glance

The harness follows a strict **producer/consumer separation**: the trainer produces weight updates, the evaluator consumes them through a structural `Protocol`, and neither layer imports the other. Any object exposing `act(observation, *, deterministic=...)` satisfies `AgentProtocol`, which is why the same evaluator scores both the stochastic `RandomAgent` baseline and the learned PPO policy without special-casing. Prerequisite for the diagram: solid arrows are function calls at training/eval time; the `TrajectoryExporter` leg is optional and only activates when an exporter instance is passed.

```mermaid
flowchart LR
    CLI["train_and_eval_ppo.py<br/>(CLI orchestration)"] -->|constructs| ENV[BioLabEnv + Task Config]
    CLI -->|train total_episodes| PPO[BaselinePPOAgent.train]
    PPO -->|reset / step| ENV
    ENV -->|reward, terminated, truncated| PPO
    PPO -->|trained weights| EA["evaluate_agent<br/>(Eval Harness)"]
    CLI -->|baseline comparison| RA[RandomAgent]
    EA -->|act obs, deterministic| PPO
    EA -->|act obs, stochastic| RA
    PPO --> EA
    RA --> EA
    EA -->|reward + info per step| ENV
    EA -->|record_step optional| TE[TrajectoryExporter]
    EA --> SUM["EvalSummary.to_dict()"]
```

The CLI auto-selects a budget profile matched to task difficulty — `strict_discovery` for `pathway_discovery`, `standard_lab` otherwise — via `load_config`, so a single command reproduces a fully specified experiment.

Sources: [eval_harness.py](/src/cellgym/agents/eval_harness.py#L13-L17), [train_and_eval_ppo.py](/examples/train_and_eval_ppo.py#L17-L19), [random_agent.py](/src/cellgym/agents/random_agent.py#L14-L20)

## The PPO Training Loop

`train(total_episodes, seed)` executes classic on-policy PPO with three CellGym-specific adaptations: belief-memory resets, a decaying exploration floor, and truncation-aware bootstrapping. Each episode begins by clearing the agent's POMDP belief buffers (`reset_episode_memory`) and resetting the environment with a **deterministic seed schedule** (`env.reset(seed=seed + ep)`), making training runs reproducible from a single integer. Prerequisite for the flowchart: buffer accumulation happens per episode; gradient updates happen only at batch boundaries, so memory use is bounded by `batch_episodes` episode lengths rather than the full run.

```mermaid
flowchart TD
    S([for ep in range total_episodes]) --> M[reset_episode_memory<br/>clear belief buffers]
    M --> R["env.reset seed=seed+ep"]
    R --> D{done?}
    D -- "no" --> F["featurize obs → belief-augmented feature vector"]
    F --> FW["forward pass → intervention / target / assay / dose heads"]
    FW --> EX["mix policy with uniform floor<br/>ε = 0.10 → 0.05 over training"]
    EX --> A["sample masked action<br/>dose ~ N μ, σ, clip 0.05–0.98"]
    A --> ST["env.step → reward, terminated, truncated"]
    ST --> BUF[append features, actions, rewards,<br/>values, old log-probs to episode buffers]
    BUF --> D
    D -- "yes" --> TB{last_truncated<br/>and not terminated?}
    TB -- "yes" --> BV["next_val = V next_obs (bootstrap)"]
    TB -- "no" --> NV["next_val = 0"]
    BV --> GAE[reverse-pass GAE-λ advantages<br/>returns = advantages + values]
    NV --> GAE
    GAE --> EXT[extend batch buffers]
    EXT --> BND{ep+1 % batch_episodes == 0<br/>or last episode?}
    BND -- "no" --> S
    BND -- "yes" --> UP["_update_ppo (ppo_epochs × clipped update)"]
    UP --> S
```

Sources: [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L466-L510), [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L555-L607)

### Exploration Floor: Why Training Time Differs From `act()`

During rollouts the intervention-head distribution is blended with a uniform distribution over *allowed* interventions: `eps_floor = 0.10 * (1.0 - 0.5 * progress_frac)` starts at ε=0.10 and decays linearly to 0.05 as training progresses. The comment in code states the purpose directly — preventing **terminal-action collapse**, where an early-training policy commits to ending actions (e.g., declaring the task solved) and never explores again. This floor lives exclusively inside `train()`; the public `act()` method samples from the raw masked policy, so evaluation metrics measure the learned policy without scaffolding.

> [!TIP]
> The exploration floor is the single most important detail separating `train()` from `act()`: if you reproduce training with `act()` instead, terminal-action collapse can stall learning at near-zero exploration, and no hyperparameter in `PPOConfig` compensates for it.

Sources: [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L501-L511), [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L431-L464)

### GAE With Truncation-Aware Bootstrapping

Advantages are computed with a reverse-pass GAE(λ=0.95) over each episode's buffers, but the bootstrapping term is **conditioned on how the episode ended**. Only when `last_truncated and not last_terminated` does the loop featurize the post-episode observation and set `next_val = V(next_obs)`; genuinely terminated episodes (culture death, task solved) correctly get `next_val = 0`, so a time-limit cutoff never corrupts value targets with phantom terminal credit. Returns are reconstructed as `advantages + values` for the critic's MSE target.

> [!TIP]
> This distinction is enforced by test `test_ppo_truncation_bootstrap_target_masking_and_pomdp_memory`, which forces constant V=2.0 and asserts truncated returns equal `1.0 + γ·2.0` while terminated returns equal exactly `1.0` — a precise regression guard against the classic time-limit bootstrapping bug.

Sources: [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L559-L573), [test_agents_and_exporter.py](/tests/test_agents_and_exporter.py#L127-L142)

## The PPO Update: `_update_ppo()` Mechanics

The update phase runs `ppo_epochs` (default 6) passes over the batched trajectories with six stability mechanisms working in concert. First, advantages are **normalized to zero mean, unit std** across the whole batch (only when `t_len > 1`). Second, the importance ratio `exp(new_lp − old_lp)` is clipped to `[−10, 10]` before exponentiation, and the surrogate gradient is zeroed wherever the PPO clip condition triggers (`ratio > 1+ε` on positive advantages, `ratio < 1−ε` on negative ones, ε=0.2). Third, entropy regularization is applied per action head via an exact categorical-gradient form, with a raised floor on the intervention head (`max(eff_ent, 0.08)`). Fourth, gradients are clipped elementwise to ±2.0 inside every Adam step, with bias-corrected first/second moments. Fifth, the intervention head trains at **double the learning rate** (`lr * 2.0`) — the highest-leverage head gets faster adaptation. Sixth, the actor and critic sit on **decoupled trunks** (`fc1/fc2` vs `v_fc1/v_fc2`), so value-fitting pressure cannot distort the policy's shared representation.

Sources: [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L609-L640), [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L640-L702), [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L83-L98)

### `PPOConfig` Hyperparameter Reference

Every knob of the harness is a dataclass field with a production-tested default; the CLI example only ever overrides `seed`, indicating the defaults are tuned for the bundled tasks.

| Parameter | Default | Role in the Harness |
|---|---|---|
| `hidden_dim` | `64` | Width of both actor and critic hidden trunks |
| `learning_rate` | `1e-3` | Base Adam step size (intervention head runs at ×2) |
| `gamma` | `0.90` | Discount factor; short biological horizons favor aggressive discounting |
| `gae_lambda` | `0.95` | GAE bias/variance trade-off |
| `clip_eps` | `0.2` | PPO clipped-surrogate trust region |
| `value_coef` | `0.5` | Critic MSE loss weight |
| `entropy_coef` | `0.05` | Entropy bonus (floored to 0.08 on the intervention head during updates) |
| `ppo_epochs` | `6` | Optimization passes per batch |
| `batch_episodes` | `4` | Episodes collected before each update — the harness's batching unit |
| `seed` | `42` | RNG seed for network init and training-time action sampling |

Sources: [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L45-L58), [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L622-L631)

## The Evaluation Harness

`evaluate_agent(env, agent, ...)` is the canonical scoring loop: it rolls `n_episodes` episodes with **per-episode seeds** (`seed + ep`, default base 1000), accumulates return/success/viability telemetry, and collapses everything into a frozen `EvalSummary` dataclass. Because the agent parameter is typed as the `AgentProtocol` structural interface rather than a concrete class, the identical code path evaluates learned policies, random baselines, or any third-party policy that emits BioLabEnv-compatible hybrid action dicts. Passing an optional `TrajectoryExporter` hooks step-level recording into the same loop — the exporter receives `episode_id=f"{agent_name}_ep{ep}"` plus reward/terminated/truncated/info and the latent state — without duplicating any evaluation logic.

Sources: [eval_harness.py](/src/cellgym/agents/eval_harness.py#L50-L92), [eval_harness.py](/src/cellgym/agents/eval_harness.py#L13-L17)

### `EvalSummary` Metric Contract

Each metric answers a distinct scientific question about the policy, from raw optimization outcome to safety telemetry:

| Field | Computation | Question Answered |
|---|---|---|
| `mean_return` / `std_return` | Per-episode discounted-free reward sum, mean ± std | Did the policy optimize, and how variable is it across seeds? |
| `success_rate` | Fraction of episodes with `last_info["task_solved"]` | How often does the policy actually achieve the task objective? |
| `mean_final_viability` | Viability from `latent_state` (falls back to `env.state`) | Does the policy keep its cell culture alive? |
| `mean_steps` | Mean episode length in env steps | How efficient is the experimental plan? |
| `mean_remaining_budget_usd` | From `last_info["budget_receipt"]` | Does the policy finish with lab budget to spare? |
| `ood_action_rate` | Fraction of steps where `info["ood_assessment"].is_ood` | How often does the policy push the biology out of distribution? |
| `agent_name` / `task_name` / `n_episodes` | Identity metadata | Report labeling for cross-agent comparison tables |

`to_dict()` rounds each field for direct JSON/dict reporting. The OOD rate is the evaluation-time echo of the mechanisms described in [Anti-Reward-Hacking Mechanisms](17-anti-reward-hacking-mechanisms).

Sources: [eval_harness.py](/src/cellgym/agents/eval_harness.py#L20-L47), [eval_harness.py](/src/cellgym/agents/eval_harness.py#L88-L118)

### Determinism Protocol

Reproducibility is structured, not incidental: evaluation seeds each episode independently (`seed + ep`) so episode *k* is identical across agents and across runs; `deterministic=True` (the default) switches the PPO policy to argmax over masked distributions with the dose mean clipped to `[0.05, 0.98]`. The CLI deliberately evaluates `RandomAgent` with `deterministic=False` — a deterministic random policy would always replay one fixed action sequence, destroying the baseline's statistical meaning — while the PPO agent is evaluated deterministically for a best-policy estimate.

Sources: [eval_harness.py](/src/cellgym/agents/eval_harness.py#L54-L69), [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L444-L457), [train_and_eval_ppo.py](/examples/train_and_eval_ppo.py#L21-L28)

## Running the CLI Harness: `train_and_eval_ppo.py`

The bundled script is the reference workflow in under 42 lines: parse flags → build configured env → baseline-evaluate Random → train PPO → evaluate PPO → print the comparison. Its output includes a built-in **learning-curve proxy** — the average training return of the first 5 episodes versus the last 5 — which gives an immediate signal of whether training is progressing before you even look at eval metrics.

```bash
python examples/train_and_eval_ppo.py --task sensitization --episodes 40 --eval-episodes 10
```

| CLI Flag | Default | Meaning |
|---|---|---|
| `--task` | `sensitization` | `sensitization` or `pathway_discovery` |
| `--episodes` | `40` | PPO training episodes |
| `--eval-episodes` | `10` | Episodes per evaluation (both agents) |

| Output Line | How to Interpret |
|---|---|
| `PPO training return (first 5 avg -> last 5 avg)` | Before/after learning signal: a healthy run shows the right value rising materially; near-equal values suggest under-training or a stuck policy |
| `RandomAgent: {...}` | Untrained-behavior floor: `success_rate` and OOD rate here contextualize PPO gains |
| `BaselinePPOAgent: {...}` | Compare field-by-field against Random: expect higher `mean_return`/`success_rate`, competitive `mean_final_viability`, and low `ood_action_rate` |

Sources: [train_and_eval_ppo.py](/examples/train_and_eval_ppo.py#L10-L34), [train_and_eval_ppo.py](/examples/train_and_eval_ppo.py#L30-L34)

The integration test mirrors this workflow at miniature scale — a 2000-gene, 6-step env with `PPOConfig(hidden_dim=32, ppo_epochs=2)`, six training episodes, then a recorded evaluation — and asserts the full artifact pipeline (Parquet + `.h5ad`) works from within `evaluate_agent`. This test doubles as a minimal usage template when you want a fast harness smoke test. Export formats themselves are detailed in [Trajectory Export: Parquet & AnnData](20-trajectory-export-parquet-and-anndata).

Sources: [test_agents_and_exporter.py](/tests/test_agents_and_exporter.py#L21-L63)

## Checkpointing & Weight Portability

Trained policies are first-class artifacts. `export_weights()` returns a snapshot where every array is copy-protected via `setflags(write=False)`, guaranteeing callers cannot mutate live network state through the returned dict. `save_weights()` persists that snapshot plus a `schema_version=4` marker to `.npz`; `load_weights_file()` reads archives back while discarding the version key. The loader is **backward-compatible across schema generations**: weight dicts missing the critic trunk (`v_fc1`/`v_fc2`, absent in v3 snapshots) fall back to the policy trunk weights, and legacy `fc1` shapes from older feature dimensions are zero-padded into the current `feat_dim` layout — verified directly by the v3-restore assertion in the test suite.

| Method | Purpose | Key Behavior |
|---|---|---|
| `export_weights()` | In-memory snapshot | Returns read-only array copies; live weights untouched |
| `load_weights(dict)` | Restore from snapshot | v1–v4 schemas; critic fallback + legacy shape padding; raises `ValueError` on true mismatches |
| `save_weights(path)` | Persist to `.npz` | Creates parent dirs; stamps `schema_version=4` |
| `load_weights_file(path)` | Restore from `.npz` | `allow_pickle=False` for safe loading of untrusted files |
| `fork_for_env(env, seed=None)` | Rebind policy to another env | Full clone (weights + belief memory) with a fresh RNG; enables cross-environment transfer without disturbing the source agent |

`fork_for_env` deserves special attention: it copies not just weights but the **POMDP belief state** (`_belief_expr`, `_belief_mask`, initial-belief bookkeeping), so a forked agent continues reasoning from identical evidence — the test asserts `np.allclose` equality of belief buffers post-fork. This is the mechanism to use when evaluating one trained policy against multiple task environments.

Sources: [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L204-L221), [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L174-L202), [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L223-L249), [test_agents_and_exporter.py](/tests/test_agents_and_exporter.py#L143-L163)

## What the Harness Guarantees — and What It Defers

The harness enforces correctness at its seams: deterministic seeding, time-limit-aware bootstrapping, action masking during both sampling and updates, and read-only weight snapshots. It deliberately defers responsibility elsewhere — reward shaping lives in the task layer ([Reward Registry & Task Design](15-reward-registry-and-task-design)), export schemas live in the logging layer, and budget pressure is the environment's job ([Lab Budget & Viability Management](9-lab-budget-and-viability-management)). For a production-scale benchmark evaluation built on this same evaluator, continue to [Thyroid GPNMB Benchmark](16-thyroid-gpnmb-benchmark); for the agent's network and feature-engineering internals referenced throughout, see [NumPy PPO Baseline Agent](18-numpy-ppo-baseline-agent); to understand how `load_config` composes the task/budget YAML used by the CLI, see [Configuration System](22-configuration-system).
