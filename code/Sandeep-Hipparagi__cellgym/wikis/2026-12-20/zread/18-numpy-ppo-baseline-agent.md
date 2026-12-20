

This page dissects `BaselinePPOAgent`, the reference reinforcement-learning policy shipped with CellGym. It is a **self-contained, dependency-free PPO implementation written entirely in NumPy** — no PyTorch, no JAX, no autograd — designed to solve `BioLabEnv`'s hybrid discrete/continuous action space while remaining small enough to serialize as `.npz` files and run inside a serverless function. You will learn how the agent converts a partially observable lab observation into a belief-state feature vector, how it factorizes its policy over four action heads, how the PPO update with GAE and truncation bootstrapping is computed by hand, and how weights persist across schema versions.

Sources: [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L1-L11), [\_\_init\_\_.py](/src/cellgym/agents/__init__.py#L5-L16)

## Why a Pure-NumPy PPO?

The design constraint is stated in the module docstring: *"Self-contained NumPy Actor-Critic PPO baseline for BioLabEnv's hybrid Dict action space"* [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L1). This has three architectural consequences. First, gradients are derived analytically (exact softmax policy gradients, Gaussian score functions, manual backpropagation through `tanh` trunks) rather than obtained from a tape-based autodiff engine — every gradient in this file is mathematically explicit and auditable. Second, the entire parameter set is a dictionary of `float32` NumPy arrays, so `export_weights()` produces an *immutable snapshot* (arrays are copied and marked `write=False`) that maps 1:1 onto a compressed `.npz` artifact — the same artifacts served under `api/weights/` [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L163-L173). Third, deterministic seeding via `np.random.default_rng(config.seed)` makes training runs exactly reproducible across machines, which the verification tests rely on heavily [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L104-L107).

The agent also implements the minimal `AgentProtocol` contract — a single `act(observation, *, deterministic)` method — so it is interchangeable with `RandomAgent` anywhere the evaluation harness accepts a policy [eval_harness.py](/src/cellgym/agents/eval_harness.py#L14-L17). For a deep treatment of how policies are benchmarked and compared, see [Training & Evaluation Harness](19-training-and-evaluation-harness).

Sources: [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L1-L11), [eval_harness.py](/src/cellgym/agents/eval_harness.py#L14-L17), [random_agent.py](/src/cellgym/agents/random_agent.py#L12-L19)

## Architecture: Multi-Head Actor-Critic for a Hybrid Action Space

`BioLabEnv` exposes a Gymnasium `Dict` action space with four components — intervention type, target, dose, and assay — paired with a partially observable observation dict [biolab_env.py](/src/cellgym/envs/biolab_env.py#L41-L59). A single multinomial head cannot represent this structure, so `BaselinePPOAgent` factorizes the policy into **independent heads sharing one trunk**, plus a structurally decoupled critic [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L120-L130). Two separate two-layer `tanh` MLPs (`fc1`/`fc2` for the actor, `v_fc1`/`v_fc2` for the critic) are initialized with Glorot-style scaling, so gradient interference between policy and value objectives is avoided by construction rather than by loss weighting alone [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L61-L74). Head dimensions are derived from the live environment — `n_interventions` from the allowed-intervention mask, `n_targets` from `len(env.catalog)`, and a fixed 4 assays — so the network adapts automatically to task-specific catalogs [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L116-L130).

```mermaid
flowchart TB
    subgraph OBS["POMDP Dict observation"]
        direction LR
        A1["observed_expression (obs_dim)"]
        A2["observed_mask (obs_dim)"]
        A3["viability · budget · elapsed<br/>uncertainty(2) · last_assay · step_index"]
    end
    subgraph FEAT["featurize() — belief memory"]
        B1["blended expression belief<br/>0.35·prior + 0.65·raw"]
        B2["decaying mask belief (×0.95)"]
        B3["13 derived scalars"]
    end
    subgraph ACTOR["Policy trunk (tanh × 2, hidden 64)"]
        C1["fc1 → tanh → fc2 → tanh → h2"]
    end
    subgraph CRITIC["Decoupled critic trunk"]
        C2["v_fc1 → tanh → v_fc2 → tanh"]
    end
    subgraph HEADS["Action heads on h2"]
        D1["head_int → masked Categorical(5)"]
        D2["head_tgt → Categorical(N), conditioned on a_int"]
        D3["head_assay → Categorical(4)"]
        D4["head_dose → Gaussian(μ, σ=0.22)"]
    end
    D5["head_value → scalar V(s) on critic trunk"]
    OBS --> FEAT
    FEAT --> ACTOR
    FEAT --> CRITIC
    ACTOR --> HEADS
    CRITIC --> D5
```

Sources: [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L101-L130), [biolab_env.py](/src/cellgym/envs/biolab_env.py#L41-L59)

| Head | Output layer | Distribution | Action space component | Conditioning / masking |
|---|---|---|---|---|
| `head_int` | `h → 5` | Categorical, logits squashed via `3·tanh(z/3)` | `intervention_type` | Invalid interventions masked to `-1e9` logits before softmax |
| `head_tgt` | `h → N` | Categorical | `target_id_or_smiles` | **Action-conditioned**: only targets valid for the sampled intervention class |
| `head_assay` | `h → 4` | Categorical | `assay_readout_type` | None |
| `head_dose` | `h → 1` | Gaussian with fixed σ = 0.22, μ = sigmoid(z) | `dosage_level` | Sampled dose clipped to [0.05, 0.98] |
| `head_value` | critic → 1 | Point estimate | — | Fed by the separate critic trunk |

Sources: [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L120-L132), [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L353-L398), [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L431-L464)

## POMDP Featurization & Belief Memory

Because `BioLabEnv` is a POMDP — most steps return an all-zero `observed_mask` and only assay steps reveal genes — the agent maintains **episode-scoped belief buffers** instead of treating each observation as complete state [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L134-L148). In `featurize()`, raw expression is normalized by 16.0 and zeroed where unobserved; whenever an assay arrives, the belief blends prior and raw measurements as `0.35·prior + 0.65·raw`, the mask belief is set to 1.0 at newly observed genes, and the very first transcriptomic readout is frozen as the `_initial_belief_expr` baseline against which later expression *shift* is measured [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L247-L289). Memory resets automatically at step 0 or when a step-index regression signals a new episode, and it is carried across `fork_for_env()` clones [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L262-L267).

> [!TIP]
> The mask belief decays geometrically by ×0.95 on every step in which a gene is not re-assayed. This means the policy's certainty about a stale readout fades over time — an inductive bias that mirrors real lab practice, where old measurements become less trustworthy as interventions accumulate. The companion scalar `steps_since_assay` makes this staleness *explicitly* visible to the network (amplified ×4 in feature scaling).

The final feature vector is `concat([belief_expr, belief_mask, 13 scalars])` — dimensionality `2·obs_dim + 13`. The 13 scalars encode the POMDP meta-state: viability, remaining budget, elapsed time, both uncertainties (÷5), last assay type (÷3), step progress, plus five *derived* statistics (`has_transcriptomic_assay`, `measured_fraction`, `measured_expr_mean`, `measured_expr_std`, `expr_shift`, `steps_since_assay`) computed from the belief state [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L299-L339). Before the forward pass, `_scale_features()` rebalances the vector: the wide mask block is damped ×0.20 so its "energy" doesn't dominate, while temporal/shift scalars are amplified (step ×2.0, assay flag ×1.5, shift ×2.0, staleness ×4.0) — commented as deliberate anti-saturation tuning for the `tanh` trunk [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L341-L351).

Sources: [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L247-L289), [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L299-L351)

## Hybrid Action Distribution: Log-Probability and Entropy

The joint action log-probability is the **exact sum of four factor log-probs**: three masked categoricals plus one Gaussian dose term with the fixed standard deviation — `-0.5·((dose−μ)/σ)² − log(σ√(2π))` [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L400-L429). Two masking layers make invalid actions *unreachable* rather than merely improbable. `_masked_intervention_probs` sets disallowed intervention logits to `-1e9` before the softmax [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L378-L383), and `_masked_target_probs` applies the environment's `get_valid_target_mask(intervention)` *conditioned on the actually sampled intervention*, which the tests verify even under adversarially corrupted head biases [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L385-L398), [test_agents_and_exporter.py](/tests/test_agents_and_exporter.py#L105-L118). Entropy is reported as the sum of the three categorical entropies (the Gaussian contributes no entropy bonus term) [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L424-L429).

`act()` exposes two modes. **Deterministic** inference takes per-head argmax and clips μ into dose range — this is the mode used by the evaluation harness for trained policies. **Stochastic** sampling draws from each masked categorical and from `Normal(μ, 0.22)`, returning the canonical four-key action dict the environment consumes [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L431-L464). Note the subtle interaction: because target sampling depends on the sampled intervention, the *effective* joint policy is not the product of marginals — the log-prob computation correctly re-evaluates the target distribution under the chosen intervention when scoring stored actions [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L411-L418).

Sources: [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L378-L429), [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L431-L464)

## Training Loop: Episodes, Batches, GAE, and the Exploration Floor

`train(total_episodes, seed)` runs standard on-policy PPO with one rollouts-per-update twist: trajectories are collected episode-by-episode and gradients are only applied every `batch_episodes` (default 4) episodes [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L466-L478). During collection, a **training-only exploration floor** mixes the intervention distribution with a uniform distribution over allowed interventions: `ε = 0.10·(1 − 0.5·progress)`, decaying as training progresses. The code comment is explicit about why: it *prevents terminal-action collapse* — without it, an early policy that commits to one intervention class would never collect gradient signal for the others [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L502-L514).

> [!TIP]
> Termination handling is asymmetric and deliberately so: if the episode was **truncated** (time-budget exhaustion) rather than terminated, GAE bootstraps from `V(next_obs)`; if it truly terminated, `next_val = 0`. This distinction is pinned by a test that monkeypatches `env.step` and asserts truncated returns equal `1.0 + γ·2.0` while terminated returns equal exactly `1.0` [test_agents_and_exporter.py](/tests/test_agents_and_exporter.py#L120-L153).

Advantages are computed with a reversed-loop GAE recursion (γ = 0.90, λ = 0.95), and returns are defined as `advantages + values` — the standard λ-return formulation [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L559-L573). The whole cycle is:

```mermaid
flowchart TD
    A["reset_episode_memory() + env.reset(seed+ep)"] --> B["featurize → belief update"]
    B --> C["forward → masked probs + V(s)"]
    C --> D["mix ε-floor uniform over allowed interventions"]
    D --> E["sample hybrid action, record log-prob"]
    E --> F["env.step → reward"]
    F --> G{"done?"}
    G -- "no" --> B
    G -- "yes" --> H{"truncated?"}
    H -- "yes" --> I["bootstrap V(next_obs)"]
    H -- "no" --> J["next_val = 0"]
    I --> K["reversed GAE → advantages, returns"]
    J --> K
    K --> L["append episode to batch buffers"]
    L --> M{"(ep+1) % batch_episodes == 0?"}
    M -- "yes" --> N["_update_ppo: normalize adv → 6 PPO epochs → Adam"]
    M -- "no" --> O
    N --> O{"episodes remain?"}
    O -- "yes" --> A
    O -- "no" --> P["return episode_returns"]
```

Sources: [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L466-L607)

## Exact Gradients & Adam, by Hand

`_update_ppo()` is the analytical heart of the file. Advantages are first standardized across the batch; then for each of `ppo_epochs` (default 6) passes, the importance ratio `exp(clip(new_lp − old_lp, −10, 10))` is computed and the PPO clip surrogate is applied via a boolean `clipped_mask` — samples whose ratio violates `1 ± clip_eps` contribute exactly zero policy-gradient weight [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L622-L647). Each categorical head receives the exact softmax gradient `(p − onehot)·pg_weight` plus the negative-entropy regularization gradient `p·(log p + H(p))`, implemented in `_categorical_grad` [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L25-L42). The dose head uses the Gaussian score function `−(dose−μ)/σ²` pushed back through the sigmoid `μ(1−μ)` [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L667-L669), and the critic receives the MSE gradient `2·value_coef·(V − return)` [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L671-L674). Manual backprop then chains through both `tanh` trunks, including the chain-rule factor `(1 − t²)` for the tanh logit-cap on intervention logits [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L676-L689).

Several anti-collapse mechanisms are baked into the optimizer stage. Every `_LinearLayer.step_adam` call **clips gradients elementwise to [−2, 2]** before the bias-corrected Adam update (β₁ = 0.9, β₂ = 0.999, ε = 10⁻⁸) [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L76-L98). The intervention head is treated as fragile and receives special care: its effective learning rate is **doubled** (`lr·2.0`), its entropy coefficient is floored at `max(eff_ent, 0.08)` regardless of config, a small `0.008` L2 pull keeps raw logits near zero, and gradients are zeroed outside the allowed intervention mask [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L649-L660), [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L691-L701). The combined effect is a policy that explores all intervention classes early and reliably, even on tasks where one class dominates the reward.

Sources: [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L25-L42), [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L609-L702)

## Weight Persistence & Schema Evolution

The persistence API is three methods plus a cloning primitive. `export_weights()` returns copies with `write=False` flags — a caller physically cannot corrupt live parameters [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L163-L173). `save_weights()` stamps a `schema_version = 4` array alongside the 18 weight/bias arrays and writes a single `.npz`; `load_weights_file()` is the inverse [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L204-L221). `fork_for_env(env, seed)` builds an independent agent bound to a *different environment instance* with fresh RNG but fully copied weights **and belief memory** — this is how the API tier instantiates per-request policies without cross-request state bleed, and the test asserts belief buffers survive the fork bit-exactly [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L223-L245), [test_agents_and_exporter.py](/tests/test_agents_and_exporter.py#L101-L103).

Backward compatibility is handled inside `load_weights()` with two fallbacks: missing critic layers (`v_fc1`/`v_fc2`) are initialized from the actor's `fc1`/`fc2`, and first-layer weights from **legacy feature layouts** (`2·obs_dim + 7` or `2·obs_dim + 11` inputs) are zero-padded to the current `2·obs_dim + 13` schema. Shape mismatches that survive both fallbacks raise a precise `ValueError` [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L111-L114), [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L175-L202). This is why `.npz` checkpoints trained on older versions of the agent still load into the current one — verified by the v3-compatibility test [test_agents_and_exporter.py](/tests/test_agents_and_exporter.py#L155-L162).

| Schema concern | Mechanism | Behavior on load |
|---|---|---|
| Current format (v4) | `schema_version` array + 18 arrays | Direct load, exact shapes required |
| Old critic-less snapshot (v3-era) | Missing `v_fc1.*`/`v_fc2.*` keys | Critic cloned from `fc1`/`fc2` |
| Legacy input width | `fc1.w` with `2·obs_dim+7` or `+11` rows | Zero-padded rows to `2·obs_dim+13` |
| Genuine mismatch | Any surviving shape conflict | `ValueError` with expected/got shapes |

Sources: [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L163-L245), [test_agents_and_exporter.py](/tests/test_agents_and_exporter.py#L155-L162)

## Configuration Reference

All hyperparameters live in the frozen-dataclass-style `PPOConfig`, so a training run is fully described by one object plus a seed [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L45-L58). Note that `gamma = 0.90` is intentionally lower than typical PPO defaults — episodes are short (a handful of lab steps), so distant rewards need little discounting.

| Parameter | Default | Role |
|---|---|---|
| `hidden_dim` | 64 | Width of both actor and critic trunks |
| `learning_rate` | 1e-3 | Base Adam step size (×2 for `head_int`) |
| `gamma` | 0.90 | Discount factor for GAE recursion |
| `gae_lambda` | 0.95 | Bias/variance trade-off in advantage estimation |
| `clip_eps` | 0.2 | PPO ratio trust region |
| `value_coef` | 0.5 | Weight of critic MSE gradient |
| `entropy_coef` | 0.05 | Entropy bonus (floored at 0.08 for the intervention head) |
| `ppo_epochs` | 6 | Optimization passes per batch |
| `batch_episodes` | 4 | Episodes aggregated before each update |
| `seed` | 42 | Seeds the agent RNG (env seed is passed separately to `train`) |

Sources: [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L45-L58)

## Hands-On: Training, Evaluating, and Shipping Weights

The canonical end-to-end script is `examples/train_and_eval_ppo.py`. It loads a task/budget config, builds the environment, benchmarks `RandomAgent` first, then trains `BaselinePPOAgent` for `--episodes` (default 40) and evaluates both for `--eval-episodes` (default 10) with `deterministic=True`, printing first-5 vs last-5 training returns as a quick learning-curve check [train_and_eval_ppo.py](/examples/train_and_eval_ppo.py#L11-L41):

```bash
python examples/train_and_eval_ppo.py --task sensitization --episodes 40 --eval-episodes 10
```

For the shipped thyroid benchmark, `examples/build_vercel_weights.py` trains one compact agent per cohort and writes the exact `.npz` files the web API serves: `hidden_dim=32`, `lr=2e-3`, `entropy_coef=0.07`, `batch_episodes=8`, with per-cohort episode/seed pairs [build_vercel_weights.py](/examples/build_vercel_weights.py#L12-L17), [build_vercel_weights.py](/examples/build_vercel_weights.py#L39-L51). The API tier then loads these checkpoints through `load_weights_file()` and caches a template agent per cohort — the deployment mechanics belong to [FastAPI & Vercel Deployment](21-fastapi-and-vercel-deployment) [api/index.py](/api/index.py#L24), [api/index.py](/api/index.py#L49-L51).

| Cohort checkpoint | Training episodes | Seed | Output artifact |
|---|---|---|---|
| B-CPAP | 80 | 42 | `api/weights/thyroid_gpnmb_B-CPAP.npz` |
| IHH-4 | 80 | 43 | `api/weights/thyroid_gpnmb_IHH-4.npz` |
| TPC-1 | 100 | 44 | `api/weights/thyroid_gpnmb_TPC-1.npz` |
| random_blinded | 160 | 45 | `api/weights/thyroid_gpnmb_random_blinded.npz` |

Sources: [train_and_eval_ppo.py](/examples/train_and_eval_ppo.py#L11-L41), [build_vercel_weights.py](/examples/build_vercel_weights.py#L12-L51)

The two built-in policies make a useful contrast in what "baseline" means at each level of sophistication. `RandomAgent` samples uniformly over *allowed* interventions with no learning and no observation use — it exists to establish the floor the PPO agent must beat on every benchmark [random_agent.py](/src/cellgym/agents/random_agent.py#L21-L42).

| Property | `RandomAgent` | `BaselinePPOAgent` |
|---|---|---|
| Observations used | None (ignored) | Belief-state feature vector |
| Intervention sampling | Uniform over allowed | Learned masked categorical + ε-floor |
| Target sampling | Uniform over full catalog | Action-conditioned valid-target categorical |
| Dose | Uniform [0.1, 0.95] | Gaussian(μ_policy, σ=0.22), clipped |
| Stateful across steps | No | Yes (belief memory per episode) |
| Trainable / serializable | No / No | Yes / `.npz` v4 schema |

Sources: [random_agent.py](/src/cellgym/agents/random_agent.py#L21-L42), [baseline_ppo.py](/src/cellgym/agents/baseline_ppo.py#L431-L464)

## Verified Guarantees: What the Tests Pin Down

The behavioral contract of the agent is enforced in `tests/test_agents_and_exporter.py`, which exercises the full pipeline — train, evaluate, export trajectories — and then isolates four invariants [test_agents_and_exporter.py](/tests/test_agents_and_exporter.py#L18-L59). First, **belief retention**: after a `VIABILITY_ONLY` step whose raw observation mask is entirely zero, the featurized vector still reproduces the previous 50-gene panel beliefs bit-for-bit, proving partial observability does not erase knowledge [test_agents_and_exporter.py](/tests/test_agents_and_exporter.py#L75-L99). Second, **mask soundness**: even with head biases adversarially saturated toward an out-of-class target, both deterministic and stochastic `act()` never emit a target outside the intervention's valid set [test_agents_and_exporter.py](/tests/test_agents_and_exporter.py#L105-L118). Third, the **truncation bootstrap asymmetry** described above [test_agents_and_exporter.py](/tests/test_agents_and_exporter.py#L120-L153). Fourth, **schema compatibility** for v3-era weight files [test_agents_and_exporter.py](/tests/test_agents_and_exporter.py#L155-L162). Together these make the agent safe to embed in larger systems: its state handling, action validity, and checkpoint format are all load-bearing and tested.

Sources: [test_agents_and_exporter.py](/tests/test_agents_and_exporter.py#L18-L59), [test_agents_and_exporter.py](/tests/test_agents_and_exporter.py#L63-L163)

## Where to Go Next

Having understood the policy itself, the natural next steps in this catalog are: **[Training & Evaluation Harness](19-training-and-evaluation-harness)** for how `train()` returns and `evaluate_agent()` metrics are aggregated into `EvalSummary`; **[BioLabEnv POMDP Design](14-biolabenv-pomdp-design)** and **[Reward Registry & Task Design](15-reward-registry-and-task-design)** for the environment dynamics and reward signals the gradients here are chasing; **[Thyroid GPNMB Benchmark](16-thyroid-gpnmb-benchmark)** for the task the shipped checkpoints were trained on; and **[FastAPI & Vercel Deployment](21-fastapi-and-vercel-deployment)** for how `.npz` weight artifacts serve live inference. To see how collected PPO trajectories become analysis-ready datasets, continue to **[Trajectory Export: Parquet & AnnData](20-trajectory-export-parquet-and-anndata)**.