

This page documents **Layer 3 of the Biological Fidelity Engine**: the module that converts the latent, noise-free `CellPopulationState` into the degraded, partial, stochastic assay readouts an RL agent actually observes. It covers the `AssayNoiseInjector` class, the four assay readout tiers, the generative UMI count pipeline (library-size scaling, Negative Binomial sampling, logistic dropout, batch effects), the `NoiseConfig` schema and its YAML presets, and the statistical invariants pinned by the test suite. This is the mechanism that makes BioLabEnv a genuine **POMDP** rather than a Markov game — the agent never sees the true state, only noisy measurements of it.

Sources: [noise.py](src/cellgym/biology/noise.py#L1-L14), [biolab_env.py](src/cellgym/envs/biolab_env.py#L41-L59)

## Layer 3 in the Biological Fidelity Engine

The engine is organized as a layered pipeline: Layer 1 holds the heterogeneous population state in bounded `log2(1 + CPM)` space across ~20,000 genes and up to hundreds of subclones; Layer 2 applies CellGemma-backed transition dynamics; Layer 3 — this page's subject — is the *measurement apparatus*. Its single responsibility is stated in the module docstring: "Biological and technical scRNA-seq noise injection". Everything upstream is latent truth; everything downstream is what the agent perceives.

```mermaid
flowchart LR
    A["CellPopulationState<br/>(latent log2(1+CPM), Layer 1)"] --> B["CellGemmaTransition<br/>(kinetics, Layer 2)"]
    B --> C["AssayNoiseInjector<br/>(Layer 3, this page)"]
    D["NoiseConfig<br/>(7 parameters)"] --> C
    E["seed / batch_id"] --> C
    C --> F["AssayOutput"]
    F --> G["Observation space<br/>observed_expression + mask"]
    F --> H["Reward computation<br/>(task.compute_step_reward)"]
    F --> I["info['assay_output']<br/>(raw counts / log_cpm)"]
```

The module boundary is deliberately narrow. `AssayNoiseInjector` imports only `CellPopulationState` and `NoiseConfig`, exports three public symbols (`AssayNoiseInjector`, `AssayOutput`, `AssayReadoutType`) through the biology package `__init__`, and never mutates the state it measures. This makes Layer 3 independently testable and independently configurable.

Sources: [noise.py](src/cellgym/biology/noise.py#L1-L12), [state.py](src/cellgym/biology/state.py#L158-L179), [__init__.py](src/cellgym/biology/__init__.py#L22-L36)

## Core Abstractions: AssayReadoutType and AssayOutput

`AssayReadoutType` is an `IntEnum` encoding a **cost/resolution trade-off** that mirrors real wet-lab economics — the same four enum names are priced in `BudgetConfig.assay_costs_usd` (from $20 viability-only up to $1,500 full scRNA-seq) and timed (2h to 48h), so information gain is directly budgeted.

| Readout | Value | Genes observed | Biological analog | Artifacts returned |
|---|---|---|---|---|
| `VIABILITY_ONLY` | 0 | 0 | CellTiter-Glo / MTT assay | `noisy_viability` only |
| `TARGETED_PANEL_50` | 1 | 50 | Targeted qPCR / nanostring panel | Calibrated 50-gene vector |
| `BULK_RNA_SEQ` | 2 | all (panel-windowed) | Pooled bulk transcriptomics | Mean profile + 1-pseudo-cell `log_cpm` |
| `FULL_SCRNA_SEQ` | 3 | all (panel-windowed) | Full single-cell UMI profiling | Per-cell `counts` + `log_cpm` matrices |

`AssayOutput` is a frozen, slots-optimized dataclass carrying the complete measurement record: `observed_vector` (the agent-facing expression window), `observed_mask` (1.0 where assayed this step, −1.0 padding elsewhere — the POMDP masking semantics), `noisy_viability`, `subclone_dispersion` (a scalar summary of cross-subclone technical spread), optional `single_cell_counts`/`single_cell_log_cpm`, and `batch_id`. It defines a field-wise `__eq__` using `np.array_equal` so frozen-dataclass identity never accidentally falls back to object comparison in tests or reward bookkeeping.

Sources: [noise.py](src/cellgym/biology/noise.py#L15-L74), [config.py](src/cellgym/config.py#L36-L55)

## The Generative Count Model

The heart of the module is `_simulate_scrna_counts`, a seven-stage generative pipeline that degrades a latent `log2(1 + CPM)` matrix of shape `(n_cells, n_genes)` into realistic UMI counts, then re-normalizes the sampled counts back into the same unit space. The round trip — linearize, sample, re-log — is what makes downstream LFC comparisons between latent and observed values dimensionally consistent.

```mermaid
flowchart TD
    A["latent log2(1+CPM)<br/>(n_cells, n_genes)"] --> B["1. + batch shift<br/>N(0, batch_effect_std), clip [0, 16]"]
    B --> C["2. expm1(x · ln 2)<br/>exact inverse → CPM"]
    C --> D["3. row-normalize<br/>→ relative abundance"]
    D --> E["4. × library size<br/>LogNormal(mean, CV) per cell"]
    E --> F["5. Negative Binomial<br/>Gamma(θ) → Poisson, θ = 1/φ"]
    F --> G["6. logistic dropout<br/>p = σ(−k · (x − m))"]
    G --> H["7. re-normalize<br/>counts → CPM → log2(1+CPM)"]
```

### Batch Shift and Linearization

The pipeline begins by adding a per-gene Gaussian batch shift and clipping to the valid expression domain `[0, 16]` — matching `CellPopulationState.max_expression`. Linearization uses `np.expm1(shifted_log * ln2)`, which is the exact algebraic inverse of `log2(1 + CPM)` (since `x = log2(1+c) ⟹ c = 2^x − 1`), avoiding the floating-point error of a naive `2**x − 1`. Rows are then normalized to relative abundance with a `1e-6` denominator guard, converting expression *levels* into compositional *shares* — the correct substrate for count generation.

Sources: [noise.py](src/cellgym/biology/noise.py#L87-L94)

### Log-Normal Library Sizes

Library sizes are drawn per cell from a log-normal distribution with a carefully matched parameterization: `sigma_sq = log1p(cv²)` and `mu_log = log(mean) − 0.5·sigma_sq`. Because a log-normal with those parameters has mean exactly `library_size_mean` and coefficient of variation exactly `library_size_cv`, the config values are *literal moments*, not latent distribution parameters requiring mental rescaling. Setting `library_size_cv = 0` short-circuits to a constant library size, disabling the depth-variance noise channel entirely.

> [!TIP]
> The `μ = ln(mean) − σ²/2` correction is what makes `library_size_mean` interpretable as the arithmetic mean of drawn library sizes — without it, log-normal draws would systematically overshoot the configured mean by a factor of `exp(σ²/2)` ≈ 1.06 at the default CV of 0.35, biasing every count upward.

Sources: [noise.py](src/cellgym/biology/noise.py#L95-L105)

### Negative Binomial via Gamma–Poisson Mixture

Overdispersion is generated classically: with dispersion `φ = nb_dispersion > 1e-6`, a size parameter `θ = 1/φ` feeds `rng.gamma(shape=θ, scale=expected/θ)` (whose mean is exactly the expected count), and the gamma rates are thinned through `rng.poisson`. The resulting marginal is Negative Binomial with `Var = μ + φμ²` — quadratic mean–variance coupling, the canonical scRNA-seq noise model. Below the `1e-6` threshold the mixture degenerates gracefully to pure Poisson, giving a clean ablation switch for noise-sensitivity studies.

Sources: [noise.py](src/cellgym/biology/noise.py#L106-L113)

### Expression-Dependent Logistic Dropout

Zero-inflation is applied *after* count sampling, as a mask: `dropout_logits = −steepness · (log_expr − midpoint)`, squashed through a numerically clipped sigmoid and compared against uniform randoms. Two design decisions matter. First, the probability is a **decreasing function of the (batch-shifted) latent expression** — transcripts below `dropout_midpoint` (default 2.2 in `log2(1+CPM)` units) are dropped with p > 0.5, while highly expressed markers survive — reproducing the empirical low-abundance dropout curve of real droplet assays. Second, dropout acts on sampled counts rather than latent rates, so zero-inflation composes with NB overdispersion instead of replacing it.

> [!TIP]
> Because dropout is evaluated on `shifted_log` (post-batch-shift), batch effects and dropout interact multiplicatively: a gene suppressed in a given batch also enters the high-dropout regime of the sigmoid. This coupling is intentional — it makes batch identity partially inferable from dropout patterns, exactly as in real multi-batch experiments.

Sources: [noise.py](src/cellgym/biology/noise.py#L115-L121)

### Re-Normalization to the Observation Space

Finally, counts are row-summed (floored at 1.0 for dead cells whose counts were fully dropped), scaled to CPM at 10⁶, and mapped through `log2(1 + CPM)` — returning the readout to the *identical* units as the latent state. This closure of the loop is why observed vectors can be compared against `TaskConfig.target_signature` thresholds without unit conversion anywhere in the reward path.

Sources: [noise.py](src/cellgym/biology/noise.py#L123-L129), [state.py](src/cellgym/biology/state.py#L160-L163)

## Assay-Specific Readout Paths

`measure()` is the public entry point, dispatching on `assay_type` to compose the shared count pipeline with assay-specific observation construction. Every branch first computes a universal **viability noise** term — `N(0, 0.015)` clipped to `[0, 1]` — representing plate-reader measurement error, so even a bare viability assay is not a clean channel.

```mermaid
flowchart TD
    S["measure(state, assay_type,<br/>panel_size, batch_id, seed)"] --> V{"assay_type?"}
    V -->|VIABILITY_ONLY| A["early return:<br/>vector = −1, mask = 0"]
    V -->|gene assays| B["draw batch shift<br/>rng keyed by batch_id + 9001"]
    B --> P["TARGETED_PANEL_50<br/>50-gene counts + calibration blend<br/>+ N(0, 0.12)"]
    B --> K["BULK_RNA_SEQ<br/>weighted mean + batch shift<br/>+ N(0, 0.08 + 0.35·φ)"]
    B --> F["FULL_SCRNA_SEQ<br/>per-cell counts + log_cpm<br/>(n_cells, n_genes)"]
```

### Targeted Panel: Composition-Range Calibration

The 50-gene branch runs the *full* count pipeline on the first 50 genes only, then subclone-weight averages the panel `log_cpm`. Because CPM is compositional, restricting to 50 genes inflates every gene's share of the denominator — so the raw panel mean sits on a different dynamic range than the full transcriptome. The module corrects this explicitly: `calibrated = clip(0.65·latent_mean + 0.35·(0.65·panel_mean) + N(0, 0.12), 0, max_expression)`. The 0.65 rescale maps panel CPM back toward full-transcriptome scale, and the 0.65/0.35 blend anchors the observation to the latent truth while retaining 35% measured character. Un-observed panel slots are padded with −1.0 and mask 0.0, preserving the POMDP contract.

Sources: [noise.py](src/cellgym/biology/noise.py#L165-L187)

### Bulk vs. Single-Cell: Two Noise Regimes

The bulk branch takes a deliberately different route — it skips count generation entirely and applies additive Gaussian noise with dispersion-coupled magnitude `σ = 0.08 + 0.35·nb_dispersion` to the subclone-weighted mean plus batch shift. This models the fact that bulk sequencing averages away single-cell dropout but retains library-level amplification noise that scales with the same dispersion parameter. It returns a `(1, n_genes)` pseudo-cell in `single_cell_log_cpm` for downstream consumers expecting matrix-shaped outputs. The full scRNA-seq branch, by contrast, runs the complete pipeline on the entire `(n_cells, n_genes)` latent matrix, averaging per-cell `log_cpm` via `subclone_weights` for the observation vector while exposing the full per-cell `counts` and `log_cpm` tensors as artifacts — and reports `subclone_dispersion` as the mean per-gene cross-cell standard deviation, a measurable heterogeneity signal.

Sources: [noise.py](src/cellgym/biology/noise.py#L188-L216)

## Determinism, Seeding, and Batch Identity

Reproducibility is engineered at three granularities. Per-call: `measure()` accepts an explicit `seed`, instantiating a private `np.random.Generator`, so an identical `(state, assay_type, panel_size, batch_id, seed)` tuple reproduces byte-identical `AssayOutput` (guaranteed by the field-wise `__eq__`). Per-batch: the gene-wise batch shift is drawn from a *separate* RNG keyed as `default_rng(batch_id + 9001)`, so all measurements sharing a `batch_id` see the **same** shift vector — batch is a stable experimental condition, not per-step jitter. Per-step: `BioLabEnv` derives `noise_seed` from `np.random.SeedSequence([episode_seed, step_index]).spawn(2)`, splitting each step's entropy into a transition seed and a noise seed so kinetics stochasticity and assay stochasticity are decorrelated yet jointly reproducible per episode.

The environment passes `batch_id=next_state.passage_number` at each `measure()` call — meaning **culture passages act as batch identities**. As an experiment progresses across passages, the agent observes systematic between-passage expression shifts that it must disentangle from intervention effects, faithfully recreating a notorious confound in real screening labs.

Sources: [noise.py](src/cellgym/biology/noise.py#L141-L166), [biolab_env.py](src/cellgym/envs/biolab_env.py#L147-L163), [biolab_env.py](src/cellgym/envs/biolab_env.py#L508-L515)

## Configuration: NoiseConfig and Presets

All seven noise channels are exposed through the `NoiseConfig` Pydantic model with hard validation bounds, then wired into the environment via `BioLabEnv.__init__` (`AssayNoiseInjector(self.config.noise)`). YAML presets live in `src/cellgym/configs/noise/` and are resolved by `load_config`, which defaults to `scrna_realistic` when no noise preset is requested.

| Parameter | Default | Constraint | Noise channel |
|---|---|---|---|
| `library_size_mean` | 10000.0 | `> 0` | Sequencing depth scale |
| `library_size_cv` | 0.35 | `[0, 2]` | Per-cell depth variance |
| `nb_dispersion` (φ) | 0.18 | `[0, 5]` | NB overdispersion (`Var = μ + φμ²`) |
| `dropout_midpoint` | 2.2 | `[0, 16]` | Dropout sigmoid center (log2 CPM) |
| `dropout_steepness` | 1.4 | `(0, 10]` | Dropout expression sensitivity |
| `batch_effect_std` | 0.12 | `[0, 2]` | Per-gene batch shift magnitude |
| `enable_batch_effects` | `True` | bool | Batch channel master switch |

The repository ships two presets trading realism against signal clarity:

| Parameter | `scrna_realistic` | `low_noise` | Intent |
|---|---|---|---|
| `library_size_mean` | 10000.0 | 20000.0 | Deeper sequencing in ablation mode |
| `library_size_cv` | 0.35 | 0.10 | Near-constant depth |
| `nb_dispersion` | 0.18 | 0.05 | Near-Poisson counts |
| `dropout_midpoint` | 2.2 | 0.8 | Dropout pushed into low-expression tail |
| `dropout_steepness` | 1.4 | 2.0 | Sharper (more predictable) dropout curve |
| `batch_effect_std` | 0.12 | 0.02 | Negligible batch drift |
| `enable_batch_effects` | `true` | `false` | Batch channel fully disabled |

Sources: [config.py](src/cellgym/config.py#L25-L33), [config.py](src/cellgym/config.py#L149-L198), [scrna_realistic.yaml](src/cellgym/configs/noise/scrna_realistic.yaml#L1-L9), [low_noise.yaml](src/cellgym/configs/noise/low_noise.yaml#L1-L8), [biolab_env.py](src/cellgym/envs/biolab_env.py#L97-L103)

## Statistical Guarantees Under Test

The fidelity suite pins the noise model's core invariants with `test_assay_noise_injector_dropout_and_pomdp_masking`. The test constructs a population where gene 0 is forced to 11.5 (high) and gene 1 to 0.4 (very low), then asserts three properties: **masking semantics** (mask sums of exactly 0 / 50 / 256 for the three gene-reporting tiers), **artifact shapes** (`single_cell_counts.shape == (n_cells, panel_dim)`), and — most importantly — **dropout monotonicity**: the fraction of zero counts at the low-expression gene must strictly exceed that at the high-expression gene under identical sequencing conditions.

| Invariant | Assertion | Noise property verified |
|---|---|---|
| Viability assay reveals no expression | `mask.sum() == 0`, vector all −1.0 | POMDP partial observability |
| Panel reveals exactly 50 genes | `mask.sum() == 50`, `mask[50:].sum() == 0` | Assay-tier masking |
| Full scRNA-seq reveals full panel | `mask.sum() == 256`, counts shape `(48, 256)` | Artifact dimensionality |
| Dropout is expression-dependent | `dropout_low > dropout_high` | Logistic zero-inflation curve |
| Viability is always perturbed | measured within `N(0, 0.015)` of truth | Measurement error floor |

Sources: [tests/test_biological_fidelity.py](tests/test_biological_fidelity.py#L79-L102)

## Integration Boundaries with BioLabEnv

Within `BioLabEnv.step()`, the injector sits at a precise point in the control flow: after the transition engine advances the latent state and the OOD guard evaluates the action, but *before* reward computation and observation assembly. The returned `AssayOutput` feeds three consumers simultaneously — `_build_observation` maps `observed_vector`/`observed_mask`/`noisy_viability` into the Gymnasium observation space, `task.compute_step_reward` receives the assay output so rewards are computed from *noisy* evidence (never latent truth), and `info["assay_output"]` exposes the raw counts/log-CPM matrices to logging and trajectory exporters. The budget manager prices each call according to the readout tier, closing the loop between information fidelity and experimental cost.

```mermaid
flowchart LR
    subgraph BioLabEnv.step
        T["transition_engine.step()"] --> O["ood_guard.evaluate()"]
        O --> M["noise_injector.measure()"]
        M --> R["task.compute_step_reward<br/>(assay_output=…)"]
        M --> B["_build_observation<br/>(vector + mask + viability)"]
        M --> I["info['assay_output']"]
    end
```

Because reward signals are computed exclusively from injected observations, an agent that overfits to noise-free assumptions is structurally punished — the noise model is thus also an anti-reward-hacking device. Deep dives on those downstream consumers belong to their own pages: [BioLabEnv POMDP Design](14-biolabenv-pomdp-design) and [Reward Registry & Task Design](15-reward-registry-and-task-design).

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L508-L545)

## Where to Go Next

The noise injector consumes what Layer 1 produces and is parameterized by what the configuration system loads. For the upstream state representation it measures — subclone heterogeneity, resistance structure, and `log2(1+CPM)` encoding — see [Cell Population State Model](5-cell-population-state-model). For the transition dynamics that generate the latent state being measured, see [Hill Kinetics & Transition Dynamics](6-hill-kinetics-and-transition-dynamics). The uncertainty quantification layer that complements technical noise with epistemic uncertainty is covered in [OOD Guard & Uncertainty Estimation](8-ood-guard-and-uncertainty-estimation); the economics of choosing between the four assay tiers in [Lab Budget & Viability Management](9-lab-budget-and-viability-management); and the YAML loading mechanics behind `NoiseConfig` presets in [Configuration System](22-configuration-system).