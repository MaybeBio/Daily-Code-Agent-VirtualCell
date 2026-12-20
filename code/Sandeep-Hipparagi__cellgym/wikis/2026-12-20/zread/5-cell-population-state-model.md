

The Cell Population State Model is the foundational data substrate of CellGym's Biological Fidelity Engine. Implemented as `CellPopulationState` in `src/cellgym/biology/state.py`, it is explicitly labeled **Layer 1** of the engine — the *ground-truth latent state* of the reinforcement learning environment. It represents a heterogeneous population of tumor or engineered cells as a per-subclone expression matrix, and it is the single object that every downstream fidelity layer (kinetics, noise, OOD guard) reads from and writes back to. This page explains the state's structure, its statistically-grounded initialization, its curated baseline profiles, and the invariants that make it a trustworthy substrate for RL experimentation.

## Architectural Role: Layer 1 of the Biological Fidelity Engine

CellGym organizes biological fidelity into five layers, and the population state sits at the center of them. The state holds the *true* expression values, true viability, and true stress load — quantities the RL agent never sees directly. Transitions (Layer 2) mutate the state after interventions, noise injection (Layer 3) produces lossy observations of it, and the OOD guard (Layer 4) evaluates proposed actions against it. This separation between latent truth and observed signal is precisely what makes BioLabEnv a Partially Observable Markov Decision Process (POMDP) rather than a fully observed simulator.

```mermaid
flowchart LR
    A["Intervention<br/>(drug / cytokine / CRISPR)"] --> L2["Layer 2<br/>Hill Kinetics<br/>CellGemmaTransition"]
    L1["<b>Layer 1<br/>CellPopulationState</b><br/>ground-truth latent state"] --> L2
    L2 -->|"mutates state"| L1
    L1 --> L3["Layer 3<br/>Assay Noise Injector<br/>scRNA-seq dropout"]
    L3 --> O["Observation<br/>(noisy, masked)"]
    L1 --> L4["Layer 4<br/>OOD Guard"]
    A --> L4
    L1 --> L5["Layer 5<br/>Budget & Viability"]
    O --> AG["RL Agent"]
```

The critical design consequence: the agent's observation space only exposes assay-derived vectors (`observed_expression` with `-1.0` sentinels for unassayed genes), while the full `(n_cells, n_genes)` expression matrix remains hidden in `env._state`. This is intentional — an agent that could read the latent state could trivially reverse-engineer optimal interventions without doing biology.

Sources: [state.py](src/cellgym/biology/state.py#L1), [biolab_env.py](src/cellgym/envs/biolab_env.py#L210-L229), [__init__.py](src/cellgym/biology/__init__.py#L1-L2)

## Anatomy of `CellPopulationState`

The state is a mutable Python dataclass whose first four fields define the biological substrate and whose remaining fields carry protocol metadata. Expressions are stored in bounded `log2(1 + CPM)` space — the logarithmic scale standard in single-cell transcriptomics — across a gene universe defaulting to ~20,000 protein-coding genes for `n_cells` heterogeneous subclones.

| Field | Type | Default | Role |
|---|---|---|---|
| `cell_expressions` | `NDArray[float32]` | required | `(n_cells, n_genes)` expression matrix, log2(1+CPM), clipped to `[0, max_expression]` |
| `subclone_weights` | `NDArray[float32]` | required | Per-clone population proportions, normalized to sum to 1 |
| `subclone_resistance` | `NDArray[float32]` | required | Per-clone drug resistance in `[0.02, 0.92]` |
| `gene_names` | `tuple[str, ...]` | required | Gene universe ordering (panel genes occupy indices 0–49) |
| `viability` | `float` | `1.0` | Fraction of live cells, clipped to `[0, 1]` |
| `passage_number` | `int` | `1` | Culture passage count |
| `stress_load` | `float` | `0.0` | Accumulated cellular stress, clamped to ≥ 0 |
| `elapsed_hours` | `float` | `0.0` | Simulated experimental time |
| `baseline_name` | `str` | `"melanoma_braf_resistant"` | Which baseline profile seeded the population |
| `max_expression` | `float` | `16.0` | Upper bound of the log-expression space |
| `target_repeat_counts` | `dict[str, int]` | `{}` | Re-dosing tracker (feeds anti-reward-hacking) |
| `history` | `list[InterventionRecord]` | `[]` | Append-only audit trail of interventions |
| `assays_run` | `list[str]` | `[]` | Assay provenance log |
| `diagnostic_evidence_flags` | `dict[str, bool]` | `{}` | Evidence markers for protocol-level diagnostics |

Sources: [state.py](src/cellgym/biology/state.py#L157-L178)

Construction invariants are enforced in `__post_init__`, making it impossible to instantiate a biologically malformed state: the expression matrix must be 2D with `n_genes` matching `len(gene_names)`; subclone weight and resistance arrays must match `n_cells`; expressions are force-clipped to `[0, max_expression]`; subclone weights are re-normalized (falling back to uniform `1/n_cells` if the incoming sum is non-positive); and `viability` is clipped to `[0, 1]` while `stress_load` is clamped non-negative. A custom `__eq__` compares every field including exact array equality, which supports deterministic episode replay in tests.

```mermaid
classDiagram
    class CellPopulationState {
        +NDArray~float32~ cell_expressions
        +NDArray~float32~ subclone_weights
        +NDArray~float32~ subclone_resistance
        +tuple~str~ gene_names
        +float viability
        +int passage_number
        +float stress_load
        +float elapsed_hours
        +str baseline_name
        +float max_expression
        +dict target_repeat_counts
        +list~InterventionRecord~ history
        +from_baseline(baseline, genes, n_cells, seed)$ CellPopulationState
        +mean_expression() NDArray~float32~
        +std_expression() NDArray~float32~
        +gene_value(gene_symbol) float
        +is_alive(min_viability) bool
        +clone() CellPopulationState
    }
    class InterventionRecord {
        <<frozen dataclass>>
        +int step
        +str intervention_class
        +str target_id
        +float dosage_normalized
        +float viability_after
        +float stress_after
    }
    CellPopulationState "1" *-- "0..*" InterventionRecord : history
```

Sources: [state.py](src/cellgym/biology/state.py#L180-L201), [state.py](src/cellgym/biology/state.py#L203-L220)

## Heterogeneous Population Generation: `from_baseline`

Real tumors are not homogeneous cultures, so the factory method `from_baseline` constructs each population through a layered statistical recipe rather than a flat vector. The default configuration spawns `n_cells = 64` subclones over `n_genes = 20000` genes, and the entire process is reproducible under a seed (default `42`).

```mermaid
flowchart TD
    S["seed → numpy Generator"] --> G["1. Gamma-distributed baseline<br/>shape=2.0, scale=1.4<br/>clip to [0.2, 11.0]"]
    G --> P["2. Apply BASELINE_PROFILES<br/>overrides for curated genes"]
    P --> R["3. Beta-distributed resistance<br/>a=1.6, b=4.5, clip [0.02, 0.92]"]
    R --> PP["4. Inject ~20% persister subclones<br/>resistance ~ Uniform[0.55, 0.92]"]
    PP --> N["5. Add Gaussian cell noise<br/>σ = 0.45 per cell per gene"]
    N --> M["6. Resistance-correlated marker shifts<br/>AXL +1.2 · ABCB1 +1.4 · BCL2 +0.9 · GPNMB −0.8"]
    M --> C["7. Clip to [0, 16.0],<br/>uniform subclone weights"]
    C --> F["CellPopulationState<br/>viability=0.98 · passage=1 · stress=0.10"]
```

Each stage encodes a distinct biological phenomenon, summarized below:

| Stage | Distribution / Rule | Biological Rationale |
|---|---|---|
| Baseline expression | Gamma(2.0, 1.4), clipped [0.2, 11.0] | Real transcriptomes show right-skewed log-expression distributions |
| Profile overrides | `BASELINE_PROFILES[baseline_name]` | Patient-specific marker expression for curated genes |
| Subclone resistance | Beta(1.6, 4.5), clipped [0.02, 0.92] | Most clones are low-resistance; resistance is rare |
| Persister subpopulation | Top `n_cells // 5` clones set to Uniform[0.55, 0.92] | ~20% drug-tolerant persister cells, a canonical tumor phenomenon |
| Per-cell noise | Gaussian, σ = 0.45 | Cell-to-cell transcriptional variability |
| Marker shifts | Proportional to `subclone_resistance` | Resistant clones over-express survival/efflux markers (AXL, ABCB1, BCL2) |
| Initial conditions | viability=0.98, passage=1, stress=0.10 | Healthy starting culture at episode reset |

Sources: [state.py](src/cellgym/biology/state.py#L274-L334), [config.py](src/cellgym/config.py#L101-L102)

The marker-shift stage deserves particular attention: the negative shift on **GPNMB** (`−0.8 × resistance`) means persister clones start with *suppressed* levels of the benchmark's primary biomarker. This is a deliberate difficulty mechanism — an RL agent in the sensitization task cannot passively inherit high GPNMB expression; it must actively push the population toward the target signature. Heterogeneity itself is asserted directly by the fidelity test suite (`np.std(state.cell_expressions[:, 0]) > 0.0`), so any regression to a flat population would fail CI.

Sources: [state.py](src/cellgym/biology/state.py#L302-L318), [test_biological_fidelity.py](tests/test_biological_fidelity.py#L31)

> [!TIP]
> Because `from_baseline` derives everything from a single seeded `numpy.random.default_rng`, two states built with the same `(baseline_profile, gene_names, n_cells, seed)` tuple are bit-identical. When debugging reward anomalies, reproduce the exact latent state by replaying the environment's reset seed rather than trying to snapshot the matrix.

## Curated Baseline Profiles

`BASELINE_PROFILES` provides seven patient tumor phenotypes as dictionaries of gene-symbol → log2(1+CPM) values. The first four are therapy-resistant disease contexts; the final three are the prospective thyroid carcinoma cell lines (annotated as Wang et al., Dec 2026) that power the Thyroid GPNMB benchmark. Profiles are partially-specified — only curated genes are overridden, and all other genes retain the gamma-distributed baseline, so every profile yields a plausible full-transcriptome population.

| Profile | Representative markers | Curated genes | Role |
|---|---|---|---|
| `melanoma_braf_resistant` | BRAF=9.8, AXL=9.4, MYC=8.9, MKI67=8.6 | 17 | Default sensitization task baseline |
| `nsclc_egfr_tki_resistant` | EGFR=10.2, MET=8.4, KRAS=8.9 | 14 | TKI-resistance context |
| `tnbc_chemo_resistant` | ABCB1=9.1, EZH2=8.6, MYC=9.5 | 11 | Chemoresistant triple-negative breast cancer |
| `healthy_reference` | TP53=8.2, HLA-A=8.5, MKI67=3.5 | 10 | Low-proliferation non-tumor control |
| `B-CPAP` | BRAF=10.5, CCND1=9.2, JUN=8.5 | 21 | Thyroid line, BRAF-driven |
| `IHH-4` | PIK3CA=9.6, EGFR=8.8, VEGFA=8.9 | 20 | Thyroid line, PI3K/EGFR-high |
| `TPC-1` | CD274=8.8, AXL=9.6, MET=9.8, BRAF=3.6 | 20 | Thyroid line, PD-L1-high / BRAF-low |

The three thyroid profiles are engineered to be *distinguishable across the 50-gene panel* — e.g., TPC-1 pairs low BRAF (3.6) with very high CD274 (8.8), while B-CPAP shows the opposite pattern. This contrast is what makes the benchmark's blinded cell-line identification task solvable from assay data alone. Unknown profile names fall back safely to `melanoma_braf_resistant` rather than raising, which keeps configuration drift non-fatal.

Sources: [state.py](src/cellgym/biology/state.py#L11-L12), [state.py](src/cellgym/biology/state.py#L73-L142), [state.py](src/cellgym/biology/state.py#L294-L296)

The profiles bind into the **gene universe** built by `catalog.build_gene_universe(n_genes)`, which deterministically places the 50-gene clinical/immunotherapy panel at indices 0–49, 30 extended curated signaling and lineage markers at indices 50–79, and deterministic protein-coding identifiers thereafter. Because profile overrides are applied by *symbol lookup* (`gene_to_idx`), a profile remains valid under any `n_genes ≥ 50` universe — the same code path powers the tiny 256-gene test universes and the full 20,000-gene production configuration.

Sources: [catalog.py](src/cellgym/biology/catalog.py#L22-L73), [catalog.py](src/cellgym/biology/catalog.py#L75-L106), [catalog.py](src/cellgym/biology/catalog.py#L109-L117)

## Aggregation and Query API

Because downstream layers reason about *populations*, the state exposes subclone-weighted statistics rather than raw per-cell access as its primary interface. All aggregates respect `subclone_weights`, so a subclone that has been driven to near-zero frequency contributes proportionally little to the population mean — the same weighting a flow cytometer or bulk assay would effectively measure.

| API | Returns | Semantics |
|---|---|---|
| `n_cells` / `n_genes` | `int` | Matrix shape accessors |
| `mean_expression` | `NDArray[float32]` | `subclone_weights @ cell_expressions` — population-mean vector |
| `std_expression` | `NDArray[float32]` | Weighted per-gene standard deviation (heterogeneity measure) |
| `gene_value(symbol)` | `float` | Population-mean expression of one named gene; raises `KeyError` for unknown symbols |
| `is_alive(min_viability=0.05)` | `bool` | Population above the death threshold used for episode termination |
| `clone()` | `CellPopulationState` | Deep copy with independent array/list/dict fields — safe checkpointing |

Sources: [state.py](src/cellgym/biology/state.py#L222-L253), [state.py](src/cellgym/biology/state.py#L255-L272)

`gene_value` is the canonical read used across the engine — the transition engine measures biomarker deltas via `res.next_state.gene_value("GPNMB")`, and task metrics propagate from these population means. The `clone()` method exists because intervention steps must apply changes to a copied state; immutability-by-convention here prevents the notorious RL bug where in-place simulation mutation silently corrupts trajectory history.

Sources: [test_biological_fidelity.py](tests/test_biological_fidelity.py#L49-L50)

## The Audit Trail: `InterventionRecord` and History

Every intervention applied to the population is captured as a frozen `InterventionRecord` — an immutable 6-tuple snapshot of *when* (`step`), *what* (`intervention_class`, `target_id`, `dosage_normalized`), and *what it did* (`viability_after`, `stress_after`). Because the dataclass is `frozen=True`, records cannot be silently rewritten after the fact, giving the `history` list append-only, tamper-evident semantics.

| Field | Type | Captures |
|---|---|---|
| `step` | `int` | Environment step index at application time |
| `intervention_class` | `str` | One of the five `InterventionClass` values |
| `target_id` | `str` | Catalog target (e.g., `"trametinib"`, `"CRISPR:MYC+STAT3"`) |
| `dosage_normalized` | `float` | Dose/MOI intensity in `[0, 1]` |
| `viability_after` | `float` | Post-intervention population viability |
| `stress_after` | `float` | Post-intervention stress load |

This audit trail is not cosmetic bookkeeping — it is a primary input to CellGym's anti-reward-hacking machinery, which cross-checks claimed protocol outcomes against the recorded intervention history, alongside the `target_repeat_counts` re-dosing tracker maintained on the state itself. The frozen-record design means an agent cannot "launder" a reward by retroactively altering what it did.

Sources: [state.py](src/cellgym/biology/state.py#L145-L155), [types.py](src/cellgym/types.py#L8-L19)

## Lifecycle in BioLabEnv: Reset and the POMDP Boundary

The environment owns exactly one `CellPopulationState` (`self._state`), created during `reset()` and accessible thereafter via the `state` property (which raises `RuntimeError` if reset was never called — a guard against inspecting stale latent state). Reset resolves the baseline profile from the active task, honors `options["cell_line"]` / `options["baseline_profile"]` overrides, and expands the special `"random_blinded"` keyword into a uniformly-sampled thyroid cell line for blinded benchmark evaluation.

```mermaid
sequenceDiagram
    participant AG as Agent
    participant ENV as BioLabEnv
    participant ST as CellPopulationState
    participant NZ as AssayNoiseInjector (Layer 3)

    AG->>ENV: reset(seed, options)
    ENV->>ENV: resolve baseline_profile<br/>(task default / cell_line / random_blinded)
    ENV->>ST: from_baseline(profile, gene_names,<br/>n_cells, seed)
    ST-->>ENV: latent state (hidden from agent)
    ENV->>NZ: measure(state, initial_assay, seed)
    NZ-->>ENV: noisy observation
    ENV-->>AG: obs (observed_expression, viability, budget, ...)
    Note over AG,ST: Agent never sees cell_expressions,<br/>subclone_resistance, or true stress_load
```

The reset-time observation is deliberately minimal: by default only a `VIABILITY_ONLY` assay is returned at `t=0`, unless the caller requests an initial assay via options. Everything else the agent learns about the population must be purchased with assay budget across subsequent steps — the economic pressure that makes the POMDP non-trivial. For debugging and visualization, `include_latent_state_in_info=True` opt-in places the full state in the `info` dict; the configuration default is `False`, keeping the latent state hidden in normal training.

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L150-L154), [biolab_env.py](src/cellgym/envs/biolab_env.py#L231-L261), [biolab_env.py](src/cellgym/envs/biolab_env.py#L265-L280), [config.py](src/cellgym/config.py#L107)

> [!TIP]
> The state's `is_alive()` threshold (default 0.05) aligns with `EnvironmentConfig.min_viability` (default 0.05). If you tighten `min_viability` in a config, episode termination becomes stricter than the state's self-reported liveness — pass the config value into `is_alive()` in any custom termination logic to avoid divergence.

## Verified Invariants

The population state model is pinned by tests in `test_biological_fidelity.py`, which exercise it as the substrate for every downstream layer. These are the guarantees you can rely on when building agents or new tasks on top of the state:

| Invariant | Verification |
|---|---|
| Population heterogeneity is non-trivial | `np.std(cell_expressions[:, 0]) > 0.0` at initialization |
| Expression bounds hold under repeated dosing | `all(expr >= 0)` and `all(expr <= max_expression)` after 6 consecutive drug steps |
| Population-mean biomarkers track causally | `gene_value("GPNMB")` delta measured state-over-state across steps |
| All four intervention classes mutate valid states | Small molecule, cytokine, CRISPR, and baseline resets all preserve `n_genes` |
| Latent state drives assay shapes | Full scRNA-seq readout returns `(n_cells, n_genes)` shaped counts (e.g., `(48, 256)`) |

Sources: [test_biological_fidelity.py](tests/test_biological_fidelity.py#L23-L58), [test_biological_fidelity.py](tests/test_biological_fidelity.py#L61-L101)

For a working end-to-end demonstration of the state in action — including how task metrics like GPNMB expression and viability flow out of the latent state into `info` — see the quickstart protocol in `examples/mock_quickstart.py`, which drives a three-step sensitization sequence (trametinib → IFNG → vorinostat) against a `melanoma_braf_resistant` population.

Sources: [mock_quickstart.py](examples/mock_quickstart.py#L16-L53)

## Next Steps

Having understood the latent substrate, the natural reading order through the remaining Biological Fidelity Engine is: how interventions *mutate* this state in [Hill Kinetics & Transition Dynamics](6-hill-kinetics-and-transition-dynamics), how noisy observations of it are generated in [scRNA-seq Noise Modeling](7-scrna-seq-noise-modeling), how implausible action–state combinations are caught in [OOD Guard & Uncertainty Estimation](8-ood-guard-and-uncertainty-estimation), and how the state's viability and the lab's resources are jointly managed in [Lab Budget & Viability Management](9-lab-budget-and-viability-management). For the full architectural context of how Layer 1 fits with the inference backend and RL environment, see [Architecture Overview](4-architecture-overview).