

This page documents **Layer 2 of the Biological Fidelity Engine**: the `CellGemmaTransition` class, which converts raw CellGemma perturbation predictions into biophysically-bounded updates of the `CellPopulationState`. It covers the Hill dose-response function, drug tolerance and desensitization, subclone-heterogeneous expression scaling with saturation ceilings, stress accumulation/clearance, viability homeostasis, Darwinian persister selection, and the special-case regimes (washout, zero-dose, CRISPR ablation, protocol termination). Prerequisite context for the state container itself is covered in [Cell Population State Model](5-cell-population-state-model).

Sources: [kinetics.py](src/cellgym/biology/kinetics.py#L1-L14), [README.md](README.md#L88-L94)

## Architectural Position: Layer 2 of the Fidelity Engine

`CellGemmaTransition` is explicitly declared as *"Layer 2: Perturbation Transition Engine and State-Update Kinetics Layer"* and occupies a precise slot in the 5-layer engine: it consumes **Layer 1 state** (`CellPopulationState`), consults a `TargetSpec` from the target catalog, queries a pluggable `CellGemmaBackend`, and produces both a new state and the ensemble predictions that downstream guards consume. The critical design property is the **decoupling of direction from magnitude**: the backend supplies only directional log-fold-change (LFC) priors (`raw_lfc`), while the kinetics layer owns every scalar magnitude — Hill scaling, tolerance attenuation, per-subclone sensitivity, saturation bounds, and stress/viability economics. This is why Mock, HuggingFace, and llama.cpp backends are fully interchangeable without touching the dynamics.

Sources: [kinetics.py](src/cellgym/biology/kinetics.py#L1), [kinetics.py](src/cellgym/biology/kinetics.py#L177-L187), [README.md](README.md#L36-L44)

```mermaid
flowchart TB
    subgraph L1["Layer 1 — CellPopulationState (state.py)"]
        EXPR["cell_expressions<br/>n_cells × n_genes in log2(1+CPM), clipped to [0, 16]"]
        RES["subclone_resistance / subclone_weights"]
        DYN["viability · stress_load · passage_number<br/>target_repeat_counts · history"]
    end

    subgraph L2["Layer 2 — CellGemmaTransition (kinetics.py)"]
        HILL["hill_dose_response()<br/>d^n / (EC50^n + d^n), bounded [0, 1.35]"]
        TOL["Tolerance factor<br/>1 / (1 + 0.22 · repeat_count)"]
        SCALE["Subclone-heterogeneous scaling<br/>+ saturation ceiling / floor damping"]
        DYN2["Stress, viability, senescence,<br/>Darwinian selection"]
    end

    TS["TargetSpec<br/>ec50_reference · max_physiological_dose · crispr_genes"]
    BK["CellGemmaBackend<br/>predict_stochastic_ensemble(n_rollouts=3)"]

    TS --> HILL
    TS --> TOL
    BK -->|"raw lfc_vector"| SCALE
    HILL --> SCALE
    TOL --> SCALE
    EXPR -->|"headroom / floor context"| SCALE
    SCALE -->|"bounded deltas"| EXPR
    SCALE --> DYN2
    DYN2 --> DYN
    L2 -->|"ensemble_predictions"| L4["OODGuard (Layer 4)"]
    EXPR -->|"true latent state"| L3["AssayNoiseInjector (Layer 3)"]
```

The data direction is strictly one-way through the latent state: Layer 2 mutates expressions, stress, and viability; Layer 3 then observes that *true* state through assay noise, and Layer 4 scores the action's plausibility using the ensemble Layer 2 just produced. The RL agent never sees the latent state directly — that POMDP contract is detailed in [BioLabEnv POMDP Design](14-biolabenv-pomdp-design).

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L479-L515), [README.md](README.md#L56-L68)

## The Biophysical Parameter Contract: `KineticsParams`

All tunable dynamics are frozen into a single immutable, slotted dataclass so a transition engine's behavior is fully determined at construction time. Seven parameters govern the entire kinetic repertoire:

| Parameter | Default | Dynamic it governs |
|---|---|---|
| `hill_coefficient` | 1.6 | Cooperativity exponent `n` in the Hill equation |
| `max_expression` | 16.0 | Saturation ceiling in log2(1+CPM) space |
| `desensitization_decay` | 0.22 | Per-repeat tolerance strength for repeated drug dosing |
| `stress_clearance_rate` | 0.25 | Fraction of accumulated stress cleared per step |
| `apoptosis_viability_weight` | 0.14 | Conversion of apoptosis-marker signal into viability loss |
| `dose_toxicity_weight` | 0.28 | Linear dose term in added stress |
| `passage_senescence_drift` | 0.03 | Viability penalty per passage beyond P3 |

Because `KineticsParams` is `frozen=True` with `slots=True`, parameters cannot drift mid-episode — an important property for reproducible RL rollouts. The constructor accepts `params: KineticsParams | None` and falls back to defaults, so `BioLabEnv` currently runs the stock parameter set while custom labs can inject stiffer or more permissive biology without subclassing.

Sources: [kinetics.py](src/cellgym/biology/kinetics.py#L17-L27), [kinetics.py](src/cellgym/biology/kinetics.py#L46-L55)

## The Hill Dose-Response Function

The core nonlinearity is a static method, `hill_dose_response(dosage_normalized, ec50, hill_n)`, implementing the classic Hill–Langmuir saturation curve with two deliberately non-ideal extensions:

```
d = max(0.0, dosage_normalized)        # 0.0 → response 0.0 (hard zero)
effective_d = min(d, 2.5)              # dose rail above 2.5×
base = effective_d**n / (EC50**n + effective_d**n)
response = min(1.35, base * 1.15 + 0.25 * max(0.0, effective_d - 1.0))
```

Three properties matter for downstream reasoning. **First**, the response is hard-zero at zero dose, which anchors the washout/threshold semantics described below. **Second**, the curve is monotone non-decreasing in dose — directly asserted by the fidelity test comparing responses at 0.2 vs 0.8 with `EC50=0.25, n=1.6`. **Third**, the output is clamped to `[0.0, 1.35]`: the `1.15` gain and the `overdose_boost` term encode that supra-physiological dosing (above 1.0 normalized) *amplifies stress* rather than proportionally amplifying target modulation — a non-ideal saturation the comment describes as "supra-physiological overdose slightly amplifies stress response up to saturation."

The `ec50` argument comes per-target from `TargetSpec.ec50_reference` (default 0.35), so pharmacological identity is data, not code:

| Target | Class | `ec50_reference` | `max_physiological_dose` |
|---|---|---|---|
| Trametinib (MEKi) | Small molecule | 0.25 | 10.0 µM |
| Vorinostat (HDACi) | Small molecule | 0.40 | 20.0 µM |
| Vemurafenib (BRAFi) | Small molecule | 0.35 | 15.0 µM |
| Decitabine (DNMTi) | Small molecule | 0.30 | 10.0 µM |
| Bortezomib (Proteasome i) | Small molecule | 0.18 | 2.0 µM |
| Catalog default | any | 0.35 | 25.0 µM |

Note bortezomib's tight `EC50=0.18` and `max_physiological_dose=2.0` — a deliberately sharp curve matching its mechanism ("strong ER stress and apoptosis at high dose"), so the same normalized action produces very different kinetics across the panel.

Sources: [kinetics.py](src/cellgym/biology/kinetics.py#L57-L73), [catalog.py](src/cellgym/biology/catalog.py#L133-L145), [catalog.py](src/cellgym/biology/catalog.py#L150-L199), [test_biological_fidelity.py](tests/test_biological_fidelity.py#L32-L36)

## Anatomy of a Transition: the `step()` Pipeline

`step(state, target, dosage_normalized, *, duration_hours, step_index, seed)` is the single entry point that advances a population across one intervention, and it always executes the same ordered pipeline. The flowchart below is the exact control flow of the 208-line method:

```mermaid
flowchart TD
    A["step(state, target, dosage)"] --> B{"DECLARE_RESISTANT?"}
    B -->|yes| C["No-op branch: clone state, set<br/>diagnostic flag, zero vectors, stub prediction"]
    B -->|no| D["SeedSequence([seed, step_index])<br/>→ per-step rng + rollout_base_seed"]
    D --> E["physical_dose = dosage × max_physiological_dose<br/>build PerturbationQuery (context, passage, stress_load)"]
    E --> F["backend.predict_stochastic_ensemble<br/>primary = ensemble[0]"]
    F --> G{"PATIENT_TUMOR_BASELINE<br/>or duration ≥ 36h?"}
    G -->|yes| H2["passage_number += 1"]
    G -->|no| H
    H2 --> H["tolerance = 1/(1 + 0.22·repeats)<br/>CRISPR: 1.35 first hit / 0.25 repeat"]
    H --> I["hill_factor = Hill(dose, target.ec50_reference, n=1.6)"]
    I --> J["effective_scale = hill × tolerance<br/>DMSO → 0.15 · dose ≤ 0.02 → 0.0"]
    J --> K["scaled_deltas = sensitivity[:,None] × raw_lfc[None,:] × scale"]
    K --> L["positive deltas × headroom (16−x)/16<br/>negative deltas × floor x/(x+1.5); clip [0, 16]"]
    L --> M["stress: apoptosis markers + 0.28·dose + 0.45·overdose<br/>+ CRISPR burden; clearance = prev × 0.75"]
    M --> N["viability: −loss, or DMSO recovery if stress < 1.2"]
    N --> O{"added_stress > 0.35?"}
    O -->|yes| P["weights × exp(0.35·stress·resistance),<br/>renormalize"]
    O -->|no| Q
    P --> Q["increment repeat_counts,<br/>append InterventionRecord"]
    Q --> R["Return TransitionResult<br/>(applied_lfc_mean = Δmean_expression)"]
```

Two structural details deserve attention before diving into the math. The **seeding discipline**: randomness is derived from `np.random.SeedSequence([seed, step_index])`, giving both the subclone-sensitivity noise generator and the backend's rollout base seed collision-free, replayable values per (seed, step) pair. And the **special-case ordering**: the DMSO/zero-dose overrides of `effective_scale` happen *after* the Hill and tolerance computation, meaning washout and threshold semantics override pharmacology rather than composing with it.

Sources: [kinetics.py](src/cellgym/biology/kinetics.py#L75-L86), [kinetics.py](src/cellgym/biology/kinetics.py#L118-L143), [kinetics.py](src/cellgym/biology/kinetics.py#L148-L183)

## Expression Update: Heterogeneous Scaling, Saturation, and Floors

The scaled delta construction is where population heterogeneity enters the dynamics. For each subclone *i* and gene *g*:

```
sensitivity_i = clip(1.0 − 0.45·resistance_i + N(0, 0.06), 0.20, 1.30)
scaled_deltas[i, g] = sensitivity_i × raw_lfc[g] × effective_scale
```

Resistance is per-subclone (Layer 1 initializes ~20% of the population as drug-tolerant persisters with resistance ∈ [0.55, 0.92]), so an identical LFC prior lands with 20–130% per-subclone efficiency plus Gaussian jitter — the population diffuses in expression space rather than moving rigidly. Persister initialization and resistance-correlated baseline markers (AXL, ABCB1, BCL2 shifted up; GPNMB shifted down in resistant subclones) are Layer 1 concerns documented in [Cell Population State Model](5-cell-population-state-model).

Sources: [kinetics.py](src/cellgym/biology/kinetics.py#L169-L187), [state.py](src/cellgym/biology/state.py#L302-L318)

> [!TIP]
> Positive and negative deltas are bounded by **different multiplicative factors**, and this is the mathematical heart of the engine. Positive deltas are damped by `headroom = (16 − x)/16`, so as a gene approaches the ceiling its absolute upward movement shrinks toward zero — a discrete logistic map that can *never* overshoot `max_expression`. Negative deltas are damped by `x/(x + 1.5)`, a Michaelis-like soft floor that suppresses knockdowns of already-low genes. This dual mechanism is why the fidelity test can assert `0 ≤ expressions ≤ 16` after any number of steps without ever observing clipping as the *primary* mechanism.

Sources: [kinetics.py](src/cellgym/biology/kinetics.py#L189-L209), [test_biological_fidelity.py](tests/test_biological_fidelity.py#L51-L52)

A final subtlety: the senescence penalty (`0.03 × max(0, passage − 3)`) is computed and applied to viability in this step, but the expression clip `np.clip(x + bounded_deltas, 0.0, 16.0)` is the authoritative write to `cell_expressions`. The reported `applied_lfc_mean` is then computed as the *difference of weighted means* (`next.mean_expression − state.mean_expression`) rather than the raw scaled deltas — so what downstream consumers see is the realized, subclone-weighted, bound-respecting population shift, which is the quantity reward functions actually respond to.

Sources: [kinetics.py](src/cellgym/biology/kinetics.py#L203-L209), [kinetics.py](src/cellgym/biology/kinetics.py#L273-L282), [state.py](src/cellgym/biology/state.py#L231-L233)

## Stress and Viability Dynamics

Stress is a scalar accumulator with first-order clearance, driven by four additive channels:

```
apoptosis_signal = mean of max(0, raw_lfc[g] × effective_scale)
                   over markers {ATF4, DDIT3, HSPA1A, CASP3, BAX, BCL2L11}
added_stress = 0.28·dose + 0.45·max(0, dose − 0.85)
             + 0.25·apoptosis_signal + 0.18·len(crispr_genes)
next_stress = max(0, prev_stress × (1 − 0.25) + added_stress)
```

The apoptosis channel reads the *real decoded LFC values* of six canonical ER-stress/apoptosis markers from the panel gene universe, meaning stress is causally downstream of the biology the backend predicted, not a separate random penalty. The overdose channel activates only above normalized dose 0.85, and each CRISPR target gene adds a fixed 0.18 burden. DMSO vehicle and patient-tumor-baseline interventions have their added stress multiplied by 0.15 — passive culture handling is nearly innocuous.

Sources: [kinetics.py](src/cellgym/biology/kinetics.py#L211-L237), [catalog.py](src/cellgym/biology/catalog.py#L22-L73)

Viability then integrates stress with its own conversion coefficients:

```
viability_loss = 0.035·next_stress + 0.14·apoptosis_signal
               + 0.22·overdose + 0.02·senescence_penalty
DMSO recovery (stress < 1.2): delta = +0.04·(1 − viability) − 0.01·stress
otherwise:                    delta = −viability_loss
viability ← clip(viability + delta, 0.0, 1.0)
```

The DMSO branch is a proportional-recovery term: culture health regenerates toward 1.0 at 4% of the remaining gap per washout step, which the test suite verifies by stressing a state to `viability=0.75` and asserting post-washout viability strictly increases. Since episode termination fires when viability drops below `min_viability` (0.05 by default), these coefficients collectively define the lethal-dose economics of the virtual lab — repeated high-dose bortezomib regimens are lethal, while interleaved washouts sustain the culture. Budget/termination semantics are covered in [Lab Budget & Viability Management](9-lab-budget-and-viability-management).

Sources: [kinetics.py](src/cellgym/biology/kinetics.py#L239-L253), [test_biological_fidelity.py](tests/test_biological_fidelity.py#L147-L168), [test_biological_fidelity.py](tests/test_biological_fidelity.py#L40-L58)

> [!TIP]
> When `added_stress > 0.35`, a **Darwinian selection** step reshapes the population *composition*, not just its expressions: subclone weights are multiplied by `exp(0.35 · added_stress · resistance_i)` and renormalized, exponentially enriching resistant persisters under sustained pressure. Because `mean_expression = weights @ cell_expressions`, this changes population-average expression (e.g., AXL/ABCB1 drift upward) *without any new LFC being applied* — and it is cumulative across episodes of drug pressure, modeling acquired resistance rather than instantaneous resistance. Any reward function measuring population-level biomarkers is therefore sensitive to dosing *history*, which is exactly what makes naive greedy drug-spamming policies fail.

Sources: [kinetics.py](src/cellgym/biology/kinetics.py#L255-L259), [state.py](src/cellgym/biology/state.py#L231-L233)

## Special-Case Regimes

Five regimes override or bypass the standard pharmacological pipeline, each with distinct semantics:

| Regime | Trigger | Kinetic behavior |
|---|---|---|
| **Protocol no-op** | `DECLARE_RESISTANT` class | No biology runs: state is cloned, `diagnostic_evidence_flags["declared_resistant"]=True`, all vectors zeroed, stub prediction returned |
| **Zero/sub-threshold dose** | Active drug, `dosage ≤ 0.02` | `effective_scale = 0.0` — expressions are bit-identical to input; `applied_lfc_mean` is exactly zero |
| **DMSO washout** | `target_id == "dmso_vehicle"` | `effective_scale = 0.15` (partial reversion), stress input ×0.15, viability recovery if `stress < 1.2` |
| **CRISPR durability** | `CRISPR` class | First hit tolerance 1.35 (supra-additive knockout), repeats collapse to 0.25; +0.18 stress per target gene |
| **Passage progression** | Baseline class or `duration ≥ 36h` | `passage_number += 1`; senescence viability penalty accrues beyond P3 |

The CRISPR asymmetry is the most biologically loaded rule: knockouts are durable *genetic* ablations rather than reversible receptor occupancy, so a second edit of the same target does not re-sensitize — instead repeat efficacy drops to 0.25 of the prior, encoding that the knockout already happened. This is also why the zero-dose invariant is exact equality (`np.allclose`) rather than a statistical assertion: at `scale = 0` the scaled deltas are identically zero, stress additions vanish into the clearance term, and the only state change is bookkeeping (`repeat_counts`, `history`).

Sources: [kinetics.py](src/cellgym/biology/kinetics.py#L86-L116), [kinetics.py](src/cellgym/biology/kinetics.py#L154-L183), [kinetics.py](src/cellgym/biology/kinetics.py#L221-L232), [test_biological_fidelity.py](tests/test_biological_fidelity.py#L147-L158)

## Determinism, Ensembles, and the `TransitionResult` Contract

Every step returns a `TransitionResult` — the frozen contract between Layer 2 and its consumers:

| Field | Type | Consumer |
|---|---|---|
| `next_state` | `CellPopulationState` | Env state advance; Layer 3 observation source |
| `primary_prediction` | `CellGemmaPrediction` | Logging, prompt provenance |
| `ensemble_predictions` | tuple of N predictions | `OODGuard` epistemic uncertainty |
| `applied_lfc_mean` | `NDArray[float32]` | Reward/tracing of realized shift |
| `hill_response` | float | Diagnostics of dose-response saturation |
| `viability_delta` / `stress_delta` | float | Reward toxicity terms, export telemetry |

The ensemble is produced by `backend.predict_stochastic_ensemble(query, n_rollouts, base_seed)` with `n_rollouts=3` by default; `BioLabEnv` wires this to `config.backend.n_rollouts_uncertainty` (config-valid range 1–16). Layer 2 itself consumes only `ensemble[0]` for the state update — the remaining rollouts exist purely so Layer 4 can measure gene-wise LFC variance and rank instability as hallucination evidence. This split (one rollout for physics, N for epistemics) is the engine's answer to stochastic foundation-model inference: state evolution stays cheap, uncertainty estimation stays available.

Sources: [kinetics.py](src/cellgym/biology/kinetics.py#L30-L55), [kinetics.py](src/cellgym/biology/kinetics.py#L118-L143), [config.py](src/cellgym/config.py#L14-L24), [biolab_env.py](src/cellgym/envs/biolab_env.py#L96-L99)

## RL Integration Contract in `BioLabEnv`

The environment's `step()` is a thin orchestrator around Layer 2: it charges the budget, spawns collision-free seeds (`SeedSequence.spawn(2)` → transition seed + noise seed), then calls `transition_engine.step()` with `duration_hours` set to the *sum of incubation and assay hours* — so assay choices retroactively affect biology (a 48h full-scRNA-seq readout crosses the 36h passage threshold that drug-only steps do not). The returned ensemble feeds `OODGuard.evaluate()` immediately after the state advance, and only then does Layer 3 mask the (now-updated) latent state into an observation. Intervention-class routing, action masking, and the `DECLARE_RESISTANT` fast path are handled in the env *before* the kinetics layer is invoked, so Layer 2's own no-op branch is a defensive duplicate rather than the primary enforcement point.

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L473-L506), [biolab_env.py](src/cellgym/envs/biolab_env.py#L141-L148), [biolab_env.py](src/cellgym/envs/biolab_env.py#L396-L399)

## Test-Verified Invariants

The dynamics on this page are pinned by `tests/test_biological_fidelity.py`, which asserts them against the `MockCellGemmaBackend`:

| Invariant | Assertion |
|---|---|
| `hill_dose_response(0, ·, ·) == 0` and monotone in dose | Exact zero at dose 0; response(0.8) > response(0.2) |
| Expression bounds | `0 ≤ cell_expressions ≤ max_expression` after 6 repeated trametinib steps |
| Diminishing marginal returns | First-step ΔGPNMB > 0.3 and final-step Δ < first (desensitization + ceiling) |
| Cumulative burden | `stress_load` strictly increases, `viability` strictly decreases under repeated dosing |
| Class coverage | All 4 biological classes (small molecule, cytokine, CRISPR, baseline) transition without error |
| Zero-dose identity | `np.allclose(next_state.cell_expressions, state.cell_expressions)` and `applied_lfc_mean == 0` |
| Washout recovery | DMSO step on a stressed state (v=0.75, s=0.5) strictly increases viability |

These are the properties that make the engine a *fidelity* engine rather than an arbitrary transition function: saturation, non-negativity, tolerance, and recovery are invariants an RL policy can rely on when planning multi-step protocols. Their interaction with reward design is analyzed in [Reward Registry & Task Design](15-reward-registry-and-task-design), and how ensemble predictions become uncertainty penalties in [OOD Guard & Uncertainty Estimation](8-ood-guard-and-uncertainty-estimation).

Sources: [test_biological_fidelity.py](tests/test_biological_fidelity.py#L23-L78), [test_biological_fidelity.py](tests/test_biological_fidelity.py#L147-L168)

## Where to Go Next

Layer 2 is the deterministic spine of the fidelity engine; the pages that complete the picture: how the true state it produces is corrupted into realistic assay readouts in [scRNA-seq Noise Modeling](7-scrna-seq-noise-modeling); how unphysiological actions are caught before or after transition in [OOD Guard & Uncertainty Estimation](8-ood-guard-and-uncertainty-estimation); how the heterogeneous state it mutates is constructed in [Cell Population State Model](5-cell-population-state-model); and the full POMDP wiring in [BioLabEnv POMDP Design](14-biolabenv-pomdp-design).
