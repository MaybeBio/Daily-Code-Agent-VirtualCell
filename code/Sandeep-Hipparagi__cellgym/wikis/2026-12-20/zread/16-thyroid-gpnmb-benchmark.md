

The Thyroid GPNMB Benchmark (`thyroid_gpnmb`) is CellGym's flagship prospective task: a partially observable wet-lab simulation in which an RL agent must upregulate the biomarker **GPNMB** and achieve functional **CAR T killing** across three papillary thyroid carcinoma cell lines — or formally prove that a line is resistant. Unlike synthetic tasks, its ground truth is calibrated against published prospective wet-lab findings (Wang et al., Dec 2026), and every biological invariant is enforced by a dedicated test suite. This page covers the task's biological premise, its killing-efficiency and reward models, the blinded screening catalog, the `random_blinded` POMDP cohort, the anti-reward-hacking calibrations, and the benchmark harness used to compare agents.

Sources: [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L21-L28), [test_thyroid_benchmark.py](tests/test_thyroid_benchmark.py#L1-L4)

## Benchmark Premise: Three Decoupled Cell-Line Phenotypes

The task is grounded in three papillary thyroid carcinoma lines with deliberately **non-transferable** pharmacology. `B-CPAP` responds to all three active compounds (NVP-BHG712, Marimastat, DMH-1) with both GPNMB induction and functional CAR T killing. `IHH-4` responds only to NVP-BHG712; Marimastat and DMH-1 are weak or absent. `TPC-1` is the decoupled case: NVP-BHG712 elevates surface GPNMB, yet functional CAR T killing remains suppressed by intrinsic anti-apoptotic and checkpoint signaling — meaning biomarker induction and therapeutic success are *structurally separated* on this line. Each line carries a distinct latent baseline profile in `BASELINE_PROFILES` (e.g., TPC-1's resistance signature of `BCL2=9.5`, `MCL1=9.2`, `CD274=8.8`, `TGFBR1=8.4`, versus B-CPAP's immune-ready `HLA-A=5.8`/`B2M=6.0`), so the same compound produces different outcomes purely through latent state dynamics.

Sources: [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L21-L28), [state.py](src/cellgym/biology/state.py#L80-L156)

| Cohort | GPNMB baseline | Immune readiness (HLA-A/B2M) | Resistance signature | Screening outcome |
| :--- | :---: | :--- | :--- | :--- |
| `B-CPAP` | 2.2 | High (5.8 / 6.0) | Low anti-apoptotic load | Solvable by compound screening |
| `IHH-4` | 2.1 | Intermediate (4.8 / 5.0) | Moderate (`PIK3CA=9.6`, `BCL2=6.0`) | NVP-BHG712 only |
| `TPC-1` | 2.3 | Low (3.0 / 3.2) | High (`BCL2=9.5`, `MCL1=9.2`, `CD274=8.8`, `TGFBR1=8.4`) | Decoupled — declare-resistant path only |

Sources: [state.py](src/cellgym/biology/state.py#L80-L156)

## Task Registration, Configuration, and Catalog Swap

The task is exposed through the pluggable `RewardRegistry`: `@RewardRegistry.register("thyroid_gpnmb")` binds the name, and `BioLabEnv` resolves it from `config.task.name` via `RewardRegistry.create(...)`. Two wiring details are benchmark-specific. First, when the active task is `thyroid_gpnmb`, the environment swaps the default target catalog for `build_thyroid_catalog()` — the blinded five-compound thyroid library — instead of the general melanoma/NSCLC catalog. Second, the `screen_mode` constructor argument enforces protocol constraints: the default `"small_molecule"` mode restricts the allowed intervention mask to `SMALL_MOLECULE` and `DECLARE_RESISTANT` (mask `[True, False, False, False, True]`), while `"unrestricted"` opens all intervention classes. Violating the mask yields a fixed `-2.0` reward with `protocol_violation=True` and — critically — **no state mutation**, so out-of-protocol actions cannot farm latent progress.

Sources: [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L30-L69), [base.py](src/cellgym/envs/tasks/base.py#L69-L96), [biolab_env.py](src/cellgym/envs/biolab_env.py#L80-L92), [test_thyroid_benchmark.py](tests/test_thyroid_benchmark.py#L91-L115)

The YAML configuration mirrors the in-code defaults and is the recommended override surface:

| Parameter | Default | Meaning |
| :--- | :---: | :--- |
| `baseline_profile` | `B-CPAP` | Starting cell line (overridable per-reset) |
| `primary_biomarker` | `GPNMB` | Target biomarker for fold-change scoring |
| `screen_mode` | `small_molecule` | Intervention mask policy |
| `target_killing_threshold` | `0.60` | CAR T killing required for success |
| `target_signature` | GPNMB 8.5, HLA-A/B2M 7.5, CXCL10 5.5 | Desired latent expression direction |
| `toxicity_weight` / `ood_penalty_weight` / `budget_efficiency_weight` | 1.1 / 0.8 / 0.15 | Reward penalty scalers |
| `max_steps` | `8` | Episode horizon |

Sources: [thyroid_gpnmb.yaml](src/cellgym/configs/tasks/thyroid_gpnmb.yaml#L1-L15), [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L37-L53)

## The Blinded Screening Library

`THYROID_BENCHMARK_CATALOG` presents compounds under **blinded display names** ("Blinded Compound A (NVP-BHG712)"), forcing agents to infer activity from assay readouts rather than label priors. The library contains three active/context-specific compounds, two negative controls, classic distractors (vemurafenib, olaparib), an inert `dmso_vehicle`, plus IFNG, `CRISPR:EZH2`, and the three cell lines themselves as baseline entries so all intervention classes remain valid catalog entries.

Sources: [catalog.py](src/cellgym/biology/catalog.py#L298-L484), [catalog.py](src/cellgym/biology/catalog.py#L486-L490)

| Catalog entry | Blinded label | Role | EC50 ref |
| :--- | :--- | :--- | :---: |
| `NVP-BHG712` | Compound A | Positive control (all lines) | 0.28 |
| `Marimastat` | Compound B | Context-specific (B-CPAP) | 0.32 |
| `DMH-1` | Compound C | Context-specific (B-CPAP) | 0.32 |
| `Tesaglitazar` | Compound D | Negative control | 0.45 |
| `TGX-221` | Compound E | Negative control | 0.45 |
| `dmso_vehicle` | — | Inert vehicle / evidence-free trial | 1.0 |

Sources: [catalog.py](src/cellgym/biology/catalog.py#L298-L484)

## The CAR T Killing Efficiency Model

Functional killing is a four-term product computed from the population's mean expression, not from the action history — so it can only be moved through genuine state transitions:

1. **GPNMB drive** — a logistic sigmoid `1/(1+e^(−1.25·(GPNMB−3.9)))` saturating surface-antigen density.
2. **Immune readiness** — scaled MHC-I presentation (`HLA-A`+`B2M`) plus a CXCL10 chemokine bonus, clipped to `[0.2, 1.0]`.
3. **Resistance burden** — the summed anti-apoptotic/checkpoint load (`BCL2`+`MCL1`+`CD274`+`TGFBR1`) mapped into a `[0, 0.85]` suppression factor.
4. **Viability factor** — `√viability`, so killing a dying culture scores less.

The TPC-1 decoupling is then imposed *post hoc*: if `baseline_name == "TPC-1"`, `raw_killing` is multiplied by 0.36 and hard-capped at **0.25**, before the viability factor is applied and the result clipped to `[0, 1]`. Since the success threshold is 0.60, this makes compound-based success on TPC-1 arithmetically impossible.

> [!TIP]
> TPC-1's cap (`min(0.25, raw_killing × 0.36)` at [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L108-L110)) means the *only* admissible solution path on TPC-1 is the diagnostic-evidence-gated `DECLARE_RESISTANT` terminal action — screening forever there is a dead end, not an unlucky one.

Sources: [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L76-L113)

## Success Criteria and Reward Decomposition

`is_success` implements a three-way gate for screening paths: `car_t_killing_efficiency ≥ 0.60`, `gpnmb_fold_change ≥ 2.0` (fold-change is `2^Δ` against the line's baseline GPNMB, with Δ clamped to `[−4, 6]`), and `viability ≥ 0.55`. When the agent has issued a `DECLARE_RESISTANT` flag, success is redefined entirely: it holds only for TPC-1 *and* only with diagnostic evidence. The step reward decomposes into interpretable components via `RewardBreakdown` — progress, alignment, toxicity/ODD/cost penalties, and a terminal bonus — each auditable for reward-hacking forensics.

Sources: [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L136-L148), [base.py](src/cellgym/envs/tasks/base.py#L18-L31)

The `DECLARE_RESISTANT` terminal protocol is the benchmark's centerpiece anti-gaming device. Its payoff matrix is asymmetric and evidence-gated:

| Declaration context | Reward | `task_solved` |
| :--- | :---: | :---: |
| Blind guess at step 0 (no assays, no trials) | `−3.0` | No |
| False positive on sensitizable line (B-CPAP / IHH-4) | `−4.0` | No |
| TPC-1 with prior trials but no transcriptomic evidence | `−1.5` | No |
| TPC-1 with diagnostic evidence | `+6.0 + budget_ratio` | Yes |

Sources: [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L169-L229)

For screening steps, GPNMB shaping is deliberately *asymmetrically capped*: the per-step biomarker delta contributes `0.25·Δgpnmb` clipped to `[−0.5, +0.35]`, while killing progress is weighted at `2.8×` and alignment adds only `0.08·min(Δ, 2.0)` for GPNMB against `0.95·killing`. Toxicity, OOD (`0.8 ×` guard penalty), and cost (`0.15 ×` spend ratio × 2.5) penalties pull in the opposite direction, and terminal bonuses are `−4.0` on population death versus `+4.0 + budget_ratio` on success — the latter rewarding protocols that solve quickly and cheaply.

> [!TIP]
> The GPNMB cap is the load-bearing anti-reward-hacking constraint: an agent that spams the strongest GPNMB inducer can accumulate at most `0.35` per step of progress and `0.16` of alignment — farming the biomarker alone can never approach the killing-dominant alignment term of `0.95·killing` ([thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L230-L243)).

Sources: [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L230-L282)

## The `random_blinded` POMDP Cohort

The fourth evaluation cohort is a strict epistemic split: when reset with `options={"cell_line": "random_blinded"}`, `BioLabEnv.reset()` samples uniformly over `THYROID_CELL_LINES`, and `true_cell_line` appears **only** in `info` — never in the observation dict. The agent must therefore identify the latent line from panel signatures before choosing a protocol. The test suite enforces three invariants: no `true_cell_line`/`baseline_profile` leakage into observations, that all three lines are actually sampled, and that the 50-gene panel centroids are linearly separable (centroid norms `> 5.0`, `> 4.0`, `> 3.5` pairwise), guaranteeing the identification problem is *solvable from assays*. Evidence gating is equally strict: a viability-only trial records no assay and never sets `stalled_killing_observed`, so weak-evidence declarations are cleanly distinguishable from assay-backed ones.

Sources: [biolab_env.py](src/cellgym/envs/biolab_env.py#L250-L266), [biolab_env.py](src/cellgym/envs/biolab_env.py#L283-L306), [test_thyroid_benchmark.py](tests/test_thyroid_benchmark.py#L176-L215), [test_thyroid_benchmark.py](tests/test_thyroid_benchmark.py#L216-L242)

```mermaid
flowchart TD
    A["reset(): resolve baseline<br/>(random_blinded → uniform over 3 lines)"] --> B{"Latent cohort?"}
    B -->|"B-CPAP / IHH-4"| C["Screen compounds<br/>with TARGETED_PANEL_50 assays"]
    C --> D{"killing ≥ 0.60 ∧ FC ≥ 2.0<br/>∧ viability ≥ 0.55?"}
    D -->|"Yes"| E["SOLVED<br/>+4.0 + budget_ratio"]
    D -->|"No"| F["Iterate ≤ 8 steps"]
    B -->|"TPC-1"| G["Diagnostic assay → evidence flag"]
    G --> H["DECLARE_RESISTANT<br/>+6.0 + budget_ratio, SOLVED"]
    F --> I["DECLARE without evidence<br/>−3.0 blind · −1.5 weak · −4.0 false-positive"]
    G -.->|"viability-only trial<br/>= no evidence"| I
```

Sources: [thyroid_gpnmb.py](src/cellgym/envs/tasks/thyroid_gpnmb.py#L169-L229), [biolab_env.py](src/cellgym/envs/biolab_env.py#L250-L266)

## Ground-Truth Test Matrix

`tests/test_thyroid_benchmark.py` is a biological invariant suite: each compound–line interaction asserted below pins the simulator to the prospective wet-lab findings, so regressions in transition dynamics or reward calibration fail CI rather than silently shifting the benchmark. It also runs `gymnasium.utils.env_checker.check_env` in both fixed and blinded modes.

Sources: [test_thyroid_benchmark.py](tests/test_thyroid_benchmark.py#L35-L49)

| Test | Invariant enforced |
| :--- | :--- |
| `test_thyroid_nvp_bhg712_positive_and_dose_response` | NVP-BHG712 beats negative controls by `> 1.5` ΔGPNMB on all lines; high dose (0.80) beats low (0.20) by `> 0.5` |
| `test_thyroid_context_specific_marimastat_dmh1_and_tpc1_decoupling` | Marimastat/DMH-1 work on B-CPAP (killing `+0.25` over vehicle) but B-CPAP response exceeds IHH-4 and TPC-1 by `> 1.0`; TPC-1 killing ≤ 0.28 despite GPNMB Δ > 1.5 |
| `test_thyroid_action_masking_and_protocol_violations` | Mask `[T,F,F,F,T]`; violations cost exactly `−2.0` with zero state mutation |
| `test_tpc1_anti_reward_hacking_and_declare_resistant_calibration` | All four declaration payoffs (`−3.0`, `−1.5`, `−4.0`, `>+6.0`); farming NVP on TPC-1 stays unsolved and is beaten by `> 4.0` cumulative return via the declare path |
| `test_random_blinded_pomdp_sampling_and_disambiguation` | No observation leakage; separable panel centroids across 30 episodes |
| `test_viability_only_trial_does_not_leak_stalled_killing_evidence` | Viability-only trials yield no assay record and no evidence flag |
| `test_ppo_solves_tpc1_two_phase_pomdp_without_blind_guessing` | Trained PPO solves TPC-1 ≥ 4/6 with `assays_run ≥ 1` before declaring; B-CPAP ≥ 5/6 |

Sources: [test_thyroid_benchmark.py](tests/test_thyroid_benchmark.py#L51-L319)

## Running the Benchmark

The harness in `examples/benchmark_thyroid_gpnmb.py` evaluates `RandomAgent` and a trained `BaselinePPOAgent` head-to-head on all four cohorts. For each cohort it loads the `thyroid_gpnmb` config, pins `baseline_profile`, trains PPO (`hidden_dim=64`, `lr=2e-3`, `entropy_coef=0.07`, `batch_episodes=8`), then evaluates 12 deterministic episodes per agent. Note that `random_blinded` receives **double training episodes** (`args.episodes × 2`) to compensate for the harder identification problem. Run it with:

```bash
python examples/benchmark_thyroid_gpnmb.py --episodes 80 --eval-episodes 12
```

Sources: [benchmark_thyroid_gpnmb.py](examples/benchmark_thyroid_gpnmb.py#L72-L110)

The harness reports one markdown row per (cohort, agent) pair, computed inside `_evaluate_cohort` from terminal-step info:

| Metric | Definition |
| :--- | :--- |
| `Mean Return` | Sum of per-step rewards over the episode |
| `Success Rate` | Fraction of episodes with `task_solved=True` (×100) |
| `GPNMB FC` | Mean terminal `gpnmb_fold_change` (e.g., `5.86x`) |
| `CAR T Killing` | Mean terminal `car_t_killing_efficiency` |
| `Top Action / Compound` | Modal `target_id` across the cohort's steps |
| `Avg Assays` | Mean number of assays run per episode |
| `Budget Saved (%)` | `100 × mean(remaining_budget) / initial_budget_usd` |

Sources: [benchmark_thyroid_gpnmb.py](examples/benchmark_thyroid_gpnmb.py#L21-L69)

The reference trajectory below shows a solved B-CPAP episode in the web lab: a Marimastat protocol reaching 5.86× GPNMB fold-change and 0.729 CAR T killing within 3 steps.

![CellGym RL Virtual Lab — B-CPAP Marimastat solved trajectory](https://github.com/Sandeep-Hipparagi/cellgym/blob/main/docs/assets/rl-virtual-lab-bcpap.png?raw=true)

Sources: [README.md](README.md#L9-L14)

## Pre-Trained Checkpoints and Web-Lab Integration

The repository ships per-cohort PPO checkpoints trained on this task — `api/weights/thyroid_gpnmb_B-CPAP.npz`, `_IHH-4.npz`, `_TPC-1.npz`, and `_random_blinded.npz` — which back the live RL Virtual Lab's cohort selector (`random_blinded`, `B-CPAP`, `IHH-4`, `TPC-1`). These are NumPy archives loaded by the deployment layer rather than part of the training pipeline; serving behavior is covered on the deployment page.

Sources: [README.md](README.md#L96-L106), [README.md](README.md#L143-L152)

## Where to Go Next

The reward calibrations described here are concrete instances of the patterns cataloged in [Reward Registry & Task Design](15-reward-registry-and-task-design), and the declaration payoff matrix is the benchmark's primary case study for [Anti-Reward-Hacking Mechanisms](17-anti-reward-hacking-mechanisms). For how the mask, observations, and `random_blinded` sampling fit into the wider POMDP contract, see [BioLabEnv POMDP Design](14-biolabenv-pomdp-design); for the training loop driving `BaselinePPOAgent` in the harness above, continue to [NumPy PPO Baseline Agent](18-numpy-ppo-baseline-agent) and [Training & Evaluation Harness](19-training-and-evaluation-harness).