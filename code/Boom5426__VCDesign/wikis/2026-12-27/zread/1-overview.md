

This page orients you to the **VCDesign** repository: what problem it solves, how its pieces fit together, where the code lives, and which entry points to run first. It is written for developers meeting the project for the first time — every deep technical topic referenced here has its own page in the documentation catalog.

## What Is VCDesign?

VCDesign is a research codebase for **finite-budget intervention design for virtual cells** — published as the Python package `vcdesign-ced` (version 0.3.1, Python 3.11). In plain terms: instead of asking "which gene perturbation best moves a cell toward a target state?", VCDesign asks *"which experiments are worth running?"* — ranking a whole set of feasible CRISPRi interventions (gene knockdowns measured by single-cell Perturb-seq) against a limited experimental budget, where the value of a selection is judged by the measured outcomes of the candidates actually executed.

![VCDesign framework: finite-budget candidate ranking, outcome-based evaluation, and Candidate Effect Distillation for response-unseen deployment](https://github.com/Boom5426/VCDesign/blob/main/assets/vcdesign_overview.png?raw=true)

Sources: [README.md](README.md#L1-L16), [pyproject.toml](pyproject.toml#L5-L12), [CODE_PACKAGE_README.md](CODE_PACKAGE_README.md#L3-L6)

## The Core Idea: Rank Experiments, Then Grade Them by Outcomes

The problem is formulated as **finite-budget ranking over a variable candidate set**. A solver ranks feasible interventions for a requested source-to-target cell-state transition; evaluation then scores the *executable top-B prefix* (the first B candidates you would actually run) using independently measured, held-out outcomes — so the grade reflects decision quality, not prediction accuracy alone. Three pillars summarize the design:

| Pillar | What it means |
| :--- | :--- |
| 🎯 **Rank a candidate set** | Score a variable set of feasible interventions for a requested transition and select the top-B prefix |
| 🧪 **Evaluate decisions by outcomes** | Exclude the query identity and grade selected candidates using independently measured held-out outcomes |
| 🧬 **Transfer to unmeasured candidates** | Distill historical responses into an effect predictor using STRING and MAP-KG candidate knowledge |

Which route you take depends on what information exists at decision time:

| Candidate information at decision time | Recommended route |
| :--- | :--- |
| Measured candidate responses are available | Direct response-profile retrieval |
| Candidate responses are unavailable | VCDesign-CED predicted-effect scoring |

Both routes share the same downstream decision interface: a candidate pool, an experimental budget, and outcome-based evaluation.

Sources: [README.md](README.md#L28-L35), [README.md](README.md#L39-L62), [CODE_PACKAGE_README.md](CODE_PACKAGE_README.md#L5-L6)

## How the Pieces Fit Together

The reference realization is **Candidate Effect Distillation (CED)**, a deliberately simple transfer map: historical perturbation responses are compressed into a **response basis**; a **ridge effect predictor** maps STRING + MAP-KG candidate knowledge features onto that basis; and for a deployment candidate whose response was never measured, its knowledge features alone produce a predicted effect aligned to the target. Separately, a trained **base scorer** provides a baseline ranking; the two score branches are fused per query, and the fused ranking's top-B prefix is graded against held-out measured outcomes.

```mermaid
flowchart LR
    subgraph IN["Data inputs"]
        RESP["Historical perturbation responses<br/>across four cellular contexts"]
        KNOW["Candidate knowledge features<br/>STRING + MAP-KG"]
    end

    subgraph CED["Candidate Effect Distillation (CED)"]
        BASIS["Response basis"]
        PRED["Ridge effect predictor"]
    end

    BASE["Base scorer<br/>dual-encoder capability model"]
    FUSE["Score fusion<br/>per-query standardization"]
    RANK["Top-B candidate ranking"]
    EVAL["Outcome-based evaluation<br/>vs held-out measured responses"]

    RESP --> BASIS
    RESP --> BASE
    KNOW --> PRED
    BASIS --> PRED
    BASE --> FUSE
    BASIS --> FUSE
    PRED --> FUSE
    FUSE --> RANK
    RANK --> EVAL
```

> [!TIP]
> The deployment candidate's measured response is **never** an input to scoring — only its knowledge features are. This response-masking rule is what makes the evaluation honest for candidates never measured in the deployment context, and it is enforced by protocol tests rather than convention.

Sources: [README.md](README.md#L106-L120), [README.md](README.md#L195-L211)

## Evaluation Contexts and Reported Results

Everything is benchmarked on CRISPRi Perturb-seq data across four cellular contexts, with one primary genome-scale setting and three held-out or external settings:

| Context | Perturbation setting | Role |
| :--- | :--- | :--- |
| **K562** | CRISPRi Perturb-seq | Primary genome-scale setting |
| **RPE1** | CRISPRi Perturb-seq | Cross-context evaluation |
| **HepG2** | CRISPRi Perturb-seq | External cellular context |
| **Jurkat** | CRISPRi Perturb-seq | External cellular context |

The manuscript reports a pooled paired **BU@20 gain of +0.0492** over the same base scorer on held-context, response-masked pools (about **1.11 more top-5% candidates** among 20 selections on average), while direct profile retrieval scores higher (pooled BU@20 **0.675 vs 0.508**) when candidate responses *have* been measured elsewhere. These are retrospective results for transcriptomic directional prioritization — not prospective evidence of improved biological endpoints.

Sources: [README.md](README.md#L135-L144), [README.md](README.md#L64-L70)

## Repository Layout

The source lives under `src/gene_open_inverse/` as a set of versioned modules (`..._v1`, `..._v2`), each owning a stage of the pipeline or a protocol contract. Top-level directories separate configuration, the synthetic demo, verification tools, and the paper.

```text
VCDesign/
├── src/gene_open_inverse/
│   ├── candidate_effect_distillation_v1/  CED basis, predictor, fusion, evaluation
│   ├── final_clean_model_v1/              base scorer, selection, locked evaluation
│   ├── four_context_v1/                   K562/RPE1/HepG2/Jurkat data contracts
│   ├── external_baselines_v1/             comparator adapters and reporting
│   ├── open_vocab_generalization_v1/      masking and open-vocabulary analyses
│   ├── revision_v1/                       gene-grouped ridge selection (post-review fix)
│   ├── model/                             frozen knowledge features + model components
│   └── (additional versioned protocol/evaluation modules)
├── configs/paper_run_v1.json              portable paper-run configuration
├── examples/ced_demo.py                   synthetic, data-free end-to-end demo
├── tools/verify_processed_data.py         SHA-256 release verification
├── paper/VCDesign.pdf                     manuscript PDF
└── requirements*.txt / pyproject.toml     environment and packaging
```

| Module | Responsibility |
| :--- | :--- |
| `candidate_effect_distillation_v1` | CED pipeline: `basis.py`, `predictor.py`, `fuse.py`, `run.py`, plus its protocol test |
| `final_clean_model_v1` | The base scorer: training, checkpoint selection, locked evaluation |
| `four_context_v1` | Data contracts and build/audit/evaluation harness for the four contexts |
| `external_baselines_v1` | Adapters and reporting for comparators (GEARS, CellNavi) |
| `open_vocab_generalization_v1` | Response masking and open-vocabulary analyses |
| `revision_v1` | Gene-grouped ridge penalty selection — the post-review default |
| `model/` | Frozen knowledge features and model components |

Sources: [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L1-L19), [README.md](README.md#L195-L211)

## Key Entry Points

Five commands cover nearly everything a new contributor needs. The demo and tests run entirely offline on synthetic data; training and release verification require the frozen artifacts from the companion dataset.

| Task | Entry point |
| :--- | :--- |
| Try CED without external data | `python examples/ced_demo.py` |
| Protocol tests | `python -m pytest -q` |
| Verify the processed release | `python tools/verify_processed_data.py --root .` |
| Train the final base scorer | `python -m gene_open_inverse.final_clean_model_v1.train` |
| Run Candidate Effect Distillation | `python -m gene_open_inverse.candidate_effect_distillation_v1.run` |
| Build four-context inputs | `python -m gene_open_inverse.four_context_v1.build` |

> [!TIP]
> The training command **refuses to overwrite an existing output directory**, and the frozen reference checkpoint (`final_clean_epoch_008.pt`) is pinned by SHA-256 in both the run configuration and the data manifest — so paper runs are reproducible byte-for-byte by construction, not by discipline.

Sources: [README.md](README.md#L186-L192), [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L21-L31), [README.md](README.md#L174-L184)

## Trust and Reproducibility

Two mechanisms make this release auditable. First, **frozen artifacts live in a companion Hugging Face dataset** (`inputs/`, `checkpoints/`, `records/`, and a `DATA_MANIFEST.json` with byte sizes and SHA-256 digests), verified locally with `tools/verify_processed_data.py`; GitHub holds only source, configuration, the synthetic demo, and the manuscript. Second, the release was **corrected after external review**: ridge penalty selection now cuts cross-validation folds over gene identities (in `revision_v1`), fusion normalization is documented precisely, and the protocol checks in `revision_v1`, `external_baselines_v1`, and `open_vocab_generalization_v1` now fail under pytest when violated. The expected result of the full protocol suite is **169 passed**.

Sources: [README.md](README.md#L146-L159), [README.md](README.md#L122-L133), [CODE_PACKAGE_README.md](CODE_PACKAGE_README.md#L34-L47), [CODE_PACKAGE_README.md](CODE_PACKAGE_README.md#L98-L100)

## Suggested Reading Path

For a smooth ramp-up, read in this order: start with **[Quick Start](2-quick-start)** to run the offline demo and protocol tests, then **[Repository Map and Entry Points](3-repository-map-and-entry-points)** to learn the module layout in depth, and **[Verifying the Frozen Data Release](4-verifying-the-frozen-data-release)** before touching real data. From there, **[Problem Formulation: Finite-Budget Intervention Design](5-problem-formulation-finite-budget-intervention-design)** and **[Architecture Overview](6-architecture-overview)** formalize what this page introduced, followed by the Candidate Effect Distillation deep dives (**[Response Basis via Randomized SVD](7-response-basis-via-randomized-svd)**, **[Ridge Knowledge-to-Effect Predictor](8-ridge-knowledge-to-effect-predictor)**, **[Out-of-Fold Score Fusion](9-out-of-fold-score-fusion)**).
