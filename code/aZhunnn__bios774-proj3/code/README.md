# BIOS 774 Project 3: Bayesian AI Agent for Multimodal Representation Learning

This repository contains a modular biomedical multimodal-learning agent. It inspects a dataset and user objective, proposes registry-supported representation-learning plans, validates them deterministically, executes compatible training workflows, evaluates held-out representations, and records the decisions and artifacts needed for auditability.

The project emphasizes meaningful agent decisions: an LLM may choose among executable strategies and parameters, but it cannot invent models or code. Local registries and validators remain authoritative. A Bayesian decision layer can evaluate multiple validated candidates using real validation measurements, computational costs, and an objective-specific utility model.

## Datasets

The implemented real-data adapters support:

- ROCOv2: paired radiology images and report captions. The workflow validates caption/image pairing and evaluates held-out image-to-text and text-to-image retrieval.
- 10x Genomics Multiome PBMC: paired single-cell RNA-seq and ATAC-seq measurements. The workflow aligns cell barcodes, preserves sparse matrices, applies train-fitted RNA/ATAC preprocessing, learns joint representations, and evaluates retrieval and unsupervised clustering.

The repository includes bounded real-data artifacts under `outputs/`. Large source datasets are not required for the lightweight tests.

## Architecture and workflow

The shared workflow is:

```text
dataset + objective
        ↓
inspection and pairing validation
        ↓
deterministic profile + executable capability registry
        ↓
deterministic planner or LLM planner
        ↓
strict local plan validation and bounded revision
        ↓
Bayesian candidate selection (optional)
        ↓
train / validation evaluation / final held-out test
        ↓
embeddings, metrics, checkpoints, traces, and report
```

Important modules include:

- `inspection.py`, `roco.py`, and `multiome.py`: data loading, modality inspection, pairing, sparse handling, and reproducible splits.
- `registry.py` and `validation.py`: allow-listed encoders, strategies, objectives, fusion methods, resource checks, and compatibility validation.
- `preprocessing.py`: canonical preprocessing registry, parameter validation, dependency ordering, and train-fitted operation contracts.
- `llm_planner.py`: structured Anthropic/OpenAI-compatible planning, compact profiles, native JSON schema support, validation feedback, and auditable traces.
- `bayesian_decision.py` and `bayesian_execution.py`: posterior updates, Thompson-sampling exploration, cost-aware utility, bounded budgets, and final posterior selection.
- `roco_workflow.py` and `multiome_workflow.py`: dataset-specific execution through the shared interfaces.

## Planning modes

Three modes are intentionally distinct:

1. Deterministic planning is the default and is reproducible without credentials or network access.
2. Live LLM planning uses a configured provider, currently verified with Anthropic Claude. Claude proposes structured executable plans; local validation rejects unsupported strategies, encoders, preprocessing, or parameters and may request one bounded revision.
3. Accepted-plan replay reuses a previously saved LLM planning trace for reproducible execution when a fresh API call is unavailable. Replay artifacts are labeled `injected_transport` and must not be described as a new API-backed run.

The LLM sees compact semantic profiles rather than raw matrices, barcodes, feature names, or high-cardinality records. Encoder identifiers and preprocessing operations are registry-constrained. For Multiome, the required encoder roles are `rna` and `atac`; for ROCOv2, they are `image` and `text`.

## Supported representation strategies

The registry currently exposes:

- ROCOv2: CLIP-style paired contrastive learning and pretrained/registered feature-extraction interfaces.
- Multiome: paired RNA/ATAC contrastive alignment and a modality-specific multimodal autoencoder with a shared latent and modality-specific reconstruction decoders.

Only strategies with compatible modality, pairing, encoder, objective, and trainer support can execute.

## Bayesian decision-making

When `--bayesian` is enabled, each accepted plan is validated before entering the decision engine. The engine uses Thompson sampling for exploration, ensures compatible candidates are initially evaluated, updates objective-specific posteriors from real validation metrics, penalizes compute cost, and selects the final candidate by posterior expected utility. The untouched test split is evaluated only after selection.

For the latest verified Multiome pilot, the validation metric was silhouette. It was modeled as a continuous Normal-Normal metric after normalization from `[-1, 1]`; it was not compared directly with retrieval or reconstruction loss. The pilot used a Bayesian budget of 4.0 so both candidate costs fit.

## Installation

Python 3.10 or newer is required.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[dev]"
```

For local 10x HDF5 loading, install the optional reader used by the adapter:

```bash
python -m pip install h5py
```

Anthropic planning uses the shell environment, never a tracked file:

```bash
export ANTHROPIC_API_KEY='your-key-in-your-shell-only'
```

Do not place credentials in source code, traces, reports, or Git. `.env` and `.env.*` are ignored by the repository.

## Reproducible commands

Run the test suite:

```bash
PYTHONPATH=src pytest -q
```

Deterministic ROCOv2 subset workflow:

```bash
PYTHONPATH=src python -m multimodal_agent.cli \
  --dataset-type roco \
  --dataset-path data/real/roco_v2/subset \
  --objective "held-out radiology image-text retrieval" \
  --output-dir outputs/roco_v2_real \
  --seed 2026 --max-train-samples 79 --max-validation-samples 20 \
  --max-test-samples 37 --batch-size 8 --epochs 3 --compute cpu
```

Live Anthropic planning-only verification for Multiome:

```bash
PYTHONPATH=src python -m multimodal_agent.cli \
  --dataset-type multiome \
  --dataset-path data/real/multiome/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5 \
  --objective "learn a joint RNA-ATAC embedding and cluster cells" \
  --output-dir outputs/multiome_llm_planning_live \
  --planner llm --llm-provider anthropic --llm-model claude-haiku-5-5 \
  --max-cells 128 --max-rna-features 256 --max-atac-features 512 \
  --llm-max-validation-revisions 1 --planning-only
```

Live LLM-guided Bayesian Multiome pilot:

```bash
PYTHONPATH=src python -m multimodal_agent.cli \
  --dataset-type multiome \
  --dataset-path data/real/multiome/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5 \
  --objective "learn a joint RNA-ATAC embedding and cluster cells" \
  --output-dir outputs/real_multiome_llm_bayesian_pilot_live \
  --planner llm --llm-provider anthropic --llm-model claude-haiku-5-5 \
  --bayesian --bayesian-budget 4.0 --max-bayesian-decisions 3 \
  --max-cells 128 --max-rna-features 256 --max-atac-features 512 \
  --epochs 3 --batch-size 32 --latent-dim 16 \
  --compute cpu --memory-gb 8 --seed 2026 \
  --llm-max-validation-revisions 1
```

The live pilot’s first proposals requested 200 epochs and were rejected by local parameter validation. A bounded LLM revision returned plans requesting 50 epochs. The pilot explicitly capped effective execution at 3 epochs and recorded both requested and effective values.

## Outputs and provenance

Typical workflow output includes:

- `llm_planning_trace.json`: compact profile, provider/model provenance, proposals, accepted/rejected plans, validation outcomes, and revision counts.
- `bayesian_execution.json` and `multiome_bayesian_run.json`: candidates, decisions, real validation results, posterior trajectory, budget accounting, final selection, and final test result.
- `training_config.json`, checkpoints, and embedding arrays.
- `evaluation_metrics.json`, retrieval results, and `generated_report_1.md` or `generated_report_2.md`.
- `replay_metadata.json` for accepted-plan replay runs.

Generated outputs and checkpoints are ignored by Git and should be retained locally or archived separately for reproducibility.

## Verified real-data results

### ROCOv2

The saved real subset contains 37 held-out image-text pairs. Image→Text Recall@10 is `0.27027`; Text→Image Recall@10 is `0.24324`. With 37 retrieval candidates, random Recall@10 is `10/37 = 0.27027`. Therefore Image→Text Recall@10 is exactly chance, not evidence of above-chance retrieval. The source artifact is `outputs/roco_v2_real/`.

### Latest live LLM + Bayesian Multiome pilot

The verified artifact is `outputs/real_multiome_llm_bayesian_pilot_live/`. It uses 128 paired cells, effective caps of 256 RNA and 512 ATAC features, CPU, seed 2026, and 3 effective epochs. Validation silhouettes were 0.0832595 for the autoencoder and 0.0914277 for contrastive learning. Final posterior expected utilities were 0.487884 and 0.477874, respectively, after compute-cost penalties. The selected strategy was `multimodal_autoencoder`.

On 12 untouched paired test cells, the selected model had silhouette 0.0724091, RNA→ATAC Recall@1/5/10 of 0.0833/0.4167/0.8333, and ATAC→RNA Recall@1/5/10 of 0.0833/0.4167/0.8333. Recall@10 with 12 candidates has random level `10/12 = 0.8333`, so these Recall@10 values are at chance.

This pilot used the actual live Anthropic planning trace. The trace shows one validation revision, from invalid 200-epoch proposals to accepted 50-epoch proposals, followed by the explicit 3-epoch pilot cap.

## Limitations and future work

- Results are bounded subset experiments, not full-dataset benchmarks.
- ROCOv2 uses a lightweight CPU-compatible trainable contrastive backend rather than a large pretrained biomedical vision-language model.
- Multiome silhouette is an unsupervised geometric measure; no biological reference labels were available for the pilot.
- Small retrieval candidate pools make Recall@K coarse, especially at K=10 with 12 or 37 candidates.
- Broader baselines, hyperparameter studies, pretrained encoders, and larger-scale training remain future work.

The academic report is in `report/`: `report/report.tex`, `report/report.pdf`, `report/references.bib`, and generated figures under `report/figures/`. From the repository root, run `python create_report_pdf.py`; this regenerates artifact-derived figures and compiles the report. Alternatively, run `python scripts/generate_figures.py` followed by two `pdflatex report.tex` invocations from inside `report/`.
