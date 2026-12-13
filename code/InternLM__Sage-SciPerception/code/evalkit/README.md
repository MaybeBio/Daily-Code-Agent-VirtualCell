# EvalKit

EvalKit maintains versioned evaluation protocols, scoring, and the prediction generation loop. Scoring runs on CPU and needs no torch, transformers, or network access.

## Install and score

Requires Python 3.12 and `uv`. Run from the directory that contains `evalkit/`:

```bash
uv run --project evalkit scip-eval score --task scits-neu06 \
  --references <SciTS>/meta_data.jsonl \
  --responses <run>/responses.jsonl \
  --out-dir <run>/score
```

`--dataset` is accepted as an alias for `--task`, and `--workers` sets worker processes for datasets with parallel metrics such as `qm9s-allspectra`. `<SciTS>` is a local copy of [OpenTSLab/SciTS](https://huggingface.co/datasets/OpenTSLab/SciTS) at revision `6ce690e904898cc8fd9014ea2e5bebdfa749c1d2`. The command prints a summary and writes `summary.json` and per-item `scores.jsonl` to `--out-dir`. The library entry point is `evalkit.score.score_files(task, references, responses)`. By default every frozen ID is scored, and IDs without a prediction count as empty answers; `--only-responded` scores only the IDs that have a prediction record and marks the result as a subset.

## Registered datasets

| Dataset ID | Protocol | Optional runtime extras |
| --- | --- | --- |
| `scits-neu06` | `scits-neu06-v1` | none (stdlib) |
| `scits-phu01` | `scits-classification-text-3dp-ecg100hz-v1` | none (stdlib) |
| `llm4mat-jarvis` | `llm4mat-jarvis-formation-energy-cif-v1` | none (stdlib) |
| `qm9s-allspectra` | `diffspectra-compute-metrics-v1` | `rdkit`, `myopic-mces`, `pulp` (for molecular scoring) |
| `atom3d-psr` | `atom3d-psr-year-backbone-text-gdt-ts-v2` | `scipy` (`lmdb` only for raw LMDB input extraction) |
| `gue-splice` | `gue-splice-reconstructed-mcc-v1` | none (stdlib) |
| `beacon-ncrna` | `beacon-rna-bioinstructions-v1` | none (stdlib) |
| `mpbind-ba1` | `mpbind-ppi-reconstructed-ba1-sequence-sites-v1` | none (stdlib) |
| `simxrd-ol` | `simxrd-ol-crystal7-text-maxbin0.1deg-v1` | none (stdlib) |
| `hpancreas` | `scgpt-hpancreas-v1` | `h5py` (`pip install "scipkit[bio]"`) |

## Extending

| Module | Responsibility |
| --- | --- |
| `datasets/base.py` | Small base class `EvalDataset`: `name`, `protocol`, `load`, `metadata`, `score_items`, `score`, and shared `answer_span` |
| `datasets/<suite>.py` | One module (or package such as `datasets/qm9s/`) per upstream dataset or benchmark suite, holding references, prompts, parsing, and metrics |
| `datasets/__init__.py` | The `DATASETS` registry |
| `contract.py`, `score.py`, `cli.py` | Prediction file reading, scoring dispatch, result writing, and `scip-eval score` |
| `generation.py` | Generation loop: concurrency, OpenAI-compatible `/completions` requests recording `http_status`, and run-bound appending and resumption |
| `glm_prompt_embeds.py` | vLLM `prompt_embeds` adapters (`GlmProjectorPrompt` and reusable variable-length `GlmProjectorSession`; supports multiple objects, `atom_numbering`/`payload_labels`, and optional `discrete`/`side`/`counts` passthrough); needs torch, transformers, and safetensors at runtime |

**Adding a dataset or task**: implement an `EvalDataset` subclass in the suite module, register it in `datasets/__init__.py`, and add fixed fixtures under `tests/`. `tests/test_dataset_contract.py` demonstrates this with a non-SciTS regression dataset; dispatch and the CLI need no changes.

**Adding a model**: a model called the same way only needs new weights, configuration, and service name in the calling script. For a different calling convention, add an adapter module that assembles the request and supplies the model identity, combine it with `generation.completion` or your own transport function into `generate(eval_id)`, and pass that to `generation.run`.

## Prediction input

- Each JSONL line is one attempt with `eval_id`, `content`, and an optional `status` (`ok`, `truncated`, `api_error`); other fields are ignored by scoring. For a repeated `eval_id`, the last line wins.
- `generation.run` writes a `run_id` into every line and saves the run identity (task, ordered inputs, model, service address and model name, decoding parameters) to `<filename>.run.json` in the same directory. A run with the same identity can resume and skips IDs already written; writing to the same file with a different identity is rejected. Only one generation process may write to a path at a time, enforced by `<filename>.lock`; after an abnormal exit, remove the stale lock by hand.
- Older files without a `run_id` are scored as usual but cannot be appended to; write reruns to a new file.

## SciTS NEU06 protocol `scits-neu06-v1`

| Item | Definition |
| --- | --- |
| Test set | The 1,024 rows of SciTS `meta_data.jsonl` whose `task_id` contains `NEU06`, with `eval_id = "NEU06:" + id`; loading checks the row count and the SHA-256 of `[eval_id, label]`, `1469911c…7cc` |
| Classes | Wake, N1, N2, N3, REM, with supports 324, 101, 365, 94, 140 |
| Holdout subjects | `neu06_holdout_subjects(meta)` checks the frozen test set, then returns the 8 Sleep-EDF subjects given by the input file-name prefixes, so data preparation can exclude them |
| Answer parsing | Take the text after the last `</think>`; if it contains `<answer>…</answer>`, take the last one; strip an outer code fence. A line equal to a class name predicts that class |
| Validity | An answer is valid only if it has at least one line and every line is a class name. Validity is reported separately and does not clear predictions: `N2` plus a line `unsure` is invalid but still predicts N2 |
| Missing and status | Missing IDs are scored as empty answers; `status` is only reported and does not affect parsing |
| Macro-F1 | Mean F1 over the reference classes that occur in the scored rows, with TP/FP/FN counted by label-set membership |
| Accuracy | The predicted label set equals the reference set |

Parsing and scoring follow the rules used for the published Sage-SciPerception scores. For `hpancreas` (`scgpt-hpancreas-v1`), `scip-eval score` verifies the frozen 4,218-cell `demo_test.h5ad` digest (`d637cc52…6d2b`), parses case-insensitive 11-class labels in `<answer>...</answer>`, and reports unweighted 11-class Macro-F1 and accuracy.
