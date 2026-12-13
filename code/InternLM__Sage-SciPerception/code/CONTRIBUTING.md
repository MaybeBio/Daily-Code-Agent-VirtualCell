# Contributing to Sage-SciPerception (`scipkit`)

Contributions of new scientific modalities, encoders, language-model backbones, benchmark adapters, inference cookbooks, and CLI tooling are welcome.

## Development setup

Requires Python 3.12+ and [`uv`](https://docs.astral.sh/uv/):

```bash
git clone https://github.com/InternLM/Sage-SciPerception.git
cd Sage-SciPerception
uv venv --python 3.12
uv pip install --index-url https://download.pytorch.org/whl/cpu torch
uv pip install safetensors huggingface_hub transformers numpy scipy rdkit myopic-mces pulp pytest ruff
uv pip install --no-deps -e .
```

Run local checks before opening a PR (use `changed` to run only checks affected by your diff, or `all` for the full suite):

```bash
bash scripts/check.sh changed
bash scripts/check.sh
scip doctor --json
```

## Four standardized extension seams

Sage-SciPerception separates scientific perception into four orthogonal interfaces (`Encoder × Projector × Backbone × Task/Verifier`). Minimal runnable examples live in [`tests/test_contributor_fixtures.py`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/tests/test_contributor_fixtures.py).

### 1. Add an evaluation dataset (`Task / Verifier`, 3 steps)

1. Subclass `EvalDataset` in `evalkit/src/evalkit/datasets/<suite>.py` with a unique `name`, versioned `protocol`, deterministic `load(references)`, `metadata(references)`, and `score_items(references, predictions)`.
2. Register an instance in `evalkit/src/evalkit/datasets/__init__.py` (`DATASETS`).
3. Add a unit test with fixed small fixtures under `evalkit/tests/` covering loading, answer parsing, missing/invalid predictions, and metric scoring.

### 2. Add a scientific modality or encoder (`Encoder`, 3 steps)

1. Export frozen representations in `sage-training-data-v1` layout (`dataset.json`, `train.jsonl`, `features/{features.json,index.jsonl,offsets.npy,nodes.npy}` plus optional `modality.npy` / `side.npy`).
2. Add a task entry in `trainkit/src/trainkit/prompt.py` / `config.json` (`scientific_inputs` and `prompt` spec).
3. Verify data loading and sequence packing on CPU with `scip train preflight` and end-to-end inference with `examples/vllm_projector.py --sample-dir ... --dry-run`.

### 3. Add a language-model backbone (`Backbone`)

Use `scipkit.ProjectorSession` (or `evalkit.glm_prompt_embeds.ProjectorSession`):

1. Ensure the backbone checkpoint provides `config.json` (`eos_token_id`) and safetensors embedding weights (`model.safetensors.index.json` or `model.safetensors`).
2. Pass `embed_key` (if different from `*embed_tokens.weight`) and `template_kwargs` matching the model's `apply_chat_template` signature.
3. Add a stub test in `tests/` verifying `prompt_embeds` assembly and `stop_token_ids`.

## Submitting PRs and benchmark results

- Check open [`good first issue`](https://github.com/InternLM/Sage-SciPerception/issues?q=is%3Aopen+label%3A%22good+first+issue%22) and [`help wanted`](https://github.com/InternLM/Sage-SciPerception/issues?q=is%3Aopen+label%3A%22help+wanted%22) items or the pinned Roadmap issue.
- Never commit credentials, private keys, absolute local or cluster paths, or large raw datasets (`tests/test_public_sanitization.py` enforces this in CI).
