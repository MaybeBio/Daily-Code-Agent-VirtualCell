# hPancreas single-cell annotation

This example runs the released `glm-5.3-flash/sc-rna/hpancreas` projector together with the B0 whole-human scGPT readout encoder (`encoders/sc-rna/hpancreas/`) on the official 4,218-cell hPancreas query split (`demo_test.h5ad`, 11 cell types including the unseen `"MHC class II"` class). [`scgpt_features.py`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/hpancreas/scgpt_features.py) extracts the 33 contextualized scGPT states and calibrated 10-class probabilities in pure PyTorch (without requiring the `scgpt` package), [`generate_hpancreas.py`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/hpancreas/generate_hpancreas.py) sends the projected prompt embeddings to vLLM, and [EvalKit](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/evalkit) scores the answers on CPU.

| Run | 11-class Macro-F1 (%) | 10-seen Macro-F1 (%) | Accuracy (%) | Valid predictions |
| --- | ---: | ---: | ---: | ---: |
| Side-only B0 projector (`hf-858`) | 79.73 | 87.70 | 94.93 | 4,210 / 4,218 |

> [!NOTE]
> While the `internlm` organization Hugging Face PRO LFS quota is pending renewal, download the full 10-modality mirror (including `glm-5.3-flash/sc-rna/hpancreas` and `encoders/sc-rna/hpancreas/`) with `--repo-id yuhangzang/Sage-SciPerception`.

## Inputs

| Input | Source | Revision | License |
| --- | --- | --- | --- |
| hPancreas query split (`demo_test.h5ad`) | Official scGPT pancreas bundle | SHA-256 `1977b282…3f465` | See upstream |
| B0 scGPT readout weights | [`yuhangzang/Sage-SciPerception`](https://huggingface.co/yuhangzang/Sage-SciPerception/tree/main/encoders/sc-rna/hpancreas) (`encoders/sc-rna/hpancreas/`) | `readout.pt` SHA-256 `f278deb5…531e` | MIT (scGPT code) / Apache-2.0 (tuned readout) |
| GLM-5.3-Flash-BF16 | [`zai-org/GLM-5.3-Flash-BF16`](https://huggingface.co/zai-org/GLM-5.3-Flash-BF16) | `f9fed3bbc82291073373d67452e9f25317ef7577` | See upstream |
| hPancreas projector | [`yuhangzang/Sage-SciPerception`](https://huggingface.co/yuhangzang/Sage-SciPerception/tree/main/projectors/glm-5.3-flash/sc-rna/hpancreas) | `v0.2.2` | Apache-2.0 |

## Score existing predictions (CPU)

```bash
scip-eval score --task hpancreas \
  --references /path/to/demo_test.h5ad \
  --responses /path/to/responses.jsonl \
  --out-dir /path/to/score
```

`scip-eval score --task hpancreas` verifies that `demo_test.h5ad` matches the frozen 4,218-cell digest (`d637cc52…6d2b`) and requires `h5py` (`pip install "scipkit[bio]"` or `uv run --with h5py`).

## Extract scGPT features (pure PyTorch, CPU or GPU)

Download the projector and matching B0 readout encoder, then extract standardized `[N, 33, 512]` float16 states and calibrated `[N, 10]` side probabilities directly from `demo_test.h5ad`:

```bash
pip install "scipkit[infer,bio]"

scip download glm-5.3-flash/sc-rna/hpancreas --repo-id yuhangzang/Sage-SciPerception --local-dir ./checkpoints
hf download yuhangzang/Sage-SciPerception --include "encoders/sc-rna/hpancreas/*" --local-dir ./checkpoints

python examples/hpancreas/scgpt_features.py \
  --h5ad /path/to/demo_test.h5ad \
  --encoder-dir ./checkpoints/encoders/sc-rna/hpancreas \
  --out ./run/features \
  --device cpu
```

For full 4,218-cell throughput, pass `--device cuda` when a GPU is available.

## Verify prompt assembly and generate answers

First check prompt assembly on CPU without starting vLLM (`--dry-run`):

```bash
python examples/hpancreas/generate_hpancreas.py \
  --features ./run/features \
  --projector ./checkpoints/projectors/glm-5.3-flash/sc-rna/hpancreas \
  --base-model /path/to/GLM-5.3-Flash-BF16 \
  --query /path/to/demo_test.h5ad \
  --dry-run
```

Start a matching vLLM server with `--enable-prompt-embeds` (see the [examples overview](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/README.md)), then generate and score answers:

```bash
python examples/hpancreas/generate_hpancreas.py \
  --features ./run/features \
  --projector ./checkpoints/projectors/glm-5.3-flash/sc-rna/hpancreas \
  --base-model /path/to/GLM-5.3-Flash-BF16 \
  --query /path/to/demo_test.h5ad \
  --api-base http://127.0.0.1:8000/v1 \
  --model sage-sciperception \
  --out ./run/responses.jsonl

scip-eval score --task hpancreas \
  --references /path/to/demo_test.h5ad \
  --responses ./run/responses.jsonl \
  --out-dir ./run/score
```
