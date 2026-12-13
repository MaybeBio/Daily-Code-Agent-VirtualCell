# SciTS NEU06 sleep staging

This example evaluates the released `glm-5.3-flash/eeg/neu06` projector on [SciTS](https://huggingface.co/datasets/OpenTSLab/SciTS) NEU06: 1,024 single-channel Fpz-Cz EEG segments of 30 seconds, labelled Wake, N1, N2, N3 or REM. [`reve_features.py`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/neu06/reve_features.py) extracts REVE-base features, [`generate_neu06.py`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/neu06/generate_neu06.py) sends the projected features to a vLLM server as prompt embeddings, and [EvalKit](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/evalkit) scores the answers on CPU.

| Run | Macro-F1 (%) | Accuracy (%) |
| --- | ---: | ---: |
| Released (v0.1.0) | 72.01 | 76.46 |
| Rerun | 71.82 | 76.46 |

Both runs cover all 1,024 items. They are separate runs, and per-item predictions of the released run are not available. The scripts in this directory pass local smoke tests.

## Inputs

| Input | Source | Revision | License |
| --- | --- | --- | --- |
| SciTS | [`OpenTSLab/SciTS`](https://huggingface.co/datasets/OpenTSLab/SciTS) | `6ce690e904898cc8fd9014ea2e5bebdfa749c1d2` | CC BY-NC-SA 4.0 |
| REVE-base | [`brain-bzh/reve-base`](https://huggingface.co/brain-bzh/reve-base) | `33841986f6cc1438d9dcdbca5a2137d60f6007d9` | REVE Responsible Use License v1.0 |
| `positions.json` | [`brain-bzh/reve-positions`](https://huggingface.co/brain-bzh/reve-positions) | `befa5b57a455b77cf302daf610c2e9ed8140bace` | Not stated upstream |
| GLM-5.3-Flash-BF16 | [`zai-org/GLM-5.3-Flash-BF16`](https://huggingface.co/zai-org/GLM-5.3-Flash-BF16) | `f9fed3bbc82291073373d67452e9f25317ef7577` | See upstream |
| NEU06 projector | [`internlm/Sage-SciPerception`](https://huggingface.co/internlm/Sage-SciPerception/tree/main/projectors/glm-5.3-flash/eeg/neu06) | `7c228fc03394027fed19bda1ff26388394b0031a` | Apache-2.0 |

Download these files from their sources; this repository does not redistribute them.

## Score existing predictions

Scoring needs only Python 3.12+ and [uv](https://docs.astral.sh/uv/). Run from the repository root:

```bash
SCITS=/path/to/SciTS
RUN=/path/to/neu06-run    # holds responses.jsonl

uvx --from huggingface-hub hf download OpenTSLab/SciTS meta_data.jsonl --repo-type dataset \
  --revision 6ce690e904898cc8fd9014ea2e5bebdfa749c1d2 --local-dir "$SCITS"
uv run --project evalkit scip-eval score --task scits-neu06 \
  --references "$SCITS/meta_data.jsonl" --responses "$RUN/responses.jsonl" --out-dir "$RUN/score"
```

Each line of `responses.jsonl` has `eval_id` (`NEU06:` plus the SciTS `id`) and the answer `content`. The [EvalKit README](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/evalkit/README.md) defines the format and the scoring protocol.

## Reproduce from raw EEG

Prepare the client environment, download the inputs and extract features. These steps run on CPU:

```bash
WORK=/path/to/neu06-work
SCITS=$WORK/SciTS
REVE=$WORK/reve-base
GLM=$WORK/GLM-5.3-Flash-BF16
PROJECTOR=./checkpoints/projectors/glm-5.3-flash/eeg/neu06
RUN=$WORK/run

python3.12 -m venv "$WORK/venv"
. "$WORK/venv/bin/activate"
python -m pip install torch==2.15.0 transformers==5.24.1 scipy==1.18.1 safetensors numpy einops huggingface_hub
python -m pip install ./evalkit

hf download OpenTSLab/SciTS --repo-type dataset --revision 6ce690e904898cc8fd9014ea2e5bebdfa749c1d2 \
  --include meta_data.jsonl --include "Neuroscience-Sleep-Sleep_staging-Classification/*" --local-dir "$SCITS"
hf download brain-bzh/reve-base --revision 33841986f6cc1438d9dcdbca5a2137d60f6007d9 --local-dir "$REVE"
hf download brain-bzh/reve-positions positions.json --revision befa5b57a455b77cf302daf610c2e9ed8140bace \
  --local-dir "$WORK/reve-positions"
hf download zai-org/GLM-5.3-Flash-BF16 --revision f9fed3bbc82291073373d67452e9f25317ef7577 --local-dir "$GLM"
python load_projector.py glm-5.3-flash/eeg/neu06 --revision 7c228fc03394027fed19bda1ff26388394b0031a \
  --local-dir ./checkpoints

python examples/neu06/reve_features.py --scits "$SCITS" --reve "$REVE" \
  --positions "$WORK/reve-positions/positions.json" --out "$RUN/features"
```

Start the language model with vLLM 0.32.0 on eight GPUs. These are the arguments of the rerun:

```bash
vllm serve "$GLM" \
  --served-model-name sage-sciperception \
  --tensor-parallel-size 8 \
  --dtype bfloat16 \
  --max-model-len 98304 \
  --max-num-seqs 256 \
  --max-num-batched-tokens 16384 \
  --gpu-memory-utilization 0.88 \
  --enable-chunked-prefill \
  --no-enable-prefix-caching \
  --enable-prompt-embeds \
  --generation-config vllm \
  --seed 20261018 \
  --trust-remote-code \
  --logprobs-mode raw_logprobs \
  --no-enable-flashinfer-autotune \
  --reasoning-parser glm47 \
  --tool-call-parser glm47 \
  --enable-auto-tool-choice \
  --host 127.0.0.1 --port 8000
```

Generate the answers and score them:

```bash
python examples/neu06/generate_neu06.py --features "$RUN/features" --projector "$PROJECTOR" \
  --projector-code modeling_projector.py --base-model "$GLM" \
  --api-base http://127.0.0.1:8000/v1 --model sage-sciperception --out "$RUN/responses.jsonl"
uv run --project evalkit scip-eval score --task scits-neu06 \
  --references "$SCITS/meta_data.jsonl" --responses "$RUN/responses.jsonl" --out-dir "$RUN/score"
```

Decoding is greedy with up to 8,192 output tokens. Add `--limit 16` to `generate_neu06.py` to try a small batch first. Scores are written to `$RUN/score/summary.json`.
