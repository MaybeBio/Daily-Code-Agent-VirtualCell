# Inference and Evaluation Examples

This directory contains runnable client examples for serving and evaluating `Sage-SciPerception` projectors.

| Example | Scope | Key features |
| --- | --- | --- |
| [`vllm_cif.py`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/vllm_cif.py) | Standalone crystal (`cif/jarvis`) client | Self-contained (`load_projector` + `modeling_projector`), no `evalkit`/`trainkit` install required |
| [`vllm_projector.py`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/vllm_projector.py) | Unified 10-task client | Uses `GlmProjectorSession`; supports `discrete`, `side`, `counts`, `atom_numbering`, `payload_labels`, multi-object payloads, and `--sample-dir` |
| [`neu06/`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/neu06/README.md) | Full SciTS NEU06 benchmark loop | Raw EEG extraction (`reve_features.py`), resumable batched generation (`generate_neu06.py`), and CPU scoring (`scip-eval`) |
| [`hpancreas/`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/hpancreas/README.md) | Full hPancreas single-cell loop | Pure-PyTorch B0 scGPT readout extraction (`scgpt_features.py`), `generate_hpancreas.py`, and CPU scoring (`scip-eval --task hpancreas`) |

## Prerequisites

Install `scipkit` with runtime dependencies (`pip install "scipkit[infer]"` or `pip install -e ".[infer]"` from the repository root):

```bash
pip install "scipkit[infer]"   # or from a local checkout: pip install -e ".[infer]"
```

Download any projector checkpoint (for example `spectra/qm9s`) and a matching `GLM-5.3-Flash-BF16` snapshot:

```bash
scip download glm-5.3-flash/spectra/qm9s --local-dir ./checkpoints
```

Start a matching vLLM server with `--enable-prompt-embeds`:

```bash
vllm serve /path/to/GLM-5.3-Flash-BF16 \
  --served-model-name sage-sciperception \
  --enable-prompt-embeds \
  --no-enable-prefix-caching \
  --tensor-parallel-size 8 \
  --generation-config vllm \
  --host 127.0.0.1 --port 8000
```

## Run with public training samples (`--sample-dir`)

Two-row `sage-training-data-v1` slices for all ten verified tasks are hosted at [`yuhangzang/Sage-SciPerception-Training`](https://huggingface.co/datasets/yuhangzang/Sage-SciPerception-Training) (temporary mirror including `sc-rna/hpancreas` while `internlm` HF LFS quota resets; the first 9 tasks are also at `internlm/Sage-SciPerception-Training`). After downloading a slice, `vllm_projector.py` automatically reads `nodes.npy`, `offsets.npy`, optional `modality.npy` (`discrete`) / `side.npy` (`side`), `payload_labels`, and `question`.

Use `--dry-run` first to verify projector loading, channel shapes, and prompt assembly on CPU without starting vLLM:

```bash
hf download internlm/Sage-SciPerception-Training --repo-type dataset \
  --include "samples/spectra/qm9s/*" --local-dir ./training-samples

python examples/vllm_projector.py \
  --component ./checkpoints/projectors/glm-5.3-flash/spectra/qm9s \
  --base-model /path/to/GLM-5.3-Flash-BF16 \
  --sample-dir ./training-samples/samples/spectra/qm9s \
  --row 0 \
  --dry-run
```

Drop `--dry-run` to send the assembled `prompt_embeds` to vLLM:

```bash
python examples/vllm_projector.py \
  --component ./checkpoints/projectors/glm-5.3-flash/spectra/qm9s \
  --base-model /path/to/GLM-5.3-Flash-BF16 \
  --sample-dir ./training-samples/samples/spectra/qm9s \
  --row 0 \
  --api-base http://127.0.0.1:8000/v1 \
  --model sage-sciperception
```

## Task-specific feature channels across all 10 tasks

When passing your own prepared arrays with `--features` instead of `--sample-dir`, match the input channels declared by the checkpoint's `config.json`:

| Task | Projector ID | `--features` shape | Extra CLI flags |
| --- | --- | --- | --- |
| Crystal formation energy | `glm-5.3-flash/cif/jarvis` | `[num_atoms, 64]` | — |
| ECG classification | `glm-5.3-flash/ecg/phu01` | `[360, 768]` | — |
| EEG sleep staging | `glm-5.3-flash/eeg/neu06` | `[34, 512]` | See [`neu06/`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/neu06/README.md) for raw extraction |
| DNA splice classification | `glm-5.3-flash/dna/splice` | `[1, 3]` | — |
| Protein structure ranking | `glm-5.3-flash/protein-struct/psr` | `[<=256, 384]` | — |
| XRD crystal system | `glm-5.3-flash/xrd/simxrd` | `[110, 512]` | — |
| Molecular spectra | `glm-5.3-flash/spectra/qm9s` | `[347, 50]` | `--discrete modality.npy` (`[347, 1]`, values `0`/`1`/`2`) |
| RNA family classification | `glm-5.3-flash/rna/ncrna` | `[len_seq, 640]` | `--side side.npy` (`[len_seq, 13]` broadcast per nucleotide) |
| Protein interface sites | `glm-5.3-flash/protein-seq/mpbind` | `[len_win, 1280]` | `--side side.npy` (`[len_win, 2]`) and optional `--payload-labels` |
| Single-cell annotation | `glm-5.3-flash/sc-rna/hpancreas` | `[<=33, 512]` | `--side side.npy` (`[<=33, 10]` broadcast per cell); see [`hpancreas/`](https://github.com/InternLM/Sage-SciPerception/blob/HEAD/examples/hpancreas/README.md) |

### Examples with `discrete`, `side`, `payload_labels`, and multi-object inputs

```bash
# Spectra (QM9S): continuous patches + discrete spectrum-type column + automatic atom_numbering
python examples/vllm_projector.py \
  --component ./checkpoints/projectors/glm-5.3-flash/spectra/qm9s \
  --base-model /path/to/GLM-5.3-Flash-BF16 \
  --features /path/to/nodes.npy \
  --discrete /path/to/modality.npy \
  --question "Identify the molecule from its IR, Raman, and UV-Vis spectra."

# RNA (BEACON ncRNA): per-nucleotide states + broadcast 13-class side probabilities
python examples/vllm_projector.py \
  --component ./checkpoints/projectors/glm-5.3-flash/rna/ncrna \
  --base-model /path/to/GLM-5.3-Flash-BF16 \
  --features /path/to/nodes.npy \
  --side /path/to/side.npy \
  --question "Classify this non-coding RNA sequence into its Rfam family."

# Protein sequence (MPBind): per-residue states + per-residue side features + 1-based residue labels
python examples/vllm_projector.py \
  --component ./checkpoints/projectors/glm-5.3-flash/protein-seq/mpbind \
  --base-model /path/to/GLM-5.3-Flash-BF16 \
  --features /path/to/nodes.npy \
  --side /path/to/side.npy \
  --payload-labels '[[1, 2, 3, 4, 5]]' \
  --question "Predict protein-protein interaction interface residues in positions 1 through 5."

# Multi-object comparison: concatenate features in object order and pass --payload-tokens
python examples/vllm_projector.py \
  --component ./checkpoints/projectors/glm-5.3-flash/cif/jarvis \
  --base-model /path/to/GLM-5.3-Flash-BF16 \
  --features /path/to/two_crystals.pt \
  --payload-tokens 12,18 \
  --question "Compare the formation energies of the two crystals."
```
