

This page explains how Helical routes models to the fastest viable attention implementation on a given device, and how GPU acceleration is provisioned through its dependency strategy. The design rests on two mechanisms: a shared **attention backend selector** that returns a compatible `(attn_implementation, dtype)` pair to HuggingFace `from_pretrained`, and a **prebuilt wheel strategy** in `requirements_cuda.txt` that supplies CUDA-13-native kernels for flash attention and state-space models without source compilation. Because Helical hosts models with fundamentally different compute backends — transformers, state-space models (Mamba2), and custom runtimes (StripedHyena) — backend selection is deliberately per-model rather than global.

Sources: [attn_backend.py](helical/utils/attn_backend.py#L5-L34), [requirements_cuda.txt](requirements_cuda.txt#L1-L19), [pyproject.toml](pyproject.toml#L23-L55)

## The Backend Selector: A Three-Way Decision Function

The single source of truth for transformer attention dispatch is `select_attn_backend()` in `helical/utils/attn_backend.py`. It accepts three inputs — the target device, whether attention weights are requested, and whether the model class declares Flash Attention 2 support — and returns a tuple consumed directly by `from_pretrained(attn_implementation=..., torch_dtype=...)`. Note that the `supports_fa2` flag is not a capability probe of the hardware; it is a declaration that the *model class* registers HF's `_supports_flash_attn`/`_supports_flash_attn_2` dispatcher. Models lacking that registration must wire flash attention themselves at the consumer site.

Sources: [attn_backend.py](helical/utils/attn_backend.py#L5-L34)

```mermaid
flowchart TD
    A["select_attn_backend(device, output_attentions, supports_fa2)"] --> B{"output_attentions?"}
    B -- "True" --> C["eager + float32"]
    B -- "False" --> D{"supports_fa2 AND<br/>flash_attn_2_available() AND<br/>device is CUDA?"}
    D -- "Yes" --> E["flash_attention_2 + bfloat16"]
    D -- "No" --> F["sdpa + float32"]
```

The returned pairs encode a deliberate coupling between implementation and precision:

| Condition | `attn_impl` | `dtype` | Rationale |
|---|---|---|---|
| Attention weights requested | `eager` | `float32` | Only eager materializes per-layer attention matrices; sdpa and FA2 kernels do not expose them |
| FA2-capable model + flash-attn installed + CUDA device | `flash_attention_2` | `bfloat16` | FA2 kernels require half/bfloat16 inputs; bfloat16 preserves dynamic range for activations |
| Everything else | `sdpa` | `float32` | PyTorch's native Scaled Dot Product Attention is the safe CPU/GPU default with fused kernels |

The dtype coupling is critical: Helix-mRNA explicitly logs a warning when it loads in bfloat16, signaling that FA2 compatibility forces a precision change on the *entire* model, not just the attention layers — outputs will differ numerically from float32 runs.

Sources: [attn_backend.py](helical/utils/attn_backend.py#L26-L34), [helix_mrna/model.py](helical/models/helix_mrna/model.py#L64-L72)

## Model Integration Patterns: Two Dispatch Families

Repository analysis reveals two distinct integration families. Models built on HuggingFace `PreTrainedModel` use the shared selector; models with custom runtimes implement their own attention configuration. The selector is intentionally *opt-in per model class* — there is no central registry.

```mermaid
flowchart LR
    subgraph HF["HuggingFace attn_implementation path"]
        G["Geneformer<br/>BertForMaskedLM<br/>supports_fa2=False"] --> S["select_attn_backend"]
        H["Helix-mRNA<br/>custom PreTrainedModel<br/>supports_fa2=True"] --> S
    end
    subgraph Custom["Custom runtime path"]
        T["Tahoe-x1<br/>attn_impl: flash / torch"]
        C2["scGPT<br/>Accelerator + autocast"]
        M["Mamba2-mRNA<br/>state-space kernels"]
        E["Evo 2<br/>vortex / TransformerEngine"]
    end
```

| Model | Mechanism | FA2 capable | Attention weights | Notes |
|---|---|---|---|---|
| Geneformer | `select_attn_backend` (no FA2 flag) | No | eager only | `BertForMaskedLM` lacks HF's FA2 dispatcher declaration, so the FA2 branch is unreachable; falls through to sdpa |
| Helix-mRNA | `select_attn_backend` with `supports_fa2=True` | Yes | eager only | Full three-branch consumer; warns on bfloat16 load |
| Tahoe-x1 | Own `attn_impl` config (`"flash"`/`"torch"`) | Yes (proprietary path) | `"torch"` only | `TXModel.from_hf(attn_impl=...)` — orthogonal to HF dispatch |
| scGPT | `Accelerator` + `torch.amp.autocast("cuda")` | No | Always available via `_encode(output_attentions=True)` | No construction-time constraint; per-layer `attn_layer` selection at call time |
| Mamba2-mRNA | None — plain `from_pretrained` | N/A | N/A | State-space model: `mamba-ssm` CUDA kernels replace attention entirely |
| Evo 2 | None — vortex/StripedHyena runtime | N/A | N/A | Acceleration via `transformer-engine` extra |

Sources: [geneformer/model.py](helical/models/geneformer/model.py#L92-L104), [helix_mrna/model.py](helical/models/helix_mrna/model.py#L64-L77), [tahoe/model.py](helical/models/tahoe/model.py#L90-L97), [tahoe_config.py](helical/models/tahoe/tahoe_config.py#L26-L29), [scgpt/model.py](helical/models/scgpt/model.py#L78-L82), [scgpt/model.py](helical/models/scgpt/model.py#L163-L166), [mamba2_mrna/model.py](helical/models/mamba2_mrna/model.py#L57-L60), [evo_2/model.py](helical/models/evo_2/model.py#L24-L33)

> [!TIP]
> The `supports_fa2` parameter exists because HF's `attn_implementation="flash_attention_2"` silently falls back (or errors) for model classes that don't declare `_supports_flash_attn_2`. Geneformer's code comment documents this exact constraint: extending FA2 to a Bert-based architecture requires upstream support, not just an installed flash-attn package.

## The `output_attentions` Contract

Attention introspection imposes a hard construction-time constraint across models. Flash Attention and SDPA are memory-efficient precisely because they never materialize the full attention matrix — so requesting attention weights requires loading the model in eager mode from the start. Geneformer, Helix-mRNA, and Tahoe all enforce this with an explicit `ValueError` if `output_attentions=True` is passed to `get_embeddings()` on a model constructed without eager attention:

> *"output_attentions=True requires the model to be loaded with eager attention. Set output_attentions=True in GeneformerConfig before instantiating the model."*

The trade-off table for advanced users:

| Requirement | Default path | Attention introspection path |
|---|---|---|
| Configuration | `output_attentions=False` (construction) | `output_attentions=True` (construction) |
| Attention implementation | `flash_attention_2` or `sdpa` | `eager` |
| Precision | possibly `bfloat16` | `float32` always |
| Memory | O(seq) per layer (fused kernels) | O(seq²) materialized matrix — OOM risk on long sequences/large batches |
| Output shape | embeddings only | Geneformer/Helix-mRNA: `(batch, heads, seq, seq)` per batch; Tahoe: `(n_batches, batch, heads, seq, seq)`; scGPT: per-layer selectable maps |

Sources: [geneformer/model.py](helical/models/geneformer/model.py#L244-L248), [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L40-L44), [helix_mrna/model.py](helical/models/helix_mrna/model.py#L122-L149), [tahoe/model.py](helical/models/tahoe/model.py#L53-L58), [scgpt/model.py](helical/models/scgpt/model.py#L173-L186)

The runnable example `run_geneformer_attention.py` demonstrates the introspection path end-to-end: construct with `GeneformerConfig(output_attentions=True)`, then call `get_embeddings(dataset, output_attentions=True)` to receive both embeddings and attention weights. Because eager attention was selected at construction, the returned weights reflect averaged-head attention from the configured embedding layer.

Sources: [run_geneformer_attention.py](examples/run_models/run_geneformer_attention.py#L12-L24)

> [!TIP]
> scGPT is the exception to the construction-time rule: its transformer implementation supports attention output through `_encode(output_attentions=...)` at any time, with per-layer selection via the `attn_layer` parameter supporting negative indexing. If you need repeated introspection without reload costs, scGPT's path avoids the eager/sdpa model-swap entirely.

## GPU Provisioning: Pinning, Wheels, and Extras

The dependency architecture enforces an exact ABI contract so that prebuilt accelerator kernels match the runtime. Three interlocking pieces:

**1. Exact pins in `pyproject.toml`.** `torch==2.10.0` is pinned exactly because the prebuilt flash-attn/mamba/causal-conv1d wheels are only built for torch 2.10 with CUDA 13 + CPython 3.12. The `transformers` ceiling (`<5.21`) carries its own attention-relevant comment: Gemma2 (used by C2S) rejects `sdpa`, which is precisely the selector's fallback branch — an upstream version bump could break C2S loading.

Sources: [pyproject.toml](pyproject.toml#L30-L38)

**2. Prebuilt wheels in `requirements_cuda.txt`.** Direct wheel URLs for `mamba_ssm` 2.3.2, `causal_conv1d` 1.6.2, and `flash_attn` 2.8.3 (all `+cu13torch2.10cxx11abiTRUE-cp312-cp312-linux_x86_64` builds) cannot live in `pyproject.toml` — PyPI rejects distributions whose metadata carries direct-reference dependencies, including inside extras. The intended flow is layered installation:

```bash
pip install helical                      # base install
pip install -r requirements_cuda.txt     # prebuilt CUDA 13 accelerator wheels
```

This is the **no-compile alternative** to `pip install .[mamba-ssm]`, which builds mamba-ssm/causal-conv1d from source (requiring a matching CUDA toolchain).

Sources: [requirements_cuda.txt](requirements_cuda.txt#L1-L19), [pyproject.toml](pyproject.toml#L72-L75)

**3. Optional extras for specialized runtimes.** The `evo-2` extra supplies `transformer-engine[pytorch]` for Evo 2's StripedHyena runtime, while the uv configuration routes torch through the `cu130` index so the CUDA 13 ABI matches the nvidia wheel index.

Sources: [pyproject.toml](pyproject.toml#L77-L99)

| Install strategy | Command | Requires compiler | Wheels provided |
|---|---|---|---|
| Base (CPU/CUDA generic) | `pip install helical` | No | torch cu12 default |
| Prebuilt acceleration | `pip install helical` + `pip install -r requirements_cuda.txt` | No | flash_attn 2.8.3, mamba_ssm 2.3.2, causal_conv1d 1.6.2 (cu13/torch2.10/cp312, Linux x86_64) |
| Source build | `pip install .[mamba-ssm]` | Yes (CUDA toolchain) | builds mamba-ssm + causal-conv1d locally |
| Evo 2 runtime | `pip install .[evo-2]` | No (prebuilt TE wheels) | transformer-engine 1.13 |

Sources: [requirements_cuda.txt](requirements_cuda.txt#L9-L19), [pyproject.toml](pyproject.toml#L72-L80)

Two GPU-side efficiency measures appear outside the selector: scGPT enables `pin_memory` whenever CUDA is available on its DataLoader and wraps inference in `torch.amp.autocast("cuda")`, providing mixed-precision acceleration independent of attention implementation. Tahoe's config exposes throughput knobs (`num_workers`, `prefetch_factor`) for its DataLoader-based pipeline.

Sources: [scgpt/model.py](helical/models/scgpt/model.py#L148-L166), [tahoe_config.py](helical/models/tahoe/tahoe_config.py#L32-L35)

## Decision Guide

Choosing the right backend configuration for your workload:

1. **Maximum throughput, no introspection**: install `requirements_cuda.txt`; on CUDA, HF-based models with FA2 support (Helix-mRNA) get flash_attention_2 + bfloat16 automatically; Geneformer gets sdpa + float32.
2. **Attention map analysis**: set `output_attentions=True` in the model's Config *before* instantiation; accept the eager/float32/O(seq²) cost, and reduce `batch_size` for long sequences.
3. **CPU-only environments**: the selector's CUDA guard means you always land on sdpa + float32; no accelerator packages needed.
4. **State-space workloads**: Mamba2-mRNA and Evo 2 bypass attention dispatch — acceleration comes from `mamba_ssm` wheels (or the `.[mamba-ssm]` source build) and `transformer-engine` respectively.

For environment setup details and hardware prerequisites, continue to [Installation and GPU Setup](3-installation-and-gpu-setup). To see how these backends affect per-model behavior, see [Single-Cell RNA Foundation Models](14-single-cell-rna-foundation-models) and [State-Space and mRNA Models](16-state-space-and-mrna-models). For extending the selector to a new model class, consult [Adding a New Model](21-adding-a-new-model).
