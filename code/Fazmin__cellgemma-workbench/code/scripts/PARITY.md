# CellGemma on llama.cpp: parity record

Date: 2026-12-01. Hardware: NVIDIA RTX 4000 SFF Ada (20 GB). llama.cpp build `b12900` (CUDA 13.5).
Model: `google/cellgemma-e4b` (Gemma 4 E4B architecture, 282,240-token vocabulary).

## Tokenizer

CellGemma adds 20,256 gene symbols to the Gemma 4 vocabulary as non-special *added tokens*
that also live in the BPE vocab. llama.cpp's stock converter therefore saw 0 added tokens and
typed them as NORMAL BPE pieces, so ` MYC` would have been BPE-merged instead of emitted as the
single `MYC` token that Hugging Face produces. `convert_cellgemma.py` re-types every non-special
added token as USER_DEFINED, which llama.cpp matches before BPE (as HF does).

`phase0_checks.py`, five full prompts compared token-for-token with the HF tokenizer:

| Prompt | Tokens | Literal `<bos>` | Server-added BOS |
|---|---:|:---:|:---:|
| Panobinostat 0.5 uM (tahoe) | 4,128 | identical | identical |
| Dasatinib 5 uM (tahoe) | 4,135 | identical | identical |
| MYC knockdown (k562) | 4,484 | identical | identical |
| IFNG cytokine-style text (k562) | 4,910 | identical | identical |
| MYC + MAX double knockdown (k562) | 4,930 | identical | identical |

Perturba sends the prompt without a literal `<bos>` and lets llama-server add it.

## Numerical stability

A plain `Q8_0` quant produced NaN logits after 20–30 generated tokens (deterministically, also
with flash attention off and with a full-size SWA cache). BF16 did not. Bisection by tensor
group: keeping `ffn_down` in BF16 removes the NaNs; embeddings, per-layer-embedding projections
and the output head made no difference. Shipped quant: `Q8_0` with `--tensor-type ffn_down=bf16`
(8.8 GB).

## Fidelity against Hugging Face transformers

Greedy decoding of the model card's Panobinostat/tahoe example, first 64 generated tokens,
reference = transformers 5.25 in float32 on CPU (`fidelity_check.py`):

| Runtime | Identical greedy prefix |
|---|---:|
| llama.cpp BF16 GGUF | 64 / 64 |
| llama.cpp Q8_0 (ffn_down BF16) | 47 / 64, then two adjacent genes swap rank |

## Decoder

The Rust `ExpressionDecoder` port matches the model card's PyTorch reference on real decoders
and control cells (`make_fixtures.py`, `cargo test --test decoder_golden`): maximum absolute
error 4.8e-7 over 1,920 decoded genes (f32 rounding).

## Throughput

Single stream: ~35–41 tokens/s. One prediction generates the model card's 8,192 tokens
(about 4,000 ranked genes), so ~4 minutes. Four parallel slots run concurrently on 20 GB.

## Native converter (CellGemma Workbench)

The app converts the safetensors to GGUF in Rust (`src-tauri/src/convert.rs`) using a recipe generated from the
reference file by `make_recipe.py`: 48 metadata keys in order (the four tokenizer arrays rebuilt from
`tokenizer.json` with the same token-type rules as the Python path), 666 tensors in file order with their target
types, and the reference SHA-256. Tensors are copied (BF16), widened (F32 norms) or quantised with ggml's
`quantize_row_q8_0_ref` rounding (Q8_0), and `rope_freqs` is synthesised (64 ones, 192 × 1e30).

| Check | Result |
|---|---|
| Header + metadata + tensor table (16.2 MB) | byte-identical (`cargo test convert::tests::header_matches_reference`) |
| Full file, 9,289,565,728 bytes | SHA-256 `e042cf80…84ec8`, identical to the llama.cpp-converted reference |
| Time (release build) | 18.5 s from the 15.6 GB shards |
| In-app one-click install on a clean library | identical SHA-256; self-test passed |

The Hugging Face download is pinned to revision `6212145e0131d3744171739ea5232afc6aaa7c76`, so the inputs — and
therefore the output hash — cannot change underneath the app.
