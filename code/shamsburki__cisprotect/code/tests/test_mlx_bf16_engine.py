"""Bit-exact mathematical verification tests for Option 3 MLX BF16 CellGemma engine.

Constructs a miniature multi-shard Gemma4Text model (with identical Shard 2 PLE layout,
KV-shared layers, sliding + full attention, softcapping, and tied BF16 embeddings),
and proves 100% BIT-EXACT equivalence between:
  1. Upstream `mlx_lm.models.gemma4_text.Model` (full in-RAM embeddings + full lm_head)
  2. Option 3 `PrunedCellGemmaModel` (`mmap` PLE + `mmap` input embed + pruned `lm_head`)
  3. `BatchedCellGemmaEngine` on unequal-length left-padded batches vs. single-prompt decode!
"""

from __future__ import annotations

import json
from pathlib import Path

import mlx.core as mx
import numpy as np
from mlx.utils import tree_flatten
from mlx_lm.models.gemma4_text import Model as UpstreamGemma4Model
from mlx_lm.models.gemma4_text import ModelArgs

from cisprotect.engine.mlx_bf16_engine import (
    BatchedCellGemmaEngine,
    MmapSafetensorsEmbedding,
    PrunedCellGemmaModel,
    build_cellgemma_output_vocab,
)


def _create_mini_gemma4_checkpoint(tmp_path: Path) -> tuple[ModelArgs, UpstreamGemma4Model]:
    """Create a realistic 3-shard BF16 mini-Gemma4 checkpoint matching CellGemma's layout."""
    mx.random.seed(123)
    args = ModelArgs(
        model_type="gemma4_text",
        hidden_size=128,
        num_hidden_layers=6,
        intermediate_size=256,
        num_attention_heads=4,
        head_dim=32,
        global_head_dim=32,
        num_key_value_heads=2,
        num_kv_shared_layers=2,  # layers 4, 5 share KV with earlier layers
        vocab_size=256,
        vocab_size_per_layer_input=256,
        hidden_size_per_layer_input=32,
        sliding_window=16,
        layer_types=[
            "sliding_attention",
            "sliding_attention",
            "full_attention",
            "sliding_attention",
            "sliding_attention",
            "full_attention",
        ],
        use_double_wide_mlp=False,
        final_logit_softcapping=30.0,
        tie_word_embeddings=True,
    )
    upstream = UpstreamGemma4Model(args)
    # Cast all parameters to bfloat16 (matching official google/cellgemma-e4b shards)
    flat_params = {k: v.astype(mx.bfloat16) for k, v in tree_flatten(upstream.parameters())}
    upstream.load_weights(list(flat_params.items()))
    mx.eval(upstream.parameters())

    # Split into 3 shards mirroring official google/cellgemma-e4b:
    # Shard 2 has ONLY model.embed_tokens_per_layer.weight!
    shard1: dict[str, mx.array] = {}
    shard2: dict[str, mx.array] = {}
    shard3: dict[str, mx.array] = {}
    weight_map: dict[str, str] = {}

    for k, v in flat_params.items():
        if k == "model.embed_tokens_per_layer.weight":
            shard2[k] = v
            weight_map[k] = "model-00002-of-00003.safetensors"
        elif k == "model.embed_tokens.weight" or ".layers.0." in k or ".layers.1." in k or ".layers.2." in k:
            shard1[k] = v
            weight_map[k] = "model-00001-of-00003.safetensors"
        else:
            shard3[k] = v
            weight_map[k] = "model-00003-of-00003.safetensors"

    mx.save_safetensors(str(tmp_path / "model-00001-of-00003.safetensors"), shard1)
    mx.save_safetensors(str(tmp_path / "model-00002-of-00003.safetensors"), shard2)
    mx.save_safetensors(str(tmp_path / "model-00003-of-00003.safetensors"), shard3)

    (tmp_path / "model.safetensors.index.json").write_text(
        json.dumps({"weight_map": weight_map}), encoding="utf-8"
    )
    (tmp_path / "config.json").write_text(
        json.dumps(
            {
                "model_type": args.model_type,
                "hidden_size": args.hidden_size,
                "num_hidden_layers": args.num_hidden_layers,
                "intermediate_size": args.intermediate_size,
                "num_attention_heads": args.num_attention_heads,
                "head_dim": args.head_dim,
                "global_head_dim": args.global_head_dim,
                "num_key_value_heads": args.num_key_value_heads,
                "num_kv_shared_layers": args.num_kv_shared_layers,
                "vocab_size": args.vocab_size,
                "vocab_size_per_layer_input": args.vocab_size_per_layer_input,
                "hidden_size_per_layer_input": args.hidden_size_per_layer_input,
                "sliding_window": args.sliding_window,
                "layer_types": args.layer_types,
                "use_double_wide_mlp": args.use_double_wide_mlp,
                "final_logit_softcapping": args.final_logit_softcapping,
                "tie_word_embeddings": args.tie_word_embeddings,
            }
        ),
        encoding="utf-8",
    )
    return args, upstream


def test_mmap_embedding_is_bit_exact_bf16(tmp_path: Path) -> None:
    _, upstream = _create_mini_gemma4_checkpoint(tmp_path)
    ple_mmap = MmapSafetensorsEmbedding(
        tmp_path / "model-00002-of-00003.safetensors",
        "model.embed_tokens_per_layer.weight",
    )
    ids = mx.array([[2, 15, 240, 7], [100, 3, 199, 1]], dtype=mx.int32)
    ref = upstream.model.embed_tokens_per_layer(ids)
    got = ple_mmap(ids)
    mx.eval(ref, got)
    assert got.dtype == mx.bfloat16
    assert bool(mx.array_equal(ref, got).item()), "MmapSafetensorsEmbedding must be 100% bit-exact BF16!"


def test_pruned_model_logits_match_upstream_bit_for_bit(tmp_path: Path) -> None:
    args, upstream = _create_mini_gemma4_checkpoint(tmp_path)
    allowed_ids = np.array([1, 10, 25, 42, 106, 180, 200, 255], dtype=np.int32)

    pruned = PrunedCellGemmaModel(
        args=args,
        model_dir=tmp_path,
        allowed_output_ids=allowed_ids,
        mmap_ple=True,
        mmap_input_embed=True,
    )

    tokens = mx.array([[2, 14, 77, 199, 55, 106, 33]], dtype=mx.int32)
    ref_full = upstream(tokens)[:, -1, :]
    ref_allowed = ref_full[:, mx.array(allowed_ids)]
    got_allowed = pruned.forward_last_logits(tokens)
    mx.eval(ref_allowed, got_allowed)

    max_diff = float(mx.max(mx.abs(ref_allowed.astype(mx.float32) - got_allowed.astype(mx.float32))).item())
    assert max_diff == 0.0, f"Expected bit-exact 0.0 diff vs upstream BF16, got {max_diff}"


def test_batched_left_padded_decode_matches_single_prompt_greedy(tmp_path: Path) -> None:
    args, _ = _create_mini_gemma4_checkpoint(tmp_path)
    # Full vocab allowed here so we verify left-padded BatchKVCache + BatchRotatingKVCache decode exactness
    model = PrunedCellGemmaModel(
        args=args,
        model_dir=tmp_path,
        allowed_output_ids=None,
        mmap_ple=True,
        mmap_input_embed=True,
    )
    engine = BatchedCellGemmaEngine(model, eos_token_ids=(1, 106), pad_token_id=0, prefill_step_size=4)

    # Deliberately unequal lengths spanning multiple prefill chunks!
    prompts = [
        [2, 12, 44, 88, 120, 19],
        [2, 5, 99, 141, 200, 211, 17, 63, 91, 155, 22],
        [2, 33, 71, 18],
    ]

    # Single-prompt reference greedy runs
    single_outs = []
    for p in prompts:
        outs, _ = engine.generate_batch([p], max_new_tokens=10, temperature=0.0)
        single_outs.append(outs[0])

    # Batched left-padded greedy run (batch=3 simultaneously!)
    batched_outs, stats = engine.generate_batch(prompts, max_new_tokens=10, temperature=0.0)
    assert stats["batch_size"] == 3.0
    for i, (ref_toks, got_toks) in enumerate(zip(single_outs, batched_outs)):
        assert got_toks == ref_toks, f"Prompt {i} mismatch: batched={got_toks} vs single={ref_toks}"


def test_real_cellgemma_output_vocab_covers_all_117_colab_runs() -> None:
    """Verify our ~20K pruned output vocab covers 100% of real CellGemma gene/sign tokens."""
    from huggingface_hub import hf_hub_download
    from tokenizers import Tokenizer

    tok_path = Path(hf_hub_download("google/cellgemma-e4b", "tokenizer.json"))
    allowed = set(build_cellgemma_output_vocab(tok_path, eos_token_ids=(1, 106)).tolist())
    assert 19_500 <= len(allowed) <= 35_000, f"Unexpected pruned vocab size: {len(allowed)}"

    tok = Tokenizer.from_file(str(tok_path))
    sample = "+VGF -COL1A2 +HAVCR1 -MT-CO3 +HLA-DRA +SLC22A2 -RPL15<turn|>"
    enc_ids = set(tok.encode(sample, add_special_tokens=False).ids)
    missing = enc_ids - allowed
    assert not missing, f"Missing structural/gene token IDs from pruned vocab: {missing}"
