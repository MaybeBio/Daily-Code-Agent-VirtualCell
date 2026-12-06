"""Option 3: Bit-Exact Full BF16 CellGemma Engine for 16 GB Apple Silicon (MLX).

Key optimizations (100% mathematically bit-exact over valid Stage 1 outputs):
1. Zero-RAM NVMe `mmap` Per-Layer Embedding (PLE):
   Streams `model.embed_tokens_per_layer.weight` (6.07 GB in Shard 2) directly from disk
   via `np.memmap` (uint16 -> mx.bfloat16 view), reading only ~21 KB per decode token.
2. Zero-RAM NVMe `mmap` Input Embedding + Gene-Only Pruned `lm_head`:
   Streams `model.embed_tokens.weight` (1.44 GB in Shard 1) on input lookup and keeps ONLY
   the ~20,350 valid Stage-1 output token rows (all ~19,881 protein-coding gene symbols,
   `+`, `-`, `▁+`, `▁-`, whitespace, ASCII gene fallback chars, `<eos>`, `<turn|>`) in
   Metal GPU RAM (~104 MB instead of 1.44 GB) — cutting active BF16 weights from
   15.46 GB -> ~8.05 GB and shrinking the `lm_head` matmul by ~13.8x!
3. Last-Token Logit Slicing + Chunked Left-Padded Batched Decode (`batch=8`):
   Computes `lm_head` ONLY on the final hidden state (`h[:, -1:, :]`), uses Gemma 4's
   native `BatchKVCache` + `BatchRotatingKVCache(512)` across only the 24 non-KV-shared
   layers (<30 MB KV cache per prompt), and reads transformer weights ONCE per batch step.
"""

from __future__ import annotations

import gc
import json
import mmap
import struct
import time
from pathlib import Path
from typing import Any, Sequence

import mlx.core as mx
import mlx.nn as nn
import numpy as np
from mlx_lm.models.cache import BatchKVCache, BatchRotatingKVCache, KVCache, RotatingKVCache
from mlx_lm.models.gemma4_text import Model as UpstreamGemma4Model
from mlx_lm.models.gemma4_text import ModelArgs, logit_softcap
from mlx.utils import tree_unflatten


def _read_safetensors_tensor_meta(shard_path: Path, tensor_name: str) -> tuple[int, tuple[int, ...], str]:
    """Read byte offset, shape, and dtype of a single tensor from a safetensors header."""
    with shard_path.open("rb") as fh:
        header_len = struct.unpack("<Q", fh.read(8))[0]
        header = json.loads(fh.read(header_len).decode("utf-8"))
    if tensor_name not in header:
        raise KeyError(f"Tensor '{tensor_name}' not found in {shard_path}")
    info = header[tensor_name]
    data_start = 8 + header_len + int(info["data_offsets"][0])
    shape = tuple(int(d) for d in info["shape"])
    dtype = str(info["dtype"])
    return data_start, shape, dtype


class MmapSafetensorsEmbedding(nn.Module):
    """Zero-GPU-RAM NVMe `mmap` embedding layer for raw BF16 safetensors weights.

    Reads only the requested rows from OS-cached `np.memmap` as raw uint16 bit patterns
    and reinterprets them as bit-exact `mx.bfloat16` arrays on Apple Silicon Metal GPU.
    """

    def __init__(self, shard_path: Path | str, tensor_name: str) -> None:
        super().__init__()
        self.shard_path = Path(shard_path)
        self.tensor_name = tensor_name
        data_offset, shape, dtype = _read_safetensors_tensor_meta(self.shard_path, tensor_name)
        if dtype != "BF16":
            raise ValueError(f"Expected BF16 tensor for {tensor_name}, got {dtype}")
        if len(shape) != 2:
            raise ValueError(f"Expected 2D embedding matrix for {tensor_name}, got shape {shape}")
        self.vocab_size, self.embed_dim = shape
        self._mmap = np.memmap(
            self.shard_path,
            dtype=np.uint16,
            mode="r",
            offset=data_offset,
            shape=shape,
        )
        # Advise macOS VM to disable aggressive sequential read-ahead on the 6 GB PLE shard,
        # preventing page-cache bloat from pushing wired Metal GPU buffers into swap on 16 GB Macs.
        if hasattr(self._mmap, "_mmap") and self._mmap._mmap is not None and hasattr(mmap, "MADV_RANDOM"):
            try:
                self._mmap._mmap.madvise(mmap.MADV_RANDOM)
            except OSError:
                pass

    def gather_numpy_bf16(self, ids_np: np.ndarray) -> mx.array:
        """Zero-sync gather directly from CPU int64 token IDs into Metal `mx.bfloat16`."""
        raw_u16 = np.ascontiguousarray(self._mmap[ids_np])
        return mx.array(raw_u16).view(mx.bfloat16)

    def __call__(self, input_ids: mx.array) -> mx.array:
        ids_np = np.asarray(input_ids, dtype=np.int64)
        return self.gather_numpy_bf16(ids_np)

    def slice_rows_bf16(self, token_ids: Sequence[int] | np.ndarray) -> mx.array:
        """Materialize a compact subset of rows into Metal GPU RAM as bit-exact `mx.bfloat16`."""
        idx = np.asarray(token_ids, dtype=np.int64)
        raw_u16 = np.ascontiguousarray(self._mmap[idx])
        return mx.array(raw_u16).view(mx.bfloat16)


def build_cellgemma_output_vocab(
    tokenizer_json_path: Path | str,
    eos_token_ids: Sequence[int] = (1, 106),
    include_ascii_fallback: bool = True,
) -> np.ndarray:
    """Build the sorted array of valid Stage-1 output token IDs (~20,350 tokens out of 282,240).

    Includes:
    - All gene-native added tokens (excluding `<unused_extra_*>` and `<pad>`)
    - EOS / turn stop tokens (`<eos>`, `<turn|>`)
    - Exact sign/whitespace tokens (`+`, `-`, `▁+`, `▁-`, `▁`, ` `, `\\n`)
    - Optional single-character ASCII uppercase/digit/hyphen tokens for any non-vocab gene symbol
    """
    raw = json.loads(Path(tokenizer_json_path).read_text(encoding="utf-8"))
    allowed: set[int] = {int(tid) for tid in eos_token_ids}

    # 1. All added tokens (gene symbols + control tokens, skipping unused padding slots)
    for item in raw.get("added_tokens", []):
        tid = int(item["id"])
        content = str(item.get("content", ""))
        if content.startswith("<unused") or content == "<pad>":
            continue
        allowed.add(tid)

    # 2. Structural sign/separator tokens + optional compact gene-spelling tokens from base vocab
    vocab: dict[str, int] = raw.get("model", {}).get("vocab", {})
    structural = {"+", "-", "\u2581+", "\u2581-", "\u2581", " ", "\n", "\t", "▁", "+ ", "- "}
    for tok_str in structural:
        if tok_str in vocab:
            allowed.add(int(vocab[tok_str]))

    if include_ascii_fallback:
        valid_chars = set("ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789+-_\u2581")
        for tok_str, tid in vocab.items():
            # Include short pure uppercase/alphanumeric gene-fragment tokens (length 1-3)
            if 1 <= len(tok_str) <= 3 and all(ch in valid_chars for ch in tok_str):
                allowed.add(int(tid))

    return np.array(sorted(allowed), dtype=np.int32)


class PrunedCellGemmaModel(nn.Module):
    """Memory-lean, bit-exact BF16 Gemma4Text model with `mmap` PLE + pruned `lm_head`.

    Active Metal GPU weight footprint for `google/cellgemma-e4b`: ~8.05 GB (down from 15.46 GB).
    """

    def __init__(
        self,
        args: ModelArgs,
        model_dir: Path | str,
        allowed_output_ids: Sequence[int] | np.ndarray | None = None,
        mmap_ple: bool = True,
        mmap_input_embed: bool = True,
    ) -> None:
        super().__init__()
        self.args = args
        self.model_dir = Path(model_dir)
        self.final_logit_softcapping = args.final_logit_softcapping

        # Instantiate upstream architecture shell, then immediately free placeholder embedding tensors
        upstream = UpstreamGemma4Model(args)
        self.model = upstream.model
        self._sanitize_fn = upstream.sanitize

        # Discover exact shard locations from model.safetensors.index.json (or single-file fallback)
        index_path = self.model_dir / "model.safetensors.index.json"
        if index_path.exists():
            weight_map: dict[str, str] = json.loads(index_path.read_text(encoding="utf-8"))["weight_map"]
        else:
            single = self.model_dir / "model.safetensors"
            with single.open("rb") as fh:
                hlen = struct.unpack("<Q", fh.read(8))[0]
                hdr = json.loads(fh.read(hlen).decode("utf-8"))
            weight_map = {k: "model.safetensors" for k in hdr if k != "__metadata__"}

        embed_shard = self.model_dir / weight_map["model.embed_tokens.weight"]
        ple_key = "model.embed_tokens_per_layer.weight"
        ple_shard = (self.model_dir / weight_map[ple_key]) if ple_key in weight_map else None

        # Set up pruned (or full) output head matrix directly from embed_tokens shard
        embed_mmap = MmapSafetensorsEmbedding(embed_shard, "model.embed_tokens.weight")
        if allowed_output_ids is not None:
            self.allowed_ids_np = np.asarray(allowed_output_ids, dtype=np.int32)
            self.allowed_ids_mx = mx.array(self.allowed_ids_np)
            self.lm_head_weight = embed_mmap.slice_rows_bf16(self.allowed_ids_np)
            self.is_pruned = True
        else:
            self.allowed_ids_np = np.arange(args.vocab_size, dtype=np.int32)
            self.allowed_ids_mx = mx.array(self.allowed_ids_np)
            self.lm_head_weight = embed_mmap.slice_rows_bf16(self.allowed_ids_np)
            self.is_pruned = False

        # Replace massive embedding tables with zero-RAM NVMe mmap layers BEFORE loading shards
        skip_keys: set[str] = set()
        if mmap_input_embed:
            self.model.embed_tokens = embed_mmap
            skip_keys.add("model.embed_tokens.weight")
        if mmap_ple and ple_shard is not None and self.model.embed_tokens_per_layer is not None:
            self.model.embed_tokens_per_layer = MmapSafetensorsEmbedding(ple_shard, ple_key)
            skip_keys.add(ple_key)

        # Load remaining transformer weights shard-by-shard to keep peak load RAM < 9.5 GB
        shards_needed: dict[str, list[str]] = {}
        for k, shard_name in weight_map.items():
            if k in skip_keys:
                continue
            shards_needed.setdefault(shard_name, []).append(k)

        loaded_weights: dict[str, mx.array] = {}
        for shard_name, keys in sorted(shards_needed.items()):
            shard_path = self.model_dir / shard_name
            raw_shard = mx.load(str(shard_path))
            keep_set = set(keys)
            filtered = {k: v for k, v in raw_shard.items() if k in keep_set}
            del raw_shard
            sanitized = self._sanitize_fn(filtered)
            loaded_weights.update(sanitized)
            del filtered
            mx.eval(loaded_weights)
            mx.clear_cache()
            gc.collect()

        # Strip leading "model." prefix because self.model is Gemma4TextModel
        model_weights = {
            (k[len("model.") :] if k.startswith("model.") else k): v
            for k, v in loaded_weights.items()
        }
        del loaded_weights
        self.model.update(tree_unflatten(list(model_weights.items())))
        del model_weights
        mx.eval(self.model.parameters(), self.lm_head_weight)
        mx.clear_cache()
        gc.collect()

    def make_batch_cache(self, left_padding: Sequence[int]) -> list[Any]:
        """Construct exact Gemma 4 KV caches (lean KVCache for batch=1; BatchKVCache for batch>1)."""
        first_kv_shared = self.args.num_hidden_layers - self.args.num_kv_shared_layers
        pad_list = [int(p) for p in left_padding]
        use_single = len(pad_list) == 1 and pad_list[0] == 0
        caches: list[Any] = []
        for i in range(first_kv_shared):
            if self.args.layer_types[i] == "full_attention":
                caches.append(KVCache() if use_single else BatchKVCache(pad_list))
            else:
                caches.append(
                    RotatingKVCache(max_size=self.args.sliding_window, keep=0)
                    if use_single
                    else BatchRotatingKVCache(
                        max_size=self.args.sliding_window,
                        left_padding=pad_list,
                    )
                )
        return caches

    def pre_gather_embeddings(
        self,
        ids_np: np.ndarray,
    ) -> tuple[mx.array, mx.array | None]:
        """Gather both input embeddings and raw scaled PLE tensors on CPU BEFORE Metal launch.

        Eliminates mid-graph GPU->CPU synchronization stalls during batched decode!
        """
        idx = np.asarray(ids_np, dtype=np.int64)
        if isinstance(self.model.embed_tokens, MmapSafetensorsEmbedding):
            emb = self.model.embed_tokens.gather_numpy_bf16(idx)
        else:
            emb = self.model.embed_tokens(mx.array(idx, dtype=mx.int32))

        ple = None
        if self.model.hidden_size_per_layer_input and self.model.embed_tokens_per_layer is not None:
            if isinstance(self.model.embed_tokens_per_layer, MmapSafetensorsEmbedding):
                raw_ple = self.model.embed_tokens_per_layer.gather_numpy_bf16(idx)
            else:
                raw_ple = self.model.embed_tokens_per_layer(mx.array(idx, dtype=mx.int32))
            raw_ple = raw_ple * self.model.embed_tokens_per_layer_scale
            ple = mx.unflatten(
                raw_ple,
                -1,
                (self.args.num_hidden_layers, self.model.hidden_size_per_layer_input),
            )
        return emb, ple

    def forward_last_logits(
        self,
        inputs: mx.array | None = None,
        cache: list[Any] | None = None,
        input_embeddings: mx.array | None = None,
        per_layer_inputs: mx.array | None = None,
    ) -> mx.array:
        """Run exact Gemma 4 forward pass and project ONLY the final token to pruned logits."""
        h = self.model(
            inputs=inputs,
            cache=cache,
            input_embeddings=input_embeddings,
            per_layer_inputs=per_layer_inputs,
        )
        h_last = h[:, -1, :]  # [B, hidden_size] — avoids projecting prefill history!
        logits = h_last @ self.lm_head_weight.T  # [B, V_pruned] in exact bf16
        if self.final_logit_softcapping is not None:
            logits = logit_softcap(self.final_logit_softcapping, logits)
        return logits

    @classmethod
    def from_pretrained(
        cls,
        model_dir: Path | str,
        prune_vocab: bool = True,
        eos_token_ids: Sequence[int] = (1, 106),
        mmap_ple: bool = True,
        mmap_input_embed: bool = True,
    ) -> "PrunedCellGemmaModel":
        """Load local `google/cellgemma-e4b` directory into the Option 3 engine."""
        model_path = Path(model_dir)
        cfg = json.loads((model_path / "config.json").read_text(encoding="utf-8"))
        # Map per_layer_config global head_dim if present
        if "global_head_dim" not in cfg and isinstance(cfg.get("per_layer_config"), dict):
            for v in cfg["per_layer_config"].values():
                if isinstance(v, dict) and "head_dim" in v:
                    cfg["global_head_dim"] = int(v["head_dim"])
                    break
        args = ModelArgs.from_dict(cfg)
        allowed_ids = None
        if prune_vocab:
            tok_json = model_path / "tokenizer.json"
            if not tok_json.exists():
                raise FileNotFoundError(f"tokenizer.json not found in {model_path}")
            allowed_ids = build_cellgemma_output_vocab(tok_json, eos_token_ids=eos_token_ids)
        return cls(
            args=args,
            model_dir=model_path,
            allowed_output_ids=allowed_ids,
            mmap_ple=mmap_ple,
            mmap_input_embed=mmap_input_embed,
        )


class BatchedCellGemmaEngine:
    """High-throughput batched prefill + decode driver for `PrunedCellGemmaModel` on Apple Silicon."""

    def __init__(
        self,
        model: PrunedCellGemmaModel,
        eos_token_ids: Sequence[int] = (1, 106),
        pad_token_id: int = 0,
        prefill_step_size: int = 512,
    ) -> None:
        self.model = model
        self.eos_set = {int(t) for t in eos_token_ids}
        self.pad_token_id = int(pad_token_id)
        self.prefill_step_size = int(prefill_step_size)

    def _sample_local_indices(self, logits: mx.array, temperature: float) -> mx.array:
        """Sample local vocabulary indices [B] from pruned logits [B, V_pruned]."""
        if temperature <= 0.0:
            return mx.argmax(logits, axis=-1)
        scaled = logits.astype(mx.float32) / float(temperature)
        return mx.random.categorical(scaled)

    def generate_batch(
        self,
        prompt_token_batches: Sequence[Sequence[int]],
        max_new_tokens: int = 768,
        temperature: float = 0.7,
        seed: int | None = None,
    ) -> tuple[list[list[int]], dict[str, float]]:
        """Run left-padded chunked prefill + batched decode for `B` prompts simultaneously.

        Returns:
            generated_token_lists: list of generated full-vocab token ID lists (excluding EOS)
            stats: timing, throughput (prefill tok/s, decode eff. tok/s), and peak GPU GB
        """
        if seed is not None:
            mx.random.seed(seed)

        B = len(prompt_token_batches)
        if B == 0:
            return [], {}

        lengths = [len(p) for p in prompt_token_batches]
        max_len = max(lengths)
        left_padding = [max_len - l for l in lengths]

        padded = np.full((B, max_len), self.pad_token_id, dtype=np.int32)
        for i, p in enumerate(prompt_token_batches):
            padded[i, left_padding[i] :] = np.asarray(p, dtype=np.int32)

        cache = self.model.make_batch_cache(left_padding)

        # 1. Chunked prefill (pre-gathers embeddings cleanly per chunk; skips lm_head until final chunk)
        t_prefill_start = time.perf_counter()
        pos = 0
        logits = None
        while pos < max_len:
            end = min(pos + self.prefill_step_size, max_len)
            chunk_np = padded[:, pos:end]
            emb_chunk, ple_chunk = self.model.pre_gather_embeddings(chunk_np)
            if end < max_len:
                h_chunk = self.model.model(
                    inputs=None,
                    cache=cache,
                    input_embeddings=emb_chunk,
                    per_layer_inputs=ple_chunk,
                )
                mx.eval(h_chunk, [c.state for c in cache])
            else:
                logits = self.model.forward_last_logits(
                    inputs=None,
                    cache=cache,
                    input_embeddings=emb_chunk,
                    per_layer_inputs=ple_chunk,
                )
                mx.eval(logits, [c.state for c in cache])
            pos = end
        t_prefill = time.perf_counter() - t_prefill_start

        assert logits is not None
        generated: list[list[int]] = [[] for _ in range(B)]
        active_orig_idx = list(range(B))  # maps current compact batch slot -> original prompt index
        total_gen_tokens = 0

        # 2. Batched autoregressive decode with dynamic batch compaction + zero-sync pre-gather
        t_decode_start = time.perf_counter()
        for step in range(max_new_tokens):
            local_idx = self._sample_local_indices(logits, temperature)
            next_ids = self.model.allowed_ids_mx[local_idx]
            mx.eval(next_ids)
            next_list = next_ids.tolist()

            keep_slots: list[int] = []
            keep_tokens: list[int] = []
            for slot, tid in enumerate(next_list):
                tid_int = int(tid)
                orig_i = active_orig_idx[slot]
                if tid_int not in self.eos_set:
                    generated[orig_i].append(tid_int)
                    total_gen_tokens += 1
                    keep_slots.append(slot)
                    keep_tokens.append(tid_int)

            if not keep_slots or step == max_new_tokens - 1:
                break

            # Dynamically compact KV caches whenever any sequence finishes (eliminates straggler waste!)
            if len(keep_slots) < len(active_orig_idx):
                keep_mx = mx.array(keep_slots, dtype=mx.int32)
                for c in cache:
                    c.filter(keep_mx)
                active_orig_idx = [active_orig_idx[s] for s in keep_slots]

            # Pre-gather next step's embeddings + PLE on CPU in one shot -> pure Metal forward pass!
            step_np = np.array(keep_tokens, dtype=np.int64)[:, None]
            emb_step, ple_step = self.model.pre_gather_embeddings(step_np)
            logits = self.model.forward_last_logits(
                inputs=None,
                cache=cache,
                input_embeddings=emb_step,
                per_layer_inputs=ple_step,
            )
            mx.eval(logits)

        t_decode = time.perf_counter() - t_decode_start
        peak_gb = mx.get_peak_memory() / (1024**3)
        mx.clear_cache()

        total_prompt_tokens = sum(lengths)
        stats = {
            "batch_size": float(B),
            "total_prompt_tokens": float(total_prompt_tokens),
            "total_gen_tokens": float(total_gen_tokens),
            "prefill_sec": round(t_prefill, 3),
            "decode_sec": round(t_decode, 3),
            "total_sec": round(t_prefill + t_decode, 3),
            "prefill_tok_per_sec": round(total_prompt_tokens / max(t_prefill, 1e-6), 1),
            "decode_eff_tok_per_sec": round(total_gen_tokens / max(t_decode, 1e-6), 1),
            "overall_eff_tok_per_sec": round(total_gen_tokens / max(t_prefill + t_decode, 1e-6), 1),
            "peak_metal_gb": round(peak_gb, 2),
        }
        return generated, stats
