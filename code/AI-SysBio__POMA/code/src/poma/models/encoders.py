"""Biological foundation model (`SELFormer`, `ESM2`) and LLM (`Qwen3`, `RoBERTa`) feature extractors
with multi-process CPU sharding and global length-sorted batching for zero-padding-waste throughput."""

from __future__ import annotations

import multiprocessing as mp
import os
from typing import Iterable

import numpy as np
import torch
from transformers import AutoModel, AutoModelForMaskedLM, AutoTokenizer


def _worker_embed_shard(args: tuple[list[str], str, int, int, int]) -> np.ndarray:
    """Worker entrypoint executing on dedicated CPU threads without OpenMP cross-socket contention."""
    shard_seqs, model_name, batch_size, max_length, threads_per_worker = args
    os.environ["OMP_NUM_THREADS"] = str(threads_per_worker)
    os.environ["MKL_NUM_THREADS"] = str(threads_per_worker)
    os.environ["TOKENIZERS_PARALLELISM"] = "false"
    torch.set_num_threads(threads_per_worker)

    is_antiberty = "antiberty" in model_name.lower()
    tok_kwargs = {"do_lower_case": False} if is_antiberty else {}
    tokenizer = AutoTokenizer.from_pretrained(model_name, local_files_only=True, **tok_kwargs)
    model = AutoModel.from_pretrained(model_name, local_files_only=True, dtype=torch.float32).eval()

    outputs: list[np.ndarray] = []
    with torch.inference_mode():
        for start in range(0, len(shard_seqs), batch_size):
            batch = shard_seqs[start : start + batch_size]
            enc = tokenizer(
                batch,
                padding=True,
                truncation=True,
                max_length=max_length,
                return_tensors="pt",
            )
            hidden = model(**enc).last_hidden_state
            mask = enc["attention_mask"].unsqueeze(-1).to(hidden.dtype)
            mean_pool = (hidden * mask).sum(dim=1) / torch.clamp(mask.sum(dim=1), min=1.0)
            cls_pool = hidden[:, 0, :]
            pooled = torch.cat([cls_pool, mean_pool], dim=-1)
            outputs.append(pooled.numpy().astype(np.float32))

    return np.concatenate(outputs, axis=0)


@torch.no_grad()
def extract_masked_lm_embeddings(
    sequences: list[str],
    model_name: str,
    batch_size: int = 128,
    max_length: int = 256,
    device: str = "cpu",
    num_threads: int = 16,
    num_workers: int = 8,
) -> np.ndarray:
    """Extract attention-masked CLS + mean pooled hidden states `(N, 2 * D)` from a BioFM (`SELFormer` / `ESM2`).

    Automatically length-sorts sequences to minimize padding overhead and shards across
    `num_workers` independent processes when running on multi-core CPU for >= 1,024 sequences.
    """
    if not sequences:
        raise ValueError("Cannot extract embeddings from empty sequence list.")
    is_antiberty = "antiberty" in model_name.lower()
    if is_antiberty and sequences and " " not in sequences[0]:
        sequences = [" ".join(list(s.upper())) for s in sequences]
    tok_kwargs = {"do_lower_case": False} if is_antiberty else {}

    # Warm local HF cache in main process before spawning workers with local_files_only=True
    _ = AutoTokenizer.from_pretrained(model_name, **tok_kwargs)
    _ = AutoModel.from_pretrained(model_name, dtype=torch.float32)

    order = np.argsort([len(s) for s in sequences])
    inv_order = np.empty_like(order)
    inv_order[order] = np.arange(len(sequences))
    sorted_seqs = [sequences[i] for i in order]

    if device == "cpu" and num_workers > 1 and len(sequences) >= 1024:
        # Interleave length-sorted sequences across workers so every worker gets balanced lengths!
        shards = [sorted_seqs[w::num_workers] for w in range(num_workers)]
        threads_per_w = max(1, (os.cpu_count() or 32) // (num_workers * 2))
        ctx = mp.get_context("spawn")
        with ctx.Pool(processes=num_workers) as pool:
            shard_outs = pool.map(
                _worker_embed_shard,
                [(sh, model_name, batch_size, max_length, threads_per_w) for sh in shards],
            )
        emb_sorted = np.empty((len(sequences), shard_outs[0].shape[1]), dtype=np.float32)
        for w, out_w in enumerate(shard_outs):
            emb_sorted[w::num_workers] = out_w
        return emb_sorted[inv_order]

    if device == "cpu" and num_threads > 0:
        torch.set_num_threads(num_threads)

    tokenizer = AutoTokenizer.from_pretrained(model_name, **tok_kwargs)
    model = AutoModel.from_pretrained(model_name, dtype=torch.float32).to(device).eval()

    outputs: list[np.ndarray] = []
    with torch.inference_mode():
        for start in range(0, len(sorted_seqs), batch_size):
            batch = sorted_seqs[start : start + batch_size]
            enc = tokenizer(
                batch,
                padding=True,
                truncation=True,
                max_length=max_length,
                return_tensors="pt",
            ).to(device)
            hidden = model(**enc).last_hidden_state
            mask = enc["attention_mask"].unsqueeze(-1).to(hidden.dtype)
            mean_pool = (hidden * mask).sum(dim=1) / torch.clamp(mask.sum(dim=1), min=1.0)
            cls_pool = hidden[:, 0, :]
            pooled = torch.cat([cls_pool, mean_pool], dim=-1)
            outputs.append(pooled.cpu().to(torch.float32).numpy())

    emb_sorted = np.concatenate(outputs, axis=0)
    return emb_sorted[inv_order]


@torch.no_grad()
def extract_llm_prompt_embeddings(
    prompts: list[str],
    model_name: str = "Qwen/Qwen3-0.6B",
    batch_size: int = 32,
    max_length: int = 256,
    device: str = "cpu",
) -> np.ndarray:
    """Extract last-token + mean pooled prompt contextualization states from `Qwen3` (or `roberta-base`)."""
    tokenizer = AutoTokenizer.from_pretrained(model_name)
    if tokenizer.pad_token is None:
        tokenizer.pad_token = tokenizer.eos_token
    model = AutoModel.from_pretrained(model_name, dtype=torch.float32).to(device).eval()

    outputs: list[np.ndarray] = []
    with torch.inference_mode():
        for start in range(0, len(prompts), batch_size):
            batch = prompts[start : start + batch_size]
            enc = tokenizer(
                batch,
                padding=True,
                truncation=True,
                max_length=max_length,
                return_tensors="pt",
            ).to(device)
            hidden = model(**enc).last_hidden_state
            attn = enc["attention_mask"]
            lengths = torch.clamp(attn.sum(dim=1) - 1, min=0)
            batch_idx = torch.arange(hidden.shape[0], device=device)
            last_tok = hidden[batch_idx, lengths, :]
            mask_f = attn.unsqueeze(-1).to(hidden.dtype)
            mean_tok = (hidden * mask_f).sum(dim=1) / torch.clamp(mask_f.sum(dim=1), min=1.0)
            pooled = 0.5 * (last_tok + mean_tok)
            outputs.append(pooled.cpu().to(torch.float32).numpy())

    return np.concatenate(outputs, axis=0)


@torch.no_grad()
def sample_mlm_mutations(
    seed_sequence: str,
    mutable_char_indices: Iterable[int] | None,
    model: AutoModelForMaskedLM,
    tokenizer: AutoTokenizer,
    num_candidates: int = 64,
    mutations_per_candidate: int = 2,
    temperature: float = 1.0,
    device: str = "cpu",
    rng_seed: int = 42,
) -> list[str]:
    """Propose plausible discrete edits via masked-token conditional likelihoods (`ESM2` / `SELFormer`)."""
    rng = np.random.default_rng(rng_seed)
    enc = tokenizer(seed_sequence, return_tensors="pt", add_special_tokens=True).to(device)
    input_ids = enc["input_ids"][0]
    seq_len = input_ids.shape[0]
    mask_id = tokenizer.mask_token_id
    if mask_id is None:
        raise ValueError("Tokenizer must define mask_token_id for MLM candidate proposal.")

    valid_positions = list(range(1, seq_len - 1))
    if mutable_char_indices is not None:
        allowed = {i + 1 for i in mutable_char_indices if 1 <= i + 1 < seq_len - 1}
        if allowed:
            valid_positions = sorted(allowed)

    candidates: list[str] = []
    k_mut = min(mutations_per_candidate, len(valid_positions))
    if k_mut == 0:
        return [seed_sequence]

    batch_masked = input_ids.unsqueeze(0).repeat(num_candidates, 1)
    chosen_pos_list: list[np.ndarray] = []
    for b in range(num_candidates):
        pos = rng.choice(valid_positions, size=k_mut, replace=False)
        batch_masked[b, pos] = mask_id
        chosen_pos_list.append(pos)

    with torch.inference_mode():
        logits = model(input_ids=batch_masked).logits / max(temperature, 1e-3)
        probs = torch.softmax(logits, dim=-1)

    for b in range(num_candidates):
        new_ids = input_ids.clone()
        for p in chosen_pos_list[b]:
            sampled_tok = int(torch.multinomial(probs[b, p], num_samples=1).item())
            new_ids[p] = sampled_tok
        decoded = tokenizer.decode(new_ids[1:-1], skip_special_tokens=True).replace(" ", "")
        candidates.append(decoded)

    return list(dict.fromkeys(candidates))
