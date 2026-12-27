"""Exact official wrapper for EmbeddingGemma for Biomedicine & EmbeddingGemma 2.

Implements:
- Selective modality loading (text-only 270M vs. text+vision 440M; audio omitted)
- Strict numerical precision (``bfloat16`` / ``float32`` only — never ``float16``)
- Exact mean-pooling over ``attention_mask`` (``include_prompt: true``) + ``float32`` L2 norm
- Exact Matryoshka (MRL) dimension truncation (768 -> 512 -> 256) with ``float32`` L2 re-norm
- Exact Google Section 5 single-cell RNA-seq serialization against ``canonical_genes.tsv``
- Exact ``EmbeddingGemma2Model`` vision image token expansion (no ``torchvision`` required)
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np

if TYPE_CHECKING:
    import torch

BIOMED_MODEL_ID = "google/embeddinggemma-biomed"
BASE_MODEL_ID = "google/embeddinggemma-2"

TASK_PROMPTS: dict[str, str] = {
    "SearchQuery": "task: search result | query: ",
    "QuestionAnswering": "task: question answering | query: ",
    "FactChecking": "task: fact checking | query: ",
    "Classification": "task: classification | query: ",
    "Clustering": "task: clustering | query: ",
    "SentenceSimilarity": "task: sentence similarity | query: ",
}


def format_query_text(query: str, prompt_name: str | None = "SearchQuery") -> str:
    """Format a query string using Google's exact EmbeddingGemma task prefix."""
    clean = query.strip()
    if prompt_name is None:
        return clean
    if prompt_name not in TASK_PROMPTS:
        raise ValueError(f"Unknown EmbeddingGemma task prompt_name: {prompt_name!r}")
    return f"{TASK_PROMPTS[prompt_name]}{clean}"


def format_document_text(title: str | None, text: str | None) -> str:
    """Format an indexed document as ``title: {title} | text: {content}`` per official spec."""
    t_clean = (title or "").strip() or "none"
    body = (text or "").strip()
    if not body:
        body = t_clean
    return f"title: {t_clean} | text: {body}"


def truncate_and_renormalize(embeddings: np.ndarray, dim: int) -> np.ndarray:
    """Slice 768-D embeddings to an MRL dimension and L2 re-normalize in ``float32``."""
    arr = np.asarray(embeddings, dtype=np.float32)
    if arr.ndim == 1:
        sliced = arr[:dim]
        norm = float(np.linalg.norm(sliced))
        return sliced / max(norm, 1e-12)
    if dim > arr.shape[-1]:
        raise ValueError(f"Requested MRL dim {dim} exceeds embedding dim {arr.shape[-1]}")
    sliced = np.ascontiguousarray(arr[..., :dim], dtype=np.float32)
    norms = np.linalg.norm(sliced, axis=-1, keepdims=True)
    return np.asarray(sliced / np.maximum(norms, 1e-12), dtype=np.float32)


def load_canonical_genes(tsv_path: Path | None = None) -> tuple[frozenset[str], dict[str, str]]:
    """Load the official 18,080 canonical HGNC protein-coding genes from ``canonical_genes.tsv``.

    Returns ``(canonical_symbol_set, upper_to_canonical_symbol)``.
    """
    if tsv_path is None:
        from huggingface_hub import hf_hub_download

        tsv_path = Path(hf_hub_download(BIOMED_MODEL_ID, "canonical_genes.tsv"))
    symbols: list[str] = []
    upper_map: dict[str, str] = {}
    with tsv_path.open("r", encoding="utf-8") as fh:
        header = fh.readline()
        if not header:
            raise ValueError(f"Empty canonical_genes.tsv: {tsv_path}")
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 2:
                continue
            sym = parts[1].strip()
            if not sym:
                continue
            symbols.append(sym)
            upper_map[sym.upper()] = sym
    return frozenset(symbols), upper_map


def serialize_single_cell_profile(
    gene_counts: Mapping[str, float] | Iterable[tuple[str, float]],
    canonical_upper_map: Mapping[str, str],
    *,
    max_genes: int = 2048,
) -> tuple[str, int]:
    """Serialize one cell's raw UMI counts into Google's exact Section 5 text format.

    1. Filters genes to canonical HGNC symbols (matching case-insensitively so uppercased mouse
       MGI symbols map 1-to-1 per Section 5) and sums duplicate rows if present.
    2. Applies ``norm10k`` + ``log1p`` over total canonical counts.
    3. Builds the 16-bin fixed-width histogram header (``bin=0.5``, values ``>= 7.5`` clamped to
       ``7.5``).
    4. Emits up to the top ``max_genes`` expressed genes grouped by 2-decimal rounded expression
       tiers in descending order (deterministic alphabetical tie-breaking inside each tier).

    Returns ``(serialized_string, n_canonical_expressed_genes)``.
    """
    items = gene_counts.items() if isinstance(gene_counts, Mapping) else gene_counts
    filtered: dict[str, float] = {}
    for raw_sym, val in items:
        if val <= 0.0:
            continue
        canon = canonical_upper_map.get(raw_sym.strip().upper())
        if canon is None:
            continue
        filtered[canon] = filtered.get(canon, 0.0) + float(val)

    n_expr = len(filtered)
    if n_expr == 0:
        return "Expressed genes: 0. Expression histogram (log1p, bin=0.5): . Genes: ", 0

    total = sum(filtered.values())
    scale = 10_000.0 / total
    log1p_vals: list[tuple[str, float]] = [
        (sym, math.log1p(cnt * scale)) for sym, cnt in filtered.items()
    ]

    # 16-bin fixed-width histogram over ALL canonical expressed genes (bin=0.5, clamped at 7.5)
    hist_counts: dict[float, int] = {}
    for _, v in log1p_vals:
        edge = min(7.5, math.floor(v / 0.5) * 0.5)
        hist_counts[edge] = hist_counts.get(edge, 0) + 1
    hist_str = " ".join(f"{edge:.1f}:{hist_counts[edge]}" for edge in sorted(hist_counts))

    # Top-max_genes in descending order (tie-break deterministically by canonical symbol)
    log1p_vals.sort(key=lambda kv: (-kv[1], kv[0]))
    top_vals = log1p_vals[:max_genes]

    tiers: dict[str, list[str]] = {}
    tier_order: list[str] = []
    for sym, v in top_vals:
        key = f"{v:.2f}"
        if key not in tiers:
            tiers[key] = []
            tier_order.append(key)
        tiers[key].append(sym)

    genes_str = "; ".join(f"{k}: {', '.join(tiers[k])}" for k in tier_order)
    serialized = (
        f"Expressed genes: {n_expr}. "
        f"Expression histogram (log1p, bin=0.5): {hist_str}. "
        f"Genes: {genes_str}"
    )
    return serialized, n_expr


def _resolve_device_and_dtype(
    device: str | None,
    dtype: torch.dtype | None,
) -> tuple[str, torch.dtype]:
    import torch

    # On CUDA, use bfloat16 on GPU. On macOS Apple Silicon, CPU AMX float32 + SDPA
    # outperforms PyTorch MPS across long abstracts, 6,400-token single cells, and
    # 2,520-patch multimodal images with zero MPS kernel stalls and exact fp32 precision.
    dev = ("cuda" if torch.cuda.is_available() else "cpu") if device is None else device

    if dtype is None:
        dt = torch.bfloat16 if (dev == "cuda" and torch.cuda.is_bf16_supported()) else torch.float32
    else:
        if dtype == torch.float16:
            raise ValueError("float16 is unsupported by EmbeddingGemma2; use bfloat16 or float32.")
        dt = dtype
    return dev, dt


class EmbeddingGemma2Encoder:
    """Thin, leak-free wrapper around Hugging Face ``EmbeddingGemma2Model``."""

    def __init__(
        self,
        model_id: str,
        *,
        include_vision: bool = False,
        device: str | None = None,
        dtype: torch.dtype | None = None,
        attn_implementation: str | None = None,
    ) -> None:
        import torch
        from transformers import AutoConfig, AutoImageProcessor, AutoModel, AutoTokenizer

        self.model_id = model_id
        self.include_vision = include_vision
        resolved_device = (
            "cpu"
            if (device is None and include_vision and not torch.cuda.is_available())
            else device
        )
        self.device, self.dtype = _resolve_device_and_dtype(resolved_device, dtype)
        self.attn_implementation = (
            attn_implementation
            if attn_implementation is not None
            else ("eager" if (self.device == "mps" and not include_vision) else "sdpa")
        )

        cfg = AutoConfig.from_pretrained(model_id)
        if not include_vision:
            cfg.vision_config = None
        cfg.audio_config = None
        self.config = cfg

        self.tokenizer = AutoTokenizer.from_pretrained(model_id)
        self.image_processor: Any = (
            AutoImageProcessor.from_pretrained(model_id) if include_vision else None  # type: ignore[no-untyped-call]
        )
        self.model = (
            AutoModel.from_pretrained(
                model_id,
                config=cfg,
                dtype=self.dtype,
                attn_implementation=self.attn_implementation,
            )
            .to(self.device)
            .eval()
        )
        probe = self.tokenizer("<|image|>", add_special_tokens=True)["input_ids"]
        self._append_eos = (
            self.tokenizer.eos_token_id is not None
            and len(probe) > 0
            and probe[-1] == self.tokenizer.eos_token_id
        )

    def close(self) -> None:
        """Release model weights and clear accelerator cache."""
        import torch

        del self.model
        if self.device == "mps":
            torch.mps.empty_cache()
        elif self.device == "cuda":
            torch.cuda.empty_cache()

    def encode_texts(
        self,
        texts: list[str],
        *,
        max_length: int = 2048,
        batch_size: int = 8,
        token_budget: int | None = None,
        show_progress_every: int = 0,
        checkpoint_path: Path | None = None,
        checkpoint_every: int = 1000,
    ) -> np.ndarray:
        """Encode texts with length-sorted dynamic micro-batching, float32 L2 norm, and resumable checkpoints."""
        import torch

        n = len(texts)
        if n == 0:
            return np.zeros((0, 768), dtype=np.float32)

        out = np.zeros((n, 768), dtype=np.float32)
        done_mask = np.zeros(n, dtype=bool)
        if checkpoint_path is not None and checkpoint_path.is_file():
            ck = np.load(checkpoint_path)
            if ck["out"].shape == (n, 768) and ck["done_mask"].shape == (n,):
                out[:] = ck["out"].astype(np.float32)
                done_mask[:] = ck["done_mask"].astype(bool)
                already = int(done_mask.sum())
                if already > 0:
                    print(
                        f"  [{self.model_id}] resumed {already}/{n} texts from {checkpoint_path.name}",
                        flush=True,
                    )

        pending = [i for i in range(n) if not done_mask[i]]
        # Sort pending items by character length to minimize padding waste
        order = sorted(pending, key=lambda i: len(texts[i]))

        since_ckpt = 0
        pos = 0
        total_pending = len(order)
        while pos < total_pending:
            if token_budget is not None:
                first_est = max(32, min(max_length, len(texts[order[pos]]) // 3))
                cur_bs = max(1, min(batch_size, token_budget // first_est))
            else:
                cur_bs = batch_size
            chunk_idx = order[pos : pos + cur_bs]
            chunk_texts = [texts[i] for i in chunk_idx]
            enc = self.tokenizer(
                chunk_texts,
                padding=True,
                truncation=True,
                max_length=max_length,
                return_tensors="pt",
            ).to(self.device)

            with torch.inference_mode():
                hidden = self.model(**enc).last_hidden_state
                mask = enc["attention_mask"].unsqueeze(-1).to(hidden.dtype)
                pooled = (hidden * mask).sum(dim=1) / mask.sum(dim=1).clamp(min=1e-9)
                normed = torch.nn.functional.normalize(pooled.float(), p=2, dim=-1)
                arr = normed.cpu().numpy()

            for k, orig_i in enumerate(chunk_idx):
                out[orig_i] = arr[k]
                done_mask[orig_i] = True

            pos += len(chunk_idx)
            since_ckpt += len(chunk_idx)
            done = int(done_mask.sum())
            if self.device == "mps" and (pos % 256 < cur_bs):
                torch.mps.empty_cache()
            if checkpoint_path is not None and (
                since_ckpt >= checkpoint_every or pos == total_pending
            ):
                checkpoint_path.parent.mkdir(parents=True, exist_ok=True)
                tmp = checkpoint_path.with_suffix(".tmp.npz")
                np.savez(tmp, out=out, done_mask=done_mask)
                tmp.replace(checkpoint_path)
                since_ckpt = 0
            if show_progress_every > 0 and (done % show_progress_every < cur_bs or done == n):
                print(
                    f"  [{self.model_id}] encoded {done}/{n} texts",
                    flush=True,
                )

        if np.isnan(out).any():
            raise RuntimeError(f"NaN detected in embeddings for {self.model_id}")
        return out

    def encode_images(self, image_paths: list[Path]) -> np.ndarray:
        """Encode 2D RGB scientific/medical images into the shared 768-D vector space."""
        import torch
        from PIL import Image

        if not self.include_vision or self.image_processor is None:
            raise RuntimeError("Encoder was initialized with include_vision=False.")
        n = len(image_paths)
        if n == 0:
            return np.zeros((0, 768), dtype=np.float32)

        out = np.zeros((n, 768), dtype=np.float32)
        bos = int(self.tokenizer.bos_token_id)
        boi = int(self.config.boi_token_id)
        img_tok = int(self.config.image_token_id)
        eoi = int(self.config.eoi_token_id)
        eos = int(self.tokenizer.eos_token_id) if self._append_eos else None

        for idx, path in enumerate(image_paths):
            with Image.open(path) as im:
                rgb = im.convert("RGB")
                img_out: dict[str, Any] = self.image_processor(images=rgb, return_tensors="pt")
            n_soft = int(img_out["num_soft_tokens_per_image"][0].item())
            ids = [bos, boi] + [img_tok] * n_soft + [eoi]
            if eos is not None:
                ids.append(eos)
            input_ids = torch.tensor([ids], dtype=torch.long, device=self.device)
            attn = torch.ones_like(input_ids)
            pixel_values = img_out["pixel_values"].to(self.device, dtype=self.dtype)
            image_position_ids = img_out["image_position_ids"].to(self.device)

            with torch.inference_mode():
                hidden = self.model(
                    input_ids=input_ids,
                    attention_mask=attn,
                    pixel_values=pixel_values,
                    image_position_ids=image_position_ids,
                ).last_hidden_state
                mask = attn.unsqueeze(-1).to(hidden.dtype)
                pooled = (hidden * mask).sum(dim=1) / mask.sum(dim=1).clamp(min=1e-9)
                normed = torch.nn.functional.normalize(pooled.float(), p=2, dim=-1)
                out[idx] = normed[0].cpu().numpy()

        if np.isnan(out).any():
            raise RuntimeError(f"NaN detected in image embeddings for {self.model_id}")
        return out
