"""Extract standardized scGPT features and calibrated B0 probabilities for hPancreas."""

from __future__ import annotations

import argparse
from collections.abc import Iterator, Mapping
from dataclasses import dataclass
from importlib import import_module
import json
from pathlib import Path
from typing import Any

import numpy as np
import torch
from torch import nn

from evalkit.datasets.hpancreas import CLASSES
from evalkit.glm_prompt_embeds import file_sha256

SEEN_CLASSES = tuple(label for label in CLASSES if label != "MHC class II")
SEED = 42
MAX_TOKENS = 33
NORM_BLOCK = 8192
PREPROCESSING = {
    "matrix": "X, no additional normalization",
    "vocabulary": "scGPT whole-human",
    "bins": 51,
    "ties": "seeded scGPT quantile digitization, stable gene-column order for sorting",
    "sequence": "[CLS] followed by at most 1199 positive in-vocabulary genes ranked by descending expression",
}


class GeneEncoder(nn.Module):
    """Gene token embedding and layer normalization matching scGPT whole-human."""

    def __init__(self, num_embeddings: int, embedding_dim: int, padding_idx: int | None = None) -> None:
        super().__init__()
        self.embedding = nn.Embedding(num_embeddings, embedding_dim, padding_idx=padding_idx)
        self.enc_norm = nn.LayerNorm(embedding_dim)

    def forward(self, tokens: torch.Tensor) -> torch.Tensor:
        return self.enc_norm(self.embedding(tokens))


class ContinuousValueEncoder(nn.Module):
    """MLP encoder for binned gene expression levels matching scGPT whole-human."""

    def __init__(self, d_model: int, dropout: float = 0.1, max_value: float = 512.0) -> None:
        super().__init__()
        self.max_value = max_value
        self.dropout = nn.Dropout(p=dropout)
        self.linear1 = nn.Linear(1, d_model)
        self.activation = nn.ReLU()
        self.linear2 = nn.Linear(d_model, d_model)
        self.norm = nn.LayerNorm(d_model)

    def forward(self, values: torch.Tensor) -> torch.Tensor:
        x = values.clamp(max=self.max_value).unsqueeze(-1)
        x = self.activation(self.linear1(x))
        x = self.linear2(x)
        return self.dropout(self.norm(x))


class ScGptReadout(nn.Module):
    """Pure-PyTorch reimplementation of the B0 scGPT cell-type readout model."""

    def __init__(self, spec: Mapping[str, Any], vocab: Mapping[str, int], dropout: float = 0.1) -> None:
        super().__init__()
        dim = int(spec["embsize"])
        self.pad = int(vocab[str(spec["pad_token"])])
        self.encoder = GeneEncoder(len(vocab), dim, padding_idx=self.pad)
        self.value_encoder = ContinuousValueEncoder(dim, dropout=dropout)
        layer = nn.TransformerEncoderLayer(
            d_model=dim,
            nhead=int(spec["nheads"]),
            dim_feedforward=int(spec["d_hid"]),
            dropout=dropout,
            batch_first=True,
        )
        self.transformer_encoder = nn.TransformerEncoder(layer, num_layers=int(spec["nlayers"]))
        self.transformer_encoder.use_nested_tensor = False
        self.head = nn.Sequential(
            nn.LayerNorm(dim * 2),
            nn.Linear(dim * 2, dim),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(dim, len(SEEN_CLASSES)),
        )

    def forward(self, tokens: torch.Tensor, values: torch.Tensor, padded: bool) -> tuple[torch.Tensor, torch.Tensor]:
        padding = tokens.eq(self.pad)
        states = self.transformer_encoder(
            self.encoder(tokens) + self.value_encoder(values),
            src_key_padding_mask=padding if padded else None,
        )
        valid = ~padding[:, 1:]
        pooled = (states[:, 1:].float() * valid.unsqueeze(-1)).sum(dim=1) / valid.sum(dim=1, keepdim=True).clamp_min(1)
        logits = self.head(torch.cat((states[:, 0], pooled), dim=-1))
        return logits, states


@dataclass
class TokenizedCells:
    ids: np.ndarray
    tokens: torch.Tensor
    values: torch.Tensor
    lengths: np.ndarray

    def batch(self, rows: np.ndarray) -> tuple[torch.Tensor, torch.Tensor, bool]:
        lengths = self.lengths[rows]
        width = min(self.tokens.shape[1], (int(lengths.max()) + 7) // 8 * 8)
        indices = torch.as_tensor(rows, device=self.tokens.device)
        return self.tokens[indices, :width], self.values[indices, :width], bool(lengths.min() < width)


def load_encoder_assets(encoder_dir: Path) -> tuple[dict[str, Any], dict[str, int], dict[str, Any]]:
    """Load `args.json`, `vocab.json`, and `standardization.json` from the B0 encoder directory."""
    spec = json.loads((encoder_dir / "args.json").read_text(encoding="utf-8"))
    vocab = json.loads((encoder_dir / "vocab.json").read_text(encoding="utf-8"))
    for token in ("<pad>", "<cls>", "<eoc>"):
        vocab.setdefault(token, len(vocab))
    std_meta = json.loads((encoder_dir / "standardization.json").read_text(encoding="utf-8"))
    return spec, vocab, std_meta


def bin_expression(values: np.ndarray, rng: np.random.Generator, n_bins: int) -> np.ndarray:
    """Seeded quantile digitization matching scGPT expression binning."""
    edges = np.quantile(values, np.linspace(0, 1, n_bins - 1))
    left = np.searchsorted(edges, values, side="left")
    right = np.searchsorted(edges, values, side="right")
    return np.ceil(right + rng.random(len(values)) * (left - right))


def _iter_x_batches(x_node: Any, n_cells: int, n_genes: int, batch_size: int = 256) -> Iterator[tuple[int, np.ndarray]]:
    if hasattr(x_node, "__contains__") and not hasattr(x_node, "ndim") and "indptr" in x_node:
        indptr = x_node["indptr"]
        indices = x_node["indices"]
        data = x_node["data"]
        for start in range(0, n_cells, batch_size):
            stop = min(start + batch_size, n_cells)
            ptrs = indptr[start : stop + 1]
            base = int(ptrs[0])
            end_ptr = int(ptrs[-1])
            chunk_idx = indices[base:end_ptr]
            chunk_data = data[base:end_ptr]
            dense = np.zeros((stop - start, n_genes), dtype=np.float32)
            for row_i in range(stop - start):
                s, e = int(ptrs[row_i]) - base, int(ptrs[row_i + 1]) - base
                if e > s:
                    dense[row_i, chunk_idx[s:e]] = chunk_data[s:e]
            yield start, dense
        return

    for start in range(0, n_cells, batch_size):
        stop = min(start + batch_size, n_cells)
        yield start, np.asarray(x_node[start:stop], dtype=np.float32)


def tokenize_h5ad(
    path: Path, vocab: Mapping[str, int], spec: Mapping[str, Any], device: torch.device
) -> TokenizedCells:
    """Read `.h5ad` expression counts and build ranked `[CLS] + gene` token tensors."""
    try:
        h5py = import_module("h5py")
    except ModuleNotFoundError as exc:
        if exc.name != "h5py":
            raise
        raise RuntimeError(
            "hPancreas feature extraction requires h5py. "
            "Install with `pip install 'scipkit[bio]'` or use `uv run --with h5py`."
        ) from exc

    rng = np.random.default_rng(SEED)
    max_seq_len = int(spec["max_seq_len"])
    n_bins = int(spec["n_bins"])
    with h5py.File(path, "r") as source:
        obs, var = source["obs"], source["var"]
        ids = np.asarray(obs[obs.attrs["_index"]].asstr()[:], dtype=str)
        var_names = var[var.attrs["_index"]].asstr()[:]
        raw_gene_ids = np.array([vocab.get(str(name), -1) for name in var_names], dtype=np.int64)
        known = raw_gene_ids >= 0
        gene_ids = raw_gene_ids[known]

        tokens = np.full((len(ids), max_seq_len), int(vocab[str(spec["pad_token"])]), dtype=np.int64)
        values = np.full(tokens.shape, float(spec["pad_value"]), dtype=np.float32)
        tokens[:, 0], values[:, 0] = int(vocab["<cls>"]), 0.0
        lengths = np.ones(len(ids), dtype=np.int64)

        for start, dense in _iter_x_batches(source["X"], len(ids), len(var_names)):
            for offset, cell in enumerate(dense[:, known]):
                row_idx = start + offset
                nz = np.flatnonzero(cell > 0)
                if nz.size == 0:
                    continue
                expressed = cell[nz]
                bins = bin_expression(expressed, rng, n_bins)
                top = np.argsort(-expressed, kind="stable")[: max_seq_len - 1]
                end = len(top) + 1
                tokens[row_idx, 1:end] = gene_ids[nz[top]]
                values[row_idx, 1:end] = bins[top]
                lengths[row_idx] = end

    return TokenizedCells(
        ids=ids,
        tokens=torch.from_numpy(tokens).to(device),
        values=torch.from_numpy(values).to(device),
        lengths=lengths,
    )


@torch.inference_mode()
def extract_features(
    h5ad_path: Path,
    encoder_dir: Path,
    out_dir: Path,
    *,
    device: str = "cpu",
    batch_size: int = 64,
) -> Path:
    """Run B0 scGPT readout extraction, standardize to float16, and save a feature directory."""
    torch.backends.mha.set_fastpath_enabled(False)
    torch_device = torch.device(device)
    spec, vocab, std_meta = load_encoder_assets(encoder_dir)
    dropout = float(spec.get("dropout", 0.2))
    model = ScGptReadout(spec, vocab, dropout=dropout).to(torch_device)
    checkpoint = encoder_dir / "readout.pt"
    state_dict = torch.load(checkpoint, map_location=torch_device, weights_only=True)
    model.load_state_dict(state_dict, strict=True)
    model.eval()

    cells = tokenize_h5ad(h5ad_path, vocab, spec, torch_device)
    lengths = np.minimum(cells.lengths, MAX_TOKENS)
    offsets = np.concatenate(([0], lengths.cumsum())).astype(np.int64)
    width = int(spec["embsize"])
    std_stats = std_meta["standardization"]
    mean = np.asarray(std_stats["mean"], dtype=np.float64)
    scale = np.asarray(std_stats["scale"], dtype=np.float64)
    temperature = float(std_meta["temperature"])

    out_dir.mkdir(parents=True, exist_ok=True)
    nodes = np.lib.format.open_memmap(
        out_dir / "nodes.npy", mode="w+", dtype=np.float16, shape=(int(offsets[-1]), width)
    )
    all_logits: list[torch.Tensor] = []

    use_autocast = torch_device.type == "cuda"
    for start in range(0, len(cells.ids), batch_size):
        stop = min(start + batch_size, len(cells.ids))
        tokens_b, values_b, padded = cells.batch(np.arange(start, stop))
        with torch.autocast("cuda", dtype=torch.bfloat16, enabled=use_autocast):
            logits, states = model(tokens_b, values_b, padded)
        raw_rows = states[:, :MAX_TOKENS].float().cpu().numpy()
        valid = np.arange(raw_rows.shape[1]) < lengths[start:stop, None]
        standardized = ((raw_rows[valid] - mean) / scale).astype(np.float16)
        if not np.isfinite(standardized).all():
            raise ValueError(f"Non-finite standardized states at cell {start}")
        nodes[offsets[start] : offsets[stop]] = standardized
        all_logits.append(logits.float().cpu())

    nodes.flush()
    logits_cat = torch.cat(all_logits, dim=0)
    side = (logits_cat / temperature).softmax(dim=-1).numpy().astype(np.float32)

    np.save(out_dir / "offsets.npy", offsets)
    np.save(out_dir / "side.npy", side)
    np.save(out_dir / "ids.npy", cells.ids)

    encoder_sha = file_sha256(checkpoint)
    metadata = {
        "source_sha256": file_sha256(h5ad_path),
        "encoder_sha256": encoder_sha,
        "side_classes": list(SEEN_CLASSES),
        "temperature": temperature,
        "rows": int(len(cells.ids)),
        "feature_dim": width,
        "node_shape": [int(offsets[-1]), width],
        "dtype": "float16",
        "encoder": "fine-tuned scGPT whole-human",
        "side_shape": list(side.shape),
        "max_tokens": MAX_TOKENS,
        "preprocessing": std_meta.get("preprocessing", PREPROCESSING),
        "standardization": std_stats,
    }
    (out_dir / "features.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    return out_dir


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--h5ad", type=Path, required=True, help="input AnnData file such as demo_test.h5ad")
    parser.add_argument(
        "--encoder-dir",
        type=Path,
        required=True,
        help="directory containing readout.pt, args.json, vocab.json, and standardization.json",
    )
    parser.add_argument("--out", type=Path, required=True, help="output feature directory")
    parser.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    parser.add_argument("--batch", type=int, default=64)
    return parser


def main() -> None:
    args = build_parser().parse_args()
    extract_features(args.h5ad, args.encoder_dir, args.out, device=args.device, batch_size=args.batch)


if __name__ == "__main__":
    main()
