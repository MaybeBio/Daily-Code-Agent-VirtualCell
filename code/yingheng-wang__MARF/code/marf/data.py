"""Standalone HEST-1k spatial transcriptomics dataset, spatial cropping, and batch collation."""

from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import torch
from torch.utils.data import Dataset

from .config import DataConfig


@dataclass
class TissueSlide:
    """In-memory representation of a single whole-slide spatial transcriptomics sample."""

    name: str
    visual: torch.Tensor      # [N, D_img] float32
    coords: torch.Tensor      # [N, 2] float32 (centroid-centered)
    expression: torch.Tensor  # [N, G] float32
    gene_names: List[str]

    def __post_init__(self) -> None:
        if self.coords.numel() > 0:
            self.coords = self.coords - self.coords.mean(dim=0, keepdim=True)

    @property
    def num_spots(self) -> int:
        return int(self.visual.size(0))

    def subset(self, indices: np.ndarray | torch.Tensor) -> "TissueSlide":
        return TissueSlide(
            name=self.name,
            visual=self.visual[indices],
            coords=self.coords[indices],
            expression=self.expression[indices],
            gene_names=self.gene_names,
        )


@dataclass
class SlideBatch:
    """Padded mini-batch of whole-slide or cropped tissue samples."""

    visual: torch.Tensor      # [B, N_max, D_img]
    coords: torch.Tensor      # [B, N_max, 2]
    expression: torch.Tensor  # [B, N_max, G]
    spot_mask: torch.Tensor   # [B, N_max] bool

    def to(self, device: torch.device | str) -> "SlideBatch":
        return SlideBatch(
            visual=self.visual.to(device),
            coords=self.coords.to(device),
            expression=self.expression.to(device),
            spot_mask=self.spot_mask.to(device),
        )


class SpatialCropSampler:
    """Samples contiguous spatial sub-regions of a slide via k-NN around a random seed spot."""

    def __init__(self, schedule: str = "uniform", min_spots: int = 4):
        self.schedule = schedule
        self.min_spots = min_spots

    def _draw_fraction(self, rng: np.random.Generator) -> float:
        if self.schedule == "constant_1.0" or self.schedule == "full":
            return 1.0
        if self.schedule == "uniform":
            return float(rng.uniform(0.0, 1.0))
        if self.schedule.startswith("beta_"):
            _, a_str, b_str = self.schedule.split("_")
            return float(rng.beta(float(a_str), float(b_str)))
        if self.schedule.startswith("constant_"):
            return float(self.schedule.split("_", 1)[1])
        raise ValueError(f"Unsupported crop schedule '{self.schedule}'")

    def __call__(
        self,
        coords: np.ndarray,
        tree: Optional[cKDTree] = None,
        rng: Optional[np.random.Generator] = None,
    ) -> np.ndarray:
        num_spots = len(coords)
        if num_spots <= self.min_spots or self.schedule in {"constant_1.0", "full"}:
            return np.arange(num_spots, dtype=np.int64)

        gen = rng if rng is not None else np.random.default_rng()
        frac = self._draw_fraction(gen)
        target = min(num_spots, max(self.min_spots, int(round(num_spots * frac))))
        if target >= num_spots:
            return np.arange(num_spots, dtype=np.int64)

        kd = tree if tree is not None else cKDTree(coords)
        seed_idx = int(gen.integers(0, num_spots))
        _, nbrs = kd.query(coords[seed_idx], k=target)
        return np.asarray(nbrs, dtype=np.int64).reshape(-1)


def _normalize_expression_matrix(matrix: np.ndarray, method: str) -> np.ndarray:
    arr = np.asarray(matrix, dtype=np.float32)
    if method == "none" or method is None:
        return arr
    if method == "log1p":
        return np.log1p(np.maximum(arr, 0.0))
    if method == "cpm_log1p":
        totals = arr.sum(axis=1, keepdims=True)
        scaled = np.divide(arr, np.maximum(totals, 1e-8)) * 1e4
        return np.log1p(np.maximum(scaled, 0.0))
    raise ValueError(f"Unknown normalization method '{method}'. Expected 'log1p', 'cpm_log1p', or 'none'.")


def _decode_str_array(raw: np.ndarray) -> List[str]:
    flat = np.asarray(raw).reshape(-1)
    return [x.decode("utf-8") if isinstance(x, (bytes, np.bytes_)) else str(x) for x in flat]


def load_hest_slide(
    sample_id: str,
    cohort: str,
    data_cfg: DataConfig,
) -> TissueSlide:
    """Read a HEST-1k slide's precomputed patch embeddings, coordinates, and gene panel."""
    try:
        import h5py
        import anndata as ad
    except ImportError as exc:
        raise ImportError(
            "Loading HEST-1k slides requires 'h5py' and 'anndata'. "
            "Install dependencies with `pip install -r requirements.txt`."
        ) from exc

    embed_path = (
        Path(data_cfg.embed_root)
        / cohort
        / data_cfg.encoder
        / "fp32"
        / f"{sample_id}.h5"
    )
    adata_path = Path(data_cfg.source_root) / cohort / "adata" / f"{sample_id}.h5ad"
    gene_panel_path = Path(data_cfg.source_root) / cohort / data_cfg.gene_panel

    if not embed_path.is_file():
        raise FileNotFoundError(
            f"Embedding file not found: {embed_path}. "
            "Run scripts/extract_embeddings.py or see docs/DATA.md."
        )
    if not adata_path.is_file():
        raise FileNotFoundError(
            f"AnnData expression file not found: {adata_path}. "
            "Run scripts/download_data.py or see docs/DATA.md."
        )

    with h5py.File(embed_path, "r") as hf:
        barcode_key = "barcodes" if "barcodes" in hf else "barcode"
        barcodes = _decode_str_array(hf[barcode_key][:])
        coords = np.asarray(hf["coords"][:], dtype=np.float32)
        embeddings = np.asarray(hf["embeddings"][:], dtype=np.float32)

    with open(gene_panel_path, "r", encoding="utf-8") as fh:
        panel = json.load(fh)
    gene_names = list(panel["genes"] if isinstance(panel, dict) else panel)

    adata = ad.read_h5ad(adata_path)
    adata = adata[barcodes, gene_names]
    dense = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
    expr = _normalize_expression_matrix(dense, data_cfg.normalize)

    return TissueSlide(
        name=sample_id,
        visual=torch.from_numpy(embeddings),
        coords=torch.from_numpy(coords),
        expression=torch.from_numpy(expr),
        gene_names=gene_names,
    )


def discover_cohort_splits(
    source_root: str | Path,
    cohort: str,
) -> List[Tuple[int, List[str], List[str]]]:
    """Read official K-fold ``train_{k}.csv`` and ``test_{k}.csv`` splits for a cohort."""
    split_dir = Path(source_root) / cohort / "splits"
    if not split_dir.is_dir():
        raise FileNotFoundError(
            f"Split directory not found: {split_dir}. See docs/DATA.md for HEST-1k layout."
        )

    train_files = sorted(split_dir.glob("train_*.csv"), key=lambda p: int(p.stem.split("_")[1]))
    folds: List[Tuple[int, List[str], List[str]]] = []
    for train_csv in train_files:
        fold_idx = int(train_csv.stem.split("_")[1])
        test_csv = split_dir / f"test_{fold_idx}.csv"
        if not test_csv.is_file():
            raise FileNotFoundError(f"Missing matching test split file: {test_csv}")

        train_df = pd.read_csv(train_csv)
        test_df = pd.read_csv(test_csv)
        id_col = "sample_id" if "sample_id" in train_df.columns else train_df.columns[0]
        folds.append((fold_idx, train_df[id_col].astype(str).tolist(), test_df[id_col].astype(str).tolist()))
    return folds


class SlideCollectionDataset(Dataset):
    """Dataset over one or more :class:`TissueSlide` objects with optional spatial cropping."""

    def __init__(
        self,
        slides: Sequence[TissueSlide],
        crop_schedule: str = "uniform",
        crops_per_slide: int = 10,
    ):
        if not slides:
            raise ValueError("SlideCollectionDataset requires at least one TissueSlide.")
        self.slides = list(slides)
        self.crops_per_slide = max(1, int(crops_per_slide))
        self.sampler = SpatialCropSampler(schedule=crop_schedule)
        self._kdtrees = [cKDTree(s.coords.numpy()) for s in self.slides]

    @property
    def gene_names(self) -> List[str]:
        return self.slides[0].gene_names

    @property
    def name(self) -> str:
        return self.slides[0].name if len(self.slides) == 1 else f"{len(self.slides)}_slides"

    def __len__(self) -> int:
        return len(self.slides) * self.crops_per_slide

    def __getitem__(self, index: int) -> TissueSlide:
        slide_idx = index // self.crops_per_slide
        slide = self.slides[slide_idx]
        idx = self.sampler(slide.coords.numpy(), tree=self._kdtrees[slide_idx])
        return slide.subset(idx)


def collate_slides(slides: Sequence[TissueSlide]) -> SlideBatch:
    """Pad variable-length slides in a mini-batch and attach an explicit boolean spot mask."""
    batch_size = len(slides)
    max_spots = max(s.num_spots for s in slides)
    feat_dim = slides[0].visual.size(-1)
    num_genes = slides[0].expression.size(-1)

    visual = torch.zeros((batch_size, max_spots, feat_dim), dtype=torch.float32)
    coords = torch.zeros((batch_size, max_spots, 2), dtype=torch.float32)
    expression = torch.zeros((batch_size, max_spots, num_genes), dtype=torch.float32)
    spot_mask = torch.zeros((batch_size, max_spots), dtype=torch.bool)

    for b, slide in enumerate(slides):
        n = slide.num_spots
        visual[b, :n] = slide.visual
        coords[b, :n] = slide.coords
        expression[b, :n] = slide.expression
        spot_mask[b, :n] = True

    return SlideBatch(
        visual=visual,
        coords=coords,
        expression=expression,
        spot_mask=spot_mask,
    )
