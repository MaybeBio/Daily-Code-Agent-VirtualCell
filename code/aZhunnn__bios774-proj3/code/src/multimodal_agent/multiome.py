"""Sparse loader and preprocessing contracts for 10x Genomics Multiome PBMC.

The adapter accepts Cell Ranger-style matrix directories, Matrix Market files,
SciPy sparse NPZ files, and optional 10x HDF5 files. Matrices are represented
as cells-by-features CSR matrices and are never densified during loading or
preprocessing.
"""

from __future__ import annotations

import csv
import gzip
import json
import random
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np
from scipy import sparse
from scipy.io import mmread
from sklearn.decomposition import TruncatedSVD

from .contracts import DatasetBundle


@dataclass(frozen=True)
class MultiomeConfig:
    root: Path
    rna_path: Path | None = None
    atac_path: Path | None = None
    rna_barcodes: Path | None = None
    atac_barcodes: Path | None = None
    rna_features: Path | None = None
    atac_features: Path | None = None
    labels_path: Path | None = None
    seed: int = 2026
    max_cells: int | None = None
    max_rna_features: int | None = 2000
    max_atac_features: int | None = 5000
    min_rna_features_per_cell: int = 0
    min_atac_features_per_cell: int = 0
    validation_fraction: float = 0.1
    test_fraction: float = 0.1
    lsi_components: int = 16
    latent_dim: int = 16


@dataclass(frozen=True)
class SparseMatrixData:
    matrix: sparse.csr_matrix
    barcodes: tuple[str, ...]
    features: tuple[str, ...]
    modality: str
    source: str


@dataclass(frozen=True)
class MultiomeData:
    rna: SparseMatrixData
    atac: SparseMatrixData
    labels: dict[str, str]
    splits: dict[str, tuple[int, ...]]
    schema: dict[str, object]
    dropped_barcodes: tuple[str, ...] = ()


def _open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8") if path.suffix == ".gz" else path.open(encoding="utf-8")


def _lines(path: Path) -> tuple[str, ...]:
    with _open_text(path) as handle:
        return tuple(line.strip().split("\t")[0] for line in handle if line.strip())


def _find(directory: Path, names: Iterable[str]) -> Path | None:
    return next((directory / name for name in names if (directory / name).exists()), None)


def _sidecars(path: Path, barcode_path: Path | None, feature_path: Path | None) -> tuple[Path, Path]:
    directory = path if path.is_dir() else path.parent
    barcodes = barcode_path or _find(directory, ("barcodes.tsv.gz", "barcodes.tsv", "barcodes.csv"))
    features = feature_path or _find(directory, ("features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv", "features.csv"))
    if barcodes is None or features is None:
        raise FileNotFoundError(f"Could not find barcode/features sidecars for {path}.")
    return barcodes, features


def _read_features(path: Path) -> tuple[str, ...]:
    values: list[str] = []
    with _open_text(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            values.append(fields[1] if len(fields) > 1 else fields[0])
    return tuple(values)


def _load_h5(path: Path, modality: str) -> tuple[sparse.csr_matrix, tuple[str, ...], tuple[str, ...]]:
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("Reading 10x .h5 requires optional dependency h5py; use Matrix Market or NPZ for a lightweight run.") from exc
    with h5py.File(path, "r") as handle:
        group = handle["matrix"] if "matrix" in handle else handle
        data = np.asarray(group["data"])
        indices = np.asarray(group["indices"])
        indptr = np.asarray(group["indptr"])
        shape = tuple(int(value) for value in np.asarray(group["shape"]))
        matrix = sparse.csc_matrix((data, indices, indptr), shape=shape)
        barcodes = tuple(item.decode() if isinstance(item, bytes) else str(item) for item in group["barcodes"][...])
        features_group = group.get("features")
        if features_group is None:
            features = tuple(str(index) for index in range(matrix.shape[1]))
        else:
            key = "name" if "name" in features_group else "id"
            raw_features = np.asarray(features_group[key])
            feature_types = np.asarray(features_group.get("feature_type", []))
            if feature_types.size:
                decoded_types = np.asarray([
                    item.decode() if isinstance(item, bytes) else str(item)
                    for item in feature_types
                ])
                wanted = "Gene Expression" if modality == "scrna" else "Peaks"
                mask = decoded_types == wanted
                if not mask.any():
                    raise ValueError(f"10x HDF5 file has no {wanted!r} features for modality {modality!r}.")
                matrix = matrix[mask]
                raw_features = raw_features[mask]
            features = tuple(item.decode() if isinstance(item, bytes) else str(item) for item in raw_features)
        return matrix.T.tocsr(), barcodes, features


def load_sparse_matrix(path: Path, modality: str, *, barcode_path: Path | None = None, feature_path: Path | None = None, orientation: str = "auto") -> SparseMatrixData:
    path = Path(path)
    if path.is_dir():
        matrix_path = _find(path, ("matrix.mtx.gz", "matrix.mtx", "matrix.npz"))
        if matrix_path is None:
            raise FileNotFoundError(f"No matrix.mtx(.gz) or matrix.npz found in {path}.")
        barcode_path, feature_path = _sidecars(path, barcode_path, feature_path)
        path = matrix_path
    from_h5 = False
    if path.suffix == ".npz":
        matrix = sparse.load_npz(path).tocsr()
        if barcode_path is None or feature_path is None:
            barcode_path, feature_path = _sidecars(path, barcode_path, feature_path)
        barcodes, features = _lines(barcode_path), _read_features(feature_path)
    elif path.suffix in {".h5", ".hdf5"}:
        matrix, barcodes, features = _load_h5(path, modality)
        from_h5 = True
    elif path.suffix in {".mtx", ".gz"} or path.name.endswith(".mtx.gz"):
        matrix = sparse.csr_matrix(mmread(path))
        if barcode_path is None or feature_path is None:
            barcode_path, feature_path = _sidecars(path, barcode_path, feature_path)
        barcodes, features = _lines(barcode_path), _read_features(feature_path)
    else:
        raise ValueError(f"Unsupported sparse matrix format: {path}")
    if from_h5:
        orientation = "cells_by_features"
    elif orientation == "auto":
        if matrix.shape == (len(barcodes), len(features)):
            orientation = "cells_by_features"
        elif matrix.shape == (len(features), len(barcodes)):
            orientation = "features_by_cells"
        else:
            raise ValueError(f"{modality} matrix shape {matrix.shape} is incompatible with barcode/feature lengths {len(barcodes)}/{len(features)}.")
    if orientation == "features_by_cells":
        matrix = matrix.T.tocsr()
    elif orientation != "cells_by_features":
        raise ValueError("orientation must be features_by_cells or cells_by_features")
    if matrix.shape != (len(barcodes), len(features)):
        raise ValueError(f"{modality} matrix shape {matrix.shape} does not match {len(barcodes)} barcodes and {len(features)} features.")
    return SparseMatrixData(matrix, tuple(barcodes), tuple(features), modality, str(path))


def _resolve_paths(config: MultiomeConfig) -> tuple[Path, Path]:
    root = Path(config.root)
    # 10x filtered_feature_bc_matrix.h5 files can contain both Gene
    # Expression and Peaks feature types.  Passing that single file is a
    # supported input form; _load_h5 selects the modality-specific rows.
    if root.is_file() and root.suffix in {".h5", ".hdf5"} and config.rna_path is None and config.atac_path is None:
        return root, root
    rna = config.rna_path or next((candidate for candidate in (root / "filtered_feature_bc_matrix.h5", root / "rna", root / "filtered_feature_bc_matrix") if candidate.exists()), None)
    atac = config.atac_path or next((candidate for candidate in (root / "filtered_peak_bc_matrix.h5", root / "atac", root / "filtered_peak_bc_matrix") if candidate.exists()), None)
    if rna is None or atac is None:
        raise FileNotFoundError("Expected RNA and ATAC paths. Pass --rna-path and --atac-path or provide root/rna and root/atac inputs.")
    return Path(rna), Path(atac)


def _labels(path: Path | None) -> dict[str, str]:
    if path is None or not path.exists():
        return {}
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        barcode = next((field for field in fields if field.lower() in {"barcode", "cell", "cell_id", "cell_barcode"}), fields[0] if fields else "barcode")
        label = next((field for field in fields if field.lower() in {"label", "cell_type", "celltype", "cluster"}), fields[1] if len(fields) > 1 else "label")
        return {str(row[barcode]): str(row[label]) for row in reader if row.get(barcode) and row.get(label)}


def _select_features(data: SparseMatrixData, max_features: int | None, min_cells: int = 1) -> SparseMatrixData:
    matrix = data.matrix
    keep = np.asarray((matrix > 0).sum(axis=0)).ravel() >= min_cells
    if max_features is not None and keep.sum() > max_features:
        variance = np.asarray(matrix.multiply(matrix).mean(axis=0) - np.square(matrix.mean(axis=0))).ravel()
        candidates = np.flatnonzero(keep)
        keep_indices = candidates[np.argsort(variance[candidates])[-max_features:]]
        keep = np.zeros(matrix.shape[1], dtype=bool); keep[keep_indices] = True
    return SparseMatrixData(matrix[:, keep].tocsr(), data.barcodes, tuple(feature for feature, flag in zip(data.features, keep) if flag), data.modality, data.source)


def _align(rna: SparseMatrixData, atac: SparseMatrixData) -> tuple[SparseMatrixData, SparseMatrixData, tuple[str, ...]]:
    rna_positions = {barcode: index for index, barcode in enumerate(rna.barcodes)}
    atac_positions = {barcode: index for index, barcode in enumerate(atac.barcodes)}
    shared = tuple(barcode for barcode in rna.barcodes if barcode in atac_positions)
    if not shared:
        raise ValueError("RNA and ATAC have no shared cell barcodes.")
    rna_indices = [rna_positions[barcode] for barcode in shared]
    atac_indices = [atac_positions[barcode] for barcode in shared]
    dropped = tuple(sorted((set(rna.barcodes) | set(atac.barcodes)) - set(shared)))
    return SparseMatrixData(rna.matrix[rna_indices], shared, rna.features, rna.modality, rna.source), SparseMatrixData(atac.matrix[atac_indices], shared, atac.features, atac.modality, atac.source), dropped


def _filter_cells(rna: SparseMatrixData, atac: SparseMatrixData, min_rna: int, min_atac: int) -> tuple[SparseMatrixData, SparseMatrixData, tuple[str, ...]]:
    keep_rna = np.asarray((rna.matrix > 0).sum(axis=1)).ravel() >= min_rna
    keep_atac = np.asarray((atac.matrix > 0).sum(axis=1)).ravel() >= min_atac
    keep = keep_rna & keep_atac
    dropped = tuple(barcode for barcode, flag in zip(rna.barcodes, keep) if not flag)
    return (
        SparseMatrixData(rna.matrix[keep].tocsr(), tuple(barcode for barcode, flag in zip(rna.barcodes, keep) if flag), rna.features, rna.modality, rna.source),
        SparseMatrixData(atac.matrix[keep].tocsr(), tuple(barcode for barcode, flag in zip(atac.barcodes, keep) if flag), atac.features, atac.modality, atac.source),
        dropped,
    )


def _split(n: int, seed: int, validation_fraction: float, test_fraction: float) -> dict[str, tuple[int, ...]]:
    indices = list(range(n)); random.Random(seed).shuffle(indices)
    n_test = max(1, int(n * test_fraction)) if n >= 3 and test_fraction > 0 else 0
    n_valid = max(1, int(n * validation_fraction)) if n - n_test >= 2 and validation_fraction > 0 else 0
    return {"test": tuple(indices[:n_test]), "valid": tuple(indices[n_test:n_test + n_valid]), "train": tuple(indices[n_test + n_valid:])}


def load_multiome(config: MultiomeConfig) -> MultiomeData:
    rna_path, atac_path = _resolve_paths(config)
    rna = load_sparse_matrix(rna_path, "scrna", barcode_path=config.rna_barcodes, feature_path=config.rna_features)
    atac = load_sparse_matrix(atac_path, "scatac", barcode_path=config.atac_barcodes, feature_path=config.atac_features)
    rna, atac, dropped = _align(rna, atac)
    rna, atac, qc_dropped = _filter_cells(rna, atac, config.min_rna_features_per_cell, config.min_atac_features_per_cell)
    dropped = tuple(dropped) + tuple(qc_dropped)
    if config.max_cells is not None and len(rna.barcodes) > config.max_cells:
        selected = sorted(random.Random(config.seed).sample(range(len(rna.barcodes)), config.max_cells))
        rna = SparseMatrixData(rna.matrix[selected], tuple(rna.barcodes[index] for index in selected), rna.features, rna.modality, rna.source)
        atac = SparseMatrixData(atac.matrix[selected], rna.barcodes, atac.features, atac.modality, atac.source)
    labels = _labels(config.labels_path)
    return MultiomeData(rna, atac, labels, _split(len(rna.barcodes), config.seed, config.validation_fraction, config.test_fraction), {"dataset": "10x_multiome_pbmc", "rna_source": rna.source, "atac_source": atac.source, "rna_shape": rna.matrix.shape, "atac_shape": atac.matrix.shape, "max_rna_features": config.max_rna_features, "max_atac_features": config.max_atac_features, "n_paired_cells": len(rna.barcodes), "n_dropped_barcodes": len(dropped), "labels_available": bool(labels)}, dropped)


def multiome_bundle(data: MultiomeData, objective: str = "joint embedding") -> DatasetBundle:
    return DatasetBundle(
        modalities={
            "rna": {"type": "scrna", "format": "sparse", "sample_ids": list(data.rna.barcodes), "n_samples": len(data.rna.barcodes), "n_features": data.rna.matrix.shape[1], "sparse": True, "nonnegative": True},
            "atac": {"type": "scatac", "format": "sparse", "sample_ids": list(data.atac.barcodes), "n_samples": len(data.atac.barcodes), "n_features": data.atac.matrix.shape[1], "sparse": True, "nonnegative": True},
        },
        objective=objective,
        labels=data.labels,
        expected_modalities=("scrna", "scatac"),
    )


@dataclass
class MultiomePreprocessor:
    lsi_components: int = 16
    max_rna_features: int | None = None
    max_atac_features: int | None = None
    atac_min_cells: int = 1
    rna_features: np.ndarray | None = None
    atac_features: np.ndarray | None = None
    atac_idf: np.ndarray | None = None
    rna_svd: TruncatedSVD | None = None
    atac_svd: TruncatedSVD | None = None

    def fit(self, data: MultiomeData, train_indices: tuple[int, ...]) -> "MultiomePreprocessor":
        train_rna = data.rna.matrix[list(train_indices)]
        train_atac = data.atac.matrix[list(train_indices)]
        self.rna_features = self._feature_mask(train_rna, self.max_rna_features, 1)
        self.atac_features = self._feature_mask(train_atac, self.max_atac_features, self.atac_min_cells)
        self.atac_idf = np.log1p(train_atac.shape[0] / np.maximum(np.asarray((train_atac > 0).sum(axis=0)).ravel(), 1))
        self.rna_svd = TruncatedSVD(n_components=min(self.lsi_components, max(1, self.rna_features.sum() - 1)), random_state=0)
        self.atac_svd = TruncatedSVD(n_components=min(self.lsi_components, max(1, self.atac_features.sum() - 1)), random_state=0)
        self.rna_svd.fit(self._rna_transform(train_rna))
        self.atac_svd.fit(self._atac_transform(train_atac))
        return self

    @staticmethod
    def _feature_mask(matrix: sparse.spmatrix, maximum: int | None, min_cells: int = 1) -> np.ndarray:
        counts = np.asarray((matrix > 0).sum(axis=0)).ravel()
        keep = counts >= min_cells
        if maximum is not None and int(keep.sum()) > maximum:
            variance = np.asarray(matrix.multiply(matrix).mean(axis=0) - np.square(matrix.mean(axis=0))).ravel()
            candidates = np.flatnonzero(keep)
            selected = candidates[np.argsort(variance[candidates], kind="stable")[-maximum:]]
            keep = np.zeros(matrix.shape[1], dtype=bool)
            keep[selected] = True
        return keep

    def _rna_transform(self, matrix: sparse.spmatrix) -> sparse.csr_matrix:
        selected = matrix[:, self.rna_features]
        totals = np.asarray(selected.sum(axis=1)).ravel()
        normalized = selected.multiply(1e4 / np.maximum(totals, 1)[:, None])
        return normalized.log1p().tocsr()

    def _atac_transform(self, matrix: sparse.spmatrix) -> sparse.csr_matrix:
        selected = matrix[:, self.atac_features]
        totals = np.asarray(selected.sum(axis=1)).ravel()
        tf = selected.multiply(1.0 / np.maximum(totals, 1)[:, None])
        return tf.multiply(self.atac_idf[self.atac_features]).tocsr()

    def transform(self, data: MultiomeData, indices: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
        if self.rna_svd is None or self.atac_svd is None or self.rna_features is None or self.atac_features is None:
            raise RuntimeError("MultiomePreprocessor must be fit on training cells before transform.")
        return self.rna_svd.transform(self._rna_transform(data.rna.matrix[list(indices)])).astype(np.float32), self.atac_svd.transform(self._atac_transform(data.atac.matrix[list(indices)])).astype(np.float32)
