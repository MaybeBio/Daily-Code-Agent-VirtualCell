"""Unified RELAY inference engine for PerturbQA (genes) and GeneTAK (compounds).

Supports both released checkpoint families:
  1. `relay-perturbqa-samecell-v1` (4 CRISPRi cell lines: k562, hepg2, jurkat, rpe1;
     includes standardized-effect (F, SE) increment via `effect_dual.npy`).
  2. `relay-genetak-compounds-v1` (5 Tahoe-100M cell lines: c32, hop62, hepg2_c3a,
     hs_766t, panc-1; gamma=0, no `effect_dual.npy`).

Both families support float64 (exact archival) and float32 (compact release) dual
coefficient matrices, strict SHA-256 manifest verification, zero-pickle loading,
and CPU-only execution.
"""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path
from typing import Sequence

import numpy as np
from scipy import sparse
from sklearn.decomposition import PCA
import torch
from torch import nn

GENE_SYMBOL_RE = re.compile(r"[A-Z0-9_./-]{1,64}\Z")
COMPOUND_NAME_RE = re.compile(r"[^\x00-\x1f]{1,256}\Z")
SUPPORTED_PACKAGES = {
    "relay-perturbqa-samecell-v1",
    "relay-perturbqa-73e3dfdf",
    "relay-genetak-compounds-v1",
}


def normalize_gene_symbol(value: str) -> str:
    cleaned = value.strip().upper()
    if not GENE_SYMBOL_RE.fullmatch(cleaned):
        raise ValueError(f"Invalid gene symbol: {value!r}")
    return cleaned


def normalize_perturbation(value: str, *, kind: str = "gene") -> str:
    if kind == "gene":
        return normalize_gene_symbol(value)
    if kind == "compound":
        cleaned = value.strip().upper()
        if not cleaned or not COMPOUND_NAME_RE.fullmatch(cleaned):
            raise ValueError(f"Invalid compound identifier: {value!r}")
        return cleaned
    raise ValueError(f"Unsupported perturbation kind: {kind!r}")


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def verify_manifest(root: Path) -> dict:
    root = root.resolve()
    manifest_path = root / "manifest.json"
    if not manifest_path.is_file():
        raise ValueError(f"Missing manifest.json in {root}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("schema_version") not in (1, 2):
        raise ValueError(f"Unsupported manifest schema_version: {manifest.get('schema_version')}")
    model_version = manifest.get("model_version")
    if model_version not in SUPPORTED_PACKAGES:
        raise ValueError(f"Unsupported RELAY model_version: {model_version!r}")
    if manifest.get("dir_readout") != "analytic_anchor":
        raise ValueError(f"Unsupported DIR readout: {manifest.get('dir_readout')!r}")

    has_effect = bool(manifest.get("has_effect_increment", True))
    for name, record in manifest["files"].items():
        path = (root / name).resolve()
        if not path.is_relative_to(root) or not path.is_file():
            raise ValueError(f"Checkpoint file missing or outside root: {name}")
        if path.stat().st_size != record["bytes"] or file_sha256(path) != record["sha256"]:
            raise ValueError(f"Checkpoint SHA-256/size integrity failure: {name}")

    required = {"knowledge_symbols.json"}
    per_cell_files = [
        "metadata.json",
        "knowledge_features.npz",
        "support_features.npz",
        "signed_dual.npy",
        "magnitude_dual.npy",
        "statistics.npz",
        "embedding.npz",
        "head_seed17.pt",
        "head_seed23.pt",
        "head_seed31.pt",
    ]
    if has_effect:
        per_cell_files.append("effect_dual.npy")
    for cell in manifest["cells"]:
        required.update(f"{cell}/{fname}" for fname in per_cell_files)
    missing = required - set(manifest["files"])
    if missing:
        raise ValueError(f"Incomplete checkpoint manifest; missing: {sorted(missing)[:10]}")
    return manifest


class SharedHead(nn.Module):
    """Exact 6,434-parameter shared trunk + DE/DIR linear readout head."""

    def __init__(self) -> None:
        super().__init__()
        self.trunk = nn.Sequential(
            nn.Linear(66, 64),
            nn.ReLU(),
            nn.Linear(64, 32),
            nn.ReLU(),
        )
        self.de_head = nn.Linear(32, 1)
        self.dir_head = nn.Linear(32, 1)

    def forward_all(self, features: torch.Tensor) -> torch.Tensor:
        hidden = self.trunk(features)
        return torch.cat((self.de_head(hidden), self.dir_head(hidden)), dim=1)


class CellModel:
    """Single-cell-line frozen RELAY predictor (gene or compound perturbations)."""

    def __init__(
        self,
        root: Path,
        knowledge_symbols: Sequence[str],
        *,
        perturbation_kind: str = "gene",
        has_effect_increment: bool = True,
    ) -> None:
        self.root = root
        self.perturbation_kind = perturbation_kind
        self.has_effect_increment = has_effect_increment
        self.metadata = json.loads((root / "metadata.json").read_text(encoding="utf-8"))
        self.genes = [str(g) for g in self.metadata["genes"]]
        self.gene_index = {gene: idx for idx, gene in enumerate(self.genes)}
        if len(self.gene_index) != len(self.genes):
            raise ValueError(f"Duplicate genes in checkpoint axis under {root}")

        # Build lookup by canonical stripped uppercase key directly from frozen knowledge_symbols
        self.knowledge_index: dict[str, int] = {
            str(sym).strip().upper(): idx for idx, sym in enumerate(knowledge_symbols)
        }

        self.knowledge = sparse.load_npz(root / "knowledge_features.npz").tocsr()
        self.support = sparse.load_npz(root / "support_features.npz").tocsr()
        if self.knowledge.shape[0] != len(knowledge_symbols):
            raise ValueError("Knowledge feature matrix row count does not match knowledge_symbols.json")

        self.signed_dual = np.load(root / "signed_dual.npy", mmap_mode="r", allow_pickle=False)
        self.magnitude_dual = np.load(root / "magnitude_dual.npy", mmap_mode="r", allow_pickle=False)
        expected = (self.support.shape[0], len(self.genes))
        if self.signed_dual.shape != expected or self.magnitude_dual.shape != expected:
            raise ValueError(f"Dual matrix shape mismatch: expected {expected}")

        if self.has_effect_increment:
            self.effect_dual = np.load(root / "effect_dual.npy", mmap_mode="r", allow_pickle=False)
            if self.effect_dual.shape != expected:
                raise ValueError(f"effect_dual shape mismatch: expected {expected}")
        else:
            self.effect_dual = None

        with np.load(root / "statistics.npz", allow_pickle=False) as values:
            self.statistics = {key: values[key] for key in values.files}
        with np.load(root / "embedding.npz", allow_pickle=False) as values:
            self.embedding = {key: values[key] for key in values.files}

        self.pca = PCA(n_components=32, whiten=False)
        self.pca.components_ = self.embedding["pca_components"]
        self.pca.mean_ = self.embedding["pca_mean"]
        self.pca.singular_values_ = self.embedding["pca_singular_values"]
        self.pca.n_components_ = 32
        self.pca.n_features_in_ = len(self.genes) * 2
        self.pca.explained_variance_ = np.ones(32, dtype=np.float32)

        self.target_features = (
            self.pca.components_[:, len(self.genes) :].T
            * np.sqrt(np.maximum(self.pca.singular_values_, 1e-8))[None, :]
        ).astype(np.float32)

        self.heads: list[tuple[SharedHead, np.ndarray, np.ndarray]] = []
        for seed in (17, 23, 31):
            saved = torch.load(root / f"head_seed{seed}.pt", map_location="cpu", weights_only=True)
            if saved["input_width"] != 66:
                raise ValueError(f"Unexpected head input_width: {saved['input_width']}")
            model = SharedHead()
            model.load_state_dict(saved["state_dict"], strict=True)
            model.eval()
            self.heads.append((model, saved["mean"].numpy(), saved["scale"].numpy()))

        self.thresholds = {
            "de": float(self.metadata["thresholds"]["de"]),
            "dir": float(self.metadata["thresholds"]["dir"]),
        }
        self.coefficient = float(self.metadata.get("coefficient", 0.0))

    def query_kernel(self, symbols: Sequence[str]) -> tuple[np.ndarray, list[str]]:
        known = np.array([self.knowledge_index.get(symbol, -1) for symbol in symbols], dtype=np.int64)
        query = sparse.lil_matrix((len(symbols), self.support.shape[1]), dtype=np.float64)
        valid = np.flatnonzero(known >= 0)
        if len(valid):
            query[valid] = self.knowledge[known[valid]]
        query_csr = query.tocsr()
        fallback = [
            symbols[row]
            for row in range(len(symbols))
            if query_csr.indptr[row] == query_csr.indptr[row + 1]
        ]
        kernel = (query_csr @ self.support.T).toarray().astype(np.float64)
        return kernel, fallback

    def predict_profiles(self, perturbations: Sequence[str]) -> dict[str, object]:
        """Predict full-transcriptome continuous response profiles for unseen perturbations.

        Returns mean-anchored signed profiles ``r_hat = mu + d_hat`` and magnitude
        profiles ``|r|_hat = nu + a_hat`` over this cell line's frozen gene axis,
        alongside raw transferred contrasts and zero-knowledge fallback symbols.
        """
        if len(perturbations) == 0:
            raise ValueError("Perturbations must be nonempty")
        norm_perts = [normalize_perturbation(p, kind=self.perturbation_kind) for p in perturbations]
        kernel, fallback = self.query_kernel(norm_perts)
        signed_contrast = (kernel @ self.signed_dual).astype(np.float32)
        magnitude_contrast = (kernel @ self.magnitude_dual).astype(np.float32)
        signed_mean = self.statistics["signed_mean"].astype(np.float32, copy=False)
        magnitude_mean = self.statistics["magnitude_mean"].astype(np.float32, copy=False)
        return {
            "perturbations": norm_perts,
            "genes": list(self.genes),
            "signed_contrast": signed_contrast,
            "signed_profile": (signed_contrast + signed_mean[None, :]).astype(np.float32),
            "magnitude_contrast": magnitude_contrast,
            "magnitude_profile": (magnitude_contrast + magnitude_mean[None, :]).astype(np.float32),
            "signed_mean": signed_mean.copy(),
            "magnitude_mean": magnitude_mean.copy(),
            "fallback": fallback,
        }

    @torch.inference_mode()
    def predict_arrays(self, perturbations: Sequence[str], genes: Sequence[str]) -> dict[str, object]:
        if len(perturbations) == 0 or len(perturbations) != len(genes):
            raise ValueError("Prediction pairs must be nonempty and aligned")

        norm_perts = [normalize_perturbation(p, kind=self.perturbation_kind) for p in perturbations]
        # Preserve exact case-sensitive match if present in gene_index (e.g., mixed-case symbols),
        # otherwise fall back to uppercase canonicalization.
        norm_genes: list[str] = []
        missing: set[str] = set()
        for raw_g in genes:
            stripped = raw_g.strip()
            if stripped in self.gene_index:
                norm_genes.append(stripped)
            else:
                upper = normalize_gene_symbol(stripped)
                if upper in self.gene_index:
                    norm_genes.append(upper)
                else:
                    missing.add(stripped)
        if missing:
            sample = ", ".join(sorted(missing)[:20])
            raise ValueError(f"Readout genes outside this cell's frozen axis: {sample}")

        unique_perts = list(dict.fromkeys(norm_perts))
        pert_idx = {sym: idx for idx, sym in enumerate(unique_perts)}
        q = np.array([pert_idx[sym] for sym in norm_perts], dtype=np.int64)
        g = np.array([self.gene_index[sym] for sym in norm_genes], dtype=np.int64)

        kernel, fallback = self.query_kernel(unique_perts)
        signed = (kernel @ self.signed_dual).astype(np.float32)
        magnitude = (kernel @ self.magnitude_dual).astype(np.float32)

        normalized = np.concatenate(
            (
                np.tanh(signed / self.embedding["signed_scale"][None, :]),
                np.tanh(magnitude / self.embedding["magnitude_scale"][None, :]),
            ),
            axis=1,
        ).astype(np.float32)
        coordinates = np.asarray(self.pca.transform(normalized), dtype=np.float32)
        features = np.column_stack(
            (
                coordinates[q],
                magnitude[q, g],
                self.statistics["magnitude_mean"][g],
                self.target_features[g],
            )
        ).astype(np.float32)

        scores = []
        for model, mean, scale in self.heads:
            inputs = (features - mean[None, :]) / scale[None, :]
            parts = []
            for start in range(0, len(inputs), 8192):
                logits = model.forward_all(torch.from_numpy(inputs[start : start + 8192]))[:, 0]
                parts.append(torch.tanh(logits / 2.0).float().numpy())
            scores.append(np.concatenate(parts))
        base = np.mean(np.stack(scores), axis=0).astype(np.float32)

        if self.has_effect_increment and self.effect_dual is not None:
            columns, col_index = np.unique(g, return_inverse=True)
            effect_matrix = (
                kernel @ self.effect_dual[:, columns] + self.statistics["effect_mean"][columns]
            ).astype(np.float32)
            effect = effect_matrix[q, col_index]
            increment = (
                (effect.astype(np.float64) - self.statistics["increment_mean"][g])
                / self.statistics["increment_scale"][g]
            ).astype(np.float32)
            interior = float(np.nextafter(np.float32(1.0), np.float32(0.0)))
            base_logit = 2.0 * np.arctanh(np.clip(base.astype(np.float64), -interior, interior))
            de = np.tanh((base_logit + self.coefficient * increment.astype(np.float64)) / 2.0).astype(np.float32)
        else:
            effect = None
            increment = None
            de = base

        direction = np.tanh(
            (signed[q, g] + self.statistics["signed_mean"][g]) / self.embedding["signed_scale"][g]
        ).astype(np.float32)
        is_de = de > self.thresholds["de"]
        is_up = direction > self.thresholds["dir"]
        ternary = np.where(is_de, 1 + is_up.astype(np.int8), 0).astype(np.int8)

        if not np.isfinite(de).all() or not np.isfinite(direction).all():
            raise ValueError("Non-finite prediction produced by RELAY model")

        out: dict[str, object] = {
            "de_score": de,
            "dir_score": direction,
            "de_prediction": is_de.astype(np.int8),
            "dir_prediction": is_up.astype(np.int8),
            "ternary_prediction": ternary,
            "base_de_score": base,
            "fallback": fallback,
        }
        if effect is not None and increment is not None:
            out["amplitude_predicted"] = effect
            out["amplitude_normalized"] = increment
        return out


class RelayEngine:
    """Multi-cell-line verified loader and inference facade for RELAY checkpoints."""

    def __init__(self, root: str | Path, *, verify_sha256: bool = True, threads: int | None = None) -> None:
        self.root = Path(root).resolve()
        if threads is not None and threads > 0:
            torch.set_num_threads(int(threads))
        self.manifest = (
            verify_manifest(self.root)
            if verify_sha256
            else json.loads((self.root / "manifest.json").read_text(encoding="utf-8"))
        )
        self.model_version = str(self.manifest["model_version"])
        self.perturbation_kind = str(self.manifest.get("perturbation_kind", "gene"))
        self.has_effect_increment = bool(self.manifest.get("has_effect_increment", True))
        knowledge = json.loads((self.root / "knowledge_symbols.json").read_text(encoding="utf-8"))
        self.cells: dict[str, CellModel] = {
            cell: CellModel(
                self.root / cell,
                knowledge,
                perturbation_kind=self.perturbation_kind,
                has_effect_increment=self.has_effect_increment,
            )
            for cell in self.manifest["cells"]
        }

    def available_cells(self) -> list[str]:
        return sorted(self.cells)

    @classmethod
    def from_pretrained(
        cls,
        checkpoint: str = "perturbqa-samecell-v1",
        *,
        repo_id: str = "KassdinZheng/Cyto.Perturbation",
        local_dir: str | Path | None = None,
        cache_dir: str | Path | None = None,
        revision: str | None = None,
        token: str | bool | None = None,
        verify_sha256: bool = True,
        threads: int | None = None,
    ) -> "RelayEngine":
        """Load a RELAY checkpoint from a local path or automatically download it from Hugging Face Hub."""
        candidate = Path(checkpoint)
        if candidate.is_dir() and (candidate / "manifest.json").is_file():
            return cls(candidate, verify_sha256=verify_sha256, threads=threads)
        from .hub import download_checkpoint

        downloaded = download_checkpoint(
            checkpoint=checkpoint,  # type: ignore[arg-type]
            repo_id=repo_id,
            local_dir=local_dir,
            cache_dir=cache_dir,
            revision=revision,
            token=token,
            verify_sha256=False,
        )
        return cls(downloaded, verify_sha256=verify_sha256, threads=threads)

    def _resolve_cell(self, cell: str) -> tuple[str, CellModel]:
        key = cell.strip().lower()
        if key not in self.cells:
            raise KeyError(f"Unknown cell {cell!r}; available: {', '.join(self.available_cells())}")
        return key, self.cells[key]

    def predict(
        self,
        cell: str,
        pairs: Sequence[tuple[str, str]],
    ) -> tuple[list[dict[str, object]], list[str]]:
        _, model = self._resolve_cell(cell)
        perts, genes = zip(*pairs)
        result = model.predict_arrays(perts, genes)
        labels = ("non_de", "down", "up")
        rows = [
            {
                "perturbation": normalize_perturbation(p, kind=self.perturbation_kind),
                "gene": g.strip(),
                "de_score": float(result["de_score"][i]),
                "dir_score": float(result["dir_score"][i]),
                "is_de": bool(result["de_prediction"][i]),
                "direction": "up" if bool(result["dir_prediction"][i]) else "down",
                "label": labels[int(result["ternary_prediction"][i])],
            }
            for i, (p, g) in enumerate(pairs)
        ]
        warnings = [f"zero_knowledge_fallback:{sym}" for sym in result["fallback"]]
        return rows, warnings

    def predict_grid(
        self,
        cell: str,
        perturbation: str,
        genes: Sequence[str],
    ) -> tuple[list[dict[str, object]], list[str]]:
        return self.predict(cell, [(perturbation, g) for g in genes])

    def predict_profiles(
        self,
        cell: str,
        perturbations: Sequence[str],
    ) -> dict[str, object]:
        """Predict continuous full-gene-axis response profiles for one or more perturbations."""
        _, model = self._resolve_cell(cell)
        return model.predict_profiles(perturbations)
