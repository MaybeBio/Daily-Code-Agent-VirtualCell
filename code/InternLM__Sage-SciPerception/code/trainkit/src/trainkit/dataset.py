"""Read a `sage-training-data-v1` export via `trainkit.dataset`: manifest, splits and feature cache.

This is the read side only: manifest, split JSONL rows and frozen encoder states addressed by `array_index`.
See [`internlm/Sage-SciPerception-Training`](https://huggingface.co/datasets/internlm/Sage-SciPerception-Training).
"""

from collections.abc import Iterator
import json
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray

SCHEMA = "sage-training-data-v1"


def read_rows(path: Path) -> Iterator[dict[str, Any]]:
    with Path(path).open(encoding="utf-8") as stream:
        for line in stream:
            if line.strip():
                yield json.loads(line)


def read_manifest(manifest: Path) -> dict[str, Any]:
    spec: dict[str, Any] = json.loads(Path(manifest).read_text(encoding="utf-8"))
    if spec.get("schema") != SCHEMA:
        raise ValueError(f"{manifest} is not a {SCHEMA} manifest")
    return spec


def split_files(manifest: Path, split: str) -> list[Path]:
    """The JSONL files of one split, in manifest order, resolved next to the manifest."""
    spec = read_manifest(manifest)
    return [Path(manifest).parent / name for name in spec["splits"][split]]


def features_file(manifest: Path) -> Path:
    """The `features.json` the manifest points at."""
    return Path(manifest).parent / str(read_manifest(manifest)["features"])


class FeatureCache:
    """Frozen encoder states of an export, addressed by a row's `array_index`."""

    def __init__(self, features: Path, *, side_features: Path | None = None,
                 side_per_object: bool = False, side_zero: bool = False) -> None:
        directory = Path(features)
        if directory.is_file():
            directory = directory.parent
        self.directory = directory
        self.spec: dict[str, Any] = json.loads((directory / "features.json").read_text(encoding="utf-8"))
        self.feature_dim = int(self.spec["feature_dim"])
        self.offsets: NDArray[np.int64] = np.load(directory / "offsets.npy")
        self._nodes: NDArray[Any] | None = None
        self._discrete: NDArray[Any] | None = None
        self.side_path = Path(side_features) if side_features is not None else None
        self.side_per_object = side_per_object
        self.side_zero = side_zero
        self._side: NDArray[Any] | None = None
        if self.side_path is not None:
            side = np.load(self.side_path, mmap_mode="r")
            expected = self.rows if self.side_per_object else int(self.offsets[-1])
            if side.ndim != 2 or side.shape[0] != expected:
                raise ValueError(f"side features shape {side.shape} does not match expected rows {expected}")

    @property
    def rows(self) -> int:
        return len(self.offsets) - 1

    @property
    def has_discrete(self) -> bool:
        return bool(self.spec.get("discrete"))

    @property
    def has_side(self) -> bool:
        return self.side_path is not None

    @property
    def nodes(self) -> NDArray[Any]:
        if self._nodes is None:
            # Memory-mapped so dataloader workers share the cache instead of each holding a copy.
            self._nodes = np.load(self.directory / "nodes.npy", mmap_mode="r")
        return self._nodes

    def length(self, index: int) -> int:
        return int(self.offsets[index + 1] - self.offsets[index])

    def states(self, index: int) -> NDArray[np.float32]:
        start, end = int(self.offsets[index]), int(self.offsets[index + 1])
        values = np.asarray(self.nodes[start:end], dtype=np.float32)
        if values.shape[1] != self.feature_dim:
            raise ValueError(f"feature row {index} has width {values.shape[1]}, expected {self.feature_dim}")
        return values

    def discrete(self, index: int) -> NDArray[np.int64]:
        if not self.has_discrete:
            raise ValueError(f"{self.directory}: feature export has no discrete atom columns")
        if self._discrete is None:
            arr = np.load(self.directory / str(self.spec["discrete"]), mmap_mode="r")
            if arr.shape[0] != int(self.offsets[-1]):
                raise ValueError(f"discrete rows {arr.shape[0]} != expected node count {int(self.offsets[-1])}")
            self._discrete = arr
        start, end = int(self.offsets[index]), int(self.offsets[index + 1])
        return np.asarray(self._discrete[start:end], dtype=np.int64)

    def side(self, index: int) -> NDArray[np.float32]:
        if self.side_path is None:
            raise ValueError(f"{self.directory}: no side features configured")
        if self._side is None:
            self._side = np.load(self.side_path, mmap_mode="r")
        count = self.length(index)
        if self.side_zero:
            return np.zeros((count, self._side.shape[1]), dtype=np.float32)
        if self.side_per_object:
            return np.repeat(np.asarray(self._side[index : index + 1], dtype=np.float32), count, axis=0)
        start, end = int(self.offsets[index]), int(self.offsets[index + 1])
        return np.array(self._side[start:end], dtype=np.float32, copy=True)

    def lengths(self, row: dict[str, Any]) -> list[int]:
        return [self.length(index) for index in row["array_index"]]


def feature_cache(manifest: Path) -> FeatureCache:
    spec = read_manifest(manifest)
    parent = Path(manifest).parent
    side = spec.get("side_features")
    return FeatureCache(
        parent / str(spec["features"]),
        side_features=parent / str(side) if side else None,
        side_per_object=bool(spec.get("side_features_per_object", False)),
        side_zero=bool(spec.get("side_zero", False)),
    )
