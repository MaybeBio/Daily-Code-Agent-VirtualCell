"""Configurable ROCOv2 loader for the published split/file layout.

The adapter reads the captions CSV headers instead of assuming column names.
It accepts extracted image directories, split image ZIP files, or an explicit
per-split image source. No download is performed by this module.
"""

from __future__ import annotations

import csv
import io
import random
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from PIL import Image

from .contracts import DatasetBundle


@dataclass(frozen=True)
class ROCORecord:
    sample_id: str
    image_name: str
    image_source: str
    caption: str
    source_split: str

    def to_dict(self) -> dict[str, str]:
        return {
            "sample_id": self.sample_id,
            "image_name": self.image_name,
            "image_source": self.image_source,
            "caption": self.caption,
            "source_split": self.source_split,
        }


@dataclass(frozen=True)
class ROCOConfig:
    root: Path
    max_samples: int | None = None
    max_train_samples: int | None = None
    max_validation_samples: int | None = None
    max_test_samples: int | None = None
    seed: int = 2026
    validation_fraction: float = 0.1
    test_fraction: float = 0.1
    image_size: int = 64


@dataclass(frozen=True)
class RocoLoadResult:
    splits: dict[str, tuple[ROCORecord, ...]]
    skipped_records: tuple[dict[str, str], ...]
    schema: dict[str, object]

    @property
    def all_records(self) -> tuple[ROCORecord, ...]:
        return tuple(record for records in self.splits.values() for record in records)


def _find_file(root: Path, split: str, suffix: str) -> Path | None:
    candidates = [
        root / f"{split}_{suffix}.csv",
        root / f"{split}_{suffix}.CSV",
        root / "annotations" / f"{split}_{suffix}.csv",
    ]
    return next((path for path in candidates if path.exists()), None)


def _image_source(root: Path, split: str) -> Path | None:
    candidates = [
        root / f"{split}_images",
        root / "images" / split,
        root / f"{split}_images.zip",
        root / "images" / f"{split}_images.zip",
    ]
    return next((path for path in candidates if path.exists()), None)


def _columns(fieldnames: list[str] | None) -> tuple[str, str]:
    names = [item.strip() for item in (fieldnames or [])]
    lowered = {item.lower(): item for item in names}
    image = next((lowered[key] for key in ("image", "image_name", "filename", "file", "id") if key in lowered), None)
    text = next((lowered[key] for key in ("caption", "text", "report", "description") if key in lowered), None)
    if image is None or text is None:
        if len(names) >= 2:
            return names[0], names[1]
        raise ValueError("ROCO captions CSV must contain image and caption columns, or at least two columns.")
    return image, text


def _read_caption_rows(path: Path) -> tuple[list[dict[str, str]], tuple[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        image_col, text_col = _columns(reader.fieldnames)
        rows = [{"image": str(row.get(image_col, "")).strip(), "caption": str(row.get(text_col, "")).strip()} for row in reader]
    return rows, (image_col, text_col)


def _has_image(source: Path | None, image_name: str) -> bool:
    if source is None:
        return False
    if source.is_dir():
        return (source / image_name).exists() or (source / Path(image_name).name).exists()
    if source.suffix.lower() == ".zip":
        with zipfile.ZipFile(source) as archive:
            names = set(archive.namelist())
            return image_name in names or Path(image_name).name in {Path(name).name for name in names}
    return False


def _source_for_row(source: Path, image_name: str) -> str:
    if source.is_dir():
        direct = source / image_name
        return str(direct if direct.exists() else source / Path(image_name).name)
    return f"{source}::{image_name}"


def _validate_image(source: Path, image_name: str) -> tuple[bool, str]:
    try:
        if source.is_dir():
            path = Path(_source_for_row(source, image_name))
            with Image.open(path) as image:
                image.verify()
        else:
            with zipfile.ZipFile(source) as archive:
                member = next((name for name in archive.namelist() if name == image_name or Path(name).name == Path(image_name).name), None)
                if member is None:
                    return False, "image_not_found_in_zip"
                with Image.open(io.BytesIO(archive.read(member))) as image:
                    image.verify()
    except (OSError, ValueError, zipfile.BadZipFile):
        return False, "invalid_image"
    return True, ""


def _records_for_split(root: Path, split: str, limit: int | None) -> tuple[list[ROCORecord], list[dict[str, str]], dict[str, object]]:
    captions = _find_file(root, split, "captions")
    if captions is None:
        return [], [{"split": split, "reason": "captions_file_missing"}], {"split": split, "captions_file": None}
    source = _image_source(root, split)
    rows, columns = _read_caption_rows(captions)
    records: list[ROCORecord] = []
    skipped: list[dict[str, str]] = []
    for row in rows:
        image_name, caption = row["image"], row["caption"]
        if not image_name or not caption:
            skipped.append({"split": split, "image": image_name, "reason": "missing_image_or_caption"})
            continue
        if not _has_image(source, image_name):
            skipped.append({"split": split, "image": image_name, "reason": "image_missing"})
            continue
        if source is None or not _validate_image(source, image_name)[0]:
            skipped.append({"split": split, "image": image_name, "reason": "invalid_image"})
            continue
        records.append(ROCORecord(Path(image_name).stem, image_name, _source_for_row(source, image_name), caption, split))
        if limit is not None and len(records) >= limit:
            break
    return records, skipped, {"split": split, "captions_file": str(captions), "image_source": str(source) if source else None, "columns": columns, "raw_rows": len(rows), "valid_rows": len(records)}


def load_roco_v2(config: ROCOConfig) -> RocoLoadResult:
    root = Path(config.root)
    if not root.exists():
        raise FileNotFoundError(f"ROCOv2 root does not exist: {root}")
    limits = {"train": config.max_train_samples, "valid": config.max_validation_samples, "test": config.max_test_samples}
    if config.max_samples is not None:
        limits = {split: config.max_samples for split in limits}
    splits: dict[str, tuple[ROCORecord, ...]] = {}
    skipped: list[dict[str, str]] = []
    schema: dict[str, object] = {"dataset": "ROCOv2", "source_root": str(root), "splits": {}}
    for split in ("train", "valid", "test"):
        records, invalid, split_schema = _records_for_split(root, split, limits[split])
        splits[split] = tuple(records)
        skipped.extend(invalid)
        schema["splits"][split] = split_schema  # type: ignore[index]
    if not any(splits.values()):
        raise ValueError("No valid ROCOv2 records found. Expected split captions CSVs and image directories/ZIPs.")
    if splits["train"] and not splits["valid"] and not splits["test"]:
        rows = list(splits["train"])
        random.Random(config.seed).shuffle(rows)
        n_test = max(1, int(len(rows) * config.test_fraction)) if len(rows) >= 3 and config.test_fraction > 0 else 0
        n_valid = max(1, int(len(rows) * config.validation_fraction)) if len(rows) - n_test >= 2 and config.validation_fraction > 0 else 0
        splits["test"] = tuple(rows[:n_test])
        splits["valid"] = tuple(rows[n_test:n_test + n_valid])
        splits["train"] = tuple(rows[n_test + n_valid:])
        schema["derived_splits"] = {"source": "train", "seed": config.seed, "validation_fraction": config.validation_fraction, "test_fraction": config.test_fraction}
    return RocoLoadResult(splits, tuple(skipped), schema)


def roco_bundle(result: RocoLoadResult, objective: str = "image-text retrieval") -> DatasetBundle:
    all_records = result.all_records
    return DatasetBundle(
        modalities={
            "images": {"type": "image", "format": "image_folder_or_zip", "sample_ids": [record.sample_id for record in all_records], "n_samples": len(all_records), "records": [record.to_dict() for record in all_records]},
            "reports": {"type": "text", "format": "csv_caption", "sample_ids": [record.sample_id for record in all_records], "n_samples": len(all_records), "records": [{"sample_id": record.sample_id, "text": record.caption} for record in all_records]},
        },
        objective=objective,
        expected_modalities=("image", "text"),
    )
