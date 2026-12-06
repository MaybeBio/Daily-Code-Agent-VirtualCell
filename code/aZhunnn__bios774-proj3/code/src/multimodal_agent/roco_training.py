"""Lightweight ROCOv2 image-text encoders and contrastive training.

This is intentionally a small CPU-safe implementation. Optional heavyweight
pretrained backends can be added behind the same encoder interface later.
"""

from __future__ import annotations

import hashlib
import json
import random
import time
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import torch
from PIL import Image
from torch import nn

from .contracts import PreprocessingStep
from .retrieval import retrieval_examples, retrieval_metrics
from .roco import ROCORecord


@dataclass(frozen=True)
class ROCOTrainingConfig:
    output_dir: Path
    seed: int = 2026
    image_size: int = 64
    text_dim: int = 512
    embedding_dim: int = 64
    batch_size: int = 16
    epochs: int = 3
    learning_rate: float = 1e-3
    patience: int = 2
    device: str = "auto"
    strategy: str = "clip_contrastive"
    max_train_steps: int | None = None
    preprocessing: tuple[PreprocessingStep, ...] | None = None


def _preprocessing_value(config: ROCOTrainingConfig, operation: str, key: str, default: int) -> int:
    for step in config.preprocessing or ():
        if step.operation == operation and key in step.parameters:
            return int(step.parameters[key])
    return default


def _augmentation_enabled(config: ROCOTrainingConfig) -> bool:
    return any(step.operation == "light_augmentation" and bool(step.parameters.get("enabled", False)) for step in config.preprocessing or ())


def set_seed(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)


def _image_tensor(record: ROCORecord, size: int, *, augment: bool = False) -> torch.Tensor:
    source, member = record.image_source.split("::", 1) if "::" in record.image_source else (record.image_source, None)
    if member is None:
        with Image.open(source) as image:
            image = image.convert("RGB")
            if augment and int(hashlib.blake2b(record.sample_id.encode("utf-8"), digest_size=1).hexdigest(), 16) % 2 == 0:
                image = image.transpose(Image.Transpose.FLIP_LEFT_RIGHT)
            image = image.resize((size, size))
            values = np.asarray(image, dtype=np.float32) / 255.0
    else:
        import zipfile
        import io
        with zipfile.ZipFile(source) as archive:
            name = next(name for name in archive.namelist() if name == member or Path(name).name == Path(member).name)
            with Image.open(io.BytesIO(archive.read(name))) as image:
                image = image.convert("RGB")
                if augment and int(hashlib.blake2b(record.sample_id.encode("utf-8"), digest_size=1).hexdigest(), 16) % 2 == 0:
                    image = image.transpose(Image.Transpose.FLIP_LEFT_RIGHT)
                image = image.resize((size, size))
                values = np.asarray(image, dtype=np.float32) / 255.0
    return torch.from_numpy(values.transpose(2, 0, 1)).mul(2.0).sub(1.0)


def _text_vector(text: str, dimension: int, max_tokens: int = 256) -> torch.Tensor:
    vector = np.zeros(dimension, dtype=np.float32)
    tokens = text.lower().split()[:max_tokens]
    for token in tokens:
        digest = hashlib.blake2b(token.encode("utf-8"), digest_size=8).digest()
        index = int.from_bytes(digest, "little") % dimension
        vector[index] += 1.0
    norm = np.linalg.norm(vector)
    if norm:
        vector /= norm
    return torch.from_numpy(vector)


class LightweightImageEncoder(nn.Module):
    def __init__(self, image_size: int, embedding_dim: int) -> None:
        super().__init__()
        self.net = nn.Sequential(nn.Flatten(), nn.Linear(3 * image_size * image_size, 256), nn.GELU(), nn.Linear(256, embedding_dim))

    def forward(self, values: torch.Tensor) -> torch.Tensor:
        return nn.functional.normalize(self.net(values), dim=1)


class LightweightTextEncoder(nn.Module):
    def __init__(self, text_dim: int, embedding_dim: int) -> None:
        super().__init__()
        self.net = nn.Sequential(nn.Linear(text_dim, 256), nn.GELU(), nn.Linear(256, embedding_dim))

    def forward(self, values: torch.Tensor) -> torch.Tensor:
        return nn.functional.normalize(self.net(values), dim=1)


def _batch(records: list[ROCORecord], config: ROCOTrainingConfig, *, training: bool = False) -> tuple[torch.Tensor, torch.Tensor]:
    image_size = _preprocessing_value(config, "resize", "size", config.image_size)
    max_tokens = _preprocessing_value(config, "truncate", "max_length", 256)
    images = torch.stack([_image_tensor(record, image_size, augment=training and _augmentation_enabled(config)) for record in records])
    texts = torch.stack([_text_vector(record.caption, config.text_dim, max_tokens=max_tokens) for record in records])
    return images, texts


def _chunks(records: list[ROCORecord], size: int):
    for start in range(0, len(records), size):
        yield records[start:start + size]


def _encode(records: list[ROCORecord], image_encoder: nn.Module, text_encoder: nn.Module, config: ROCOTrainingConfig, device: torch.device) -> tuple[np.ndarray, np.ndarray]:
    image_encoder.eval()
    text_encoder.eval()
    images: list[np.ndarray] = []
    texts: list[np.ndarray] = []
    with torch.no_grad():
        for rows in _chunks(records, config.batch_size):
            image_values, text_values = _batch(rows, config)
            images.append(image_encoder(image_values.to(device)).cpu().numpy())
            texts.append(text_encoder(text_values.to(device)).cpu().numpy())
    return np.concatenate(images, axis=0) if images else np.empty((0, config.embedding_dim)), np.concatenate(texts, axis=0) if texts else np.empty((0, config.embedding_dim))


def _loss(image: torch.Tensor, text: torch.Tensor, temperature: float = 0.07) -> torch.Tensor:
    logits = image @ text.T / temperature
    labels = torch.arange(len(logits), device=logits.device)
    return (nn.functional.cross_entropy(logits, labels) + nn.functional.cross_entropy(logits.T, labels)) / 2.0


def run_roco_training(train: Iterable[ROCORecord], validation: Iterable[ROCORecord], test: Iterable[ROCORecord], config: ROCOTrainingConfig) -> dict[str, object]:
    set_seed(config.seed)
    output = Path(config.output_dir)
    output.mkdir(parents=True, exist_ok=True)
    device_name = "cuda" if config.device == "auto" and torch.cuda.is_available() else (config.device if config.device != "auto" else "cpu")
    device = torch.device(device_name)
    train_rows, validation_rows, test_rows = list(train), list(validation), list(test)
    effective_image_size = _preprocessing_value(config, "resize", "size", config.image_size)
    image_encoder = LightweightImageEncoder(effective_image_size, config.embedding_dim).to(device)
    text_encoder = LightweightTextEncoder(config.text_dim, config.embedding_dim).to(device)
    history: list[dict[str, float | int]] = []
    best = float("inf")
    stale = 0
    checkpoint = output / "checkpoints" / "best.pt"
    start = time.perf_counter()
    if config.strategy == "pretrained_feature_extraction":
        epochs_ran = 0
    else:
        optimizer = torch.optim.Adam(list(image_encoder.parameters()) + list(text_encoder.parameters()), lr=config.learning_rate)
        epochs_ran = 0
        for epoch in range(config.epochs):
            image_encoder.train(); text_encoder.train()
            losses: list[float] = []
            steps = 0
            for rows in _chunks(train_rows, config.batch_size):
                image_values, text_values = _batch(rows, config, training=True)
                loss = _loss(image_encoder(image_values.to(device)), text_encoder(text_values.to(device)))
                if not torch.isfinite(loss):
                    raise FloatingPointError("Non-finite ROCOv2 contrastive loss.")
                optimizer.zero_grad(); loss.backward(); optimizer.step()
                losses.append(float(loss.detach().cpu())); steps += 1
                if config.max_train_steps is not None and steps >= config.max_train_steps:
                    break
            image_encoder.eval(); text_encoder.eval()
            with torch.no_grad():
                validation_loss = []
                for rows in _chunks(validation_rows, config.batch_size):
                    image_values, text_values = _batch(rows, config)
                    validation_loss.append(float(_loss(image_encoder(image_values.to(device)), text_encoder(text_values.to(device))).cpu()))
            train_loss = float(np.mean(losses)) if losses else float("inf")
            val_loss = float(np.mean(validation_loss)) if validation_loss else train_loss
            history.append({"epoch": epoch + 1, "train_loss": train_loss, "validation_loss": val_loss})
            epochs_ran += 1
            if val_loss < best:
                best = val_loss; stale = 0
                checkpoint.parent.mkdir(parents=True, exist_ok=True)
                torch.save({"image_encoder": image_encoder.state_dict(), "text_encoder": text_encoder.state_dict(), "config": asdict(config), "best_validation_loss": best}, checkpoint)
            else:
                stale += 1
                if stale >= config.patience:
                    break
    image_embeddings, text_embeddings = _encode(test_rows, image_encoder, text_encoder, config, device)
    metrics = retrieval_metrics(image_embeddings, text_embeddings)
    np.save(output / "image_embeddings.npy", image_embeddings)
    np.save(output / "text_embeddings.npy", text_embeddings)
    (output / "retrieval_results.json").write_text(json.dumps({"metrics": metrics, "examples": retrieval_examples(image_embeddings, text_embeddings, [row.sample_id for row in test_rows])}, indent=2, sort_keys=True) + "\n")
    (output / "training_config.json").write_text(json.dumps({**asdict(config), "output_dir": str(output), "device_resolved": str(device), "elapsed_seconds": time.perf_counter() - start}, indent=2, default=str, sort_keys=True) + "\n")
    backend = "lightweight_frozen_fallback" if config.strategy == "pretrained_feature_extraction" else "lightweight_trainable_contrastive"
    return {"metrics": metrics, "history": history, "checkpoint": str(checkpoint) if checkpoint.exists() else None, "device": str(device), "epochs_ran": epochs_ran, "test_pairs": len(test_rows), "encoder_backend": backend}
