"""Leakage-safe image-text retrieval metrics."""

from __future__ import annotations

from typing import Iterable

import numpy as np


def _ranks(query: np.ndarray, target: np.ndarray) -> np.ndarray:
    query = query / np.maximum(np.linalg.norm(query, axis=1, keepdims=True), 1e-12)
    target = target / np.maximum(np.linalg.norm(target, axis=1, keepdims=True), 1e-12)
    scores = query @ target.T
    order = np.argsort(-scores, axis=1)
    truth = np.arange(len(query))[:, None]
    positions = np.argmax(order == truth, axis=1) + 1
    return positions


def retrieval_metrics(image_embeddings: np.ndarray, text_embeddings: np.ndarray, ks: Iterable[int] = (1, 5, 10)) -> dict[str, float | int]:
    if image_embeddings.shape != text_embeddings.shape or image_embeddings.ndim != 2:
        raise ValueError("Image and text embeddings must have matching 2-D shapes.")
    image_to_text = _ranks(image_embeddings, text_embeddings)
    text_to_image = _ranks(text_embeddings, image_embeddings)
    result: dict[str, float | int] = {
        "n_pairs": int(len(image_to_text)),
        "image_to_text_mean_rank": float(np.mean(image_to_text)) if len(image_to_text) else float("nan"),
        "image_to_text_median_rank": float(np.median(image_to_text)) if len(image_to_text) else float("nan"),
        "text_to_image_mean_rank": float(np.mean(text_to_image)) if len(text_to_image) else float("nan"),
        "text_to_image_median_rank": float(np.median(text_to_image)) if len(text_to_image) else float("nan"),
    }
    for k in ks:
        result[f"image_to_text_recall@{k}"] = float(np.mean(image_to_text <= k)) if len(image_to_text) else 0.0
        result[f"text_to_image_recall@{k}"] = float(np.mean(text_to_image <= k)) if len(text_to_image) else 0.0
    result["mean_cosine_diagonal"] = float(np.mean(np.sum((image_embeddings / np.maximum(np.linalg.norm(image_embeddings, axis=1, keepdims=True), 1e-12)) * (text_embeddings / np.maximum(np.linalg.norm(text_embeddings, axis=1, keepdims=True), 1e-12)), axis=1))) if len(image_embeddings) else float("nan")
    return result


def retrieval_examples(image_embeddings: np.ndarray, text_embeddings: np.ndarray, sample_ids: list[str], top_k: int = 5) -> list[dict[str, object]]:
    image = image_embeddings / np.maximum(np.linalg.norm(image_embeddings, axis=1, keepdims=True), 1e-12)
    text = text_embeddings / np.maximum(np.linalg.norm(text_embeddings, axis=1, keepdims=True), 1e-12)
    order = np.argsort(-(image @ text.T), axis=1)[:, :top_k]
    return [{"query_image": sample_ids[index], "retrieved_text_ids": [sample_ids[item] for item in row]} for index, row in enumerate(order)]
