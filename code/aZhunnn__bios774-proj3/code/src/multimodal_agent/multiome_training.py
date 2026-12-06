"""Lightweight sparse-aware RNA/ATAC joint representation training."""

from __future__ import annotations

import json
import random
import time
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import torch
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score, silhouette_score
from torch import nn

from .contracts import PreprocessingStep
from .multiome import MultiomeData, MultiomePreprocessor
from .retrieval import retrieval_metrics


@dataclass(frozen=True)
class MultiomeTrainingConfig:
    output_dir: Path
    seed: int = 2026
    latent_dim: int = 16
    batch_size: int = 32
    epochs: int = 5
    learning_rate: float = 1e-3
    patience: int = 2
    device: str = "auto"
    strategy: str = "paired_omics_contrastive"
    n_clusters: int = 8
    hidden_dim: int = 64
    reconstruction_weight: float = 1.0
    alignment_weight: float = 0.1
    preprocessing: tuple[PreprocessingStep, ...] | None = None


def _preprocessing_parameters(data: MultiomeData, config: MultiomeTrainingConfig) -> dict[str, object]:
    """Translate a validated plan into concrete sparse preprocessing settings."""
    parameters: dict[str, object] = {"rna_max_features": data.schema.get("max_rna_features"), "atac_max_features": data.schema.get("max_atac_features"), "atac_min_cells": 1, "lsi_components": max(2, config.latent_dim)}
    for step in config.preprocessing or ():
        if step.operation == "select_features" and "max_features" in step.parameters:
            parameters["rna_max_features"] = int(step.parameters["max_features"])
        elif step.operation == "filter_sparse_features" and "min_cells" in step.parameters:
            parameters["atac_min_cells"] = int(step.parameters["min_cells"])
        elif step.operation == "lsi" and "components" in step.parameters:
            parameters["lsi_components"] = int(step.parameters["components"])
    # Dataset-level pilot caps remain authoritative even when an LLM requests
    # a larger feature budget. The requested plan is retained in the trace;
    # this effective value is what reaches the sparse preprocessor.
    schema_keys = {"rna_max_features": "max_rna_features", "atac_max_features": "max_atac_features"}
    for key, schema_key in schema_keys.items():
        configured = data.schema.get(schema_key)
        if configured is not None and parameters[key] is not None:
            parameters[key] = min(int(parameters[key]), int(configured))
    return parameters


class SparseProjection(nn.Module):
    def __init__(self, input_dim: int, latent_dim: int) -> None:
        super().__init__()
        self.net = nn.Sequential(nn.Linear(input_dim, max(latent_dim * 2, 8)), nn.GELU(), nn.Linear(max(latent_dim * 2, 8), latent_dim))

    def forward(self, values: torch.Tensor) -> torch.Tensor:
        return nn.functional.normalize(self.net(values), dim=1)


class MultiomeAutoencoder(nn.Module):
    """Two modality-specific encoders/decoders with a shared cell latent."""

    def __init__(self, rna_dim: int, atac_dim: int, hidden_dim: int, latent_dim: int) -> None:
        super().__init__()
        self.rna_encoder = nn.Sequential(nn.Linear(rna_dim, hidden_dim), nn.GELU(), nn.Linear(hidden_dim, latent_dim))
        self.atac_encoder = nn.Sequential(nn.Linear(atac_dim, hidden_dim), nn.GELU(), nn.Linear(hidden_dim, latent_dim))
        self.rna_decoder = nn.Sequential(nn.Linear(latent_dim, hidden_dim), nn.GELU(), nn.Linear(hidden_dim, rna_dim))
        self.atac_decoder = nn.Sequential(nn.Linear(latent_dim, hidden_dim), nn.GELU(), nn.Linear(hidden_dim, atac_dim))

    def forward(self, rna: torch.Tensor, atac: torch.Tensor) -> dict[str, torch.Tensor]:
        rna_latent = self.rna_encoder(rna)
        atac_latent = self.atac_encoder(atac)
        joint = (rna_latent + atac_latent) / 2.0
        return {
            "rna_latent": rna_latent,
            "atac_latent": atac_latent,
            "joint": joint,
            "rna_reconstruction": self.rna_decoder(joint),
            "atac_reconstruction": self.atac_decoder(joint),
        }


def _autoencoder_loss(outputs: dict[str, torch.Tensor], rna: torch.Tensor, atac: torch.Tensor, reconstruction_weight: float, alignment_weight: float) -> tuple[torch.Tensor, dict[str, float]]:
    rna_mse = nn.functional.mse_loss(outputs["rna_reconstruction"], rna)
    atac_mse = nn.functional.mse_loss(outputs["atac_reconstruction"], atac)
    alignment = nn.functional.mse_loss(outputs["rna_latent"], outputs["atac_latent"])
    loss = reconstruction_weight * (rna_mse + atac_mse) + alignment_weight * alignment
    return loss, {"rna_reconstruction_mse": float(rna_mse.detach().cpu()), "atac_reconstruction_mse": float(atac_mse.detach().cpu()), "latent_alignment_mse": float(alignment.detach().cpu())}


def _seed(seed: int) -> None:
    random.seed(seed); np.random.seed(seed); torch.manual_seed(seed)


def _contrastive_loss(rna: torch.Tensor, atac: torch.Tensor) -> torch.Tensor:
    logits = rna @ atac.T / 0.1
    labels = torch.arange(len(logits), device=logits.device)
    return (nn.functional.cross_entropy(logits, labels) + nn.functional.cross_entropy(logits.T, labels)) / 2


def _cluster_metrics(embedding: np.ndarray, labels: dict[str, str], barcodes: tuple[str, ...], n_clusters: int, seed: int) -> dict[str, float | int | str]:
    if len(embedding) < 2:
        return {"n_clusters": 0, "status": "insufficient_cells"}
    count = max(2, min(n_clusters, len(embedding) - 1))
    assignments = KMeans(n_clusters=count, random_state=seed, n_init=5).fit_predict(embedding)
    result: dict[str, float | int | str] = {"n_clusters": int(count), "silhouette": float(silhouette_score(embedding, assignments)) if len(set(assignments)) > 1 else 0.0, "status": "unsupervised_clusters"}
    known = [(index, labels[barcode]) for index, barcode in enumerate(barcodes) if barcode in labels]
    if len({label for _, label in known}) >= 2 and len(known) >= 2:
        indices = [index for index, _ in known]
        truth = [label for _, label in known]
        result["ari"] = float(adjusted_rand_score(truth, assignments[indices]))
        result["nmi"] = float(normalized_mutual_info_score(truth, assignments[indices]))
        result["status"] = "reference_labels_available"
    return result


def run_multiome_autoencoder(data: MultiomeData, config: MultiomeTrainingConfig) -> dict[str, object]:
    """Train the reconstruction-based Multiome strategy on real splits."""
    _seed(config.seed)
    output = Path(config.output_dir); output.mkdir(parents=True, exist_ok=True)
    device_name = "cuda" if config.device == "auto" and torch.cuda.is_available() else (config.device if config.device != "auto" else "cpu")
    device = torch.device(device_name)
    preprocessing_parameters = _preprocessing_parameters(data, config)
    preprocessor = MultiomePreprocessor(lsi_components=int(preprocessing_parameters["lsi_components"]), max_rna_features=preprocessing_parameters["rna_max_features"], max_atac_features=preprocessing_parameters["atac_max_features"], atac_min_cells=int(preprocessing_parameters["atac_min_cells"]))
    preprocessor.fit(data, data.splits["train"])
    train_rna, train_atac = preprocessor.transform(data, data.splits["train"])
    valid_indices = data.splits["valid"] or data.splits["train"][: min(2, len(data.splits["train"]))]
    valid_rna, valid_atac = preprocessor.transform(data, valid_indices)
    test_indices = data.splits["test"] or data.splits["valid"] or data.splits["train"]
    test_rna, test_atac = preprocessor.transform(data, test_indices)
    model = MultiomeAutoencoder(train_rna.shape[1], train_atac.shape[1], config.hidden_dim, config.latent_dim).to(device)
    optimizer = torch.optim.Adam(model.parameters(), lr=config.learning_rate)
    checkpoint = output / "checkpoints" / "best.pt"
    best = float("inf"); stale = 0; history: list[dict[str, float | int]] = []; start = time.perf_counter()
    for epoch in range(config.epochs):
        model.train()
        order = np.random.default_rng(config.seed + epoch).permutation(len(train_rna))
        losses: list[float] = []; components: list[dict[str, float]] = []
        for start_index in range(0, len(order), config.batch_size):
            batch = order[start_index:start_index + config.batch_size]
            rna_batch = torch.from_numpy(train_rna[batch]).to(device)
            atac_batch = torch.from_numpy(train_atac[batch]).to(device)
            loss, component = _autoencoder_loss(model(rna_batch, atac_batch), rna_batch, atac_batch, config.reconstruction_weight, config.alignment_weight)
            if not torch.isfinite(loss):
                raise FloatingPointError("Non-finite Multiome autoencoder loss.")
            optimizer.zero_grad(); loss.backward(); optimizer.step()
            losses.append(float(loss.detach().cpu())); components.append(component)
        model.eval()
        with torch.no_grad():
            valid_outputs = model(torch.from_numpy(valid_rna).to(device), torch.from_numpy(valid_atac).to(device))
            validation_loss, validation_components = _autoencoder_loss(valid_outputs, torch.from_numpy(valid_rna).to(device), torch.from_numpy(valid_atac).to(device), config.reconstruction_weight, config.alignment_weight)
        validation_value = float(validation_loss.cpu())
        history.append({"epoch": epoch + 1, "train_loss": float(np.mean(losses)) if losses else float("inf"), "validation_loss": validation_value, **validation_components})
        if validation_value < best:
            best = validation_value; stale = 0; checkpoint.parent.mkdir(parents=True, exist_ok=True)
            # Keep the checkpoint weights-only so safe PyTorch loading is
            # compatible with Path-valued training configurations.
            torch.save({"model": model.state_dict(), "best_validation_loss": best}, checkpoint)
        else:
            stale += 1
            if stale >= config.patience:
                break
    if checkpoint.exists():
        model.load_state_dict(torch.load(checkpoint, map_location=device, weights_only=True)["model"])
    model.eval()
    with torch.no_grad():
        test_outputs = model(torch.from_numpy(test_rna).to(device), torch.from_numpy(test_atac).to(device))
        test_loss, test_components = _autoencoder_loss(test_outputs, torch.from_numpy(test_rna).to(device), torch.from_numpy(test_atac).to(device), config.reconstruction_weight, config.alignment_weight)
    rna_embedding = test_outputs["rna_latent"].cpu().numpy(); atac_embedding = test_outputs["atac_latent"].cpu().numpy(); joint_embedding = test_outputs["joint"].cpu().numpy()
    retrieval = retrieval_metrics(rna_embedding, atac_embedding)
    metrics = {
        "cross_modal": {
            "rna_to_atac_mean_rank": retrieval["image_to_text_mean_rank"], "rna_to_atac_median_rank": retrieval["image_to_text_median_rank"], "rna_to_atac_recall@1": retrieval["image_to_text_recall@1"], "rna_to_atac_recall@5": retrieval["image_to_text_recall@5"], "rna_to_atac_recall@10": retrieval["image_to_text_recall@10"], "atac_to_rna_mean_rank": retrieval["text_to_image_mean_rank"], "atac_to_rna_median_rank": retrieval["text_to_image_median_rank"], "atac_to_rna_recall@1": retrieval["text_to_image_recall@1"], "atac_to_rna_recall@5": retrieval["text_to_image_recall@5"], "atac_to_rna_recall@10": retrieval["text_to_image_recall@10"], "mean_cosine_diagonal": retrieval["mean_cosine_diagonal"], "n_pairs": retrieval["n_pairs"]},
        "clustering": _cluster_metrics(joint_embedding, data.labels, tuple(data.rna.barcodes[index] for index in test_indices), config.n_clusters, config.seed),
        "reconstruction": {**test_components, "total_loss": float(test_loss.cpu())},
        "n_train_cells": len(train_rna), "n_test_cells": len(test_rna),
    }
    np.save(output / "rna_embeddings.npy", rna_embedding); np.save(output / "atac_embeddings.npy", atac_embedding); np.save(output / "joint_embeddings.npy", joint_embedding)
    (output / "evaluation_metrics.json").write_text(json.dumps(metrics, indent=2, sort_keys=True) + "\n")
    (output / "training_config.json").write_text(json.dumps({**asdict(config), "output_dir": str(output), "device_resolved": str(device), "elapsed_seconds": time.perf_counter() - start}, default=str, indent=2, sort_keys=True) + "\n")
    training_config = {**asdict(config), "output_dir": str(config.output_dir)}
    return {"metrics": metrics, "history": history, "checkpoint": str(checkpoint), "device": str(device), "epochs_ran": len(history), "test_cells": len(test_indices), "preprocessing": {"steps": [step.to_dict() for step in config.preprocessing] if config.preprocessing else None, "parameters_applied": preprocessing_parameters, "fit_indices": list(data.splits["train"])}, "model": "modality_specific_encoders_shared_latent_decoders", "loss": "weighted_rna_atac_reconstruction_plus_latent_alignment", "training_config": training_config}


def run_multiome_training(data: MultiomeData, config: MultiomeTrainingConfig) -> dict[str, object]:
    if config.strategy == "multimodal_autoencoder":
        return run_multiome_autoencoder(data, config)
    _seed(config.seed)
    output = Path(config.output_dir); output.mkdir(parents=True, exist_ok=True)
    device_name = "cuda" if config.device == "auto" and torch.cuda.is_available() else (config.device if config.device != "auto" else "cpu")
    device = torch.device(device_name)
    preprocessing_parameters = _preprocessing_parameters(data, config)
    preprocessor = MultiomePreprocessor(lsi_components=int(preprocessing_parameters["lsi_components"]), max_rna_features=preprocessing_parameters["rna_max_features"], max_atac_features=preprocessing_parameters["atac_max_features"], atac_min_cells=int(preprocessing_parameters["atac_min_cells"]))
    preprocessor.fit(data, data.splits["train"])
    train_rna, train_atac = preprocessor.transform(data, data.splits["train"])
    valid_rna, valid_atac = preprocessor.transform(data, data.splits["valid"] or data.splits["train"][: min(2, len(data.splits["train"]))])
    test_indices = data.splits["test"] or data.splits["valid"] or data.splits["train"]
    test_rna, test_atac = preprocessor.transform(data, test_indices)
    rna_encoder = SparseProjection(train_rna.shape[1], config.latent_dim).to(device)
    atac_encoder = SparseProjection(train_atac.shape[1], config.latent_dim).to(device)
    history: list[dict[str, float | int]] = []
    checkpoint = output / "checkpoints" / "best.pt"
    best = float("inf"); stale = 0; start = time.perf_counter()
    optimizer = torch.optim.Adam(list(rna_encoder.parameters()) + list(atac_encoder.parameters()), lr=config.learning_rate)
    for epoch in range(config.epochs):
        rna_encoder.train(); atac_encoder.train()
        order = np.random.default_rng(config.seed + epoch).permutation(len(train_rna))
        losses: list[float] = []
        for start_index in range(0, len(order), config.batch_size):
            batch = order[start_index:start_index + config.batch_size]
            if len(batch) < 2:
                continue
            rna_batch = torch.from_numpy(train_rna[batch]).to(device)
            atac_batch = torch.from_numpy(train_atac[batch]).to(device)
            loss = _contrastive_loss(rna_encoder(rna_batch), atac_encoder(atac_batch))
            if not torch.isfinite(loss):
                raise FloatingPointError("Non-finite RNA/ATAC contrastive loss.")
            optimizer.zero_grad(); loss.backward(); optimizer.step(); losses.append(float(loss.detach().cpu()))
        train_loss = float(np.mean(losses)) if losses else float("inf")
        rna_encoder.eval(); atac_encoder.eval()
        with torch.no_grad():
            validation_loss = float(_contrastive_loss(rna_encoder(torch.from_numpy(valid_rna).to(device)), atac_encoder(torch.from_numpy(valid_atac).to(device))).cpu()) if len(valid_rna) >= 2 else train_loss
        history.append({"epoch": epoch + 1, "train_loss": train_loss, "validation_loss": validation_loss})
        if validation_loss < best:
            best = validation_loss; stale = 0; checkpoint.parent.mkdir(parents=True, exist_ok=True)
            torch.save({"rna_encoder": rna_encoder.state_dict(), "atac_encoder": atac_encoder.state_dict(), "config": asdict(config), "best_validation_loss": best}, checkpoint)
        else:
            stale += 1
            if stale >= config.patience:
                break
    with torch.no_grad():
        rna_embedding = rna_encoder(torch.from_numpy(test_rna).to(device)).cpu().numpy()
        atac_embedding = atac_encoder(torch.from_numpy(test_atac).to(device)).cpu().numpy()
    joint_embedding = (rna_embedding + atac_embedding) / 2.0
    joint_embedding /= np.maximum(np.linalg.norm(joint_embedding, axis=1, keepdims=True), 1e-12)
    retrieval = retrieval_metrics(rna_embedding, atac_embedding)
    metrics = {
        "cross_modal": {
            "rna_to_atac_mean_rank": retrieval["image_to_text_mean_rank"],
            "rna_to_atac_median_rank": retrieval["image_to_text_median_rank"],
            "rna_to_atac_recall@1": retrieval["image_to_text_recall@1"],
            "rna_to_atac_recall@5": retrieval["image_to_text_recall@5"],
            "rna_to_atac_recall@10": retrieval["image_to_text_recall@10"],
            "atac_to_rna_mean_rank": retrieval["text_to_image_mean_rank"],
            "atac_to_rna_median_rank": retrieval["text_to_image_median_rank"],
            "atac_to_rna_recall@1": retrieval["text_to_image_recall@1"],
            "atac_to_rna_recall@5": retrieval["text_to_image_recall@5"],
            "atac_to_rna_recall@10": retrieval["text_to_image_recall@10"],
            "mean_cosine_diagonal": retrieval["mean_cosine_diagonal"],
            "n_pairs": retrieval["n_pairs"],
        },
        "clustering": _cluster_metrics(joint_embedding, data.labels, tuple(data.rna.barcodes[index] for index in test_indices), config.n_clusters, config.seed),
        "n_train_cells": len(train_rna),
        "n_test_cells": len(test_rna),
    }
    np.save(output / "rna_embeddings.npy", rna_embedding); np.save(output / "atac_embeddings.npy", atac_embedding); np.save(output / "joint_embeddings.npy", joint_embedding)
    (output / "evaluation_metrics.json").write_text(json.dumps(metrics, indent=2, sort_keys=True) + "\n")
    (output / "training_config.json").write_text(json.dumps({**asdict(config), "output_dir": str(output), "device_resolved": str(device), "elapsed_seconds": time.perf_counter() - start}, default=str, indent=2, sort_keys=True) + "\n")
    training_config = {**asdict(config), "output_dir": str(config.output_dir)}
    return {"metrics": metrics, "history": history, "checkpoint": str(checkpoint), "device": str(device), "epochs_ran": len(history), "test_cells": len(test_indices), "preprocessing": {"steps": [step.to_dict() for step in config.preprocessing] if config.preprocessing else None, "parameters_applied": preprocessing_parameters, "fit_indices": list(data.splits["train"])}, "training_config": training_config}
