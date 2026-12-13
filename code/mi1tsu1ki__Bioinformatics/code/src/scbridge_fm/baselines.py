"""Classical bioinformatics and deep MLP baselines for rigorous cross-platform comparison."""

from __future__ import annotations

import time
from typing import Any

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, f1_score, recall_score
from sklearn.neighbors import KNeighborsClassifier
from sklearn.svm import LinearSVC
from torch.utils.data import DataLoader, TensorDataset

from scbridge_fm.data import BenchmarkSplit
from scbridge_fm.losses import build_class_weights


def evaluate_predictions(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    class_names: list[str],
    train_counts: np.ndarray | None = None,
) -> dict[str, Any]:
    acc = float(accuracy_score(y_true, y_pred))
    present_test = sorted(set(int(v) for v in np.unique(y_true).tolist()))
    # Nature Methods scGPT protocol: Macro-F1 over all ground-truth classes present in the test cohort
    macro_f1 = float(f1_score(y_true, y_pred, labels=present_test, average="macro", zero_division=0))
    union_macro_f1 = float(f1_score(y_true, y_pred, average="macro", zero_division=0))
    weighted_f1 = float(f1_score(y_true, y_pred, labels=present_test, average="weighted", zero_division=0))
    per_class_f1 = f1_score(y_true, y_pred, labels=list(range(len(class_names))), average=None, zero_division=0)
    per_class_rec = recall_score(y_true, y_pred, labels=list(range(len(class_names))), average=None, zero_division=0)

    # Rare cell types: bottom 30% classes by training frequency (that exist in test)
    present_set = set(present_test)
    if train_counts is not None:
        order = np.argsort(train_counts)
        rare_ids = [int(i) for i in order if int(i) in present_set][: max(3, len(present_set) // 3)]
    else:
        counts = np.bincount(y_true, minlength=len(class_names))
        order = np.argsort(counts)
        rare_ids = [int(i) for i in order if int(i) in present_set][: max(3, len(present_set) // 3)]

    rare_recall = float(np.mean([per_class_rec[i] for i in rare_ids])) if rare_ids else 0.0
    rare_f1 = float(np.mean([per_class_f1[i] for i in rare_ids])) if rare_ids else 0.0

    return {
        "accuracy": round(acc, 4),
        "macro_f1": round(macro_f1, 4),
        "union_macro_f1": round(union_macro_f1, 4),
        "weighted_f1": round(weighted_f1, 4),
        "rare_recall": round(rare_recall, 4),
        "rare_f1": round(rare_f1, 4),
        "n_present_test_classes": len(present_test),
        "rare_classes": [class_names[i] for i in rare_ids],
        "per_class_f1": {class_names[i]: round(float(per_class_f1[i]), 4) for i in range(len(class_names))},
        "per_class_recall": {class_names[i]: round(float(per_class_rec[i]), 4) for i in range(len(class_names))},
    }


class BaselineMLP(nn.Module):
    def __init__(self, in_dim: int, n_classes: int, hidden: int = 256) -> None:
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(in_dim, hidden),
            nn.LayerNorm(hidden),
            nn.GELU(),
            nn.Dropout(0.2),
            nn.Linear(hidden, hidden),
            nn.LayerNorm(hidden),
            nn.GELU(),
            nn.Dropout(0.15),
        )
        self.head = nn.Linear(hidden, n_classes)

    def forward(self, x: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        z = self.net(x)
        return self.head(z), z


def train_baseline_mlp(
    split: BenchmarkSplit,
    device: torch.device,
    epochs: int = 25,
    batch_size: int = 128,
    seed: int = 42,
) -> tuple[BaselineMLP, dict[str, Any]]:
    torch.manual_seed(seed)
    model = BaselineMLP(split.x_train.shape[1], len(split.class_names), hidden=256).to(device)
    weights = build_class_weights(torch.from_numpy(split.y_train), len(split.class_names)).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=1.5e-3, weight_decay=1e-2)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)

    tr_loader = DataLoader(
        TensorDataset(torch.from_numpy(split.x_train), torch.from_numpy(split.y_train)),
        batch_size=batch_size,
        shuffle=True,
    )
    t0 = time.time()
    best_val_f1 = -1.0
    best_state = None
    x_val_t = torch.from_numpy(split.x_val).to(device)

    for _ in range(epochs):
        model.train()
        for xb, yb in tr_loader:
            xb, yb = xb.to(device), yb.to(device)
            opt.zero_grad(set_to_none=True)
            logits, _ = model(xb)
            loss = F.cross_entropy(logits, yb, weight=weights)
            loss.backward()
            opt.step()
        sched.step()

        model.eval()
        with torch.no_grad():
            val_logits, _ = model(x_val_t)
            val_pred = val_logits.argmax(dim=-1).cpu().numpy()
            vf1 = float(f1_score(split.y_val, val_pred, average="macro", zero_division=0))
            if vf1 > best_val_f1:
                best_val_f1 = vf1
                best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}

    if best_state is not None:
        model.load_state_dict(best_state)
    model.eval()
    with torch.no_grad():
        te_logits, _ = model(torch.from_numpy(split.x_test).to(device))
        te_pred = te_logits.argmax(dim=-1).cpu().numpy()

    tr_counts = np.bincount(split.y_train, minlength=len(split.class_names))
    metrics = evaluate_predictions(split.y_test, te_pred, split.class_names, train_counts=tr_counts)
    metrics["train_sec"] = round(time.time() - t0, 2)
    metrics["val_macro_f1"] = round(best_val_f1, 4)
    return model, metrics


def run_all_baselines(split: BenchmarkSplit, device: torch.device, seed: int = 42) -> tuple[dict[str, dict[str, Any]], BaselineMLP]:
    """Run PCA+kNN (Scanpy-style), Logistic Regression, Linear SVM, and Deep MLP baselines."""
    results: dict[str, dict[str, Any]] = {}
    tr_counts = np.bincount(split.y_train, minlength=len(split.class_names))

    # 1. Scanpy-style PCA(50) + kNN(15)
    t0 = time.time()
    n_comp = min(50, split.x_train.shape[0] - 1, split.x_train.shape[1])
    pca = PCA(n_components=n_comp, random_state=seed)
    z_tr = pca.fit_transform(split.x_train)
    z_te = pca.transform(split.x_test)
    knn = KNeighborsClassifier(n_neighbors=15, metric="cosine", weights="distance", n_jobs=-1)
    knn.fit(z_tr, split.y_train)
    pred_knn = knn.predict(z_te)
    m_knn = evaluate_predictions(split.y_test, pred_knn, split.class_names, train_counts=tr_counts)
    m_knn["train_sec"] = round(time.time() - t0, 2)
    results["PCA+kNN (Scanpy-style)"] = m_knn

    # 2. Logistic Regression (L2, class-balanced)
    t0 = time.time()
    lr = LogisticRegression(C=0.5, max_iter=300, class_weight="balanced", random_state=seed)
    lr.fit(split.x_train, split.y_train)
    pred_lr = lr.predict(split.x_test)
    m_lr = evaluate_predictions(split.y_test, pred_lr, split.class_names, train_counts=tr_counts)
    m_lr["train_sec"] = round(time.time() - t0, 2)
    results["Logistic Regression"] = m_lr

    # 3. Linear SVM (single-cell gold classical baseline)
    t0 = time.time()
    svm = LinearSVC(C=0.2, class_weight="balanced", max_iter=1500, random_state=seed)
    svm.fit(split.x_train, split.y_train)
    pred_svm = svm.predict(split.x_test)
    m_svm = evaluate_predictions(split.y_test, pred_svm, split.class_names, train_counts=tr_counts)
    m_svm["train_sec"] = round(time.time() - t0, 2)
    results["Linear SVM"] = m_svm

    # 4. Deep MLP (PyTorch)
    mlp_model, m_mlp = train_baseline_mlp(split, device=device, epochs=25, seed=seed)
    results["Deep MLP"] = m_mlp

    return results, mlp_model
