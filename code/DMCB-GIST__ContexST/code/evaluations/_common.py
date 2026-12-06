from __future__ import annotations
import json
import os
import re
import warnings
from datetime import datetime
from typing import Tuple, List, Dict
import numpy as np
import pandas as pd
import scanpy as sc
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import DataLoader, TensorDataset
from sklearn.model_selection import train_test_split
from sklearn.metrics import f1_score, balanced_accuracy_score, mean_absolute_error
from sklearn.preprocessing import StandardScaler


PROJECT_ROOT = "."
EMB_OUTPUT_ROOT = os.path.join(PROJECT_ROOT, "emb_output")
LABELS_ROOT = os.path.join(PROJECT_ROOT, "ft_dataset/st_is/geneformer_processed")
RESULTS_ROOT = os.path.join(PROJECT_ROOT, "results")
EMB_PATH_TEMPLATES: Dict[str, List[str]] = {
    "cellplm_pe": [os.path.join(EMB_OUTPUT_ROOT, "cellplm_pe/{stem}.npy")],
    "geneformer": [os.path.join(EMB_OUTPUT_ROOT, "geneformer/{stem}.npy")],
    "nicheformer": [os.path.join(EMB_OUTPUT_ROOT, "nicheformer/{stem}.npy")],
    "stofm": [os.path.join(EMB_OUTPUT_ROOT, "stofm/{stem}.npy")],
    "contexst": [
        os.path.join(EMB_OUTPUT_ROOT, "contexst/epoch_2/{stem}.npy"),
        os.path.join(EMB_OUTPUT_ROOT, "contexst/{stem}.npy"),
    ],
}
SEEDS = (42, 43, 44)
TRAIN_VALID_TEST = (0.7, 0.1, 0.2)
EPOCHS = 100
BATCH_SIZE = 32
LR = 0.0001
WEIGHT_DECAY = 1e-05
HIDDEN_DIM = 256
DROPOUT = 0.1
EARLY_STOP_PATIENCE = 10
_MEDIUM_RE = re.compile("-\\d+$")


def collapse_clust_annot(label: str) -> str:
    return _MEDIUM_RE.sub("", str(label))


def get_labels(adata, level: str) -> np.ndarray:
    if level == "easy":
        return adata.obs["cell_type"].astype(str).values
    if level == "hard":
        return adata.obs["clust_annot"].astype(str).values
    if level == "medium":
        return np.array([collapse_clust_annot(x) for x in adata.obs["clust_annot"]])
    raise ValueError(f"unknown level: {level}")


def resolve_emb_path(model: str, stem: str) -> str:
    if model in EMB_PATH_TEMPLATES:
        candidates = [t.format(stem=stem) for t in EMB_PATH_TEMPLATES[model]]
    elif "/" in model:
        candidates = [os.path.join(EMB_OUTPUT_ROOT, model, f"{stem}.npy")]
        head, tail = model.split("/", 1)
        if "/" not in tail:
            import glob

            pat = os.path.join(EMB_OUTPUT_ROOT, head, "*", tail, f"{stem}.npy")
            candidates += sorted(glob.glob(pat))
    else:
        raise KeyError(f"unknown model: {model}. known: {sorted(EMB_PATH_TEMPLATES)}")
    for p in candidates:
        if os.path.exists(p):
            return p
    raise FileNotFoundError(
        f"no embedding file found for model={model}, stem={stem}\n"
        + "tried:\n"
        + "\n".join(candidates)
    )


def _load_emb_adata(model: str, stem: str, *, fallback_subdir: str = "st_is"):
    emb_path = resolve_emb_path(model, stem) 
    labels_path = os.path.join(LABELS_ROOT, stem, f"{stem}.h5ad")
    if not os.path.exists(labels_path):
        labels_path = os.path.join(PROJECT_ROOT, "ft_dataset", fallback_subdir, f"{stem}.h5ad")
    emb = np.load(emb_path).astype(np.float32)
    adata = sc.read_h5ad(labels_path)
    if emb.shape[0] != adata.n_obs:
        raise ValueError(
            f"cell count mismatch for {model}/{stem}: emb={emb.shape[0]:,}, h5ad n_obs={adata.n_obs:,}\n  emb_path: {emb_path}\n  labels_path: {labels_path}"
        )
    return (emb, adata)


def load_emb_and_labels(model: str, stem: str, level: str) -> Tuple[np.ndarray, np.ndarray]:
    emb, adata = _load_emb_adata(model, stem)
    labels = get_labels(adata, level)
    return (emb, labels)


def _drop_by_obs_mask(adata, drop_by_obs: Dict[str, Tuple[str, ...]]):
    keep = np.ones(adata.n_obs, dtype=bool) 
    msgs = []
    for col, vals in drop_by_obs.items():
        if col not in adata.obs.columns:
            msgs.append(f"(skipped: obs column '{col}' not present)")
            continue
        drop_set = set(map(str, vals)) 
        col_vals = adata.obs[col].astype(str).values
        m = np.isin(col_vals, list(drop_set))
        msgs.append(f"{col} {sorted(drop_set)}: {int(m.sum())} cells")
        keep &= ~m
    return (keep, int((~keep).sum()), "; ".join(msgs))


class MLP3(nn.Module):

    def __init__(self, in_dim: int, hidden_dim: int, num_classes: int, dropout: float):
        super().__init__()
        self.fc1 = nn.Linear(in_dim, hidden_dim)
        self.fc2 = nn.Linear(hidden_dim, hidden_dim)
        self.fc3 = nn.Linear(hidden_dim, num_classes)
        self.dropout = nn.Dropout(dropout)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        x = F.gelu(self.fc1(x))
        x = self.dropout(x)
        x = F.gelu(self.fc2(x))
        x = self.dropout(x)
        return self.fc3(x)


def _set_seed(seed: int):
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _stratified_7_1_2(y: np.ndarray, seed: int):
    idx = np.arange(len(y))
    idx_trva, idx_te = train_test_split(
        idx, test_size=TRAIN_VALID_TEST[2], random_state=seed, stratify=y
    )
    valid_share_of_remaining = TRAIN_VALID_TEST[1] / (
        TRAIN_VALID_TEST[0] + TRAIN_VALID_TEST[1]
    )
    idx_tr, idx_va = train_test_split(
        idx_trva,
        test_size=valid_share_of_remaining,
        random_state=seed,
        stratify=y[idx_trva],
    )
    return (idx_tr, idx_va, idx_te)


def _save_predictions_npz(json_save_path: str, classes: np.ndarray, per_seed: List[Dict]) -> str:
    npz_path = os.path.splitext(json_save_path)[0] + ".preds.npz"
    arrs = {"classes": np.asarray(classes, dtype=object)}
    for r in per_seed:
        s = r["seed"]
        if "_y_true" in r:
            arrs[f"y_true_seed{s}"] = np.asarray(r.pop("_y_true"), dtype=np.int32)
        if "_y_pred" in r:
            arrs[f"y_pred_seed{s}"] = np.asarray(r.pop("_y_pred"), dtype=np.int32)
        if "_test_idx" in r:
            arrs[f"test_idx_seed{s}"] = np.asarray(r.pop("_test_idx"), dtype=np.int32)
    np.savez(npz_path, **arrs)
    return npz_path


def _to_loader(X: np.ndarray, y: np.ndarray, batch_size: int, shuffle: bool):
    ds = TensorDataset(torch.from_numpy(X), torch.from_numpy(y).long())
    return DataLoader(ds, batch_size=batch_size, shuffle=shuffle, drop_last=False)


def _evaluate(model: nn.Module, loader: DataLoader, device) -> Tuple[float, float, np.ndarray, np.ndarray]:
    model.eval()
    all_pred, all_true = ([], [])
    with torch.no_grad():
        for x, y in loader:
            logits = model(x.to(device))
            all_pred.append(logits.argmax(dim=-1).cpu().numpy())
            all_true.append(y.numpy())
    yp = np.concatenate(all_pred)
    yt = np.concatenate(all_true)
    macro_f1 = f1_score(yt, yp, average="macro", zero_division=0) 
    bal_acc = balanced_accuracy_score(yt, yp) 
    return (macro_f1, bal_acc, yp, yt)


def _train_one_seed(emb: np.ndarray, y_int: np.ndarray, num_classes: int, seed: int, device) -> Dict[str, float]:
    _set_seed(seed)
    idx_tr, idx_va, idx_te = _stratified_7_1_2(y_int, seed)
    scaler = StandardScaler().fit(emb[idx_tr])
    Xtr = scaler.transform(emb[idx_tr]).astype(np.float32)
    Xva = scaler.transform(emb[idx_va]).astype(np.float32)
    Xte = scaler.transform(emb[idx_te]).astype(np.float32)
    ytr, yva, yte = (y_int[idx_tr], y_int[idx_va], y_int[idx_te])
    train_loader = _to_loader(Xtr, ytr, BATCH_SIZE, shuffle=True)
    valid_loader = _to_loader(Xva, yva, BATCH_SIZE, shuffle=False)
    test_loader = _to_loader(Xte, yte, BATCH_SIZE, shuffle=False)
    model = MLP3(emb.shape[1], HIDDEN_DIM, num_classes, DROPOUT).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    crit = nn.CrossEntropyLoss()
    best_va_f1 = -1.0
    best_state = None
    bad_epochs = 0
    for epoch in range(1, EPOCHS + 1):
        model.train()
        for x, yy in train_loader:
            opt.zero_grad()
            loss = crit(model(x.to(device)), yy.to(device))
            loss.backward()
            opt.step()
        va_f1, _, _, _ = _evaluate(model, valid_loader, device)
        if va_f1 > best_va_f1:
            best_va_f1 = va_f1
            best_state = {
                k: v.detach().cpu().clone() for k, v in model.state_dict().items()
            }
            bad_epochs = 0
        else:
            bad_epochs += 1
            if bad_epochs >= EARLY_STOP_PATIENCE:
                break
    model.load_state_dict(best_state)
    te_f1, te_ba, yp_te, yt_te = _evaluate(model, test_loader, device)
    return {
        "seed": seed,
        "valid_macro_f1": best_va_f1,
        "test_macro_f1": te_f1,
        "test_balanced_acc": te_ba,
        "n_train": len(idx_tr),
        "n_valid": len(idx_va),
        "n_test": len(idx_te),
        "_y_true": yt_te.astype(np.int32),
        "_y_pred": yp_te.astype(np.int32),
        "_test_idx": idx_te.astype(np.int32),
    }


def run(
    model: str,
    stem: str,
    level: str,
    *,
    device: str | None = None,
    verbose: bool = True,
    save: bool = True,
    save_path: str | None = None,
    drop_label_values: Tuple[str, ...] = (),
    drop_by_obs: Dict[str, Tuple[str, ...]] | None = None,
) -> Dict[str, float]:
    warnings.filterwarnings("ignore")
    if device is None:
        device = "cuda" if torch.cuda.is_available() else "cpu"
    device_t = torch.device(device)
    emb, adata = _load_emb_adata(model, stem)
    labels = get_labels(adata, level)
    if drop_by_obs:
        keep, n_drop, info = _drop_by_obs_mask(adata, drop_by_obs)
        if verbose:
            print(f"drop_by_obs: {info}  -> {n_drop} cells removed")
        emb, labels = (emb[keep], labels[keep])
    if drop_label_values:
        drop_set = set(map(str, drop_label_values))
        keep = ~pd.Series(labels).isin(drop_set).values
        if (~keep).any() and verbose:
            print(
                f"  [info] dropped {int((~keep).sum())} cells with label in {sorted(drop_set)}"
            )
        emb, labels = (emb[keep], labels[keep])
    s = pd.Series(labels)
    counts = s.value_counts()
    keep_classes = counts[counts >= 5].index # keep more than 5 cells
    keep_mask = s.isin(keep_classes).values
    if (~keep_mask).any():
        if verbose:
            dropped = sorted(counts[counts < 5].to_dict().items())
            print(
                f"  [info] dropped {(~keep_mask).sum()} cells from {len(counts) - len(keep_classes)} low-count classes (<5): {dropped}"
            )
        emb = emb[keep_mask]
        labels = labels[keep_mask]
    classes, y_int = np.unique(labels, return_inverse=True) 
    num_classes = len(classes)
    if verbose:
        print(f"== {model} | {stem} | {level} ==")
        print(f"  emb_dim:     {emb.shape[1]}")
        print(f"  n_cells:     {emb.shape[0]:,}")
        print(f"  n_classes:   {num_classes}")
        print(f"  device:      {device}")
    per_seed = []
    for s in SEEDS:
        res = _train_one_seed(emb, y_int, num_classes, s, device_t)
        per_seed.append(res)
        if verbose:
            print(f"seed={res['seed']}  test_macro_f1={res['test_macro_f1']:.4f}  test_balanced_acc={res['test_balanced_acc']:.4f}  (best valid_macro_f1={res['valid_macro_f1']:.4f})")
    f1s = np.array([r["test_macro_f1"] for r in per_seed])
    bas = np.array([r["test_balanced_acc"] for r in per_seed])
    summary = {
        "model": model,
        "stem": stem,
        "level": level,
        "n_classes": num_classes,
        "n_cells": int(emb.shape[0]),
        "macro_f1_mean": float(f1s.mean()),
        "macro_f1_std": float(f1s.std(ddof=0)),
        "balanced_acc_mean": float(bas.mean()),
        "balanced_acc_std": float(bas.std(ddof=0)),
        "per_seed": per_seed,
    }
    if verbose:
        print(
            f"Final macro-F1: {summary['macro_f1_mean']:.4f} ± {summary['macro_f1_std']:.4f}"
        )
        print(
            f"Final balanced acc: {summary['balanced_acc_mean']:.4f} ± {summary['balanced_acc_std']:.4f}"
        )
    if save:
        if save_path is None:
            out_dir = os.path.join(RESULTS_ROOT, model)
            os.makedirs(out_dir, exist_ok=True)
            save_path = os.path.join(out_dir, f"{stem}__{level}.json")
        else:
            os.makedirs(os.path.dirname(save_path), exist_ok=True)
        payload = {
            **summary,
            "config": {
                "seeds": list(SEEDS),
                "split": {
                    "train": TRAIN_VALID_TEST[0],
                    "valid": TRAIN_VALID_TEST[1],
                    "test": TRAIN_VALID_TEST[2],
                    "stratified_on": "label",
                },
                "epochs": EPOCHS,
                "batch_size": BATCH_SIZE,
                "lr": LR,
                "weight_decay": WEIGHT_DECAY,
                "hidden_dim": HIDDEN_DIM,
                "dropout": DROPOUT,
                "early_stop_patience": EARLY_STOP_PATIENCE,
                "classifier": "Linear-GELU-Linear-GELU-Linear (3-layer MLP)",
            },
            "saved_at": datetime.now().isoformat(timespec="seconds"),
        }
        preds_npz_path = _save_predictions_npz(save_path, classes, per_seed)
        payload["preds_npz_path"] = preds_npz_path
        with open(save_path, "w") as f:
            json.dump(payload, f, indent=2, ensure_ascii=False)
        if verbose:
            print(f"saved: {save_path}")
            print(f"preds: {preds_npz_path}")
        summary["saved_path"] = save_path
        summary["preds_npz_path"] = preds_npz_path
    return summary


STEM_ALIASES = {
    "msbrain_1_0": "Allen2022Molecular_aging_MsBrainAgingSpatialDonor_1_0",
    "msbrain_4_0": "Allen2022Molecular_aging_MsBrainAgingSpatialDonor_4_0",
}
CROSS_VALID_SHARE = 0.2


def _train_cross_one_seed(
    emb_tr: np.ndarray,
    y_tr: np.ndarray,
    emb_te: np.ndarray,
    y_te: np.ndarray,
    num_classes: int,
    seed: int,
    device,
    valid_share: float = CROSS_VALID_SHARE,
) -> Dict[str, float]:
    _set_seed(seed)
    idx = np.arange(len(y_tr))
    idx_train, idx_valid = train_test_split(
        idx, test_size=valid_share, random_state=seed, stratify=y_tr
    )
    scaler = StandardScaler().fit(emb_tr[idx_train])
    Xtr = scaler.transform(emb_tr[idx_train]).astype(np.float32)
    Xva = scaler.transform(emb_tr[idx_valid]).astype(np.float32)
    Xte = scaler.transform(emb_te).astype(np.float32)
    ytr, yva, yte = (y_tr[idx_train], y_tr[idx_valid], y_te)
    train_loader = _to_loader(Xtr, ytr, BATCH_SIZE, shuffle=True)
    valid_loader = _to_loader(Xva, yva, BATCH_SIZE, shuffle=False)
    test_loader = _to_loader(Xte, yte, BATCH_SIZE, shuffle=False)
    model = MLP3(emb_tr.shape[1], HIDDEN_DIM, num_classes, DROPOUT).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    crit = nn.CrossEntropyLoss()
    best_va_f1 = -1.0
    best_state = None
    bad_epochs = 0
    for epoch in range(1, EPOCHS + 1):
        model.train()
        for x, yy in train_loader:
            opt.zero_grad()
            loss = crit(model(x.to(device)), yy.to(device))
            loss.backward()
            opt.step()
        va_f1, _, _, _ = _evaluate(model, valid_loader, device)
        if va_f1 > best_va_f1:
            best_va_f1 = va_f1
            best_state = {
                k: v.detach().cpu().clone() for k, v in model.state_dict().items()
            }
            bad_epochs = 0
        else:
            bad_epochs += 1
            if bad_epochs >= EARLY_STOP_PATIENCE:
                break
    model.load_state_dict(best_state)
    te_f1, te_ba, yp_te, yt_te = _evaluate(model, test_loader, device)
    return {
        "seed": seed,
        "valid_macro_f1": best_va_f1,
        "test_macro_f1": te_f1,
        "test_balanced_acc": te_ba,
        "n_train": len(idx_train),
        "n_valid": len(idx_valid),
        "n_test": len(yte),
        "_y_true": yt_te.astype(np.int32),
        "_y_pred": yp_te.astype(np.int32),
    }


def run_cross(
    model: str,
    train_stem: str,
    test_stem: str,
    level: str,
    *,
    drop_label_values: Tuple[str, ...] = (),
    drop_by_obs: Dict[str, Tuple[str, ...]] | None = None,
    valid_share: float = CROSS_VALID_SHARE,
    device: str | None = None,
    verbose: bool = True,
    save: bool = True,
    save_path: str | None = None,
    save_tag: str | None = None,
) -> Dict:
    warnings.filterwarnings("ignore")
    if device is None:
        device = "cuda" if torch.cuda.is_available() else "cpu"
    device_t = torch.device(device)
    emb_tr_full, adata_tr = _load_emb_adata(model, train_stem)
    emb_te_full, adata_te = _load_emb_adata(model, test_stem)
    lab_tr_full = get_labels(adata_tr, level)
    lab_te_full = get_labels(adata_te, level)
    if drop_by_obs:
        keep_tr, n_tr, info_tr = _drop_by_obs_mask(adata_tr, drop_by_obs)
        keep_te, n_te, info_te = _drop_by_obs_mask(adata_te, drop_by_obs)
        if verbose:
            print(f"drop_by_obs train : {info_tr} -> {n_tr} cells removed")
            print(f"drop_by_obs test : {info_te} -> {n_te} cells removed")
        emb_tr_full, lab_tr_full = (emb_tr_full[keep_tr], lab_tr_full[keep_tr])
        emb_te_full, lab_te_full = (emb_te_full[keep_te], lab_te_full[keep_te])
    if drop_label_values:
        drop_set = set(map(str, drop_label_values))
        keep_tr = ~pd.Series(lab_tr_full).isin(drop_set).values
        keep_te = ~pd.Series(lab_te_full).isin(drop_set).values
        if verbose:
            print(f"Dropped {int((~keep_tr).sum())} train cells with label in {sorted(drop_set)}")
            print(f"Dropped {int((~keep_te).sum())} test cells with label in {sorted(drop_set)}")
        emb_tr_full, lab_tr_full = (emb_tr_full[keep_tr], lab_tr_full[keep_tr])
        emb_te_full, lab_te_full = (emb_te_full[keep_te], lab_te_full[keep_te])
    counts_tr = pd.Series(lab_tr_full).value_counts()
    enough_tr = set(counts_tr[counts_tr >= 5].index)
    shared = set(np.unique(lab_tr_full).tolist()) & set(np.unique(lab_te_full).tolist())
    keep_set = enough_tr & shared
    mask_tr = pd.Series(lab_tr_full).isin(keep_set).values
    mask_te = pd.Series(lab_te_full).isin(keep_set).values
    if verbose:
        dropped_tr = pd.Series(lab_tr_full)[~mask_tr].value_counts().to_dict()
        dropped_te = pd.Series(lab_te_full)[~mask_te].value_counts().to_dict()
        if dropped_tr:
            print(f"Dropped {(~mask_tr).sum()} train cells (unshared / <5): {sorted(dropped_tr.items())}")
        if dropped_te:
            print(f"Dropped {(~mask_te).sum()} test cells (class not in train): {sorted(dropped_te.items())}")
    emb_tr = emb_tr_full[mask_tr]
    lab_tr = lab_tr_full[mask_tr]
    emb_te = emb_te_full[mask_te]
    lab_te = lab_te_full[mask_te]
    classes = np.array(sorted(keep_set))
    cls_to_int = {c: i for i, c in enumerate(classes)}
    y_tr = np.array([cls_to_int[c] for c in lab_tr], dtype=np.int64)
    y_te = np.array([cls_to_int[c] for c in lab_te], dtype=np.int64)
    num_classes = len(classes)
    if verbose:
        print(f"== {model} | train={train_stem} -> test={test_stem} | {level} ==")
        print(f"emb_dim: {emb_tr.shape[1]}")
        print(f"n_train: {emb_tr.shape[0]:,}")
        print(f"n_test: {emb_te.shape[0]:,}")
        print(f"n_classes: {num_classes} (shared)")
        print(f"device: {device}")
    per_seed = []
    for s in SEEDS:
        res = _train_cross_one_seed(
            emb_tr,
            y_tr,
            emb_te,
            y_te,
            num_classes,
            s,
            device_t,
            valid_share=valid_share,
        )
        per_seed.append(res)
        if verbose:
            print(f"seed={res['seed']}  test_macro_f1={res['test_macro_f1']:.4f}  test_balanced_acc={res['test_balanced_acc']:.4f}  (best valid_macro_f1={res['valid_macro_f1']:.4f})")
    f1s = np.array([r["test_macro_f1"] for r in per_seed])
    bas = np.array([r["test_balanced_acc"] for r in per_seed])
    summary = {
        "model": model,
        "train_stem": train_stem,
        "test_stem": test_stem,
        "level": level,
        "n_classes": num_classes,
        "n_train_total": int(emb_tr.shape[0]),
        "n_test_total": int(emb_te.shape[0]),
        "macro_f1_mean": float(f1s.mean()),
        "macro_f1_std": float(f1s.std(ddof=0)),
        "balanced_acc_mean": float(bas.mean()),
        "balanced_acc_std": float(bas.std(ddof=0)),
        "per_seed": per_seed,
    }
    if verbose:
        print(
            f"macro-F1: {summary['macro_f1_mean']:.4f} ± {summary['macro_f1_std']:.4f}"
        )
        print(
            f"balanced acc: {summary['balanced_acc_mean']:.4f} ± {summary['balanced_acc_std']:.4f}"
        )
    if save:
        if save_path is None:
            out_dir = os.path.join(RESULTS_ROOT, model)
            os.makedirs(out_dir, exist_ok=True)
            tag = save_tag or f"{train_stem}__to__{test_stem}"
            save_path = os.path.join(out_dir, f"cross_{tag}__{level}.json")
        else:
            os.makedirs(os.path.dirname(save_path), exist_ok=True)
        payload = {
            **summary,
            "config": {
                "seeds": list(SEEDS),
                "split": {
                    "train": 1.0 - valid_share,
                    "valid": valid_share,
                    "test_dataset": test_stem,
                    "stratified_on": "label",
                },
                "epochs": EPOCHS,
                "batch_size": BATCH_SIZE,
                "lr": LR,
                "weight_decay": WEIGHT_DECAY,
                "hidden_dim": HIDDEN_DIM,
                "dropout": DROPOUT,
                "early_stop_patience": EARLY_STOP_PATIENCE,
                "classifier": "Linear-GELU-Linear-GELU-Linear (3-layer MLP)",
            },
            "saved_at": datetime.now().isoformat(timespec="seconds"),
        }
        preds_npz_path = _save_predictions_npz(save_path, classes, per_seed)
        payload["preds_npz_path"] = preds_npz_path
        with open(save_path, "w") as f:
            json.dump(payload, f, indent=2, ensure_ascii=False)
        if verbose:
            print(f"saved: {save_path}")
            print(f"preds: {preds_npz_path}")
        summary["saved_path"] = save_path
        summary["preds_npz_path"] = preds_npz_path
    return summary


def run_mouse_msbrain(model: str, train_alias: str, test_alias: str, level: str, **kwargs) -> Dict:
    tr_stem = STEM_ALIASES.get(train_alias, train_alias)
    te_stem = STEM_ALIASES.get(test_alias, test_alias)
    if train_alias.startswith("msbrain") or test_alias.startswith("msbrain"):
        kwargs.setdefault("drop_by_obs", {"cell_type": ("cell",)})
    kwargs.setdefault("save_tag", f"{train_alias}__to__{test_alias}")
    return run_cross(
        model=model, train_stem=tr_stem, test_stem=te_stem, level=level, **kwargs
    )


def _load_emb_and_obs_col(
    model: str, stem: str, label_col: str
) -> Tuple[np.ndarray, np.ndarray]:
    emb, adata = _load_emb_adata(model, stem)
    if label_col not in adata.obs.columns:
        raise KeyError(
            f"{stem}: obs column '{label_col}' not found\n  available: {list(adata.obs.columns)}"
        )
    labels = adata.obs[label_col].astype(str).values
    return (emb, labels)


def run_loo(
    model: str,
    train_stems: List[str],
    test_stem: str,
    label_col: str = "celltype",
    *,
    drop_label_values: Tuple[str, ...] = (),
    label_map: Dict[str, str] | None = None,
    valid_share: float = CROSS_VALID_SHARE,
    device: str | None = None,
    verbose: bool = True,
    save: bool = True,
    save_path: str | None = None,
    save_tag: str | None = None,
) -> Dict:
    warnings.filterwarnings("ignore")
    if device is None:
        device = "cuda" if torch.cuda.is_available() else "cpu"
    device_t = torch.device(device)
    emb_tr_list, lab_tr_list = ([], [])
    for s in train_stems:
        e, l = _load_emb_and_obs_col(model, s, label_col)
        emb_tr_list.append(e)
        lab_tr_list.append(l)
    emb_tr_full = np.concatenate(emb_tr_list, axis=0)
    lab_tr_full = np.concatenate(lab_tr_list, axis=0)
    emb_te_full, lab_te_full = _load_emb_and_obs_col(model, test_stem, label_col)
    if drop_label_values:
        drop_set = set(map(str, drop_label_values))
        keep_tr = ~pd.Series(lab_tr_full).isin(drop_set).values
        keep_te = ~pd.Series(lab_te_full).isin(drop_set).values
        if verbose:
            print(
                f"Dropped {int((~keep_tr).sum())} train cells with label in {sorted(drop_set)}"
            )
            print(
                f"Dropped {int((~keep_te).sum())} test  cells with label in {sorted(drop_set)}"
            )
        emb_tr_full, lab_tr_full = (emb_tr_full[keep_tr], lab_tr_full[keep_tr])
        emb_te_full, lab_te_full = (emb_te_full[keep_te], lab_te_full[keep_te])
    if label_map:
        lab_tr_full = np.array([label_map.get(str(x), str(x)) for x in lab_tr_full])
        lab_te_full = np.array([label_map.get(str(x), str(x)) for x in lab_te_full])
        if verbose:
            print(
                f"Applied label_map ({len(label_map)} entries) — unique labels now: {sorted(set(lab_tr_full) | set(lab_te_full))}"
            )
    counts_tr = pd.Series(lab_tr_full).value_counts()
    enough_tr = set(counts_tr[counts_tr >= 5].index)
    shared = set(np.unique(lab_tr_full).tolist()) & set(np.unique(lab_te_full).tolist())
    keep_set = enough_tr & shared
    mask_tr = pd.Series(lab_tr_full).isin(keep_set).values
    mask_te = pd.Series(lab_te_full).isin(keep_set).values
    if verbose:
        dropped_tr = pd.Series(lab_tr_full)[~mask_tr].value_counts().to_dict()
        dropped_te = pd.Series(lab_te_full)[~mask_te].value_counts().to_dict()
        if dropped_tr:
            print(
                f"Dropped {(~mask_tr).sum()} train cells (unshared / <5): {sorted(dropped_tr.items())}"
            )
        if dropped_te:
            print(
                f"Dropped {(~mask_te).sum()} test cells (class not in train): {sorted(dropped_te.items())}"
            )
    emb_tr = emb_tr_full[mask_tr]
    lab_tr = lab_tr_full[mask_tr]
    emb_te = emb_te_full[mask_te]
    lab_te = lab_te_full[mask_te]
    classes = np.array(sorted(keep_set))
    cls_to_int = {c: i for i, c in enumerate(classes)}
    y_tr = np.array([cls_to_int[c] for c in lab_tr], dtype=np.int64)
    y_te = np.array([cls_to_int[c] for c in lab_te], dtype=np.int64)
    num_classes = len(classes)
    if verbose:
        print(f"== {model} | LOO train={train_stems} -> test={test_stem} | {label_col} ==")
        print(f"emb_dim: {emb_tr.shape[1]}")
        print(f"n_train: {emb_tr.shape[0]:,}")
        print(f"n_test: {emb_te.shape[0]:,}")
        print(f"n_classes: {num_classes} (shared)")
        print(f"device: {device}")
    per_seed = []
    for s in SEEDS:
        res = _train_cross_one_seed(
            emb_tr,
            y_tr,
            emb_te,
            y_te,
            num_classes,
            s,
            device_t,
            valid_share=valid_share,
        )
        per_seed.append(res)
        if verbose:
            print(f"seed={res['seed']}  test_macro_f1={res['test_macro_f1']:.4f}  test_balanced_acc={res['test_balanced_acc']:.4f}  (best valid_macro_f1={res['valid_macro_f1']:.4f})")
    f1s = np.array([r["test_macro_f1"] for r in per_seed])
    bas = np.array([r["test_balanced_acc"] for r in per_seed])
    summary = {
        "model": model,
        "train_stems": list(train_stems),
        "test_stem": test_stem,
        "label_col": label_col,
        "n_classes": num_classes,
        "n_train_total": int(emb_tr.shape[0]),
        "n_test_total": int(emb_te.shape[0]),
        "macro_f1_mean": float(f1s.mean()),
        "macro_f1_std": float(f1s.std(ddof=0)),
        "balanced_acc_mean": float(bas.mean()),
        "balanced_acc_std": float(bas.std(ddof=0)),
        "per_seed": per_seed,
    }
    if verbose:
        print(
            f"macro-F1: {summary['macro_f1_mean']:.4f} ± {summary['macro_f1_std']:.4f}"
        )
        print(
            f"balanced acc: {summary['balanced_acc_mean']:.4f} ± {summary['balanced_acc_std']:.4f}"
        )
    if save:
        if save_path is None:
            out_dir = os.path.join(RESULTS_ROOT, model)
            os.makedirs(out_dir, exist_ok=True)
            tag = save_tag or f"loo__{test_stem}"
            save_path = os.path.join(out_dir, f"{tag}__{label_col}.json")
        else:
            os.makedirs(os.path.dirname(save_path), exist_ok=True)
        payload = {
            **summary,
            "config": {
                "seeds": list(SEEDS),
                "split": {
                    "train": 1.0 - valid_share,
                    "valid": valid_share,
                    "test_section": test_stem,
                    "stratified_on": "label",
                },
                "epochs": EPOCHS,
                "batch_size": BATCH_SIZE,
                "lr": LR,
                "weight_decay": WEIGHT_DECAY,
                "hidden_dim": HIDDEN_DIM,
                "dropout": DROPOUT,
                "early_stop_patience": EARLY_STOP_PATIENCE,
                "classifier": "Linear-GELU-Linear-GELU-Linear (3-layer MLP)",
            },
            "saved_at": datetime.now().isoformat(timespec="seconds"),
        }
        preds_npz_path = _save_predictions_npz(save_path, classes, per_seed)
        payload["preds_npz_path"] = preds_npz_path
        with open(save_path, "w") as f:
            json.dump(payload, f, indent=2, ensure_ascii=False)
        if verbose:
            print(f"saved: {save_path}")
            print(f"preds: {preds_npz_path}")
        summary["saved_path"] = save_path
        summary["preds_npz_path"] = preds_npz_path
    return summary


STDS243_SECTIONS = [
    "STDS0000243_CS12-13_E2S3_HESTA",
    "STDS0000243_CS12-13_E2S4_HESTA",
    "STDS0000243_CS12-13_E2S5_HESTA",
    "STDS0000243_CS12-13_E2S6_HESTA",
]


def run_human_embryo(
    model: str, test_stem: str, label_col: str = "celltype", **kwargs
) -> Dict:
    if test_stem not in STDS243_SECTIONS:
        raise ValueError(f"{test_stem} not in STDS243_SECTIONS")
    train_stems = [s for s in STDS243_SECTIONS if s != test_stem]
    short = test_stem.split("_")[2]
    kwargs.setdefault("save_tag", f"stds243_loo__{short}")
    return run_loo(
        model=model,
        train_stems=train_stems,
        test_stem=test_stem,
        label_col=label_col,
        **kwargs,
    )


def run_grouped_cross(
    model: str,
    train_stems: List[str],
    test_stems: List[str],
    label_col: str,
    *,
    drop_label_values: Tuple[str, ...] = ("nan", "NaN", ""),
    valid_share: float = CROSS_VALID_SHARE,
    device: str | None = None,
    verbose: bool = True,
    save: bool = True,
    save_path: str | None = None,
    save_tag: str | None = None,
) -> Dict:
    warnings.filterwarnings("ignore")
    if device is None:
        device = "cuda" if torch.cuda.is_available() else "cpu"
    device_t = torch.device(device)
    emb_tr_list, lab_tr_list = ([], [])
    for s in train_stems:
        e, l = _load_emb_and_obs_col(model, s, label_col)
        emb_tr_list.append(e)
        lab_tr_list.append(l)
    emb_tr_full = np.concatenate(emb_tr_list, axis=0)
    lab_tr_full = np.concatenate(lab_tr_list, axis=0)
    emb_te_list, lab_te_list = ([], [])
    for s in test_stems:
        e, l = _load_emb_and_obs_col(model, s, label_col)
        emb_te_list.append(e)
        lab_te_list.append(l)
    emb_te_full = np.concatenate(emb_te_list, axis=0)
    lab_te_full = np.concatenate(lab_te_list, axis=0)
    drop_set = set(map(str, drop_label_values))
    keep_tr_lbl = ~pd.Series(lab_tr_full).isin(drop_set).values
    keep_te_lbl = ~pd.Series(lab_te_full).isin(drop_set).values
    if (~keep_tr_lbl).any() and verbose:
        print(
            f"Dropped {int((~keep_tr_lbl).sum())} train cells with missing labels {sorted(drop_set)}"
        )
    if (~keep_te_lbl).any() and verbose:
        print(
            f"Dropped {int((~keep_te_lbl).sum())} test cells with missing labels  {sorted(drop_set)}"
        )
    emb_tr_full, lab_tr_full = (emb_tr_full[keep_tr_lbl], lab_tr_full[keep_tr_lbl])
    emb_te_full, lab_te_full = (emb_te_full[keep_te_lbl], lab_te_full[keep_te_lbl])
    counts_tr = pd.Series(lab_tr_full).value_counts()
    enough_tr = set(counts_tr[counts_tr >= 5].index)
    shared = set(np.unique(lab_tr_full).tolist()) & set(np.unique(lab_te_full).tolist())
    keep_set = enough_tr & shared
    mask_tr = pd.Series(lab_tr_full).isin(keep_set).values
    mask_te = pd.Series(lab_te_full).isin(keep_set).values
    if verbose:
        dropped_tr = pd.Series(lab_tr_full)[~mask_tr].value_counts().to_dict()
        dropped_te = pd.Series(lab_te_full)[~mask_te].value_counts().to_dict()
        if dropped_tr:
            print(f"Dropped {(~mask_tr).sum()} train cells (unshared / <5): {sorted(dropped_tr.items())}")
        if dropped_te:
            print(f"Dropped {(~mask_te).sum()} test cells (class not in train): {sorted(dropped_te.items())}")
    emb_tr = emb_tr_full[mask_tr]
    lab_tr = lab_tr_full[mask_tr]
    emb_te = emb_te_full[mask_te]
    lab_te = lab_te_full[mask_te]
    classes = np.array(sorted(keep_set))
    cls_to_int = {c: i for i, c in enumerate(classes)}
    y_tr = np.array([cls_to_int[c] for c in lab_tr], dtype=np.int64)
    y_te = np.array([cls_to_int[c] for c in lab_te], dtype=np.int64)
    num_classes = len(classes)
    if verbose:
        print(f"== {model} | grouped train={train_stems} -> test={test_stems} | {label_col} ==")
        print(f"emb_dim: {emb_tr.shape[1]}")
        print(f"n_train: {emb_tr.shape[0]:,}")
        print(f"n_test: {emb_te.shape[0]:,}")
        print(f"n_classes: {num_classes} (shared) -> {list(classes)}")
        print(f"device: {device}")
    per_seed = []
    for s in SEEDS:
        res = _train_cross_one_seed(
            emb_tr,
            y_tr,
            emb_te,
            y_te,
            num_classes,
            s,
            device_t,
            valid_share=valid_share,
        )
        per_seed.append(res)
        if verbose:
            print(f"seed={res['seed']}  test_macro_f1={res['test_macro_f1']:.4f}  test_balanced_acc={res['test_balanced_acc']:.4f}  (best valid_macro_f1={res['valid_macro_f1']:.4f})")
    f1s = np.array([r["test_macro_f1"] for r in per_seed])
    bas = np.array([r["test_balanced_acc"] for r in per_seed])
    summary = {
        "model": model,
        "train_stems": list(train_stems),
        "test_stems": list(test_stems),
        "label_col": label_col,
        "n_classes": num_classes,
        "n_train_total": int(emb_tr.shape[0]),
        "n_test_total": int(emb_te.shape[0]),
        "macro_f1_mean": float(f1s.mean()),
        "macro_f1_std": float(f1s.std(ddof=0)),
        "balanced_acc_mean": float(bas.mean()),
        "balanced_acc_std": float(bas.std(ddof=0)),
        "per_seed": per_seed,
    }
    if verbose:
        print(
            f"macro-F1: {summary['macro_f1_mean']:.4f} ± {summary['macro_f1_std']:.4f}"
        )
        print(
            f"balanced acc: {summary['balanced_acc_mean']:.4f} ± {summary['balanced_acc_std']:.4f}"
        )
    if save:
        if save_path is None:
            out_dir = os.path.join(RESULTS_ROOT, model)
            os.makedirs(out_dir, exist_ok=True)
            tag = save_tag or "grouped_cross"
            save_path = os.path.join(out_dir, f"{tag}__{label_col}.json")
        else:
            os.makedirs(os.path.dirname(save_path), exist_ok=True)
        payload = {
            **summary,
            "config": {
                "seeds": list(SEEDS),
                "split": {
                    "train": 1.0 - valid_share,
                    "valid": valid_share,
                    "test_dataset": list(test_stems),
                    "stratified_on": "label",
                },
                "epochs": EPOCHS,
                "batch_size": BATCH_SIZE,
                "lr": LR,
                "weight_decay": WEIGHT_DECAY,
                "hidden_dim": HIDDEN_DIM,
                "dropout": DROPOUT,
                "early_stop_patience": EARLY_STOP_PATIENCE,
                "classifier": "Linear-GELU-Linear-GELU-Linear (3-layer MLP)",
                "drop_label_values": list(drop_label_values),
            },
            "saved_at": datetime.now().isoformat(timespec="seconds"),
        }
        preds_npz_path = _save_predictions_npz(save_path, classes, per_seed)
        payload["preds_npz_path"] = preds_npz_path
        with open(save_path, "w") as f:
            json.dump(payload, f, indent=2, ensure_ascii=False)
        if verbose:
            print(f"saved: {save_path}")
            print(f"preds: {preds_npz_path}")
        summary["saved_path"] = save_path
        summary["preds_npz_path"] = preds_npz_path
    return summary


NANOSTRING_LUNG_SECTIONS = [
    "nanostring_lung_annotated_Lung5_0",
    "nanostring_lung_annotated_Lung9_4",
    "nanostring_lung_annotated_Lung13",
]
NANOSTRING_LUNG_NICHE_MERGE = {
    "immune": "lymphoid",
    "lymphoid structure": "lymphoid",
    "plasmablast-enriched stroma": "lymphoid",
    "macrophages": "myeloid",
    "neutrophils": "myeloid",
    "myeloid-enriched stroma": "myeloid",
}


def run_human_lung(
    model: str, test_stem: str, label_col: str = "niche", **kwargs
) -> Dict:
    if test_stem not in NANOSTRING_LUNG_SECTIONS:
        raise ValueError(f"{test_stem} not in NANOSTRING_LUNG_SECTIONS")
    train_stems = [s for s in NANOSTRING_LUNG_SECTIONS if s != test_stem]
    short = test_stem.replace("nanostring_lung_annotated_", "")
    kwargs.setdefault("label_map", NANOSTRING_LUNG_NICHE_MERGE)
    drop_vals = kwargs.get("drop_label_values") or ()
    drop_suffix = ""
    if drop_vals:
        drop_suffix = "__no_" + "_".join(
            (re.sub("[^A-Za-z0-9]+", "-", str(v)).strip("-") for v in drop_vals)
        )
    merge_suffix = "__merged" if kwargs.get("label_map") else ""
    kwargs.setdefault(
        "save_tag", f"nanostring_lung_loo__{short}{drop_suffix}{merge_suffix}"
    )
    return run_loo(
        model=model,
        train_stems=train_stems,
        test_stem=test_stem,
        label_col=label_col,
        **kwargs,
    )


HUMAN_BOWEL_CD_B = ["human_bowel_CD_b_2", "human_bowel_CD_b_14", "human_bowel_CD_b_15"]
HUMAN_BOWEL_CD_C = ["human_bowel_CD_c_5", "human_bowel_CD_c_13", "human_bowel_CD_c_14"]


def run_human_bowel(
    model: str, direction: str = "b_to_c", label_col: str = "niche", **kwargs
) -> Dict:
    if direction == "b_to_c":
        train_stems, test_stems = (HUMAN_BOWEL_CD_B, HUMAN_BOWEL_CD_C)
        tag = "human_bowel__b_to_c"
    elif direction == "c_to_b":
        train_stems, test_stems = (HUMAN_BOWEL_CD_C, HUMAN_BOWEL_CD_B)
        tag = "human_bowel__c_to_b"
    else:
        raise ValueError(f"unknown direction: {direction}")
    kwargs.setdefault("save_tag", tag)
    return run_grouped_cross(
        model=model,
        train_stems=train_stems,
        test_stems=test_stems,
        label_col=label_col,
        **kwargs,
    )


MOUSE_RETINA_DV = [
    "mouse_retina_DV2_1.0",
    "mouse_retina_DV2_4.0",
    "mouse_retina_DV3_5.0",
]
MOUSE_RETINA_TN = [
    "mouse_retina_TN3_2.0",
    "mouse_retina_TN3_3.0",
    "mouse_retina_TN3_5.0",
]


def run_mouse_retina(
    model: str,
    direction: str = "dv_to_tn",
    label_col: str = "author_cell_type",
    **kwargs,
) -> Dict:
    if direction == "dv_to_tn":
        train_stems, test_stems = (MOUSE_RETINA_DV, MOUSE_RETINA_TN)
        tag = "retina__dv_to_tn"
    elif direction == "tn_to_dv":
        train_stems, test_stems = (MOUSE_RETINA_TN, MOUSE_RETINA_DV)
        tag = "retina__tn_to_dv"
    else:
        raise ValueError(f"unknown direction: {direction}")
    kwargs.setdefault("save_tag", tag)
    return run_grouped_cross(
        model=model,
        train_stems=train_stems,
        test_stems=test_stems,
        label_col=label_col,
        **kwargs,
    )


ISS_MOUSE_GROUPS: Dict[str, Tuple[List[str], str]] = {
    "CNTRL": (
        [
            "scilifelab_ISS_mouse_EAE_MS_R01_B_CNTRL_PEAK",
            "scilifelab_ISS_mouse_EAE_MS_R02_B_CNTRL_PEAK",
        ],
        "scilifelab_ISS_mouse_EAE_MS_R03_B_CNTRL_PEAK",
    ),
    "EAE": (
        [
            "scilifelab_ISS_mouse_EAE_MS_R01_B_EAE_PEAK",
            "scilifelab_ISS_mouse_EAE_MS_R02_B_EAE_PEAK",
        ],
        "scilifelab_ISS_mouse_EAE_MS_R03_B_EAE_PEAK",
    ),
}
ISS_MOUSE_LEVEL_FIELDS: Dict[str, str] = {
    "easy": "Annotation 1 (broad)",
    "medium": "Annotation 2 (medium)",
    "hard": "Annotation 4 (high)",
}


def _concat_train(
    model: str, train_stems: List[str], obs_field: str
) -> Tuple[np.ndarray, np.ndarray, List[Tuple[str, int]]]:
    emb_parts: List[np.ndarray] = []
    lab_parts: List[np.ndarray] = []
    sizes: List[Tuple[str, int]] = []
    for stem in train_stems:
        e, lab = _load_emb_and_obs_col(model, stem, obs_field)
        emb_parts.append(e)
        lab_parts.append(lab)
        sizes.append((stem, int(e.shape[0])))
    emb = np.concatenate(emb_parts, axis=0)
    lab = np.concatenate(lab_parts, axis=0)
    return (emb, lab, sizes)


def run_mouse_iss(
    model: str,
    group: str,
    level: str,
    *,
    valid_share: float = CROSS_VALID_SHARE,
    drop_label_values: Tuple[str, ...] = (),
    device: str | None = None,
    verbose: bool = True,
    save: bool = True,
    save_path: str | None = None,
) -> Dict:
    warnings.filterwarnings("ignore")
    if group not in ISS_MOUSE_GROUPS:
        raise ValueError(f"unknown group {group!r}; valid: {list(ISS_MOUSE_GROUPS)}")
    if level not in ISS_MOUSE_LEVEL_FIELDS:
        raise ValueError(
            f"unknown level {level!r}; valid: {list(ISS_MOUSE_LEVEL_FIELDS)}"
        )
    if device is None:
        device = "cuda" if torch.cuda.is_available() else "cpu"
    device_t = torch.device(device)
    train_stems, test_stem = ISS_MOUSE_GROUPS[group]
    obs_field = ISS_MOUSE_LEVEL_FIELDS[level]
    emb_tr_full, lab_tr_full, train_sizes = _concat_train(model, train_stems, obs_field)
    emb_te_full, lab_te_full = _load_emb_and_obs_col(model, test_stem, obs_field)
    if drop_label_values:
        drop_set = set(map(str, drop_label_values))
        keep_tr = ~pd.Series(lab_tr_full).isin(drop_set).values
        keep_te = ~pd.Series(lab_te_full).isin(drop_set).values
        if verbose:
            print(
                f"Dropped {int((~keep_tr).sum())} train cells with label in {sorted(drop_set)}"
            )
            print(
                f"Dropped {int((~keep_te).sum())} test  cells with label in {sorted(drop_set)}"
            )
        emb_tr_full, lab_tr_full = (emb_tr_full[keep_tr], lab_tr_full[keep_tr])
        emb_te_full, lab_te_full = (emb_te_full[keep_te], lab_te_full[keep_te])
    counts_tr = pd.Series(lab_tr_full).value_counts()
    enough_tr = set(counts_tr[counts_tr >= 5].index)
    shared = set(np.unique(lab_tr_full).tolist()) & set(np.unique(lab_te_full).tolist())
    keep_set = enough_tr & shared
    mask_tr = pd.Series(lab_tr_full).isin(keep_set).values
    mask_te = pd.Series(lab_te_full).isin(keep_set).values
    if verbose:
        dropped_tr = pd.Series(lab_tr_full)[~mask_tr].value_counts().to_dict()
        dropped_te = pd.Series(lab_te_full)[~mask_te].value_counts().to_dict()
        if dropped_tr:
            print(f"Dropped {(~mask_tr).sum()} train cells (unshared / <5): {sorted(dropped_tr.items())}")
        if dropped_te:
            print(
                f"Dropped {(~mask_te).sum()} test  cells (class not in train): {sorted(dropped_te.items())}"
            )
    emb_tr = emb_tr_full[mask_tr]
    lab_tr = lab_tr_full[mask_tr]
    emb_te = emb_te_full[mask_te]
    lab_te = lab_te_full[mask_te]
    classes = np.array(sorted(keep_set))
    cls_to_int = {c: i for i, c in enumerate(classes)}
    y_tr = np.array([cls_to_int[c] for c in lab_tr], dtype=np.int64)
    y_te = np.array([cls_to_int[c] for c in lab_te], dtype=np.int64)
    num_classes = len(classes)
    if verbose:
        print(f"== {model} | scilifelab_ISS_mouse {group} | {level} ({obs_field!r}) ==")
        print("train sources:")
        for s, n in train_sizes:
            print(f"{s} (n={n:,})")
        print(f"test source:")
        print(f"{test_stem} (n={emb_te_full.shape[0]:,} pre-filter)")
        print(f"emb_dim: {emb_tr.shape[1]}")
        print(f"n_train: {emb_tr.shape[0]:,}")
        print(f"n_test: {emb_te.shape[0]:,}")
        print(f"n_classes: {num_classes} (shared, ≥5 in train)")
        print(f"device: {device}")
    per_seed = []
    for s in SEEDS:
        res = _train_cross_one_seed(
            emb_tr,
            y_tr,
            emb_te,
            y_te,
            num_classes,
            s,
            device_t,
            valid_share=valid_share,
        )
        per_seed.append(res)
        if verbose:
            print(f"seed={res['seed']}  test_macro_f1={res['test_macro_f1']:.4f}  test_balanced_acc={res['test_balanced_acc']:.4f}  (best valid_macro_f1={res['valid_macro_f1']:.4f})")
    f1s = np.array([r["test_macro_f1"] for r in per_seed])
    bas = np.array([r["test_balanced_acc"] for r in per_seed])
    summary = {
        "model": model,
        "task": "scilifelab_ISS_mouse_cross",
        "group": group,
        "level": level,
        "obs_field": obs_field,
        "train_stems": train_stems,
        "test_stem": test_stem,
        "n_classes": num_classes,
        "n_train_total": int(emb_tr.shape[0]),
        "n_test_total": int(emb_te.shape[0]),
        "macro_f1_mean": float(f1s.mean()),
        "macro_f1_std": float(f1s.std(ddof=0)),
        "balanced_acc_mean": float(bas.mean()),
        "balanced_acc_std": float(bas.std(ddof=0)),
        "per_seed": per_seed,
    }
    if verbose:
        print(
            f"macro-F1: {summary['macro_f1_mean']:.4f} ± {summary['macro_f1_std']:.4f}"
        )
        print(
            f"balanced acc: {summary['balanced_acc_mean']:.4f} ± {summary['balanced_acc_std']:.4f}"
        )
    if save:
        if save_path is None:
            out_dir = os.path.join(RESULTS_ROOT, model)
            os.makedirs(out_dir, exist_ok=True)
            save_path = os.path.join(
                out_dir, f"scilifelab_ISS_mouse_{group}_{level}.json"
            )
        else:
            os.makedirs(os.path.dirname(save_path), exist_ok=True)
        payload = {
            **summary,
            "config": {
                "seeds": list(SEEDS),
                "split": {
                    "train": 1.0 - valid_share,
                    "valid": valid_share,
                    "test_stem": test_stem,
                    "stratified_on": "label",
                },
                "epochs": EPOCHS,
                "batch_size": BATCH_SIZE,
                "lr": LR,
                "weight_decay": WEIGHT_DECAY,
                "hidden_dim": HIDDEN_DIM,
                "dropout": DROPOUT,
                "early_stop_patience": EARLY_STOP_PATIENCE,
                "classifier": "Linear-GELU-Linear-GELU-Linear (3-layer MLP)",
            },
            "saved_at": datetime.now().isoformat(timespec="seconds"),
        }
        preds_npz_path = _save_predictions_npz(save_path, classes, per_seed)
        payload["preds_npz_path"] = preds_npz_path
        with open(save_path, "w") as f:
            json.dump(payload, f, indent=2, ensure_ascii=False)
        if verbose:
            print(f"saved: {save_path}")
            print(f"preds: {preds_npz_path}")
        summary["saved_path"] = save_path
        summary["preds_npz_path"] = preds_npz_path
    return summary


CELL_TYPES_ALL22: List[str] = [
    "Monocyte",
    "LAM",
    "KC",
    "T_cell",
    "Effector_T",
    "B_cell",
    "Neutrophil",
    "NK",
    "cDC",
    "pDC",
    "ILC1",
    "Fibroblast",
    "HSC",
    "VSMC",
    "Mesothelial_cell",
    "PC_LVEC",
    "PP_LVEC",
    "LSEC",
    "LyEC",
    "Cholangiocyte",
    "Hep",
    "LPLC",
]
CELL_TYPES_FULL: List[str] = [
    "Cholangiocyte",
    "Monocyte",
    "KC",
    "Fibroblast",
    "HSC",
    "LSEC",
    "B_cell",
    "T_cell",
    "LPLC",
    "PC_LVEC",
    "PP_LVEC",
    "Neutrophil",
    "NK",
    "cDC",
    "pDC",
    "ILC1",
    "VSMC",
] # 17 cell types
MAJOR_CELL_TYPES: List[str] = ["LAM", "KC", "HSC", "Hep", "LPLC"]
MAJOR_ONLY = False
MAJOR_TAG = "major"
CELL_TYPES: List[str] = MAJOR_CELL_TYPES if MAJOR_ONLY else CELL_TYPES_FULL
LIVER_SAMPLE_STEM = "STDS0000239_STSP0007401_D17_FR4_processed"
LIVER_CROSS_TRAIN = "STDS0000239_STSP0007400_D0_DY1_processed"
LIVER_CROSS_TEST = "STDS0000239_STSP0007399_D0_DT2_processed"
STANDARDIZE_Y = True


def _load_emb_and_scores(model: str, stem: str) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    emb, adata = _load_emb_adata(model, stem, fallback_subdir="st_is")
    missing = [c for c in CELL_TYPES if c not in adata.obs.columns]
    if missing:
        raise KeyError(
            f"{stem}: missing obs columns for cell-type scores: {missing}"
        )
    Y = adata.obs[CELL_TYPES].to_numpy().astype(np.float32)
    obs_index = np.asarray(adata.obs_names, dtype=object)
    return (emb, Y, obs_index)


class MLP3Reg(nn.Module):

    def __init__(
        self,
        in_dim: int,
        hidden_dim: int,
        out_dim: int,
        dropout: float,
    ):
        super().__init__()
        self.fc1 = nn.Linear(in_dim, hidden_dim)
        self.fc2 = nn.Linear(hidden_dim, hidden_dim)
        self.fc3 = nn.Linear(hidden_dim, out_dim)
        self.dropout = nn.Dropout(dropout)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        x = F.gelu(self.fc1(x))
        x = self.dropout(x)
        x = F.gelu(self.fc2(x))
        x = self.dropout(x)
        x = self.fc3(x)
        return x


class _IdentityScaler:

    def fit(self, X):
        return self

    def transform(self, X):
        return X

    def fit_transform(self, X):
        return X

    def inverse_transform(self, X):
        return X


def _make_y_scaler():
    return StandardScaler() if STANDARDIZE_Y else _IdentityScaler()


def _reg_to_loader(X: np.ndarray, Y: np.ndarray, batch_size: int, shuffle: bool):
    ds = TensorDataset(torch.from_numpy(X), torch.from_numpy(Y).float())
    return DataLoader(ds, batch_size=batch_size, shuffle=shuffle, drop_last=False)


def _pearson_per_col(yt: np.ndarray, yp: np.ndarray) -> np.ndarray:
    yt = yt - yt.mean(axis=0, keepdims=True)
    yp = yp - yp.mean(axis=0, keepdims=True)
    num = (yt * yp).sum(axis=0) 
    den = np.sqrt((yt**2).sum(axis=0) * (yp**2).sum(axis=0))
    den = np.where(den == 0, 1e-12, den)
    return num / den


def _pearson_per_row(yt: np.ndarray, yp: np.ndarray) -> np.ndarray:
    yt = yt - yt.mean(axis=1, keepdims=True)
    yp = yp - yp.mean(axis=1, keepdims=True)
    num = (yt * yp).sum(axis=1)
    den = np.sqrt((yt**2).sum(axis=1) * (yp**2).sum(axis=1))
    out = np.full(num.shape, np.nan, dtype=np.float64)
    mask = den > 0
    out[mask] = num[mask] / den[mask]
    return out


def _eval_regression(
    model: nn.Module, loader: DataLoader, device, y_scaler: StandardScaler
) -> Dict[str, np.ndarray]:
    model.eval()
    yp_list, yt_list = ([], [])
    with torch.no_grad():
        for x, y in loader:
            yhat = model(x.to(device)).cpu().numpy()
            yp_list.append(yhat)
            yt_list.append(y.numpy())
    yp_std = np.concatenate(yp_list, axis=0)
    yt_std = np.concatenate(yt_list, axis=0)
    yp = y_scaler.inverse_transform(yp_std)
    yt = y_scaler.inverse_transform(yt_std)
    return {"y_pred": yp.astype(np.float32), "y_true": yt.astype(np.float32)}


def _summarize(yt: np.ndarray, yp: np.ndarray) -> Dict[str, object]:
    pearson_cell = _pearson_per_row(yt, yp)
    sq_err = (yt - yp) ** 2
    return {
        "mse": float(sq_err.mean()),
        "rmse": float(np.sqrt(sq_err.mean())),
        "mae": float(np.abs(yt - yp).mean()),
        "mean_cell_pearson": float(np.nanmean(pearson_cell)),
        "median_cell_pearson": float(np.nanmedian(pearson_cell)),
        "n_valid_cells": int((~np.isnan(pearson_cell)).sum()),
        "_cell_pearson": pearson_cell.astype(np.float32),
    }


def _train_one_seed_within(emb: np.ndarray, Y: np.ndarray, seed: int, device) -> Dict:
    _set_seed(seed)
    n = emb.shape[0]
    idx = np.arange(n)
    idx_trva, idx_te = train_test_split(
        idx, test_size=TRAIN_VALID_TEST[2], random_state=seed
    )
    valid_share_of_remaining = TRAIN_VALID_TEST[1] / (
        TRAIN_VALID_TEST[0] + TRAIN_VALID_TEST[1]
    )
    idx_tr, idx_va = train_test_split(
        idx_trva, test_size=valid_share_of_remaining, random_state=seed
    )
    return _fit_eval(emb, Y, idx_tr, idx_va, idx_te, seed, device)


def _train_one_seed_cross(
    emb_src: np.ndarray,
    Y_src: np.ndarray,
    emb_te: np.ndarray,
    Y_te: np.ndarray,
    seed: int,
    device,
    valid_share: float = CROSS_VALID_SHARE,
) -> Dict:
    _set_seed(seed)
    idx = np.arange(emb_src.shape[0])
    idx_tr, idx_va = train_test_split(idx, test_size=valid_share, random_state=seed)
    return _fit_eval_pair(emb_src, Y_src, idx_tr, idx_va, emb_te, Y_te, seed, device)


def _fit_eval(emb: np.ndarray, Y: np.ndarray, idx_tr, idx_va, idx_te, seed: int, device) -> Dict:
    x_scaler = StandardScaler().fit(emb[idx_tr])
    y_scaler = _make_y_scaler().fit(Y[idx_tr])
    Xtr = x_scaler.transform(emb[idx_tr]).astype(np.float32)
    Xva = x_scaler.transform(emb[idx_va]).astype(np.float32)
    Xte = x_scaler.transform(emb[idx_te]).astype(np.float32)
    Ytr = y_scaler.transform(Y[idx_tr]).astype(np.float32)
    Yva = y_scaler.transform(Y[idx_va]).astype(np.float32)
    Yte = y_scaler.transform(Y[idx_te]).astype(np.float32)
    return _train_loop(
        Xtr, Ytr, Xva, Yva, Xte, Yte, y_scaler, seed, device, idx_te=idx_te
    )


def _fit_eval_pair(
    emb_src: np.ndarray,
    Y_src: np.ndarray,
    idx_tr,
    idx_va,
    emb_te: np.ndarray,
    Y_te: np.ndarray,
    seed: int,
    device,
) -> Dict:
    x_scaler = StandardScaler().fit(emb_src[idx_tr])
    y_scaler = _make_y_scaler().fit(Y_src[idx_tr])
    Xtr = x_scaler.transform(emb_src[idx_tr]).astype(np.float32)
    Xva = x_scaler.transform(emb_src[idx_va]).astype(np.float32)
    Xte = x_scaler.transform(emb_te).astype(np.float32)
    Ytr = y_scaler.transform(Y_src[idx_tr]).astype(np.float32)
    Yva = y_scaler.transform(Y_src[idx_va]).astype(np.float32)
    Yte = y_scaler.transform(Y_te).astype(np.float32)
    return _train_loop(
        Xtr, Ytr, Xva, Yva, Xte, Yte, y_scaler, seed, device, idx_te=None
    )


def _train_loop(
    Xtr, Ytr, Xva, Yva, Xte, Yte, y_scaler: StandardScaler, seed: int, device, idx_te
) -> Dict:
    train_loader = _reg_to_loader(Xtr, Ytr, BATCH_SIZE, shuffle=True)
    valid_loader = _reg_to_loader(Xva, Yva, BATCH_SIZE, shuffle=False)
    test_loader = _reg_to_loader(Xte, Yte, BATCH_SIZE, shuffle=False)
    model = MLP3Reg(
        Xtr.shape[1],
        HIDDEN_DIM,
        Ytr.shape[1],
        DROPOUT,
    ).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    crit = nn.MSELoss()
    best_va_mse = np.inf
    best_state = None
    bad_epochs = 0
    for epoch in range(1, EPOCHS + 1):
        model.train()
        for x, yy in train_loader:
            opt.zero_grad()
            loss = crit(model(x.to(device)), yy.to(device))
            loss.backward()
            opt.step()
        model.eval()
        with torch.no_grad():
            sq_sum = 0.0
            n_elem = 0
            for x, yy in valid_loader:
                yhat = model(x.to(device))
                sq_sum += ((yhat - yy.to(device)) ** 2).sum().item()
                n_elem += yy.numel()
        v_mse = sq_sum / max(n_elem, 1)
        if v_mse < best_va_mse:
            best_va_mse = v_mse
            best_state = {
                k: t.detach().cpu().clone() for k, t in model.state_dict().items()
            }
            bad_epochs = 0
        else:
            bad_epochs += 1
            if bad_epochs >= EARLY_STOP_PATIENCE:
                break
    model.load_state_dict(best_state)
    te = _eval_regression(model, test_loader, device, y_scaler)
    metrics = _summarize(te["y_true"], te["y_pred"])
    cell_pearson = metrics.pop("_cell_pearson")
    out = {
        "seed": seed,
        "valid_mse_standardized": best_va_mse,
        "test_mean_cell_pearson": metrics["mean_cell_pearson"],
        "test_median_cell_pearson": metrics["median_cell_pearson"],
        "test_n_valid_cells": metrics["n_valid_cells"],
        "test_mse": metrics["mse"],
        "test_rmse": metrics["rmse"],
        "test_mae": metrics["mae"],
        "n_train": int(Xtr.shape[0]),
        "n_valid": int(Xva.shape[0]),
        "n_test": int(Xte.shape[0]),
        "_y_true": te["y_true"],
        "_y_pred": te["y_pred"],
        "_cell_pearson": cell_pearson,
    }
    if idx_te is not None:
        out["_test_idx"] = idx_te.astype(np.int32)
    return out


def _reg_save_predictions_npz(
    json_save_path: str, cell_types: List[str], per_seed: List[Dict]
) -> str:
    npz_path = os.path.splitext(json_save_path)[0] + ".preds.npz"
    arrs: Dict[str, np.ndarray] = {"cell_types": np.asarray(cell_types, dtype=object)}
    for r in per_seed:
        s = r["seed"]
        arrs[f"y_true_seed{s}"] = np.asarray(r.pop("_y_true"), dtype=np.float32)
        arrs[f"y_pred_seed{s}"] = np.asarray(r.pop("_y_pred"), dtype=np.float32)
        if "_cell_pearson" in r:
            arrs[f"cell_pearson_seed{s}"] = np.asarray(
                r.pop("_cell_pearson"), dtype=np.float32
            )
        if "_test_idx" in r:
            arrs[f"test_idx_seed{s}"] = np.asarray(r.pop("_test_idx"), dtype=np.int32)
    np.savez(npz_path, **arrs)
    return npz_path


def _aggregate_and_save(
    model: str,
    task: str,
    stems: Dict[str, str],
    per_seed: List[Dict],
    n_cells_info: Dict[str, int],
    device: str,
    save: bool,
    save_path: str | None,
    verbose: bool,
) -> Dict:
    cell_p_arr = np.array([r["test_mean_cell_pearson"] for r in per_seed])
    cell_pmed = np.array([r["test_median_cell_pearson"] for r in per_seed])
    mse_arr = np.array([r["test_mse"] for r in per_seed])
    rmse_arr = np.array([r["test_rmse"] for r in per_seed])
    mae_arr = np.array([r["test_mae"] for r in per_seed])
    summary = {
        "model": model,
        "task": task,
        "stems": stems,
        "cell_types": CELL_TYPES,
        **n_cells_info,
        "mean_cell_pearson_mean": float(cell_p_arr.mean()),
        "mean_cell_pearson_std": float(cell_p_arr.std(ddof=0)),
        "median_cell_pearson_mean": float(cell_pmed.mean()),
        "median_cell_pearson_std": float(cell_pmed.std(ddof=0)),
        "mse_mean": float(mse_arr.mean()),
        "mse_std": float(mse_arr.std(ddof=0)),
        "rmse_mean": float(rmse_arr.mean()),
        "rmse_std": float(rmse_arr.std(ddof=0)),
        "mae_mean": float(mae_arr.mean()),
        "mae_std": float(mae_arr.std(ddof=0)),
        "per_seed": per_seed,
    }
    if verbose:
        print(f"cell-wise Pearson mean : {summary['mean_cell_pearson_mean']:.4f} ± {summary['mean_cell_pearson_std']:.4f}")
        print(f"cell-wise Pearson med : {summary['median_cell_pearson_mean']:.4f} ± {summary['median_cell_pearson_std']:.4f}")
        print(f"test MSE : {summary['mse_mean']:.4f} ± {summary['mse_std']:.4f}")
        print(f"test RMSE : {summary['rmse_mean']:.4f} ± {summary['rmse_std']:.4f}")
    if save:
        if save_path is None:
            out_dir = os.path.join(RESULTS_ROOT, model)
            os.makedirs(out_dir, exist_ok=True)
            suffix = f"_{MAJOR_TAG}" if MAJOR_ONLY else ""
            save_path = os.path.join(out_dir, f"STDS0000239_{task}{suffix}.json")
        else:
            os.makedirs(os.path.dirname(save_path), exist_ok=True)
        payload = {
            **summary,
            "config": {
                "seeds": list(SEEDS),
                "epochs": EPOCHS,
                "batch_size": BATCH_SIZE,
                "lr": LR,
                "weight_decay": WEIGHT_DECAY,
                "hidden_dim": HIDDEN_DIM,
                "dropout": DROPOUT,
                "early_stop_patience": EARLY_STOP_PATIENCE,
                "regressor": "Linear-GELU-Linear-GELU-Linear (3-layer MLP)",
                "y_standardized": STANDARDIZE_Y,
                "major_only": MAJOR_ONLY,
                "device": device,
            },
            "saved_at": datetime.now().isoformat(timespec="seconds"),
        }
        preds_npz_path = _reg_save_predictions_npz(save_path, CELL_TYPES, per_seed)
        payload["preds_npz_path"] = preds_npz_path
        with open(save_path, "w") as f:
            json.dump(payload, f, indent=2, ensure_ascii=False)
        if verbose:
            print(f"saved: {save_path}")
            print(f"preds: {preds_npz_path}")
        summary["saved_path"] = save_path
        summary["preds_npz_path"] = preds_npz_path
    return summary


def run_liver_sample(
    model: str,
    *,
    stem: str = LIVER_SAMPLE_STEM,
    device: str | None = None,
    verbose: bool = True,
    save: bool = True,
    save_path: str | None = None,
) -> Dict:
    warnings.filterwarnings("ignore")
    if device is None:
        device = "cuda" if torch.cuda.is_available() else "cpu"
    device_t = torch.device(device)
    emb, Y, _ = _load_emb_and_scores(model, stem)
    if verbose:
        print(f"== LiverSample :: {model} | {stem} ==")
        print(f"emb_dim: {emb.shape[1]}")
        print(f"n_cells: {emb.shape[0]:,}")
        print(f"n_targets: {Y.shape[1]}  ({', '.join(CELL_TYPES)})")
        print(f"device: {device}")
    per_seed = []
    for s in SEEDS:
        r = _train_one_seed_within(emb, Y, s, device_t)
        per_seed.append(r)
        if verbose:
            print(
                f"seed={r['seed']}  cell_mean_p={r['test_mean_cell_pearson']:.4f}  cell_med_p={r['test_median_cell_pearson']:.4f}  mse={r['test_mse']:.4f}  rmse={r['test_rmse']:.4f}  (best valid MSE std={r['valid_mse_standardized']:.4f})"
            )
    return _aggregate_and_save(
        model=model,
        task="liver_sample",
        stems={"sample": stem},
        per_seed=per_seed,
        n_cells_info={"n_cells": int(emb.shape[0])},
        device=device,
        save=save,
        save_path=save_path,
        verbose=verbose,
    )


def run_liver_cross(
    model: str,
    *,
    train_stem: str = LIVER_CROSS_TRAIN,
    test_stem: str = LIVER_CROSS_TEST,
    task_name: str = "liver_cross",
    device: str | None = None,
    verbose: bool = True,
    save: bool = True,
    save_path: str | None = None,
) -> Dict:
    warnings.filterwarnings("ignore")
    if device is None:
        device = "cuda" if torch.cuda.is_available() else "cpu"
    device_t = torch.device(device)
    emb_tr, Y_tr, _ = _load_emb_and_scores(model, train_stem)
    emb_te, Y_te, _ = _load_emb_and_scores(model, test_stem)
    if verbose:
        print(f"LiverCross :: {model} | train={train_stem} -> test={test_stem} ==")
        print(f"emb_dim: {emb_tr.shape[1]}")
        print(f"n_train_slice: {emb_tr.shape[0]:,}")
        print(f"n_test_slice: {emb_te.shape[0]:,}")
        print(f"n_targets: {Y_tr.shape[1]}  ({', '.join(CELL_TYPES)})")
        print(f"device: {device}")
    per_seed = []
    for s in SEEDS:
        r = _train_one_seed_cross(emb_tr, Y_tr, emb_te, Y_te, s, device_t)
        per_seed.append(r)
        if verbose:
            print(
                f"seed={r['seed']}  cell_mean_p={r['test_mean_cell_pearson']:.4f}  cell_med_p={r['test_median_cell_pearson']:.4f}  mse={r['test_mse']:.4f}  rmse={r['test_rmse']:.4f}  (best valid MSE std={r['valid_mse_standardized']:.4f})"
            )
    return _aggregate_and_save(
        model=model,
        task=task_name,
        stems={"train": train_stem, "test": test_stem},
        per_seed=per_seed,
        n_cells_info={
            "n_cells_train_slice": int(emb_tr.shape[0]),
            "n_cells_test_slice": int(emb_te.shape[0]),
        },
        device=device,
        save=save,
        save_path=save_path,
        verbose=verbose,
    )


LIVER_STEMS = [
    "human_liver_hepatocellular_carcinoma_1012_0",
    "human_liver_hepatocellular_carcinoma_1014_0",
    "human_liver_hepatocellular_carcinoma_122_0",
]
SHORT = {
    "human_liver_hepatocellular_carcinoma_1012_0": "1012",
    "human_liver_hepatocellular_carcinoma_1014_0": "1014",
    "human_liver_hepatocellular_carcinoma_122_0": "122",
}
ST_VOCAB_FILTER = os.path.join(PROJECT_ROOT, "ft_dataset/st_vocab_filter")


def _load_emb_and_target(
    model: str, stem: str, mask_tag: str
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    masked_stem = f"{stem}__{mask_tag}"
    emb_path = resolve_emb_path(model, masked_stem)
    tgt_path = os.path.join(ST_VOCAB_FILTER, f"{masked_stem}.targets.npz")
    if not os.path.exists(tgt_path):
        raise FileNotFoundError(f"missing targets file: {tgt_path}")
    emb = np.load(emb_path).astype(np.float32)
    z = np.load(tgt_path, allow_pickle=True)
    Y = z["target"].astype(np.float32)
    gene_ids = z["gene_ids"]
    if emb.shape[0] != Y.shape[0]:
        raise ValueError(
            f"cell count mismatch: emb={emb.shape[0]:,} vs target={Y.shape[0]:,}\n  emb_path: {emb_path}\n  tgt_path: {tgt_path}"
        )
    bad_cols = np.isnan(Y).any(axis=0)
    if bad_cols.any():
        print(f"Dropping {int(bad_cols.sum())} target columns with NaN")
        Y = Y[:, ~bad_cols]
        gene_ids = gene_ids[~bad_cols]
    return (emb, Y, gene_ids)


def _genepred_train_one_seed(
    emb_tr: np.ndarray,
    Y_tr: np.ndarray,
    emb_te: np.ndarray,
    Y_te: np.ndarray,
    seed: int,
    device,
) -> Dict:
    _set_seed(seed)
    idx = np.arange(emb_tr.shape[0])
    idx_train, idx_valid = train_test_split(
        idx, test_size=CROSS_VALID_SHARE, random_state=seed
    )
    x_scaler = StandardScaler().fit(emb_tr[idx_train])
    y_scaler = _make_y_scaler().fit(Y_tr[idx_train])
    Xtr = x_scaler.transform(emb_tr[idx_train]).astype(np.float32)
    Xva = x_scaler.transform(emb_tr[idx_valid]).astype(np.float32)
    Xte = x_scaler.transform(emb_te).astype(np.float32)
    Ytr = y_scaler.transform(Y_tr[idx_train]).astype(np.float32)
    Yva = y_scaler.transform(Y_tr[idx_valid]).astype(np.float32)
    Yte = y_scaler.transform(Y_te).astype(np.float32)
    train_loader = _reg_to_loader(Xtr, Ytr, BATCH_SIZE, shuffle=True)
    valid_loader = _reg_to_loader(Xva, Yva, BATCH_SIZE, shuffle=False)
    test_loader = _reg_to_loader(Xte, Yte, BATCH_SIZE, shuffle=False)
    net = MLP3Reg(Xtr.shape[1], HIDDEN_DIM, Ytr.shape[1], DROPOUT).to(device)
    opt = torch.optim.AdamW(net.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    crit = nn.MSELoss()
    best_va_mse = np.inf
    best_state = None
    bad_epochs = 0
    for epoch in range(1, EPOCHS + 1):
        net.train()
        for x, yy in train_loader:
            opt.zero_grad()
            loss = crit(net(x.to(device)), yy.to(device))
            loss.backward()
            opt.step()
        net.eval()
        with torch.no_grad():
            sq_sum, n_elem = (0.0, 0)
            for x, yy in valid_loader:
                yhat = net(x.to(device))
                sq_sum += ((yhat - yy.to(device)) ** 2).sum().item()
                n_elem += yy.numel()
        v_mse = sq_sum / max(n_elem, 1)
        if v_mse < best_va_mse:
            best_va_mse = v_mse
            best_state = {
                k: t.detach().cpu().clone() for k, t in net.state_dict().items()
            }
            bad_epochs = 0
        else:
            bad_epochs += 1
            if bad_epochs >= EARLY_STOP_PATIENCE:
                break
    net.load_state_dict(best_state)
    net.eval()
    yp_list, yt_list = ([], [])
    with torch.no_grad():
        for x, yy in test_loader:
            yp_list.append(net(x.to(device)).cpu().numpy())
            yt_list.append(yy.numpy())
    yp_std = np.concatenate(yp_list, axis=0)
    yt_std = np.concatenate(yt_list, axis=0)
    yp = y_scaler.inverse_transform(yp_std).astype(np.float32)
    yt = y_scaler.inverse_transform(yt_std).astype(np.float32)
    sq_err = (yt - yp) ** 2
    mse = float(sq_err.mean())
    rmse = float(np.sqrt(mse))
    mae = float(np.abs(yt - yp).mean())
    pearson_per_gene = _pearson_per_col(yt, yp)
    pearson_per_cell = _pearson_per_row(yt, yp)
    return {
        "seed": seed,
        "valid_mse_standardized": best_va_mse,
        "test_mse": mse,
        "test_rmse": rmse,
        "test_mae": mae,
        "test_mean_gene_pearson": float(np.nanmean(pearson_per_gene)),
        "test_median_gene_pearson": float(np.nanmedian(pearson_per_gene)),
        "test_mean_cell_pearson": float(np.nanmean(pearson_per_cell)),
        "test_median_cell_pearson": float(np.nanmedian(pearson_per_cell)),
        "n_train": int(Xtr.shape[0]),
        "n_valid": int(Xva.shape[0]),
        "n_test": int(Xte.shape[0]),
        "_y_true": yt,
        "_y_pred": yp,
        "_gene_pearson": pearson_per_gene.astype(np.float32),
        "_cell_pearson": pearson_per_cell.astype(np.float32),
    }


def _genepred_save_predictions_npz(
    json_save_path: str, gene_ids: np.ndarray, per_seed: List[Dict]
) -> str:
    npz_path = os.path.splitext(json_save_path)[0] + ".preds.npz"
    arrs = {"gene_ids": np.asarray(gene_ids, dtype=object)}
    for r in per_seed:
        s = r["seed"]
        arrs[f"y_true_seed{s}"] = r.pop("_y_true")
        arrs[f"y_pred_seed{s}"] = r.pop("_y_pred")
        arrs[f"gene_pearson_seed{s}"] = r.pop("_gene_pearson")
        arrs[f"cell_pearson_seed{s}"] = r.pop("_cell_pearson")
    np.savez(npz_path, **arrs)
    return npz_path


def run_liver_genepred_cross(
    model: str,
    train_stems: List[str],
    test_stem: str,
    mask_tag: str,
    *,
    device: str | None = None,
    verbose: bool = True,
    save: bool = True,
    save_path: str | None = None,
) -> Dict:
    warnings.filterwarnings("ignore")
    if device is None:
        device = "cuda" if torch.cuda.is_available() else "cpu"
    device_t = torch.device(device)
    emb_tr_list, Y_tr_list, gene_ids_ref = ([], [], None)
    for s in train_stems:
        e, Y, gene_ids = _load_emb_and_target(model, s, mask_tag)
        emb_tr_list.append(e)
        Y_tr_list.append(Y)
        if gene_ids_ref is None:
            gene_ids_ref = gene_ids
        else:
            assert np.array_equal(gene_ids_ref, gene_ids), f"gene id mismatch between train stems for mask_tag={mask_tag}"
    emb_tr = np.concatenate(emb_tr_list, axis=0)
    Y_tr = np.concatenate(Y_tr_list, axis=0)
    emb_te, Y_te, gene_ids_te = _load_emb_and_target(model, test_stem, mask_tag)
    assert np.array_equal(gene_ids_ref, gene_ids_te), f"gene id mismatch with test stem for mask_tag={mask_tag}"
    if verbose:
        print(f"== liver_genepred :: {model} | {mask_tag} | train={[SHORT[s] for s in train_stems]} -> test={SHORT[test_stem]} ==")
        print(f"emb_dim: {emb_tr.shape[1]} n_train: {emb_tr.shape[0]:,} n_test: {emb_te.shape[0]:,}")
        print(f"n_targets: {Y_tr.shape[1]} device: {device}")
    per_seed = []
    for s in SEEDS:
        r = _genepred_train_one_seed(emb_tr, Y_tr, emb_te, Y_te, s, device_t)
        per_seed.append(r)
        if verbose:
            print(
                f"seed={r['seed']}  rmse={r['test_rmse']:.4f}  gene_p={r['test_mean_gene_pearson']:.4f}  cell_p={r['test_mean_cell_pearson']:.4f}  (val_mse_std={r['valid_mse_standardized']:.4f})"
            )
    rmse_arr = np.array([r["test_rmse"] for r in per_seed])
    mse_arr = np.array([r["test_mse"] for r in per_seed])
    mae_arr = np.array([r["test_mae"] for r in per_seed])
    gene_p_arr = np.array([r["test_mean_gene_pearson"] for r in per_seed])
    gene_pm_arr = np.array([r["test_median_gene_pearson"] for r in per_seed])
    cell_p_arr = np.array([r["test_mean_cell_pearson"] for r in per_seed])
    cell_pm_arr = np.array([r["test_median_cell_pearson"] for r in per_seed])
    summary = {
        "model": model,
        "task": "liver_genepred",
        "train_stems": list(train_stems),
        "test_stem": test_stem,
        "mask_tag": mask_tag,
        "mask_seed": (
            int(mask_tag[4:])
            if mask_tag.startswith("mask") and mask_tag[4:].isdigit()
            else None
        ),
        "n_targets": int(Y_tr.shape[1]),
        "n_train": int(emb_tr.shape[0]),
        "n_test": int(emb_te.shape[0]),
        "rmse_mean": float(rmse_arr.mean()),
        "rmse_std": float(rmse_arr.std(ddof=0)),
        "mse_mean": float(mse_arr.mean()),
        "mse_std": float(mse_arr.std(ddof=0)),
        "mae_mean": float(mae_arr.mean()),
        "mae_std": float(mae_arr.std(ddof=0)),
        "mean_gene_pearson_mean": float(gene_p_arr.mean()),
        "mean_gene_pearson_std": float(gene_p_arr.std(ddof=0)),
        "median_gene_pearson_mean": float(gene_pm_arr.mean()),
        "median_gene_pearson_std": float(gene_pm_arr.std(ddof=0)),
        "mean_cell_pearson_mean": float(cell_p_arr.mean()),
        "mean_cell_pearson_std": float(cell_p_arr.std(ddof=0)),
        "median_cell_pearson_mean": float(cell_pm_arr.mean()),
        "median_cell_pearson_std": float(cell_pm_arr.std(ddof=0)),
        "per_seed": per_seed,
    }
    if verbose:
        print(f"RMSE: {summary['rmse_mean']:.4f} ± {summary['rmse_std']:.4f}")
        print(f"Gene Pearson: {summary['mean_gene_pearson_mean']:.4f} ± {summary['mean_gene_pearson_std']:.4f}")
        print(f"Cell Pearson: {summary['mean_cell_pearson_mean']:.4f} ± {summary['mean_cell_pearson_std']:.4f}")
    if save:
        if save_path is None:
            out_dir = os.path.join(RESULTS_ROOT, model)
            os.makedirs(out_dir, exist_ok=True)
            tag = f"{'_'.join((SHORT[s] for s in train_stems))}_to_{SHORT[test_stem]}"
            save_path = os.path.join(
                out_dir, f"liver_genepred__{tag}__{mask_tag}.json"
            )
        else:
            os.makedirs(os.path.dirname(save_path), exist_ok=True)
        payload = {
            **summary,
            "config": {
                "seeds": list(SEEDS),
                "valid_share": CROSS_VALID_SHARE,
                "epochs": EPOCHS,
                "batch_size": BATCH_SIZE,
                "lr": LR,
                "weight_decay": WEIGHT_DECAY,
                "hidden_dim": HIDDEN_DIM,
                "dropout": DROPOUT,
                "early_stop_patience": EARLY_STOP_PATIENCE,
                "regressor": "Linear-GELU-Linear-GELU-Linear (3-layer MLP)",
                "loss": (
                    "MSE (on standardized targets)"
                    if STANDARDIZE_Y
                    else "MSE (on raw targets)"
                ),
                "y_standardized": STANDARDIZE_Y,
                "device": device,
            },
            "saved_at": datetime.now().isoformat(timespec="seconds"),
        }
        preds_npz_path = _genepred_save_predictions_npz(
            save_path, gene_ids_ref, per_seed
        )
        payload["preds_npz_path"] = preds_npz_path
        with open(save_path, "w") as f:
            json.dump(payload, f, indent=2, ensure_ascii=False)
        if verbose:
            print(f"saved: {save_path}")
            print(f"preds: {preds_npz_path}")
        summary["saved_path"] = save_path
        summary["preds_npz_path"] = preds_npz_path
    return summary


def run_liver_genepred_all(
    model: str,
    *,
    mask_seeds: List[int] | None = None,
    tags: List[str] | None = None,
    device: str | None = None,
    verbose: bool = True,
    save: bool = True,
) -> List[Dict]:
    if tags is None:
        seeds = mask_seeds if mask_seeds is not None else (0, 1, 2)
        tags = [f"mask{n}" for n in seeds]
    out = []
    for mask_tag in tags:
        for held in LIVER_STEMS:
            tr = [s for s in LIVER_STEMS if s != held]
            res = run_liver_genepred_cross(
                model=model,
                train_stems=tr,
                test_stem=held,
                mask_tag=mask_tag,
                device=device,
                verbose=verbose,
                save=save,
            )
            out.append(res)
    return out
