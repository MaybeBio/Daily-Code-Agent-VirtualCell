"""Novel comparative analyses across tissues and cached cell representations.

1. Representation Fusion (L2-concatenation + Learnable Weighted Projection Fusion)
2. Low-Data / Subsampling Robustness Stress Test (10%, 25%, 50%, 100% training cells)
3. Cross-Condition Generalization (Kang PBMC ctrl <-> stim IFN-beta shift)
4. Biological Error & Marker-Gene Confusion Analysis + Cost-Benefit Summary
"""

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "work" / "eval_deps"),
    str(ROOT / "work" / "gpu_deps"),
    str(ROOT / "work" / "pilot_deps"),
]

import anndata as ad
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, balanced_accuracy_score, confusion_matrix, f1_score, roc_auc_score
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import LabelEncoder, StandardScaler, normalize
from torch.utils.data import DataLoader, TensorDataset

sys.path.insert(0, str(ROOT / "work"))
from evaluate_benchmark import fit_transform_autoencoder, normalize_log1p, select_hvg_dense, set_all_seeds


class WeightedFusionClassifier(nn.Module):
    """Project multiple model embeddings to a shared dimension and combine them with softmax weights.

    learn_weights=False keeps the weights fixed at 1/M (equal-weight ablation): the projection
    layers and classifier head are identical, so any difference isolates the effect of learning
    the weights.
    """

    def __init__(
        self,
        dims: list[int],
        num_classes: int,
        proj_dim: int = 128,
        dropout: float = 0.2,
        learn_weights: bool = True,
    ):
        super().__init__()
        self.projectors = nn.ModuleList(
            [
                nn.Sequential(
                    nn.Linear(d, proj_dim),
                    nn.LayerNorm(proj_dim),
                    nn.GELU(),
                    nn.Dropout(dropout),
                )
                for d in dims
            ]
        )
        if learn_weights:
            self.logits = nn.Parameter(torch.zeros(len(dims)))
        else:
            self.register_buffer("logits", torch.zeros(len(dims)))
        self.head = nn.Linear(proj_dim, num_classes)

    def forward(self, xs: list[torch.Tensor]):
        weights = torch.softmax(self.logits, dim=0)
        fused = sum(w * proj(x) for w, proj, x in zip(weights, self.projectors, xs))
        return self.head(fused), weights


def load_tissue_bundle(tag: str, input_path: Path, batch_key: str):
    adata = ad.read_h5ad(input_path)
    embs = {}
    for name, prefix in [
        ("scGPT", "scgpt"),
        ("Geneformer V2 104M", "geneformer"),
        ("scFoundation", "scfoundation"),
        ("scBERT (mean detected)", "scbert"),
    ]:
        p = ROOT / "work" / f"{prefix}_local_{tag}_embeddings.h5ad"
        if not p.exists() and tag == "kang_2000":
            p = ROOT / "work" / f"{prefix}_local_2000_embeddings.h5ad"
        if p.exists():
            e = ad.read_h5ad(p)
            if not e.obs_names.equals(adata.obs_names):
                raise ValueError(f"Cell order mismatch in {p}")
            if prefix == "scbert" and "X_scbert_mean_detected" in e.obsm:
                embs[name] = np.asarray(e.obsm["X_scbert_mean_detected"], dtype=np.float32)
            else:
                embs[name] = np.asarray(e.X, dtype=np.float32)
    return adata, embs


FUSION_SEEDS = (42, 43, 44)
FUSION_PROJ_DIMS = (64, 128)
FUSION_MAX_EPOCHS = 60


def _standardised_tensors(emb_list: list[np.ndarray], fit_idx: np.ndarray, *apply_idx: np.ndarray):
    """Fit one StandardScaler per representation on fit_idx and return tensors for each index set."""
    scalers = [StandardScaler().fit(m[fit_idx]) for m in emb_list]
    return [
        [torch.from_numpy(sc.transform(m[idx]).astype(np.float32)) for sc, m in zip(scalers, emb_list)]
        for idx in (fit_idx, *apply_idx)
    ]


def _train_fusion_model(
    tr_xs: list[torch.Tensor],
    y_tr: np.ndarray,
    n_classes: int,
    proj_dim: int,
    schedule_epochs: int,
    stop_epoch: int,
    learn_weights: bool,
    device: torch.device,
    val: tuple[list[torch.Tensor], np.ndarray] | None = None,
):
    """Train a fusion model for stop_epoch epochs of a cosine schedule spanning schedule_epochs.

    If val is given, the validation Macro-F1 is recorded after every epoch so that the number of
    epochs can be chosen without looking at the test group.
    """
    model = WeightedFusionClassifier(
        [x.shape[1] for x in tr_xs], n_classes, proj_dim=proj_dim, learn_weights=learn_weights
    ).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-3)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=schedule_epochs)
    loss_fn = nn.CrossEntropyLoss()
    loader = DataLoader(
        TensorDataset(*tr_xs, torch.from_numpy(y_tr).long()), batch_size=min(128, len(y_tr)), shuffle=True
    )
    val_scores = []
    for _ in range(stop_epoch):
        model.train()
        for batch in loader:
            *bx, by = batch
            opt.zero_grad(set_to_none=True)
            logits, _ = model([t.to(device) for t in bx])
            loss_fn(logits, by.to(device)).backward()
            opt.step()
        sched.step()
        if val is not None:
            val_xs, y_val = val
            model.eval()
            with torch.inference_mode():
                pred = model([t.to(device) for t in val_xs])[0].argmax(dim=1).cpu().numpy()
            val_scores.append(f1_score(y_val, pred, labels=np.unique(y_val), average="macro", zero_division=0))
    model.eval()
    return model, val_scores


def _predict_fusion(model, xs: list[torch.Tensor], device: torch.device):
    with torch.inference_mode():
        logits, w = model([t.to(device) for t in xs])
        probs = torch.softmax(logits, dim=1).cpu().numpy()
    return logits.argmax(dim=1).cpu().numpy(), probs, w.cpu().numpy()


def _fusion_eval_summary(
    labels: np.ndarray,
    batches: np.ndarray,
    preds: np.ndarray,
    probs: np.ndarray | None,
    classes: list[str],
) -> dict:
    labels_s = np.asarray(labels, dtype=str)
    preds_s = np.asarray(preds, dtype=str)
    batches_s = np.asarray(batches, dtype=str)
    per_cls = f1_score(labels_s, preds_s, labels=classes, average=None, zero_division=0)
    per_batch = {}
    for b in sorted(np.unique(batches_s).tolist()):
        m = batches_s == b
        b_cls = sorted(np.unique(labels_s[m]).tolist())
        per_batch[b] = round(float(f1_score(labels_s[m], preds_s[m], labels=b_cls, average="macro", zero_division=0)), 4)

    roc_auc = None
    if probs is not None and len(classes) >= 2:
        try:
            cls_to_i = {c: i for i, c in enumerate(classes)}
            y_idx = np.array([cls_to_i[c] for c in labels_s])
            if len(classes) == 2:
                roc_auc = round(float(roc_auc_score(y_idx, probs[:, 1])), 4)
            else:
                roc_auc = round(float(roc_auc_score(y_idx, probs, multi_class="ovr", average="macro")), 4)
        except Exception:
            roc_auc = None

    return {
        "accuracy": round(float(accuracy_score(labels_s, preds_s)), 4),
        "macro_f1": round(float(f1_score(labels_s, preds_s, labels=classes, average="macro", zero_division=0)), 4),
        "balanced_accuracy": round(float(balanced_accuracy_score(labels_s, preds_s)), 4),
        "roc_auc_macro_ovr": roc_auc,
        "per_class_f1": {c: round(float(v), 4) for c, v in zip(classes, per_cls)},
        "per_batch_macro_f1": per_batch,
        "confusion": confusion_matrix(labels_s, preds_s, labels=classes).tolist(),
    }


def _align_proba(clf_classes: np.ndarray, proba: np.ndarray, n_global: int) -> np.ndarray:
    out = np.zeros((proba.shape[0], n_global), dtype=np.float64)
    for col_i, cls_id in enumerate(clf_classes):
        out[:, int(cls_id)] = proba[:, col_i]
    return out


def train_eval_learnable_fusion(
    emb_list: list[np.ndarray],
    labels: np.ndarray,
    batches: np.ndarray,
    seed: int = 42,
    proj_dim: int = 128,
    epochs: int = 45,
    learn_weights: bool = True,
    n_seeds: int = 1,
):
    """LOGO evaluation of projection fusion (learnable softmax weights or fixed 1/M equal weights)."""
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    le = LabelEncoder()
    y_int = le.fit_transform(labels)
    classes = [str(c) for c in le.classes_.tolist()]
    n_classes = len(classes)
    folds = list(LeaveOneGroupOut().split(np.zeros(len(labels)), labels, batches))

    n_seeds = max(1, int(n_seeds))
    seed_metrics = []
    all_fold_weights = []
    prob_sum = np.zeros((len(labels), n_classes), dtype=np.float64)
    first_preds = None

    for s_off in range(n_seeds):
        cur_seed = seed + s_off
        set_all_seeds(cur_seed)
        preds = np.empty(len(labels), dtype=object)
        probs = np.zeros((len(labels), n_classes), dtype=np.float64)
        for fold_idx, (train_idx, test_idx) in enumerate(folds):
            set_all_seeds(cur_seed + fold_idx * 17)
            tr_xs, te_xs = _standardised_tensors(emb_list, train_idx, test_idx)
            model, _ = _train_fusion_model(
                tr_xs, y_int[train_idx], n_classes, proj_dim, epochs, epochs, learn_weights, device
            )
            pred_int, te_probs, w = _predict_fusion(model, te_xs, device)
            preds[test_idx] = le.inverse_transform(pred_int)
            probs[test_idx] = te_probs
            all_fold_weights.append(w.tolist())
        if first_preds is None:
            first_preds = preds
        prob_sum += probs
        seed_metrics.append(_fusion_eval_summary(labels, batches, preds, probs, classes))

    avg_probs = prob_sum / float(n_seeds)
    ens_preds = le.inverse_transform(np.argmax(avg_probs, axis=1)) if n_seeds > 1 else first_preds
    summary = _fusion_eval_summary(labels, batches, ens_preds, avg_probs, classes)
    if n_seeds > 1:
        summary["macro_f1"] = round(float(np.mean([m["macro_f1"] for m in seed_metrics])), 4)
        summary["macro_f1_std"] = round(float(np.std([m["macro_f1"] for m in seed_metrics])), 4)
        summary["accuracy"] = round(float(np.mean([m["accuracy"] for m in seed_metrics])), 4)
        summary["balanced_accuracy"] = round(float(np.mean([m["balanced_accuracy"] for m in seed_metrics])), 4)
        aucs = [m["roc_auc_macro_ovr"] for m in seed_metrics if m["roc_auc_macro_ovr"] is not None]
        if aucs:
            summary["roc_auc_macro_ovr"] = round(float(np.mean(aucs)), 4)

    weights_key = "mean_learned_weights" if learn_weights else "fixed_weights"
    w_arr = np.asarray(all_fold_weights, dtype=np.float64)
    summary[weights_key] = [round(float(x), 4) for x in w_arr.mean(axis=0)]
    summary["weight_std"] = [round(float(x), 4) for x in w_arr.std(axis=0)]
    summary["n_seeds"] = n_seeds
    return summary


def train_eval_fusion_tuned(
    emb_list: list[np.ndarray],
    labels: np.ndarray,
    batches: np.ndarray,
    seeds=FUSION_SEEDS,
    proj_dims=FUSION_PROJ_DIMS,
    max_epochs: int = FUSION_MAX_EPOCHS,
    learn_weights: bool = True,
):
    """LOGO evaluation of the fusion model, repeated over several seeds.

    In each outer fold, one training group is held out as an inner validation group. The projection
    size (from proj_dims) and the number of epochs (1..max_epochs) are chosen by validation Macro-F1,
    and the model is then retrained on all training groups with the chosen settings. The test group
    is never used for any choice.
    """
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    le = LabelEncoder()
    y_int = le.fit_transform(labels)
    n_classes = len(le.classes_)
    classes = sorted(np.unique(labels).tolist())
    folds = list(LeaveOneGroupOut().split(np.zeros(len(labels)), labels, batches))

    per_seed, all_weights, selections = [], [], []
    for seed in seeds:
        preds = np.empty(len(labels), dtype=object)
        for fold_idx, (train_idx, test_idx) in enumerate(folds):
            rng = np.random.default_rng(seed * 1000 + fold_idx)
            val_group = rng.choice(np.unique(batches[train_idx]))
            inner_tr = train_idx[batches[train_idx] != val_group]
            inner_val = train_idx[batches[train_idx] == val_group]

            in_tr_xs, in_val_xs = _standardised_tensors(emb_list, inner_tr, inner_val)
            best = None  # (val_f1, proj_dim, epochs)
            for proj_dim in proj_dims:
                set_all_seeds(seed + fold_idx)
                _, scores = _train_fusion_model(
                    in_tr_xs, y_int[inner_tr], n_classes, proj_dim, max_epochs, max_epochs, learn_weights,
                    device, val=(in_val_xs, y_int[inner_val]),
                )
                ep = int(np.argmax(scores)) + 1  # first epoch reaching the best validation score
                if best is None or scores[ep - 1] > best[0]:
                    best = (float(scores[ep - 1]), proj_dim, ep)

            set_all_seeds(seed + fold_idx)
            tr_xs, te_xs = _standardised_tensors(emb_list, train_idx, test_idx)
            model, _ = _train_fusion_model(
                tr_xs, y_int[train_idx], n_classes, best[1], max_epochs, best[2], learn_weights, device
            )
            pred_int, _, w = _predict_fusion(model, te_xs, device)
            preds[test_idx] = le.inverse_transform(pred_int)
            all_weights.append(w.tolist())
            selections.append({
                "seed": int(seed),
                "test_group": str(batches[test_idx][0]),
                "validation_group": str(val_group),
                "validation_macro_f1": round(best[0], 4),
                "proj_dim": int(best[1]),
                "epochs": int(best[2]),
            })
        per_seed.append({
            "seed": int(seed),
            "accuracy": float(accuracy_score(labels, preds)),
            "macro_f1": float(f1_score(labels, preds, labels=classes, average="macro", zero_division=0)),
            "balanced_accuracy": float(balanced_accuracy_score(labels, preds)),
        })

    out = {}
    for key in ("macro_f1", "accuracy", "balanced_accuracy"):
        vals = [r[key] for r in per_seed]
        out[key] = round(float(np.mean(vals)), 4)
        out[f"{key}_std"] = round(float(np.std(vals)), 4)
    out["per_seed"] = [{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()} for r in per_seed]
    out["mean_learned_weights" if learn_weights else "fixed_weights"] = [
        round(float(x), 4) for x in np.mean(all_weights, axis=0)
    ]
    out["hyperparameter_selection"] = selections
    return out


def eval_concat_logreg(emb_list: list[np.ndarray], labels: np.ndarray, batches: np.ndarray, seed: int = 42):
    folds = list(LeaveOneGroupOut().split(np.zeros(len(labels)), labels, batches))
    normed = [normalize(m, norm="l2", axis=1) for m in emb_list]
    concat = np.concatenate(normed, axis=1)
    le = LabelEncoder()
    y_int = le.fit_transform(labels)
    classes = [str(c) for c in le.classes_.tolist()]
    n_classes = len(classes)
    preds = np.empty(len(labels), dtype=object)
    probs = np.zeros((len(labels), n_classes), dtype=np.float64)
    for train_idx, test_idx in folds:
        clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1500, C=1.0, random_state=seed))
        clf.fit(concat[train_idx], y_int[train_idx])
        p_te = _align_proba(clf.classes_, clf.predict_proba(concat[test_idx]), n_classes)
        probs[test_idx] = p_te
        preds[test_idx] = le.inverse_transform(np.argmax(p_te, axis=1))
    out = _fusion_eval_summary(labels, batches, preds, probs, classes)
    out["dim"] = int(concat.shape[1])
    return out


def eval_late_fusion_prob_avg(emb_list: list[np.ndarray], labels: np.ndarray, batches: np.ndarray, seed: int = 42):
    """Late Fusion: fit an independent LogReg on each representation per LOGO fold and average OOF probabilities."""
    folds = list(LeaveOneGroupOut().split(np.zeros(len(labels)), labels, batches))
    le = LabelEncoder()
    y_int = le.fit_transform(labels)
    classes = [str(c) for c in le.classes_.tolist()]
    n_classes = len(classes)
    probs = np.zeros((len(labels), n_classes), dtype=np.float64)
    for train_idx, test_idx in folds:
        fold_prob_sum = np.zeros((len(test_idx), n_classes), dtype=np.float64)
        for mat in emb_list:
            clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1500, C=1.0, random_state=seed))
            clf.fit(mat[train_idx], y_int[train_idx])
            fold_prob_sum += _align_proba(clf.classes_, clf.predict_proba(mat[test_idx]), n_classes)
        probs[test_idx] = fold_prob_sum / float(len(emb_list))
    preds = le.inverse_transform(np.argmax(probs, axis=1))
    out = _fusion_eval_summary(labels, batches, preds, probs, classes)
    out["dim"] = int(sum(m.shape[1] for m in emb_list))
    return out


def run_fusion_analysis(adata, embs, batch_key: str, seed: int = 42):
    labels = adata.obs["cell_type"].astype(str).to_numpy()
    batches = adata.obs[batch_key].astype(str).to_numpy()

    # Precompute fold-clean Autoencoder embeddings once per fold for hybrid fusion
    log1p_csr = normalize_log1p(adata)
    folds = list(LeaveOneGroupOut().split(np.zeros(len(labels)), labels, batches))
    ae_full_oof = np.zeros((adata.n_obs, 64), dtype=np.float32)
    for f_i, (tr, te) in enumerate(folds):
        x_hvg = select_hvg_dense(log1p_csr, tr, n_hvgs=2000)
        _, z_te = fit_transform_autoencoder(x_hvg, tr, te, latent_dim=64, epochs=50, seed=seed + f_i)
        ae_full_oof[te] = z_te

    results = {}
    combos = [
        ("Concat (scFoundation + Geneformer)", ["scFoundation", "Geneformer V2 104M"]),
        ("Concat (scGPT + Geneformer + scFoundation)", ["scGPT", "Geneformer V2 104M", "scFoundation"]),
        ("Concat (Autoencoder + scFoundation)", ["Autoencoder", "scFoundation"]),
    ]
    pool = {**embs, "Autoencoder": ae_full_oof}
    for cname, keys in combos:
        if all(k in pool for k in keys):
            results[cname] = eval_concat_logreg([pool[k] for k in keys], labels, batches, seed=seed)

    fusion_sets = [
        ("3 FMs", ["scGPT", "Geneformer V2 104M", "scFoundation"]),
        ("AE + 3 FMs", ["Autoencoder", "scGPT", "Geneformer V2 104M", "scFoundation"]),
    ]
    for set_name, keys in fusion_sets:
        if not all(k in pool for k in keys):
            continue
        # Learnable weights vs. the same architecture with weights fixed at 1/M (ablation).
        # Both are tuned on an inner validation group and repeated over FUSION_SEEDS.
        for prefix, learn in (("Learnable Weighted Fusion", True), ("Equal-Weight Fusion", False)):
            print(f"  {prefix} ({set_name})", flush=True)
            res = train_eval_fusion_tuned([pool[k] for k in keys], labels, batches, learn_weights=learn)
            res["models"] = keys
            results[f"{prefix} ({set_name})"] = res
    return results


def run_low_data_stress_test(adata, embs, batch_key: str, fractions=(0.1, 0.25, 0.5, 1.0), seeds=(42, 43, 44)):
    """Subsample training cells per fold while keeping full test donor/batch intact."""
    labels = adata.obs["cell_type"].astype(str).to_numpy()
    batches = adata.obs[batch_key].astype(str).to_numpy()
    classes = sorted(np.unique(labels).tolist())
    folds = list(LeaveOneGroupOut().split(np.zeros(len(labels)), labels, batches))

    # Autoencoder baseline, fitted per fold: HVG selection, scaling and AE training use only the
    # training groups of that fold, so the held-out group is never seen (no leakage). The AE uses
    # all training-fold cells without labels; only the labelled cells given to the classifier are
    # subsampled. This matches the fold-clean AE used in run_fusion_analysis.
    log1p_csr = normalize_log1p(adata)
    ae_fold_mats = []
    for f_i, (tr, te) in enumerate(folds):
        x_hvg = select_hvg_dense(log1p_csr, tr, n_hvgs=2000)
        z_tr, z_te = fit_transform_autoencoder(x_hvg, tr, te, latent_dim=64, epochs=50, seed=42 + f_i)
        fold_mat = np.zeros((adata.n_obs, z_tr.shape[1]), dtype=np.float32)
        fold_mat[tr] = z_tr
        fold_mat[te] = z_te
        ae_fold_mats.append(fold_mat)
    # A list holds one matrix per fold; a single array is shared by all folds (frozen FM embeddings).
    methods = {"Autoencoder (64D)": ae_fold_mats, **embs}

    rows = []
    for m_name, method_mat in methods.items():
        le = LabelEncoder()
        y_int = le.fit_transform(labels)
        for frac in fractions:
            f1_logreg_seeds, f1_knn_seeds = [], []
            for s in seeds:
                rng = np.random.default_rng(s)
                preds_lr = np.empty(len(labels), dtype=object)
                preds_knn = np.empty(len(labels), dtype=object)
                for f_i, (tr, te) in enumerate(folds):
                    mat = method_mat[f_i] if isinstance(method_mat, list) else method_mat
                    if frac < 1.0:
                        # Stratified subsample within training fold (keep >=1 per class if available)
                        keep_tr = []
                        for c in np.unique(y_int[tr]):
                            c_idx = tr[y_int[tr] == c]
                            n_take = max(1, int(np.floor(len(c_idx) * frac)))
                            keep_tr.extend(rng.choice(c_idx, size=n_take, replace=False).tolist())
                        sub_tr = np.asarray(keep_tr, dtype=np.int64)
                    else:
                        sub_tr = tr
                    clf_lr = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1500, C=1.0, random_state=s))
                    clf_lr.fit(mat[sub_tr], y_int[sub_tr])
                    preds_lr[te] = le.inverse_transform(clf_lr.predict(mat[te]))

                    k_nn = min(5, len(sub_tr))
                    clf_knn = KNeighborsClassifier(n_neighbors=k_nn, metric="cosine", weights="distance")
                    clf_knn.fit(mat[sub_tr], y_int[sub_tr])
                    preds_knn[te] = le.inverse_transform(clf_knn.predict(mat[te]))
                f1_logreg_seeds.append(f1_score(labels, preds_lr, labels=classes, average="macro", zero_division=0))
                f1_knn_seeds.append(f1_score(labels, preds_knn, labels=classes, average="macro", zero_division=0))
            rows.append({
                "method": m_name,
                "train_fraction": frac,
                "logreg_macro_f1_mean": round(float(np.mean(f1_logreg_seeds)), 4),
                "logreg_macro_f1_std": round(float(np.std(f1_logreg_seeds)), 4),
                "knn5_macro_f1_mean": round(float(np.mean(f1_knn_seeds)), 4),
                "knn5_macro_f1_std": round(float(np.std(f1_knn_seeds)), 4),
            })
    return rows


def run_kang_cross_condition(adata, embs, seed: int = 42):
    """Train on ctrl cells only -> test on stim cells (and vice versa) on Kang PBMC."""
    labels = adata.obs["cell_type"].astype(str).to_numpy()
    cond = adata.obs["label"].astype(str).to_numpy()
    classes = sorted(np.unique(labels).tolist())

    log1p_csr = normalize_log1p(adata)
    ctrl_idx = np.where(cond == "ctrl")[0]
    stim_idx = np.where(cond == "stim")[0]

    out = []
    for direction, tr, te in [("ctrl->stim", ctrl_idx, stim_idx), ("stim->ctrl", stim_idx, ctrl_idx)]:
        x_hvg = select_hvg_dense(log1p_csr, tr, n_hvgs=2000)
        z_tr_ae, z_te_ae = fit_transform_autoencoder(x_hvg, tr, te, latent_dim=64, epochs=60, seed=seed)
        pool = {"Autoencoder (64D)": (z_tr_ae, z_te_ae), **{k: (v[tr], v[te]) for k, v in embs.items()}}
        le = LabelEncoder()
        y_int = le.fit_transform(labels)
        for m_name, (x_tr, x_te) in pool.items():
            lr = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1500, C=1.0, random_state=seed))
            lr.fit(x_tr, y_int[tr])
            p_lr = le.inverse_transform(lr.predict(x_te))
            knn = KNeighborsClassifier(n_neighbors=5, metric="cosine", weights="distance")
            knn.fit(x_tr, y_int[tr])
            p_knn = le.inverse_transform(knn.predict(x_te))
            out.append({
                "direction": direction,
                "method": m_name,
                "logreg_acc": round(float(accuracy_score(labels[te], p_lr)), 4),
                "logreg_macro_f1": round(float(f1_score(labels[te], p_lr, labels=classes, average="macro", zero_division=0)), 4),
                "knn5_acc": round(float(accuracy_score(labels[te], p_knn)), 4),
                "knn5_macro_f1": round(float(f1_score(labels[te], p_knn, labels=classes, average="macro", zero_division=0)), 4),
            })
    return out


ANALYSES = ("fusion", "stress", "cross")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--analyses",
        nargs="+",
        choices=ANALYSES,
        default=list(ANALYSES),
        help="Analyses to run. Results of analyses that are not run are kept from the existing output file.",
    )
    args = parser.parse_args()
    selected = set(args.analyses)

    tissues = [
        ("kang_2000", ROOT / "data" / "kang_benchmark_2000.h5ad", "replicate"),
        ("pancreas_2000", ROOT / "data" / "pancreas_benchmark_2000.h5ad", "batch"),
        ("lung_2000", ROOT / "data" / "lung_benchmark_2000.h5ad", "batch"),
    ]
    all_fusion = {}
    all_stress = []
    kang_cond = []

    for tag, path, bkey in tissues:
        adata, embs = load_tissue_bundle(tag, path, bkey)
        if not embs:
            print(f"[SKIP] No FM embeddings found yet for {tag}", flush=True)
            continue
        print(f"=== Running {sorted(selected)} on {tag} ({len(embs)} FMs loaded) ===", flush=True)
        if "fusion" in selected:
            all_fusion[tag] = run_fusion_analysis(adata, embs, bkey)
        if "stress" in selected:
            stress_rows = run_low_data_stress_test(adata, embs, bkey)
            for r in stress_rows:
                r["tissue"] = tag
            all_stress.extend(stress_rows)
        if "cross" in selected and tag == "kang_2000" and "label" in adata.obs:
            kang_cond = run_kang_cross_condition(adata, embs)

    out_path = ROOT / "work" / "novel_analyses_results.json"
    out = json.loads(out_path.read_text(encoding="utf-8")) if out_path.exists() else {}
    if "fusion" in selected:
        out["fusion_analysis"] = all_fusion
    if "stress" in selected:
        out["low_data_stress_test"] = all_stress
    if "cross" in selected:
        out["kang_cross_condition_shift"] = kang_cond
    out_path.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    if "stress" in selected and all_stress:
        pd.DataFrame(all_stress).to_csv(ROOT / "work" / "novel_low_data_stress.csv", index=False)
    if "cross" in selected and kang_cond:
        pd.DataFrame(kang_cond).to_csv(ROOT / "work" / "novel_kang_cross_condition.csv", index=False)
    print(f"Saved: {out_path}", flush=True)


if __name__ == "__main__":
    main()
