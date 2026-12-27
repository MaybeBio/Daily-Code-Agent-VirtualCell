"""Comprehensive evaluation benchmark for scRNA-seq cell representations.

Evaluates pretrained foundation models and classical/neural baselines across:
1. Supervised classification (Leave-One-Group-Out across donors/batches) with
   multiple classifier families: kNN-5, Logistic Regression, SVM-RBF, and MLP.
2. Unsupervised clustering & biological conservation (ARI, NMI, ASW_cell, AvgBIO).
3. Batch / donor integration (Batch ASW, Graph Connectivity, iLISI_norm, AvgBatch, scIB Overall).
4. Biological meaningfulness (kNN purity, cross-donor purity, rare-class F1,
   and optional within-cell-type condition separability).
"""

import argparse
import json
import sys
import time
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
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.special import softmax
from sklearn.cluster import AgglomerativeClustering, KMeans
from sklearn.decomposition import PCA, TruncatedSVD
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    adjusted_rand_score,
    balanced_accuracy_score,
    f1_score,
    normalized_mutual_info_score,
    precision_recall_fscore_support,
    roc_auc_score,
    silhouette_samples,
    silhouette_score,
)
from sklearn.model_selection import LeaveOneGroupOut, StratifiedKFold
from sklearn.neighbors import KNeighborsClassifier, NearestNeighbors
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import LabelEncoder, StandardScaler, normalize
from sklearn.svm import SVC
from torch.utils.data import DataLoader, TensorDataset

try:
    import harmonypy as hm
    HAS_HARMONY = True
except Exception:
    HAS_HARMONY = False


class TabularAutoencoder(nn.Module):
    """Symmetric MLP autoencoder for log1p-normalized HVG expression profiles."""

    def __init__(self, input_dim: int, latent_dim: int = 64, dropout: float = 0.1):
        super().__init__()
        self.encoder = nn.Sequential(
            nn.Linear(input_dim, 512),
            nn.LayerNorm(512),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(512, 128),
            nn.LayerNorm(128),
            nn.GELU(),
            nn.Linear(128, latent_dim),
        )
        self.decoder = nn.Sequential(
            nn.Linear(latent_dim, 128),
            nn.LayerNorm(128),
            nn.GELU(),
            nn.Linear(128, 512),
            nn.LayerNorm(512),
            nn.GELU(),
            nn.Linear(512, input_dim),
        )

    def forward(self, x):
        z = self.encoder(x)
        recon = self.decoder(z)
        return recon, z


def set_all_seeds(seed: int):
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def normalize_log1p(adata: ad.AnnData) -> sparse.csr_matrix:
    """Return log1p(CP10K) sparse CSR matrix from raw counts."""
    counts = adata.X.tocsr().astype(np.float32) if sparse.issparse(adata.X) else sparse.csr_matrix(adata.X, dtype=np.float32)
    totals = np.asarray(counts.sum(axis=1)).ravel()
    totals = np.where(totals > 0, totals, 1.0)
    normalized = counts.multiply(10000.0 / totals[:, None]).tocsr()
    normalized.data = np.log1p(normalized.data)
    return normalized


def select_hvg_dense(log1p_csr: sparse.csr_matrix, train_idx: np.ndarray, n_hvgs: int = 2000):
    """Select top variable genes strictly on train_idx and return dense float32 array."""
    train_mat = log1p_csr[train_idx]
    mean = np.asarray(train_mat.mean(axis=0)).ravel()
    sq_mean = np.asarray(train_mat.power(2).mean(axis=0)).ravel()
    var = np.maximum(sq_mean - mean**2, 0.0)
    k = min(n_hvgs, log1p_csr.shape[1])
    top_idx = np.argpartition(var, -k)[-k:]
    top_idx = top_idx[np.argsort(-var[top_idx])]
    return log1p_csr[:, top_idx].toarray().astype(np.float32)


def fit_transform_autoencoder(
    x_hvg: np.ndarray,
    train_idx: np.ndarray,
    test_idx: np.ndarray | None = None,
    latent_dim: int = 64,
    epochs: int = 60,
    batch_size: int = 128,
    seed: int = 42,
):
    """Fit StandardScaler + PyTorch Autoencoder on train_idx only, then encode splits."""
    set_all_seeds(seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    scaler = StandardScaler()
    train_scaled = scaler.fit_transform(x_hvg[train_idx]).astype(np.float32)

    model = TabularAutoencoder(input_dim=x_hvg.shape[1], latent_dim=latent_dim).to(device)
    optimizer = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-4)
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(optimizer, T_max=epochs)
    loss_fn = nn.MSELoss()

    dataset = TensorDataset(torch.from_numpy(train_scaled))
    loader = DataLoader(dataset, batch_size=min(batch_size, len(train_scaled)), shuffle=True)

    model.train()
    for _ in range(epochs):
        for (bx,) in loader:
            bx = bx.to(device)
            optimizer.zero_grad(set_to_none=True)
            recon, _ = model(bx)
            loss = loss_fn(recon, bx)
            loss.backward()
            optimizer.step()
        scheduler.step()

    model.eval()
    with torch.inference_mode():
        z_train = model.encoder(torch.from_numpy(train_scaled).to(device)).cpu().numpy().astype(np.float32)
        if test_idx is not None:
            test_scaled = scaler.transform(x_hvg[test_idx]).astype(np.float32)
            z_test = model.encoder(torch.from_numpy(test_scaled).to(device)).cpu().numpy().astype(np.float32)
        else:
            z_test = None
    return z_train, z_test


def build_classifier(clf_name: str, y_train: np.ndarray, seed: int, is_sparse: bool = False):
    """Construct one of the benchmark classifier pipelines."""
    scaler = StandardScaler(with_mean=not is_sparse)
    if clf_name == "kNN-5":
        return KNeighborsClassifier(n_neighbors=5, metric="cosine", weights="distance")
    if clf_name == "LogReg":
        return make_pipeline(
            scaler,
            LogisticRegression(max_iter=1500, C=1.0, random_state=seed),
        )
    if clf_name == "SVM-RBF":
        return make_pipeline(
            scaler,
            SVC(kernel="rbf", C=2.0, decision_function_shape="ovr", cache_size=1000, random_state=seed),
        )
    if clf_name == "MLP":
        _, counts = np.unique(y_train, return_counts=True)
        can_early_stop = len(y_train) >= 100 and int(counts.min()) >= 12
        return make_pipeline(
            scaler,
            MLPClassifier(
                hidden_layer_sizes=(256, 128),
                max_iter=300 if can_early_stop else 200,
                early_stopping=can_early_stop,
                n_iter_no_change=15,
                random_state=seed,
            ),
        )
    raise ValueError(f"Unknown classifier: {clf_name}")


def evaluate_classification(
    repr_name: str,
    matrix,
    labels: np.ndarray,
    folds: list,
    classifiers: list[str],
    seed: int = 42,
    n_hvgs: int = 2000,
    ae_dim: int = 64,
    ae_epochs: int = 60,
):
    """Run Leave-One-Group-Out classification across all selected classifiers."""
    classes = sorted(np.unique(labels).tolist())
    le = LabelEncoder()
    y_int = le.fit_transform(labels)
    class_counts = pd.Series(labels).value_counts()
    rarest_classes = class_counts.nsmallest(min(2, len(classes))).index.tolist()

    preds_by_clf = {clf: np.empty(labels.shape, dtype=object) for clf in classifiers}
    probs_by_clf = {
        clf: np.zeros((len(labels), len(classes)), dtype=np.float32)
        for clf in classifiers
    }
    t0 = time.perf_counter()

    for fold_idx, (train_idx, test_idx) in enumerate(folds):
        if repr_name == "Raw Counts":
            train_x = matrix[train_idx]
            test_x = matrix[test_idx]
        elif repr_name == "Log1p + SVD (50D)":
            reducer = TruncatedSVD(n_components=50, random_state=seed)
            train_x = reducer.fit_transform(matrix[train_idx])
            test_x = reducer.transform(matrix[test_idx])
        elif repr_name == "HVG + PCA (50D)":
            x_hvg = select_hvg_dense(matrix, train_idx, n_hvgs=n_hvgs)
            scaler = StandardScaler()
            train_s = scaler.fit_transform(x_hvg[train_idx])
            test_s = scaler.transform(x_hvg[test_idx])
            pca = PCA(n_components=min(50, train_s.shape[0] - 1, train_s.shape[1]), random_state=seed)
            train_x = pca.fit_transform(train_s)
            test_x = pca.transform(test_s)
        elif repr_name == f"Autoencoder ({ae_dim}D)":
            x_hvg = select_hvg_dense(matrix, train_idx, n_hvgs=n_hvgs)
            train_x, test_x = fit_transform_autoencoder(
                x_hvg, train_idx, test_idx, latent_dim=ae_dim, epochs=ae_epochs, seed=seed + fold_idx
            )
        elif isinstance(matrix, dict) and matrix.get("type") == "precomputed_oof":
            oof = matrix["folds"][fold_idx]
            if not np.array_equal(oof["train_idx"], train_idx) or not np.array_equal(oof["test_idx"], test_idx):
                raise ValueError(f"Fold split mismatch for precomputed OOF representation: {repr_name}")
            train_x = oof["train_x"]
            test_x = oof["test_x"]
        else:
            train_x = matrix[train_idx]
            test_x = matrix[test_idx]

        is_sparse = sparse.issparse(train_x)
        for clf_name in classifiers:
            clf = build_classifier(clf_name, y_int[train_idx], seed=seed, is_sparse=is_sparse)
            clf.fit(train_x, y_int[train_idx])
            preds_by_clf[clf_name][test_idx] = le.inverse_transform(clf.predict(test_x))
            if hasattr(clf, "predict_proba"):
                raw_probs = clf.predict_proba(test_x)
            else:
                dec = clf.decision_function(test_x)
                if dec.ndim == 1:
                    dec = np.column_stack([-dec, dec])
                raw_probs = softmax(dec, axis=1)
            clf_classes = clf.classes_ if hasattr(clf, "classes_") else clf[-1].classes_
            fold_probs = np.zeros((len(test_idx), len(classes)), dtype=np.float32)
            fold_probs[:, clf_classes] = np.asarray(raw_probs, dtype=np.float32)
            probs_by_clf[clf_name][test_idx] = fold_probs

    elapsed = round(time.perf_counter() - t0, 2)
    clf_metrics = {}
    for clf_name, preds in preds_by_clf.items():
        probs = probs_by_clf[clf_name]
        precision, recall, class_f1, support = precision_recall_fscore_support(
            labels, preds, labels=classes, zero_division=0
        )
        per_class_auc = {}
        for c_idx, label in enumerate(classes):
            y_bin = (y_int == c_idx).astype(np.int32)
            if len(np.unique(y_bin)) == 2:
                per_class_auc[label] = round(float(roc_auc_score(y_bin, probs[:, c_idx])), 4)
            else:
                per_class_auc[label] = None

        try:
            roc_auc_macro = round(float(roc_auc_score(y_int, probs, multi_class="ovr", average="macro")), 4)
            roc_auc_weighted = round(float(roc_auc_score(y_int, probs, multi_class="ovr", average="weighted")), 4)
        except ValueError:
            valid_aucs = [v for v in per_class_auc.values() if v is not None]
            roc_auc_macro = round(float(np.mean(valid_aucs)), 4) if valid_aucs else None
            roc_auc_weighted = None

        per_class = {
            label: {
                "precision": round(float(p), 4),
                "recall": round(float(r), 4),
                "f1": round(float(f), 4),
                "roc_auc": per_class_auc[label],
                "support": int(n),
            }
            for label, p, r, f, n in zip(classes, precision, recall, class_f1, support)
        }
        rare_f1 = float(np.mean([per_class[c]["f1"] for c in rarest_classes]))
        clf_metrics[clf_name] = {
            "accuracy": round(float(accuracy_score(labels, preds)), 4),
            "macro_f1": round(float(f1_score(labels, preds, labels=classes, average="macro", zero_division=0)), 4),
            "balanced_accuracy": round(float(balanced_accuracy_score(labels, preds)), 4),
            "rare_class_mean_f1": round(rare_f1, 4),
            "roc_auc_macro_ovr": roc_auc_macro,
            "roc_auc_weighted_ovr": roc_auc_weighted,
            "per_class": per_class,
        }
    return clf_metrics, preds_by_clf, probs_by_clf, elapsed


def evaluate_unsupervised_and_bio(
    emb,
    labels: np.ndarray,
    batches: np.ndarray,
    condition: np.ndarray | None = None,
    seed: int = 42,
):
    """Compute scIB-style clustering, batch integration, and biological meaning metrics."""
    if sparse.issparse(emb):
        x = normalize(emb.tocsr().astype(np.float32), norm="l2", axis=1)
    else:
        x = normalize(np.asarray(emb, dtype=np.float32), norm="l2", axis=1)
    n_cells = x.shape[0]
    unique_labels = np.unique(labels)
    unique_batches = np.unique(batches)
    n_classes = len(unique_labels)

    # 1. Clustering (Biological conservation)
    km = KMeans(n_clusters=n_classes, n_init=20, random_state=seed)
    km_pred = km.fit_predict(x)
    ari_km = float(adjusted_rand_score(labels, km_pred))
    nmi_km = float(normalized_mutual_info_score(labels, km_pred))

    x_for_ward = x.toarray() if sparse.issparse(x) else x
    ward = AgglomerativeClustering(n_clusters=n_classes, linkage="ward")
    ward_pred = ward.fit_predict(x_for_ward)
    ari_ward = float(adjusted_rand_score(labels, ward_pred))
    nmi_ward = float(normalized_mutual_info_score(labels, ward_pred))

    asw_cell_raw = float(silhouette_score(x, labels, metric="euclidean"))
    asw_cell_scaled = (asw_cell_raw + 1.0) / 2.0
    avg_bio = (ari_km + nmi_km + asw_cell_scaled) / 3.0

    # 2. Batch / donor integration (Technical correction)
    batch_asw_per_ct = []
    for ct in unique_labels:
        mask = labels == ct
        b_sub = batches[mask]
        if len(np.unique(b_sub)) >= 2 and np.sum(mask) >= 5:
            s_vals = silhouette_samples(x[mask], b_sub, metric="euclidean")
            batch_asw_per_ct.append(float(np.mean(1.0 - np.abs(s_vals))))
    asw_batch = float(np.mean(batch_asw_per_ct)) if batch_asw_per_ct else 0.0

    # kNN graph for connectivity (k=15) and iLISI + biological purity (k=30)
    k_max = min(31, n_cells)
    nn_model = NearestNeighbors(n_neighbors=k_max, metric="euclidean").fit(x)
    _, knn_idx_all = nn_model.kneighbors(x)
    knn_15 = knn_idx_all[:, 1:16]
    knn_30 = knn_idx_all[:, 1:]

    # Graph connectivity (scIB definition on k=15 symmetric graph)
    rows = np.repeat(np.arange(n_cells), knn_15.shape[1])
    cols = knn_15.ravel()
    adj = sparse.csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)), shape=(n_cells, n_cells))
    adj = adj.maximum(adj.T)
    conn_scores = []
    for ct in unique_labels:
        idx_ct = np.where(labels == ct)[0]
        if len(idx_ct) <= 1:
            continue
        sub_adj = adj[idx_ct][:, idx_ct]
        _, comp_labels = connected_components(sub_adj, directed=False)
        largest_cc = np.bincount(comp_labels).max()
        conn_scores.append(float(largest_cc) / len(idx_ct))
    graph_conn = float(np.mean(conn_scores)) if conn_scores else 0.0

    # Normalized iLISI (k=30)
    batch_codes, _ = pd.factorize(batches)
    n_batches = len(unique_batches)
    ilisi_vals = []
    if n_batches > 1:
        for i in range(n_cells):
            counts = np.bincount(batch_codes[knn_30[i]], minlength=n_batches)
            probs = counts / counts.sum()
            simpson = float(np.sum(probs**2))
            inv_simpson = 1.0 / max(simpson, 1e-12)
            ilisi_vals.append((inv_simpson - 1.0) / (n_batches - 1.0))
        ilisi_norm = float(np.mean(ilisi_vals))
    else:
        ilisi_norm = 0.0

    avg_batch = (asw_batch + graph_conn + ilisi_norm) / 3.0
    overall_scib = 0.6 * avg_bio + 0.4 * avg_batch

    # 3. Biological meaningfulness & neighborhood purity
    knn_purity_15 = float(np.mean(labels[knn_15] == labels[:, None]))
    cross_donor_purities = []
    for i in range(n_cells):
        nbrs = knn_15[i]
        diff_batch = batches[nbrs] != batches[i]
        if np.any(diff_batch):
            cross_donor_purities.append(float(np.mean(labels[nbrs[diff_batch]] == labels[i])))
    cross_donor_purity_15 = float(np.mean(cross_donor_purities)) if cross_donor_purities else 0.0

    # Rare class silhouette (smallest 2 cell types)
    ct_counts = pd.Series(labels).value_counts()
    rarest = set(ct_counts.nsmallest(min(2, len(unique_labels))).index.tolist())
    sample_sil = silhouette_samples(x, labels, metric="euclidean")
    rare_mask = np.isin(labels, list(rarest))
    rare_asw_scaled = float((np.mean(sample_sil[rare_mask]) + 1.0) / 2.0)

    metrics = {
        "ari_kmeans": round(ari_km, 4),
        "nmi_kmeans": round(nmi_km, 4),
        "ari_ward": round(ari_ward, 4),
        "nmi_ward": round(nmi_ward, 4),
        "asw_cell": round(asw_cell_scaled, 4),
        "avg_bio": round(avg_bio, 4),
        "asw_batch": round(asw_batch, 4),
        "graph_connectivity": round(graph_conn, 4),
        "ilisi_norm": round(ilisi_norm, 4),
        "avg_batch": round(avg_batch, 4),
        "overall_scib": round(overall_scib, 4),
        "knn_purity_15": round(knn_purity_15, 4),
        "cross_batch_purity_15": round(cross_donor_purity_15, 4),
        "rare_class_asw": round(rare_asw_scaled, 4),
    }

    if condition is not None and len(np.unique(condition)) >= 2:
        cond_asw_scores = []
        for ct in unique_labels:
            mask = labels == ct
            c_sub = condition[mask]
            uniq_c, cnt_c = np.unique(c_sub, return_counts=True)
            if len(uniq_c) >= 2 and np.min(cnt_c) >= 10:
                s_c = float(silhouette_score(x[mask], c_sub, metric="euclidean"))
                cond_asw_scores.append((s_c + 1.0) / 2.0)
        if cond_asw_scores:
            metrics["condition_asw_within_celltype"] = round(float(np.mean(cond_asw_scores)), 4)

    return metrics


def parse_embedding_args(emb_args: list[str], n_obs: int, auto_kang: bool) -> dict[str, Path]:
    mapping = {}
    if emb_args:
        for item in emb_args:
            if "=" not in item:
                raise ValueError(f"Expected NAME=PATH for --emb, got: {item}")
            name, path_str = item.split("=", 1)
            mapping[name.strip()] = Path(path_str.strip())
        return mapping
    if auto_kang:
        defaults = {
            "scGPT": ROOT / "work" / f"scgpt_local_{n_obs}_embeddings.h5ad",
            "Geneformer V2 104M": ROOT / "work" / f"geneformer_local_{n_obs}_embeddings.h5ad",
            "scFoundation": ROOT / "work" / f"scfoundation_local_{n_obs}_embeddings.h5ad",
            "scBERT": ROOT / "work" / f"scbert_local_{n_obs}_embeddings.h5ad",
        }
        return {k: v for k, v in defaults.items() if v.exists()}
    return mapping


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", default=str(ROOT / "data" / "kang_benchmark_2000.h5ad"))
    parser.add_argument("--tag", default="kang_2000")
    parser.add_argument("--label-key", default="cell_type")
    parser.add_argument("--batch-key", default="replicate")
    parser.add_argument("--condition-key", default="label")
    parser.add_argument("--emb", action="append", default=[], help="Model embeddings as NAME=PATH")
    parser.add_argument("--scvi-oof", default="", help="Optional .npz containing leak-free per-fold scVI embeddings")
    parser.add_argument("--n-hvgs", type=int, default=2000)
    parser.add_argument("--ae-dim", type=int, default=64)
    parser.add_argument("--ae-epochs", type=int, default=60)
    parser.add_argument("--classifiers", default="kNN-5,LogReg,SVM-RBF,MLP")
    parser.add_argument("--skip-raw", action="store_true", help="Skip Raw Counts baseline (useful for very large matrices)")
    parser.add_argument("--skip-unsupervised", action="store_true", help="Skip O(N^2) unsupervised metrics on very large datasets")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    set_all_seeds(args.seed)
    adata = ad.read_h5ad(args.input)
    labels = adata.obs[args.label_key].astype(str).to_numpy()
    batches = adata.obs[args.batch_key].astype(str).to_numpy() if args.batch_key in adata.obs else np.repeat("batch_0", adata.n_obs)
    condition = adata.obs[args.condition_key].astype(str).to_numpy() if args.condition_key in adata.obs else None

    if len(np.unique(batches)) >= 2:
        folds = list(LeaveOneGroupOut().split(np.zeros(len(labels)), labels, batches))
        cv_strategy = f"LeaveOneGroupOut({len(folds)} batches)"
    else:
        folds = list(StratifiedKFold(n_splits=5, shuffle=True, random_state=args.seed).split(np.zeros(len(labels)), labels))
        cv_strategy = "StratifiedKFold(5)"
    print(f"Loaded {args.input}: {adata.n_obs} cells x {adata.n_vars} genes, {len(np.unique(labels))} classes, CV={cv_strategy}.", flush=True)
    print(f"Device for Autoencoder: {'CUDA (' + torch.cuda.get_device_name(0) + ')' if torch.cuda.is_available() else 'CPU'} | Harmony available: {HAS_HARMONY}", flush=True)

    raw_csr = adata.X.tocsr().astype(np.float32) if sparse.issparse(adata.X) else sparse.csr_matrix(adata.X, dtype=np.float32)
    log1p_csr = normalize_log1p(adata)
    classifiers = [c.strip() for c in args.classifiers.split(",") if c.strip()]

    # 1. Prepare representation dictionary
    supervised_inputs = {}
    if not args.skip_raw:
        supervised_inputs["Raw Counts"] = raw_csr
    supervised_inputs["Log1p + SVD (50D)"] = log1p_csr
    supervised_inputs["HVG + PCA (50D)"] = log1p_csr
    supervised_inputs[f"Autoencoder ({args.ae_dim}D)"] = log1p_csr

    # Unsupervised full-dataset baseline matrices (no cell-type labels used)
    unsupervised_matrices = {}
    if not args.skip_unsupervised:
        all_idx = np.arange(adata.n_obs)
        full_hvg = select_hvg_dense(log1p_csr, all_idx, n_hvgs=args.n_hvgs)
        full_svd = TruncatedSVD(n_components=50, random_state=args.seed).fit_transform(log1p_csr)
        full_pca = PCA(n_components=50, random_state=args.seed).fit_transform(StandardScaler().fit_transform(full_hvg))
        full_ae, _ = fit_transform_autoencoder(
            full_hvg, all_idx, None, latent_dim=args.ae_dim, epochs=args.ae_epochs, seed=args.seed
        )
        if not args.skip_raw:
            unsupervised_matrices["Raw Counts"] = raw_csr
        unsupervised_matrices["Log1p + SVD (50D)"] = full_svd
        unsupervised_matrices["HVG + PCA (50D)"] = full_pca
        unsupervised_matrices[f"Autoencoder ({args.ae_dim}D)"] = full_ae

        if HAS_HARMONY and len(np.unique(batches)) >= 2:
            meta_df = pd.DataFrame({args.batch_key: batches})
            ho = hm.run_harmony(full_pca, meta_df, args.batch_key, random_state=args.seed)
            harmony_emb = ho.Z_corr.T if ho.Z_corr.shape[0] == 50 else ho.Z_corr
            unsupervised_matrices["Harmony (HVG+PCA)"] = np.asarray(harmony_emb, dtype=np.float32)

    emb_paths = parse_embedding_args(args.emb, adata.n_obs, auto_kang=("kang" in args.tag.lower()))
    for name, path in emb_paths.items():
        embedded = ad.read_h5ad(path)
        if not embedded.obs_names.equals(adata.obs_names) or not np.isfinite(embedded.X).all():
            raise ValueError(f"Invalid cell order or nonfinite values: {name} ({path})")
        mat = np.asarray(embedded.X, dtype=np.float32)
        if name == "scBERT":
            supervised_inputs["scBERT (mean all)"] = mat
            unsupervised_matrices["scBERT (mean all)"] = mat
            for key, display in (
                ("X_scbert_mean_detected", "scBERT (mean detected)"),
                ("X_scbert_max", "scBERT (max)"),
            ):
                if key in embedded.obsm:
                    m2 = np.asarray(embedded.obsm[key], dtype=np.float32)
                    supervised_inputs[display] = m2
                    unsupervised_matrices[display] = m2
        else:
            if name.lower().startswith("scvi"):
                # Batch-aware scVI uses batch covariates across cells, so only use it in
                # unsupervised scIB metrics unless leak-free per-fold OOF embeddings are given.
                unsupervised_matrices[name] = mat
                if args.scvi_oof:
                    oof_data = np.load(args.scvi_oof)
                    n_oof = int(oof_data["n_folds"][0])
                    if n_oof != len(folds):
                        raise ValueError(f"scVI OOF fold count mismatch: {n_oof} vs {len(folds)}")
                    supervised_inputs[name] = {
                        "type": "precomputed_oof",
                        "folds": [
                            {
                                "train_idx": oof_data[f"fold_{i}_train_idx"],
                                "test_idx": oof_data[f"fold_{i}_test_idx"],
                                "train_x": oof_data[f"fold_{i}_train"],
                                "test_x": oof_data[f"fold_{i}_test"],
                            }
                            for i in range(n_oof)
                        ],
                    }
            else:
                supervised_inputs[name] = mat
                unsupervised_matrices[name] = mat

    # 2. Run Supervised Evaluation
    supervised_results = {}
    classes_sorted = sorted(np.unique(labels).tolist())
    oof_probs_payload = {
        "labels": np.asarray(labels, dtype=str),
        "classes": np.asarray(classes_sorted, dtype=str),
    }
    oof_key_map = {}
    for name, mat in supervised_inputs.items():
        print(f"[Supervised] Evaluating {name}...", flush=True)
        clf_metrics, _, probs_by_clf, elapsed = evaluate_classification(
            name, mat, labels, folds, classifiers,
            seed=args.seed, n_hvgs=args.n_hvgs, ae_dim=args.ae_dim, ae_epochs=args.ae_epochs
        )
        supervised_results[name] = {
            "eval_seconds": elapsed,
            "classifiers": clf_metrics,
        }
        oof_key_map[name] = {}
        for clf_name, probs in probs_by_clf.items():
            safe_key = f"prob__{len(oof_probs_payload)}"
            oof_probs_payload[safe_key] = probs.astype(np.float32)
            oof_key_map[name][clf_name] = safe_key

    oof_probs_payload["key_map_json"] = np.array([json.dumps(oof_key_map, ensure_ascii=False)])
    out_probs = ROOT / "work" / f"{args.tag}_oof_probs.npz"
    np.savez_compressed(out_probs, **oof_probs_payload)
    print(f"Saved OOF probabilities: {out_probs}", flush=True)

    # 3. Run Unsupervised Clustering, Integration & Biological Evaluation
    unsupervised_results = {}
    if not args.skip_unsupervised:
        for name, mat in unsupervised_matrices.items():
            print(f"[Unsupervised/Bio] Evaluating {name}...", flush=True)
            unsupervised_results[name] = evaluate_unsupervised_and_bio(
                mat, labels, batches, condition=condition, seed=args.seed
            )

    # 4. Save results
    report = {
        "tag": args.tag,
        "input": str(args.input),
        "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "n_classes": int(len(np.unique(labels))),
        "n_batches": int(len(np.unique(batches))),
        "class_counts": adata.obs[args.label_key].value_counts().to_dict(),
        "batch_counts": adata.obs[args.batch_key].value_counts().to_dict(),
        "classifiers": classifiers,
        "supervised_metrics": supervised_results,
        "unsupervised_and_bio_metrics": unsupervised_results,
    }
    out_json = ROOT / "work" / f"{args.tag}_comprehensive_results.json"
    out_json.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")

    # Summary CSV tables for quick inspection
    sup_rows = []
    for method, res in supervised_results.items():
        for clf_name, m in res["classifiers"].items():
            sup_rows.append({
                "method": method,
                "classifier": clf_name,
                "accuracy": m["accuracy"],
                "macro_f1": m["macro_f1"],
                "balanced_accuracy": m["balanced_accuracy"],
                "rare_class_mean_f1": m["rare_class_mean_f1"],
                "roc_auc_macro_ovr": m["roc_auc_macro_ovr"],
                "roc_auc_weighted_ovr": m["roc_auc_weighted_ovr"],
            })
    sup_df = pd.DataFrame(sup_rows)
    sup_df.to_csv(ROOT / "work" / f"{args.tag}_supervised_summary.csv", index=False)

    unsup_rows = [{"method": m, **vals} for m, vals in unsupervised_results.items()]
    unsup_df = pd.DataFrame(unsup_rows)
    unsup_df.to_csv(ROOT / "work" / f"{args.tag}_unsupervised_bio_summary.csv", index=False)

    print("\n=== SUPERVISED SUMMARY (Macro F1) ===")
    print(sup_df.pivot(index="method", columns="classifier", values="macro_f1").to_string())
    print("\n=== SUPERVISED SUMMARY (Macro OvR ROC-AUC) ===")
    print(sup_df.pivot(index="method", columns="classifier", values="roc_auc_macro_ovr").to_string())
    if len(unsup_df) > 0:
        print("\n=== UNSUPERVISED / INTEGRATION / BIO SUMMARY ===")
        print(unsup_df.set_index("method")[["ari_kmeans", "nmi_kmeans", "asw_cell", "avg_bio", "asw_batch", "graph_connectivity", "ilisi_norm", "avg_batch", "overall_scib", "cross_batch_purity_15"]].to_string())
    print(f"\nSaved: {out_json}", flush=True)


if __name__ == "__main__":
    main()
