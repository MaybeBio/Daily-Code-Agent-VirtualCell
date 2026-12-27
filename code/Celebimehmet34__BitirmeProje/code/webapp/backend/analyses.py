"""Analyses offered in the web interface.

Each analysis re-uses the project's own evaluation code
(work/evaluate_benchmark.py, work/run_novel_analyses.py,
work/analyze_bio_and_costs.py) and only adds method selection and
JSON-friendly outputs for charts and tables.
"""

import json
import threading
import time

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA, TruncatedSVD
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, balanced_accuracy_score, confusion_matrix, f1_score, precision_recall_fscore_support
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import LabelEncoder, StandardScaler

from . import datasets as dsm
from .config import CLASSIFIERS, HARMONY_NAME, PCA_NAME, SVD_NAME, ae_name

_cache_lock = threading.Lock()
_cache: dict = {}


class DatasetContext:
    def __init__(self, ds_id: str):
        self.id = ds_id
        self.meta = dsm.load_meta(ds_id)
        if self.meta.get("status") != "ready":
            raise ValueError("Veri seti hazır değil; önce ön hazırlığı tamamlayın.")
        self.adata = ad.read_h5ad(dsm.dataset_dir(ds_id) / "prepared.h5ad")
        self.labels = self.adata.obs["cell_type"].astype(str).to_numpy()
        self.batches = self.adata.obs["batch"].astype(str).to_numpy()
        self.condition = self.adata.obs["condition"].astype(str).to_numpy() if "condition" in self.adata.obs else None
        self._log1p = None
        cfg = self.meta.get("config") or {}
        self.ae_dim = int(cfg.get("ae_dim", 64))
        self.ae_epochs = int(cfg.get("ae_epochs", 60))
        self.n_hvgs = int(cfg.get("n_hvgs", 2000))
        self.seed = int(cfg.get("seed", 42))
        self.pseudo_batch = bool((self.meta.get("prep") or {}).get("summary", {}).get("pseudo_batch"))

    @property
    def log1p(self):
        if self._log1p is None:
            import evaluate_benchmark as eb

            self._log1p = eb.normalize_log1p(self.adata)
        return self._log1p

    def refresh_meta(self):
        self.meta = dsm.load_meta(self.id)

    def rep(self, name: str) -> np.ndarray:
        return dsm.load_representation(self.id, name)

    def rep_info(self, name: str) -> dict:
        info = self.meta["representations"].get(name)
        if info is None:
            self.refresh_meta()
            info = self.meta["representations"].get(name)
        if info is None:
            raise KeyError(f"Temsil bulunamadı: {name}")
        return info

    def is_fold_baseline(self, name: str) -> bool:
        return name in (SVD_NAME, PCA_NAME, ae_name(self.ae_dim))

    def folds(self):
        return list(LeaveOneGroupOut().split(np.zeros(len(self.labels)), self.labels, self.batches))


def get_context(ds_id: str) -> DatasetContext:
    meta = dsm.load_meta(ds_id)
    stamp = (meta.get("prep") or {}).get("finished")
    with _cache_lock:
        hit = _cache.get(ds_id)
        if hit and hit[0] == stamp:
            hit[1].refresh_meta()
            return hit[1]
        ctx = DatasetContext(ds_id)
        if len(_cache) >= 3:
            _cache.pop(next(iter(_cache)))
        _cache[ds_id] = (stamp, ctx)
        return ctx


def invalidate(ds_id: str):
    with _cache_lock:
        _cache.pop(ds_id, None)


def _check_methods(dc: DatasetContext, methods: list[str], supervised: bool):
    if not methods:
        raise ValueError("En az bir yöntem seçin")
    for m in methods:
        info = dc.rep_info(m)
        if supervised and info.get("supervised_ok") is False:
            raise ValueError(f"{m} denetimli analizlerde kullanılamaz (batch etiketiyle tüm veriye uydurulur; sızıntı olur)")


def _classes_counts(labels):
    vc = pd.Series(labels).value_counts()
    return {str(k): int(v) for k, v in vc.items()}


# ======================================================================
# 1. Supervised classification (Leave-One-Group-Out) — evaluate_benchmark.py
# ======================================================================

def run_classification(ds_id: str, params: dict, ctx):
    import evaluate_benchmark as eb

    dc = get_context(ds_id)
    methods = params.get("methods") or []
    classifiers = [c for c in (params.get("classifiers") or CLASSIFIERS) if c in CLASSIFIERS]
    if not classifiers:
        raise ValueError("En az bir sınıflandırıcı seçin")
    _check_methods(dc, methods, supervised=True)
    folds = dc.folds()
    classes = sorted(np.unique(dc.labels).tolist())
    ctx.log(f"{len(methods)} yöntem × {len(classifiers)} sınıflandırıcı, {len(folds)} kat (her katta bir {'katman' if dc.pseudo_batch else 'batch/donör'} test)")
    out = {}
    oof_payload = {
        "labels": np.asarray(dc.labels, dtype=str),
        "classes": np.asarray(classes, dtype=str),
    }
    pred_map = {}
    for i, name in enumerate(methods):
        ctx.progress(i / len(methods), f"{name} değerlendiriliyor ({i + 1}/{len(methods)})")
        if dc.is_fold_baseline(name):
            matrix, repr_name = dc.log1p, name
            ctx.log(f"▶ {name}: her katta yalnızca eğitim hücrelerine yeniden uydurulur (sızıntısız)")
        else:
            matrix, repr_name = dc.rep(name), name
            ctx.log(f"▶ {name} ({matrix.shape[1]}D)")
        metrics, preds_by_clf, probs_by_clf, secs = eb.evaluate_classification(
            repr_name, matrix, dc.labels, folds, classifiers,
            seed=dc.seed, n_hvgs=dc.n_hvgs, ae_dim=dc.ae_dim, ae_epochs=dc.ae_epochs,
        )
        pred_map[name] = {}
        for clf, preds in preds_by_clf.items():
            preds = preds.astype(str)
            p_key = f"pred__{len(oof_payload)}"
            oof_payload[p_key] = preds
            pred_map[name][clf] = p_key
            metrics[clf]["confusion"] = confusion_matrix(dc.labels, preds, labels=classes).tolist()
            per_batch = {}
            for b in np.unique(dc.batches):
                m = dc.batches == b
                per_batch[str(b)] = round(float(f1_score(dc.labels[m], preds[m], labels=sorted(np.unique(dc.labels[m])), average="macro", zero_division=0)), 4)
            metrics[clf]["per_batch_macro_f1"] = per_batch
        out[name] = {"eval_seconds": secs, "kind": dc.rep_info(name)["kind"], "classifiers": metrics}
        best = max(metrics.items(), key=lambda kv: kv[1]["macro_f1"])
        auc_val = best[1].get("roc_auc_macro_ovr")
        auc_str = f", AUC = {auc_val:.4f}" if auc_val is not None else ""
        ctx.log(f"  {name}: en iyi Makro F1 = {best[1]['macro_f1']:.4f}{auc_str} ({best[0]}), {secs} sn")
    # Save cell-level OOF predictions for McNemar statistical significance tests
    oof_payload["pred_map_json"] = np.array([json.dumps(pred_map, ensure_ascii=False)])
    results_dir = dsm.dataset_dir(ds_id) / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    oof_filename = f"oof_preds_{int(time.time() * 1000)}.npz"
    np.savez_compressed(results_dir / oof_filename, **oof_payload)
    rare = pd.Series(dc.labels).value_counts().nsmallest(min(2, len(classes))).index.tolist()
    payload = {
        "classes": classes,
        "class_counts": _classes_counts(dc.labels),
        "rare_classes": [str(c) for c in rare],
        "classifiers": classifiers,
        "n_folds": len(folds),
        "fold_scheme": "5 katlı tabakalı CV" if dc.pseudo_batch else "Leave-One-Group-Out (batch/donör dışarıda)",
        "methods": out,
        "oof_preds_file": oof_filename,
    }
    rec = dsm.add_result(ds_id, "classification", f"Sınıflandırma: {len(methods)} yöntem", params, payload)
    return {"result_id": rec["id"]}


# ======================================================================
# 2. Clustering / integration / biological conservation — evaluate_benchmark.py
# ======================================================================

def run_clustering(ds_id: str, params: dict, ctx):
    import evaluate_benchmark as eb

    dc = get_context(ds_id)
    methods = params.get("methods") or []
    _check_methods(dc, methods, supervised=False)
    out = {}
    for i, name in enumerate(methods):
        ctx.progress(i / len(methods), f"{name} ({i + 1}/{len(methods)})")
        t0 = time.perf_counter()
        out[name] = eb.evaluate_unsupervised_and_bio(dc.rep(name), dc.labels, dc.batches, condition=dc.condition, seed=dc.seed)
        out[name]["kind"] = dc.rep_info(name)["kind"]
        out[name]["seconds"] = round(time.perf_counter() - t0, 2)
        ctx.log(f"{name}: AvgBIO={out[name]['avg_bio']:.4f}  AvgBatch={out[name]['avg_batch']:.4f}  scIB={out[name]['overall_scib']:.4f}")
    payload = {"methods": out, "pseudo_batch": dc.pseudo_batch, "has_condition": dc.condition is not None}
    rec = dsm.add_result(ds_id, "clustering", f"Kümeleme & entegrasyon: {len(methods)} yöntem", params, payload)
    return {"result_id": rec["id"]}


# ======================================================================
# 3. 2-D projection for visual inspection
# ======================================================================

def run_projection(ds_id: str, params: dict, ctx):
    dc = get_context(ds_id)
    name = params.get("method")
    algo = params.get("algorithm", "tsne")
    _check_methods(dc, [name], supervised=False)
    cache = dsm.rep_path(ds_id, f"proj_{name}_{algo}")
    if cache.exists():
        coords = np.load(cache)
        ctx.log("Önbellekteki projeksiyon kullanıldı")
    else:
        x = dc.rep(name)
        x = StandardScaler().fit_transform(x)
        if algo == "pca":
            coords = PCA(n_components=2, random_state=dc.seed).fit_transform(x)
        else:
            if x.shape[1] > 50:
                x = PCA(n_components=50, random_state=dc.seed).fit_transform(x)
            ctx.progress(0.3, "t-SNE hesaplanıyor")
            from sklearn.manifold import TSNE

            coords = TSNE(n_components=2, perplexity=min(30, max(5, (len(x) - 1) // 3)), init="pca", random_state=dc.seed).fit_transform(x)
        np.save(cache, coords.astype(np.float32))
    return {
        "method": name,
        "algorithm": algo,
        "x": [round(float(v), 3) for v in coords[:, 0]],
        "y": [round(float(v), 3) for v in coords[:, 1]],
        "cell_type": dc.labels.tolist(),
        "batch": dc.batches.tolist(),
        "condition": dc.condition.tolist() if dc.condition is not None else None,
    }


# ======================================================================
# 4. Representation fusion — run_novel_analyses.py
# ======================================================================

def _oof_autoencoder(dc: DatasetContext, ctx, epochs: int = 50):
    """Out-of-fold Autoencoder embedding, as run_novel_analyses.run_fusion_analysis does."""
    import evaluate_benchmark as eb

    cache = dsm.rep_path(dc.id, f"oof_ae_{dc.ae_dim}_{epochs}")
    if cache.exists():
        return np.load(cache)
    folds = dc.folds()
    z = np.zeros((len(dc.labels), dc.ae_dim), dtype=np.float32)
    for f_i, (tr, te) in enumerate(folds):
        ctx.log(f"  Autoencoder (kat dışı) {f_i + 1}/{len(folds)}")
        x_hvg = eb.select_hvg_dense(dc.log1p, tr, n_hvgs=dc.n_hvgs)
        _, z_te = eb.fit_transform_autoencoder(x_hvg, tr, te, latent_dim=dc.ae_dim, epochs=epochs, seed=dc.seed + f_i)
        z[te] = z_te
    np.save(cache, z)
    return z


def run_fusion(ds_id: str, params: dict, ctx):
    import run_novel_analyses as nv

    dc = get_context(ds_id)
    comps = params.get("components") or []
    strategies = params.get("strategies") or ["concat", "late", "equal", "weighted"]
    epochs = int(params.get("epochs", 45))
    proj_dim = int(params.get("proj_dim", 128))
    n_seeds = max(1, min(5, int(params.get("n_seeds", 1))))
    if len(comps) < 2:
        raise ValueError("Füzyon için en az 2 temsil seçin")
    _check_methods(dc, comps, supervised=True)

    mats = {}
    for c in comps:
        if c == ae_name(dc.ae_dim):
            ctx.log("Autoencoder için kat dışı (out-of-fold) temsil hesaplanıyor (projedeki füzyon analiziyle aynı)")
            mats[c] = _oof_autoencoder(dc, ctx)
        else:
            mats[c] = dc.rep(c)
    emb_list = [mats[c] for c in comps]
    rows = []
    valid_strats = [s for s in ("concat", "late", "equal", "weighted") if s in strategies]
    if not valid_strats:
        raise ValueError("En az bir füzyon stratejisi seçin")
    total = len(comps) * bool(params.get("include_singles", True)) + len(valid_strats)
    step = 0
    if params.get("include_singles", True):
        for c in comps:
            ctx.progress(step / total, f"Tekil: {c}")
            r = nv.eval_concat_logreg([mats[c]], dc.labels, dc.batches, seed=dc.seed)
            rows.append({"name": c, "type": "single", "models": [c], **r})
            auc_s = f", AUC {r['roc_auc_macro_ovr']:.4f}" if r.get("roc_auc_macro_ovr") is not None else ""
            ctx.log(f"Tekil {c}: Makro F1 {r['macro_f1']:.4f}{auc_s}")
            step += 1
    if "concat" in valid_strats:
        ctx.progress(step / total, "Concat + LogReg")
        r = nv.eval_concat_logreg(emb_list, dc.labels, dc.batches, seed=dc.seed)
        rows.append({"name": f"Concat ({' + '.join(comps)})", "type": "concat", "models": comps, **r})
        ctx.log(f"Concat + LogReg: Makro F1 {r['macro_f1']:.4f}, AUC {r.get('roc_auc_macro_ovr')}")
        step += 1
    if "late" in valid_strats:
        ctx.progress(step / total, "Olasılık Ortalaması (Late Fusion)")
        r = nv.eval_late_fusion_prob_avg(emb_list, dc.labels, dc.batches, seed=dc.seed)
        rows.append({"name": f"Olasılık Ortalaması ({len(comps)})", "type": "late", "models": comps, **r})
        ctx.log(f"Olasılık Ortalaması: Makro F1 {r['macro_f1']:.4f}, AUC {r.get('roc_auc_macro_ovr')}")
        step += 1
    if "equal" in valid_strats:
        ctx.progress(step / total, f"Eşit Ağırlıklı Füzyon ({n_seeds} tohum)")
        r = nv.train_eval_learnable_fusion(
            emb_list, dc.labels, dc.batches, seed=dc.seed, proj_dim=proj_dim, epochs=epochs,
            learn_weights=False, n_seeds=n_seeds,
        )
        rows.append({
            "name": f"Eşit Ağırlıklı Füzyon ({len(comps)})",
            "type": "equal",
            "models": comps,
            "dim": proj_dim,
            "weights": dict(zip(comps, r.pop("fixed_weights"))),
            "weight_std": dict(zip(comps, r.pop("weight_std", [0.0] * len(comps)))),
            **r,
        })
        ctx.log(f"Eşit Ağırlıklı Füzyon: Makro F1 {r['macro_f1']:.4f}, AUC {r.get('roc_auc_macro_ovr')}")
        step += 1
    if "weighted" in valid_strats:
        ctx.progress(step / total, f"Öğrenilebilir Ağırlıklı Füzyon ({n_seeds} tohum)")
        r = nv.train_eval_learnable_fusion(
            emb_list, dc.labels, dc.batches, seed=dc.seed, proj_dim=proj_dim, epochs=epochs,
            learn_weights=True, n_seeds=n_seeds,
        )
        rows.append({
            "name": f"Öğrenilebilir Ağırlıklı Füzyon ({len(comps)})",
            "type": "weighted",
            "models": comps,
            "dim": proj_dim,
            "weights": dict(zip(comps, r.pop("mean_learned_weights"))),
            "weight_std": dict(zip(comps, r.pop("weight_std", [0.0] * len(comps)))),
            **r,
        })
        ctx.log(f"Öğrenilebilir Ağırlıklı Füzyon: Makro F1 {r['macro_f1']:.4f}, AUC {r.get('roc_auc_macro_ovr')}")
    classes = sorted(np.unique(dc.labels).tolist())
    batches = sorted(np.unique(dc.batches).tolist())
    payload = {
        "rows": rows,
        "components": comps,
        "strategies": valid_strats,
        "classes": classes,
        "batches": batches,
        "epochs": epochs,
        "proj_dim": proj_dim,
        "n_seeds": n_seeds,
    }
    rec = dsm.add_result(ds_id, "fusion", f"Füzyon: {len(comps)} temsil ({len(valid_strats)} strateji)", params, payload)
    return {"result_id": rec["id"]}


# ======================================================================
# 5. Low-data stress test — run_novel_analyses.run_low_data_stress_test
# ======================================================================

def run_low_data(ds_id: str, params: dict, ctx):
    dc = get_context(ds_id)
    methods = params.get("methods") or []
    _check_methods(dc, methods, supervised=True)
    fractions = sorted({float(f) for f in (params.get("fractions") or [0.1, 0.25, 0.5, 1.0]) if 0 < float(f) <= 1})
    seeds = [dc.seed + i for i in range(max(1, int(params.get("n_seeds", 3))))]
    use_lr = "LogReg" in (params.get("classifiers") or ["LogReg", "kNN-5"])
    use_knn = "kNN-5" in (params.get("classifiers") or ["LogReg", "kNN-5"])
    labels = dc.labels
    classes = sorted(np.unique(labels).tolist())
    folds = dc.folds()
    le = LabelEncoder()
    y_int = le.fit_transform(labels)
    rows = []
    total = len(methods) * len(fractions)
    done = 0
    for m_name in methods:
        # Same as the project: baselines enter as their label-free full-data embeddings.
        mat = dc.rep(m_name)
        for frac in fractions:
            ctx.progress(done / total, f"{m_name}: eğitim verisinin %{int(frac * 100)}'i")
            f_lr, f_knn = [], []
            for s in seeds:
                rng = np.random.default_rng(s)
                p_lr = np.empty(len(labels), dtype=object)
                p_knn = np.empty(len(labels), dtype=object)
                for tr, te in folds:
                    if frac < 1.0:
                        keep = []
                        for c in np.unique(y_int[tr]):
                            c_idx = tr[y_int[tr] == c]
                            n_take = max(1, int(np.floor(len(c_idx) * frac)))
                            keep.extend(rng.choice(c_idx, size=n_take, replace=False).tolist())
                        sub = np.asarray(keep, dtype=np.int64)
                    else:
                        sub = tr
                    if use_lr:
                        lr = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1500, C=1.0, random_state=s))
                        lr.fit(mat[sub], y_int[sub])
                        p_lr[te] = le.inverse_transform(lr.predict(mat[te]))
                    if use_knn:
                        knn = KNeighborsClassifier(n_neighbors=min(5, len(sub)), metric="cosine", weights="distance")
                        knn.fit(mat[sub], y_int[sub])
                        p_knn[te] = le.inverse_transform(knn.predict(mat[te]))
                if use_lr:
                    f_lr.append(f1_score(labels, p_lr.astype(str), labels=classes, average="macro", zero_division=0))
                if use_knn:
                    f_knn.append(f1_score(labels, p_knn.astype(str), labels=classes, average="macro", zero_division=0))
            row = {"method": m_name, "kind": dc.rep_info(m_name)["kind"], "train_fraction": frac}
            if use_lr:
                row.update(logreg_macro_f1_mean=round(float(np.mean(f_lr)), 4), logreg_macro_f1_std=round(float(np.std(f_lr)), 4))
            if use_knn:
                row.update(knn5_macro_f1_mean=round(float(np.mean(f_knn)), 4), knn5_macro_f1_std=round(float(np.std(f_knn)), 4))
            rows.append(row)
            ctx.log(f"{m_name} %{int(frac * 100)}: " + ", ".join(f"{k}={v}" for k, v in row.items() if k.endswith("_mean")))
            done += 1
    payload = {"rows": rows, "fractions": fractions, "seeds": seeds, "classifiers": (["LogReg"] if use_lr else []) + (["kNN-5"] if use_knn else [])}
    rec = dsm.add_result(ds_id, "low_data", f"Az veri testi: {len(methods)} yöntem", params, payload)
    return {"result_id": rec["id"]}


# ======================================================================
# 6. Cross-condition generalisation — run_novel_analyses.run_kang_cross_condition
# ======================================================================

def _fit_baseline_split(dc: DatasetContext, name: str, tr, te):
    import evaluate_benchmark as eb

    if name == SVD_NAME:
        red = TruncatedSVD(n_components=min(50, len(tr) - 1), random_state=dc.seed)
        return red.fit_transform(dc.log1p[tr]), red.transform(dc.log1p[te])
    x_hvg = eb.select_hvg_dense(dc.log1p, tr, n_hvgs=dc.n_hvgs)
    if name == PCA_NAME:
        sc = StandardScaler()
        a, b = sc.fit_transform(x_hvg[tr]), sc.transform(x_hvg[te])
        pca = PCA(n_components=min(50, a.shape[0] - 1, a.shape[1]), random_state=dc.seed)
        return pca.fit_transform(a), pca.transform(b)
    return eb.fit_transform_autoencoder(x_hvg, tr, te, latent_dim=dc.ae_dim, epochs=dc.ae_epochs, seed=dc.seed)


def run_cross_condition(ds_id: str, params: dict, ctx):
    dc = get_context(ds_id)
    if dc.condition is None:
        raise ValueError("Bu veri setinde koşul sütunu seçilmedi")
    methods = params.get("methods") or []
    _check_methods(dc, methods, supervised=True)
    a, b = params.get("condition_a"), params.get("condition_b")
    if not a or not b or a == b:
        raise ValueError("İki farklı koşul değeri seçin")
    both = bool(params.get("both_directions", True))
    idx_a = np.where(dc.condition == a)[0]
    idx_b = np.where(dc.condition == b)[0]
    if len(idx_a) < 10 or len(idx_b) < 10:
        raise ValueError("Her koşulda en az 10 hücre olmalı")
    directions = [(f"{a} → {b}", idx_a, idx_b)] + ([(f"{b} → {a}", idx_b, idx_a)] if both else [])
    le = LabelEncoder()
    y_int = le.fit_transform(dc.labels)
    rows = []
    total = len(directions) * len(methods)
    done = 0
    for direction, tr, te in directions:
        classes = sorted(np.unique(dc.labels[te]).tolist())
        for m_name in methods:
            ctx.progress(done / total, f"{direction}: {m_name}")
            if dc.is_fold_baseline(m_name):
                x_tr, x_te = _fit_baseline_split(dc, m_name, tr, te)
            else:
                mat = dc.rep(m_name)
                x_tr, x_te = mat[tr], mat[te]
            lr = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1500, C=1.0, random_state=dc.seed))
            lr.fit(x_tr, y_int[tr])
            p_lr = le.inverse_transform(lr.predict(x_te))
            knn = KNeighborsClassifier(n_neighbors=5, metric="cosine", weights="distance")
            knn.fit(x_tr, y_int[tr])
            p_knn = le.inverse_transform(knn.predict(x_te))
            _, _, f_cls, _ = precision_recall_fscore_support(dc.labels[te], p_lr, labels=classes, zero_division=0)
            rows.append({
                "direction": direction,
                "method": m_name,
                "kind": dc.rep_info(m_name)["kind"],
                "n_train": int(len(tr)),
                "n_test": int(len(te)),
                "logreg_acc": round(float(accuracy_score(dc.labels[te], p_lr)), 4),
                "logreg_macro_f1": round(float(f1_score(dc.labels[te], p_lr, labels=classes, average="macro", zero_division=0)), 4),
                "knn5_acc": round(float(accuracy_score(dc.labels[te], p_knn)), 4),
                "knn5_macro_f1": round(float(f1_score(dc.labels[te], p_knn, labels=classes, average="macro", zero_division=0)), 4),
                "per_class_logreg_f1": {c: round(float(f), 4) for c, f in zip(classes, f_cls)},
            })
            ctx.log(f"{direction} {m_name}: LogReg F1 {rows[-1]['logreg_macro_f1']:.4f}, kNN-5 F1 {rows[-1]['knn5_macro_f1']:.4f}")
            done += 1
    payload = {"rows": rows, "condition_a": a, "condition_b": b, "directions": [d[0] for d in directions]}
    rec = dsm.add_result(ds_id, "cross_condition", f"Koşul geçişi: {a} ↔ {b}", params, payload)
    return {"result_id": rec["id"]}


# ======================================================================
# 7. Biological error / marker-gene analysis — analyze_bio_and_costs.py
# ======================================================================

def _group_mean(csr, mask):
    if not np.any(mask):
        return None
    return np.asarray(csr[np.where(mask)[0]].mean(axis=0)).ravel()


def run_bio_errors(ds_id: str, params: dict, ctx):
    import evaluate_benchmark as eb

    dc = get_context(ds_id)
    name = params.get("method")
    clf = params.get("classifier", "LogReg")
    n_pairs = int(params.get("n_pairs", 3))
    n_markers = int(params.get("n_markers", 3))
    _check_methods(dc, [name], supervised=True)
    classes = sorted(np.unique(dc.labels).tolist())
    matrix = dc.log1p if dc.is_fold_baseline(name) else dc.rep(name)
    ctx.progress(0.1, f"{name} + {clf} ile kat dışı tahminler")
    metrics, preds_by_clf, _, _ = eb.evaluate_classification(
        name, matrix, dc.labels, dc.folds(), [clf], seed=dc.seed, n_hvgs=dc.n_hvgs, ae_dim=dc.ae_dim, ae_epochs=dc.ae_epochs
    )
    preds = preds_by_clf[clf].astype(str)
    cm = confusion_matrix(dc.labels, preds, labels=classes)
    pairs = sorted(
        ((int(cm[i, j]), classes[i], classes[j]) for i in range(len(classes)) for j in range(len(classes)) if i != j and cm[i, j] > 0),
        reverse=True,
    )
    ctx.progress(0.7, "Marker gen gradyanları")
    log1p = dc.log1p
    genes = dc.adata.var_names.astype(str)
    focus = []
    for count, c_true, c_pred in pairs[:n_pairs]:
        m_true = _group_mean(log1p, dc.labels == c_true)
        m_pred = _group_mean(log1p, dc.labels == c_pred)
        diff = m_true - m_pred
        idx = np.concatenate([np.argsort(-diff)[:n_markers], np.argsort(diff)[:n_markers]])
        g_ok = _group_mean(log1p, (dc.labels == c_true) & (preds == c_true))
        g_mis = _group_mean(log1p, (dc.labels == c_true) & (preds == c_pred))
        g_pred = _group_mean(log1p, (dc.labels == c_pred) & (preds == c_pred))
        markers = []
        for k, g in enumerate(idx):
            markers.append({
                "gene": str(genes[g]),
                "side": "true" if k < n_markers else "pred",
                "true_correct": round(float(g_ok[g]), 3) if g_ok is not None else None,
                "misclassified": round(float(g_mis[g]), 3) if g_mis is not None else None,
                "pred_correct": round(float(g_pred[g]), 3) if g_pred is not None else None,
            })
        focus.append({"true": c_true, "pred": c_pred, "count": count, "markers": markers})
        ctx.log(f"{c_true} → {c_pred}: {count} hücre; işaretçiler: {', '.join(m['gene'] for m in markers)}")
    payload = {
        "method": name,
        "classifier": clf,
        "classes": classes,
        "confusion": cm.tolist(),
        "metrics": {k: v for k, v in metrics[clf].items()},
        "top_confusions": [{"count": c, "true": t, "pred": p} for c, t, p in pairs[:10]],
        "focus_pairs": focus,
    }
    rec = dsm.add_result(ds_id, "bio_errors", f"Hata analizi: {name} ({clf})", params, payload)
    return {"result_id": rec["id"]}


# ======================================================================
# 8. Representation space similarity (Linear CKA & k-NN Jaccard)
# ======================================================================

def run_rep_similarity(ds_id: str, params: dict, ctx):
    import rep_similarity as rs
    from scipy import sparse

    dc = get_context(ds_id)
    methods = params.get("methods") or []
    include_raw = bool(params.get("include_raw", True))
    knn_metric = params.get("knn_metric", "cosine")
    if knn_metric not in ("cosine", "euclidean"):
        knn_metric = "cosine"
    max_cells = int(params.get("max_cells", 5000))
    knn_k_values = (10, 15, 30)

    _check_methods(dc, methods, supervised=False)
    reps = {}
    kinds = {}
    if include_raw and "Raw Counts" not in methods:
        reps["Raw Counts"] = dc.adata.X.tocsr() if sparse.issparse(dc.adata.X) else np.asarray(dc.adata.X, dtype=np.float32)
        kinds["Raw Counts"] = "baseline"
    for m in methods:
        reps[m] = dc.rep(m)
        kinds[m] = dc.rep_info(m)["kind"]

    if len(reps) < 2:
        raise ValueError("Benzerlik analizi için en az 2 temsil seçin")

    ctx.progress(0.1, f"{len(reps)} temsil yükleniyor ({len(dc.labels)} hücre)")
    ctx.log(f"{len(reps)} temsil için Doğrusal CKA ve k-NN Jaccard ({knn_metric}, k={knn_k_values}) hesaplanıyor…")

    # Collect latest classification F1 scores & fusion results if available
    f1_scores = {}
    fusion_results = []
    meta_results = sorted(dc.meta.get("results", []), key=lambda r: r["created"], reverse=True)
    for r in meta_results:
        if r["analysis"] == "classification" and not f1_scores:
            try:
                cres = dsm.load_result(ds_id, r["id"])
                for m_name, m_val in (cres.get("data", {}).get("methods") or {}).items():
                    clfs = m_val.get("classifiers") or {}
                    vals = [c.get("macro_f1") for c in clfs.values() if c.get("macro_f1") is not None]
                    if vals:
                        f1_scores[m_name] = round(float(max(vals)), 4)
            except Exception:
                pass
        elif r["analysis"] == "fusion":
            try:
                fusion_results.append(dsm.load_result(ds_id, r["id"]))
            except Exception:
                pass

    builtin_key = ds_id.replace("builtin_", "") if ds_id.startswith("builtin_") else None
    t0 = time.perf_counter()
    ctx.progress(0.35, "Doğrusal CKA ve k-NN komşuluk örtüşmesi hesaplanıyor")
    payload = rs.analyze_representation_similarity(
        reps=reps,
        labels=dc.labels,
        method_kinds=kinds,
        knn_k_values=knn_k_values,
        knn_metric=knn_metric,
        max_cells=max_cells,
        seed=dc.seed,
        f1_scores=f1_scores or None,
        builtin_key=builtin_key,
        webapp_fusion_results=fusion_results or None,
    )
    payload["seconds"] = round(time.perf_counter() - t0, 2)
    ctx.progress(0.95, "Sonuç kaydediliyor")
    if payload["most_similar"]:
        ms = payload["most_similar"][0]
        ctx.log(f"En benzer çift: {ms['method_a']} ↔ {ms['method_b']} (CKA={ms['cka']:.4f})")
    if payload["top_complementary"]:
        tc = payload["top_complementary"][0]
        ctx.log(f"En tamamlayıcı füzyon adayı: {tc['method_a']} ↔ {tc['method_b']} (CKA={tc['cka']:.4f})")
    rec = dsm.add_result(ds_id, "rep_similarity", f"Temsil benzerliği: {len(reps)} temsil", params, payload)
    return {"result_id": rec["id"]}


# ======================================================================
# 9. Systematic Harmony batch-correction impact (Before vs After)
# ======================================================================

def run_harmony_impact(ds_id: str, params: dict, ctx):
    import evaluate_benchmark as eb
    import run_harmony_study as hs
    from scipy import sparse

    dc = get_context(ds_id)
    if dc.pseudo_batch or len(np.unique(dc.batches)) < 2:
        raise ValueError("Bu veri setinde gerçek bir batch/donör sütunu yok; Harmony yalnızca çok-batch'li veri setlerinde uygulanabilir.")

    methods = [m for m in (params.get("methods") or []) if m != HARMONY_NAME]
    include_raw = bool(params.get("include_raw", True))
    classifiers = [c for c in (params.get("classifiers") or CLASSIFIERS) if c in CLASSIFIERS]
    if not classifiers:
        raise ValueError("En az bir sınıflandırıcı seçin")
    _check_methods(dc, methods, supervised=True)

    work_items = []
    if include_raw and "Raw Counts" not in methods:
        raw_mat = dc.adata.X.tocsr().astype(np.float32) if sparse.issparse(dc.adata.X) else sparse.csr_matrix(dc.adata.X, dtype=np.float32)
        work_items.append(("Raw Counts", raw_mat, "baseline", False))
    for m in methods:
        work_items.append((m, dc.rep(m), dc.rep_info(m)["kind"], dc.is_fold_baseline(m)))
    if not work_items:
        raise ValueError("En az bir temsil seçin")

    folds = dc.folds()
    rows = []
    total = len(work_items)
    ctx.log(f"{total} temsil × {len(classifiers)} sınıflandırıcı için Harmony Öncesi vs. Sonrası hesaplanıyor ({len(folds)} batch)…")

    for i, (name, full_mat, kind, is_fold_base) in enumerate(work_items):
        ctx.progress(i / total, f"Harmony: {name} ({i + 1}/{total})")
        t0 = time.perf_counter()
        # Before-Harmony supervised (fold-clean for SVD/PCA/AE) + unsupervised
        sup_in_before = dc.log1p if is_fold_base else full_mat
        b_clf, _, _, _ = eb.evaluate_classification(
            name, sup_in_before, dc.labels, folds, classifiers,
            seed=dc.seed, n_hvgs=dc.n_hvgs, ae_dim=dc.ae_dim, ae_epochs=dc.ae_epochs,
        )
        b_unsup = eb.evaluate_unsupervised_and_bio(full_mat, dc.labels, dc.batches, condition=dc.condition, seed=dc.seed)

        # Apply Harmony and evaluate After
        z_harm, prep_note = hs.apply_harmony(full_mat, dc.batches, "batch", seed=dc.seed)
        a_clf, _, _, _ = eb.evaluate_classification(
            f"{name} + Harmony", z_harm, dc.labels, folds, classifiers, seed=dc.seed
        )
        a_unsup = eb.evaluate_unsupervised_and_bio(z_harm, dc.labels, dc.batches, condition=dc.condition, seed=dc.seed)

        best_f1_b = max(m["macro_f1"] for m in b_clf.values())
        best_f1_a = max(m["macro_f1"] for m in a_clf.values())
        aucs_b = [m["roc_auc_macro_ovr"] for m in b_clf.values() if m.get("roc_auc_macro_ovr") is not None]
        aucs_a = [m["roc_auc_macro_ovr"] for m in a_clf.values() if m.get("roc_auc_macro_ovr") is not None]
        best_auc_b = max(aucs_b) if aucs_b else None
        best_auc_a = max(aucs_a) if aucs_a else None

        row = {
            "method": name,
            "kind": kind,
            "harmony_prep": prep_note,
            "seconds": round(time.perf_counter() - t0, 2),
            "best_macro_f1_before": round(float(best_f1_b), 4),
            "best_macro_f1_after": round(float(best_f1_a), 4),
            "delta_best_macro_f1": round(float(best_f1_a - best_f1_b), 4),
            "best_auc_before": round(float(best_auc_b), 4) if best_auc_b is not None else None,
            "best_auc_after": round(float(best_auc_a), 4) if best_auc_a is not None else None,
            "delta_best_auc": round(float(best_auc_a - best_auc_b), 4) if (best_auc_a is not None and best_auc_b is not None) else None,
            "avg_bio_before": round(float(b_unsup["avg_bio"]), 4),
            "avg_bio_after": round(float(a_unsup["avg_bio"]), 4),
            "delta_avg_bio": round(float(a_unsup["avg_bio"] - b_unsup["avg_bio"]), 4),
            "avg_batch_before": round(float(b_unsup["avg_batch"]), 4),
            "avg_batch_after": round(float(a_unsup["avg_batch"]), 4),
            "delta_avg_batch": round(float(a_unsup["avg_batch"] - b_unsup["avg_batch"]), 4),
            "overall_scib_before": round(float(b_unsup["overall_scib"]), 4),
            "overall_scib_after": round(float(a_unsup["overall_scib"]), 4),
            "delta_overall_scib": round(float(a_unsup["overall_scib"] - b_unsup["overall_scib"]), 4),
        }
        rows.append(row)
        ctx.log(f"  {name}: Δ F1 = {row['delta_best_macro_f1']:+.4f}, Δ scIB = {row['delta_overall_scib']:+.4f} ({prep_note})")

    payload = {
        "rows": rows,
        "classifiers": classifiers,
        "n_batches": int(len(np.unique(dc.batches))),
        "n_cells": int(len(dc.labels)),
        "source": "live",
    }
    rec = dsm.add_result(ds_id, "harmony_impact", f"Harmony etkisi: {len(rows)} temsil", params, payload)
    return {"result_id": rec["id"]}


ANALYSES = {
    "classification": ("Denetimli sınıflandırma", run_classification),
    "clustering": ("Kümeleme & entegrasyon", run_clustering),
    "projection": ("2B projeksiyon", run_projection),
    "fusion": ("Temsil füzyonu", run_fusion),
    "low_data": ("Az veri testi", run_low_data),
    "cross_condition": ("Koşul geçişi", run_cross_condition),
    "bio_errors": ("Biyolojik hata analizi", run_bio_errors),
    "rep_similarity": ("Temsil uzayı benzerliği", run_rep_similarity),
    "harmony_impact": ("Harmony etkisi (öncesi vs. sonrası)", run_harmony_impact),
}
