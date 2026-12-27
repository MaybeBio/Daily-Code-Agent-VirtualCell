"""Statistical significance analyses for scRNA-seq representation benchmarks.

Provides:
1. Pairwise McNemar test on Out-of-Fold (OOF) cell-level predictions:
   - Exact two-sided binomial test when discordant count b + c < 25
   - Continuity-corrected chi-square McNemar test when b + c >= 25
   - Multiple-testing correction via Holm-Bonferroni (default) or Benjamini-Hochberg FDR
2. Multi-dataset Friedman test + Nemenyi post-hoc Critical Difference (CD) analysis:
   - Scope '6x6': 6 benchmark datasets x 6 common models (5 multi-batch datasets for scIB)
   - Scope '3xall': 3 core tissues (Kang PBMC, Human Pancreas, Human Lung) x all models
   - Exact Nemenyi critical value q_alpha via scipy.stats.studentized_range
   - Maximal non-significant cliques for vector SVG CD diagram rendering
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import binomtest, chi2, f as f_dist, friedmanchisquare, rankdata, studentized_range
from sklearn.metrics import accuracy_score, f1_score

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "work"
CACHE_DIR = WORK / "cache" / "stat_significance"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

BUILTIN_TAG_MAP = {
    "kang": {"tag": "kang_2000", "label": "Kang PBMC (2k)"},
    "pancreas": {"tag": "pancreas_2000", "label": "Human Pancreas (2k)"},
    "lung": {"tag": "lung_2000", "label": "Human Lung (2k)"},
    "ts_liver": {"tag": "ts_liver_2000", "label": "TS Liver (2k)"},
    "immune_human": {"tag": "immune_human_2000", "label": "scIB Immune (2k)"},
    "pbmc68k": {"tag": "pbmc68k_full", "label": "PBMC 68k (65.9k)"},
}

CORE_3_KEYS = ["kang", "pancreas", "lung"]
ALL_6_KEYS = ["kang", "pancreas", "lung", "ts_liver", "immune_human", "pbmc68k"]

COMMON_6_MODELS = [
    "Raw Counts",
    "Log1p + SVD (50D)",
    "HVG + PCA (50D)",
    "Autoencoder (64D)",
    "CellPLM",
    "Geneformer V1 10M",
]

CORE_ALL_SUPERVISED_MODELS = [
    "Raw Counts",
    "Log1p + SVD (50D)",
    "HVG + PCA (50D)",
    "Autoencoder (64D)",
    "scVI (30D)",
    "scGPT",
    "Geneformer V2 104M",
    "Geneformer V1 10M",
    "scFoundation",
    "CellPLM",
    "GenePT",
    "scBERT (best pooling)",
]

SCBERT_VARIANTS = ["scBERT (mean all)", "scBERT (mean detected)", "scBERT (max)"]

# Fallback Demšar (2006) Table 5 values for alpha=0.05 if studentized_range ever fails
_Q_ALPHA_005_FALLBACK = {
    2: 1.960, 3: 2.343, 4: 2.569, 5: 2.728, 6: 2.850, 7: 2.949,
    8: 3.031, 9: 3.102, 10: 3.164, 11: 3.219, 12: 3.268, 13: 3.313,
    14: 3.354, 15: 3.391, 16: 3.426, 17: 3.458, 18: 3.489, 19: 3.517, 20: 3.544,
}

METHOD_KIND_MAP = {
    "Raw Counts": "baseline",
    "Log1p + SVD (50D)": "baseline",
    "HVG + PCA (50D)": "baseline",
    "Autoencoder (64D)": "baseline",
    "Harmony (HVG+PCA)": "harmony",
    "scVI (30D)": "baseline",
    "scGPT": "foundation",
    "Geneformer V2 104M": "foundation",
    "Geneformer V1 10M": "foundation",
    "scFoundation": "foundation",
    "CellPLM": "foundation",
    "GenePT": "foundation",
    "scBERT (best pooling)": "foundation",
    "scBERT (mean all)": "foundation",
    "scBERT (mean detected)": "foundation",
    "scBERT (max)": "foundation",
}


def infer_method_kind(name: str) -> str:
    if name in METHOD_KIND_MAP:
        return METHOD_KIND_MAP[name]
    low = name.lower()
    if "harmony" in low:
        return "harmony"
    if any(k in low for k in ("scgpt", "geneformer", "scfoundation", "scbert", "genept", "cellplm")):
        return "foundation"
    if any(k in low for k in ("raw", "svd", "pca", "autoencoder", "scvi")):
        return "baseline"
    return "user"


def sig_stars(p: float) -> str:
    if p is None or math.isnan(p):
        return "ns"
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def adjust_pvalues(pvals: list[float], method: str = "holm") -> list[float]:
    """Adjust a list of raw p-values using Holm-Bonferroni or Benjamini-Hochberg FDR."""
    m = len(pvals)
    if m == 0:
        return []
    arr = np.asarray(pvals, dtype=np.float64)
    order = np.argsort(arr)
    adj = np.empty(m, dtype=np.float64)

    if method == "fdr_bh":
        ranked = arr[order]
        scaled = ranked * m / np.arange(1, m + 1, dtype=np.float64)
        # Step-up monotonicity from largest to smallest
        for i in range(m - 2, -1, -1):
            scaled[i] = min(scaled[i], scaled[i + 1])
        adj[order] = np.clip(scaled, 0.0, 1.0)
    else:
        # Holm-Bonferroni step-down
        ranked = arr[order]
        scaled = ranked * (m - np.arange(m, dtype=np.float64))
        for i in range(1, m):
            scaled[i] = max(scaled[i], scaled[i - 1])
        adj[order] = np.clip(scaled, 0.0, 1.0)
    return [float(v) for v in adj]


def mcnemar_pair(corr_a: np.ndarray, corr_b: np.ndarray) -> dict[str, Any]:
    """Compute pairwise McNemar test between two boolean correctness arrays."""
    b = int(np.sum(corr_a & ~corr_b))
    c = int(np.sum(~corr_a & corr_b))
    n_disc = b + c
    if n_disc == 0:
        return {"b": b, "c": c, "n_disc": 0, "stat": 0.0, "p_raw": 1.0, "test": "exact_binomial"}
    if n_disc < 25:
        p = float(binomtest(min(b, c), n_disc, 0.5, alternative="two-sided").pvalue)
        return {"b": b, "c": c, "n_disc": n_disc, "stat": float(min(b, c)), "p_raw": p, "test": "exact_binomial"}
    # Continuity-corrected chi-square McNemar test
    num = max(0.0, abs(b - c) - 1.0)
    stat = float((num * num) / n_disc)
    p = float(chi2.sf(stat, df=1))
    return {"b": b, "c": c, "n_disc": n_disc, "stat": stat, "p_raw": p, "test": "chi2_cc"}


def compute_mcnemar_matrix(
    y_true: np.ndarray,
    preds_by_method: dict[str, np.ndarray],
    correction: str = "holm",
    method_kinds: dict[str, str] | None = None,
) -> dict[str, Any]:
    """Compute pairwise McNemar p-value matrix and summary across methods."""
    y_true = np.asarray(y_true, dtype=str)
    n_cells = int(len(y_true))
    if len(preds_by_method) < 2:
        raise ValueError("McNemar testi için en az 2 temsil yöntemi gereklidir.")

    classes = sorted(np.unique(y_true).tolist())
    scores: dict[str, dict[str, Any]] = {}
    correct_map: dict[str, np.ndarray] = {}
    for m, pred in preds_by_method.items():
        p_arr = np.asarray(pred, dtype=str)
        if len(p_arr) != n_cells:
            raise ValueError(f"Tahmin uzunluğu uyuşmuyor ({m}): {len(p_arr)} != {n_cells}")
        acc = float(accuracy_score(y_true, p_arr))
        mf1 = float(f1_score(y_true, p_arr, labels=classes, average="macro", zero_division=0))
        scores[m] = {
            "macro_f1": round(mf1, 4),
            "accuracy": round(acc, 4),
            "kind": (method_kinds or {}).get(m) or infer_method_kind(m),
        }
        correct_map[m] = p_arr == y_true

    # Sort methods descending by Macro-F1, then Accuracy
    methods = sorted(preds_by_method.keys(), key=lambda x: (-scores[x]["macro_f1"], -scores[x]["accuracy"], x))
    k = len(methods)

    p_raw = [[1.0 if i == j else 0.0 for j in range(k)] for i in range(k)]
    p_adj = [[1.0 if i == j else 0.0 for j in range(k)] for i in range(k)]
    stars = [["—" if i == j else "ns" for j in range(k)] for i in range(k)]
    b_mat = [[0 for _ in range(k)] for _ in range(k)]
    c_mat = [[0 for _ in range(k)] for _ in range(k)]
    acc_diff = [[0.0 for _ in range(k)] for _ in range(k)]
    f1_diff = [[0.0 for _ in range(k)] for _ in range(k)]
    test_mat = [["" for _ in range(k)] for _ in range(k)]

    pair_records = []
    raw_list = []
    for i in range(k):
        for j in range(i + 1, k):
            mi, mj = methods[i], methods[j]
            res = mcnemar_pair(correct_map[mi], correct_map[mj])
            pair_records.append((i, j, res))
            raw_list.append(res["p_raw"])

    adj_list = adjust_pvalues(raw_list, method=correction)
    n_sig_05 = n_sig_01 = n_sig_001 = 0
    n_exact = n_chi2 = 0
    pair_list = []

    for (i, j, res), pa in zip(pair_records, adj_list):
        mi, mj = methods[i], methods[j]
        pr = res["p_raw"]
        st = sig_stars(pa)
        adiff = float((res["b"] - res["c"]) / n_cells)
        fdiff = float(scores[mi]["macro_f1"] - scores[mj]["macro_f1"])

        p_raw[i][j] = p_raw[j][i] = pr
        p_adj[i][j] = p_adj[j][i] = pa
        stars[i][j] = stars[j][i] = st
        b_mat[i][j] = res["b"]
        c_mat[i][j] = res["c"]
        b_mat[j][i] = res["c"]
        c_mat[j][i] = res["b"]
        acc_diff[i][j] = round(adiff, 5)
        acc_diff[j][i] = round(-adiff, 5)
        f1_diff[i][j] = round(fdiff, 4)
        f1_diff[j][i] = round(-fdiff, 4)
        test_mat[i][j] = test_mat[j][i] = res["test"]

        if res["test"] == "exact_binomial":
            n_exact += 1
        else:
            n_chi2 += 1
        if pa < 0.05:
            n_sig_05 += 1
        if pa < 0.01:
            n_sig_01 += 1
        if pa < 0.001:
            n_sig_001 += 1

        pair_list.append({
            "method_a": mi,
            "method_b": mj,
            "b": res["b"],
            "c": res["c"],
            "n_disc": res["n_disc"],
            "acc_diff": round(adiff, 4),
            "f1_diff": round(fdiff, 4),
            "p_raw": pr,
            "p_adj": pa,
            "stars": st,
            "test": res["test"],
        })

    pair_list.sort(key=lambda r: (r["p_adj"], -abs(r["acc_diff"])))
    top_ns = [r for r in pair_list if r["p_adj"] >= 0.05]
    top_ns.sort(key=lambda r: -r["p_adj"])

    return {
        "methods": methods,
        "method_scores": scores,
        "n_cells": n_cells,
        "n_classes": len(classes),
        "correction": correction,
        "correction_label": "Holm-Bonferroni" if correction == "holm" else "Benjamini-Hochberg (FDR)",
        "p_raw_matrix": p_raw,
        "p_adj_matrix": p_adj,
        "stars_matrix": stars,
        "b_matrix": b_mat,
        "c_matrix": c_mat,
        "acc_diff_matrix": acc_diff,
        "f1_diff_matrix": f1_diff,
        "test_matrix": test_mat,
        "pairs": pair_list,
        "summary": {
            "n_methods": k,
            "n_pairs": len(pair_list),
            "n_sig_05": n_sig_05,
            "n_sig_01": n_sig_01,
            "n_sig_001": n_sig_001,
            "n_ns": len(pair_list) - n_sig_05,
            "n_exact_binomial": n_exact,
            "n_chi2_cc": n_chi2,
            "best_method": methods[0],
            "best_macro_f1": scores[methods[0]]["macro_f1"],
            "best_accuracy": scores[methods[0]]["accuracy"],
            "top_significant": pair_list[:6],
            "top_indistinguishable": top_ns[:6],
        },
    }


def load_oof_preds_from_npz(
    npz_path: Path,
    classifier: str,
    methods: list[str] | None = None,
) -> tuple[np.ndarray, dict[str, np.ndarray], list[str]]:
    """Load OOF predicted labels from either probability npz or direct pred npz."""
    if not npz_path.exists():
        raise FileNotFoundError(f"OOF dosyası bulunamadı: {npz_path}")
    z = np.load(npz_path, allow_pickle=False)
    labels = z["labels"].astype(str)
    classes = z["classes"].astype(str) if "classes" in z else None

    if "pred_map_json" in z:
        pred_map = json.loads(str(z["pred_map_json"][0]))
        avail_clfs = sorted({c for m_dict in pred_map.values() for c in m_dict.keys()})
        preds_by_method = {}
        for m, clf_dict in pred_map.items():
            if methods is not None and m not in methods:
                continue
            if classifier in clf_dict:
                preds_by_method[m] = z[clf_dict[classifier]].astype(str)
        return labels, preds_by_method, avail_clfs

    if "key_map_json" in z and classes is not None:
        key_map = json.loads(str(z["key_map_json"][0]))
        avail_clfs = sorted({c for m_dict in key_map.values() for c in m_dict.keys()})
        preds_by_method = {}
        for m, clf_dict in key_map.items():
            if methods is not None and m not in methods:
                continue
            if classifier in clf_dict:
                probs = z[clf_dict[classifier]]
                pred_idx = np.argmax(probs, axis=1)
                preds_by_method[m] = classes[pred_idx]
        return labels, preds_by_method, avail_clfs

    raise ValueError(f"Desteklenmeyen OOF dosya biçimi: {npz_path.name}")


def resolve_builtin_oof_path(dataset_key_or_tag: str) -> tuple[str, str, Path]:
    key = dataset_key_or_tag.replace("builtin_", "")
    if key in BUILTIN_TAG_MAP:
        tag = BUILTIN_TAG_MAP[key]["tag"]
        label = BUILTIN_TAG_MAP[key]["label"]
        return key, label, WORK / f"{tag}_oof_probs.npz"
    # Direct tag match
    for k, v in BUILTIN_TAG_MAP.items():
        if v["tag"] == key:
            return k, v["label"], WORK / f"{v['tag']}_oof_probs.npz"
    raise KeyError(f"Bilinmeyen hazır veri seti: {dataset_key_or_tag}")


def mcnemar_from_builtin(
    dataset_key: str,
    classifier: str = "LogReg",
    correction: str = "holm",
    methods: list[str] | None = None,
    use_cache: bool = True,
) -> dict[str, Any]:
    key, label, npz_path = resolve_builtin_oof_path(dataset_key)
    cache_key = f"mcnemar_{key}_{classifier}_{correction}"
    if methods:
        h = hashlib.md5(",".join(sorted(methods)).encode("utf-8")).hexdigest()[:8]
        cache_key += f"_{h}"
    cache_file = CACHE_DIR / f"{cache_key}.json"
    if use_cache and cache_file.exists() and cache_file.stat().st_mtime >= npz_path.stat().st_mtime:
        return json.loads(cache_file.read_text(encoding="utf-8"))

    labels, preds_by_method, avail_clfs = load_oof_preds_from_npz(npz_path, classifier, methods=methods)
    if len(preds_by_method) < 2:
        raise ValueError(f"{label} ({classifier}) için yeterli OOF tahmin bulunamadı.")
    res = compute_mcnemar_matrix(labels, preds_by_method, correction=correction)
    res["source"] = "builtin_oof"
    res["dataset_key"] = key
    res["dataset_label"] = label
    res["classifier"] = classifier
    res["available_classifiers"] = avail_clfs
    if use_cache:
        cache_file.write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    return res


# ======================================================================
# Multi-dataset Friedman + Nemenyi Post-Hoc & Critical Difference (CD)
# ======================================================================

def nemenyi_q_alpha(k: int, alpha: float = 0.05) -> float:
    """Return Demšar (2006) Nemenyi critical value q_alpha = Q_alpha(k, inf) / sqrt(2)."""
    if k < 2:
        return 0.0
    try:
        q = float(studentized_range.ppf(1.0 - alpha, k, np.inf) / math.sqrt(2.0))
        if math.isfinite(q) and q > 0:
            return q
    except Exception:
        pass
    if abs(alpha - 0.05) < 1e-6 and k in _Q_ALPHA_005_FALLBACK:
        return _Q_ALPHA_005_FALLBACK[k]
    raise ValueError(f"Nemenyi q_alpha hesaplanamadı (k={k}, alpha={alpha})")


def find_cd_cliques(sorted_ranks: list[float], cd: float) -> list[list[int]]:
    """Find maximal contiguous index intervals [i, j] where r_j - r_i < CD."""
    k = len(sorted_ranks)
    raw_cliques: list[tuple[int, int]] = []
    for i in range(k):
        j = i
        while j + 1 < k and (sorted_ranks[j + 1] - sorted_ranks[i]) < cd - 1e-12:
            j += 1
        if j > i:
            raw_cliques.append((i, j))
    # Keep only maximal intervals (not contained inside another)
    maximal: list[list[int]] = []
    for a, b in raw_cliques:
        if any(oa <= a and b <= ob and (oa, ob) != (a, b) for oa, ob in raw_cliques):
            continue
        maximal.append([a, b])
    return maximal


def _extract_model_score(
    data: dict[str, Any],
    model: str,
    metric: str,
    classifier: str = "best",
) -> float | None:
    if metric == "overall_scib":
        unsup = data.get("unsupervised_and_bio_metrics") or {}
        if model == "scBERT (best pooling)":
            vals = [unsup[v]["overall_scib"] for v in SCBERT_VARIANTS if v in unsup and "overall_scib" in unsup[v]]
            return float(max(vals)) if vals else None
        if model in unsup and "overall_scib" in unsup[model]:
            return float(unsup[model]["overall_scib"])
        return None

    sup = data.get("supervised_metrics") or {}
    field = "macro_f1" if metric == "macro_f1" else "roc_auc_macro_ovr"

    def _get_for_entry(entry: dict[str, Any]) -> float | None:
        clfs = entry.get("classifiers") or {}
        if classifier != "best":
            v = (clfs.get(classifier) or {}).get(field)
            return float(v) if v is not None else None
        vals = [c_dict.get(field) for c_dict in clfs.values() if c_dict.get(field) is not None]
        return float(max(vals)) if vals else None

    if model == "scBERT (best pooling)":
        vals = [_get_for_entry(sup[v]) for v in SCBERT_VARIANTS if v in sup]
        vals = [v for v in vals if v is not None]
        return float(max(vals)) if vals else None
    if model in sup:
        return _get_for_entry(sup[model])
    return None


def compute_friedman_nemenyi(
    scope: str = "6xall",
    metric: str = "macro_f1",
    classifier: str = "best",
    alpha: float = 0.05,
    use_cache: bool = True,
) -> dict[str, Any]:
    """Run multi-dataset Friedman test + Nemenyi post-hoc CD analysis."""
    if scope not in ("6xall", "6x6", "3xall"):
        raise ValueError("Kapsam '6xall', '6x6' veya '3xall' olmalıdır.")
    if metric not in ("macro_f1", "roc_auc", "overall_scib"):
        raise ValueError("Metrik 'macro_f1', 'roc_auc' veya 'overall_scib' olmalıdır.")

    eff_clf = "label_free" if metric == "overall_scib" else classifier
    cache_file = CACHE_DIR / f"friedman_{scope}_{metric}_{eff_clf}_{str(alpha).replace('.', '_')}.json"

    ds_keys = ALL_6_KEYS if scope in ("6xall", "6x6") else CORE_3_KEYS
    json_paths = [WORK / f"{BUILTIN_TAG_MAP[k]['tag']}_comprehensive_results.json" for k in ds_keys]
    latest_mtime = max((p.stat().st_mtime for p in json_paths if p.exists()), default=0.0)
    if use_cache and cache_file.exists() and cache_file.stat().st_mtime >= latest_mtime:
        return json.loads(cache_file.read_text(encoding="utf-8"))

    loaded: list[tuple[str, str, dict[str, Any]]] = []
    skipped_datasets: list[str] = []
    for k in ds_keys:
        p = WORK / f"{BUILTIN_TAG_MAP[k]['tag']}_comprehensive_results.json"
        if not p.exists():
            skipped_datasets.append(BUILTIN_TAG_MAP[k]["label"])
            continue
        d = json.loads(p.read_text(encoding="utf-8"))
        if metric == "overall_scib" and not (d.get("unsupervised_and_bio_metrics") or {}):
            skipped_datasets.append(f"{BUILTIN_TAG_MAP[k]['label']} (tek donör — scIB batch entegrasyonu yok)")
            continue
        loaded.append((k, BUILTIN_TAG_MAP[k]["label"], d))

    if len(loaded) < 2:
        raise ValueError("Friedman testi için en az 2 veri seti gereklidir.")

    candidate_models = list(COMMON_6_MODELS if scope == "6x6" else CORE_ALL_SUPERVISED_MODELS)
    if metric == "overall_scib" and "Harmony (HVG+PCA)" not in candidate_models:
        if scope in ("6xall", "3xall"):
            candidate_models.insert(4, "Harmony (HVG+PCA)")

    # Keep only models present across ALL loaded datasets (complete block design)
    valid_models: list[str] = []
    scores_by_ds: list[list[float]] = [[] for _ in loaded]
    for m in candidate_models:
        vals = [_extract_model_score(d, m, metric, classifier=classifier) for _, _, d in loaded]
        if all(v is not None for v in vals):
            valid_models.append(m)
            for idx, v in enumerate(vals):
                scores_by_ds[idx].append(float(v))

    score_mat = np.asarray(scores_by_ds, dtype=np.float64)  # shape (N_datasets, k_models)
    n_datasets, k_models = score_mat.shape
    if k_models < 3:
        raise ValueError("Friedman testi için en az 3 ortak model gereklidir.")

    # Rank within each dataset (1 = highest score / best)
    rank_mat = np.zeros_like(score_mat)
    for i in range(n_datasets):
        rank_mat[i] = rankdata(-score_mat[i], method="average")

    mean_ranks = rank_mat.mean(axis=0)
    mean_scores = score_mat.mean(axis=0)

    # Friedman chi-square test
    f_stat, f_pval = friedmanchisquare(*[score_mat[:, j] for j in range(k_models)])
    f_stat = float(f_stat) if math.isfinite(f_stat) else 0.0
    f_pval = float(f_pval) if math.isfinite(f_pval) else 1.0

    # Iman-Davenport F_F statistic (less conservative for small N)
    denom = n_datasets * (k_models - 1) - f_stat
    if denom > 1e-12:
        ff_stat = float(((n_datasets - 1) * f_stat) / denom)
        df1 = k_models - 1
        df2 = (k_models - 1) * (n_datasets - 1)
        ff_pval = float(f_dist.sf(ff_stat, df1, df2))
    else:
        ff_stat = float("inf")
        ff_pval = 0.0

    q_alpha = nemenyi_q_alpha(k_models, alpha=alpha)
    cd = float(q_alpha * math.sqrt(k_models * (k_models + 1) / (6.0 * n_datasets)))

    # Sort models by ascending average rank (best first)
    order = np.argsort(mean_ranks, kind="mergesort")
    sorted_models = [valid_models[i] for i in order]
    sorted_mean_ranks = [round(float(mean_ranks[i]), 4) for i in order]
    sorted_mean_scores = [round(float(mean_scores[i]), 4) for i in order]
    sorted_score_mat = [[round(float(score_mat[r, c]), 4) for c in order] for r in range(n_datasets)]
    sorted_rank_mat = [[round(float(rank_mat[r, c]), 2) for c in order] for r in range(n_datasets)]

    cliques = find_cd_cliques(sorted_mean_ranks, cd)
    clique_names = [[sorted_models[idx] for idx in range(a, b + 1)] for a, b in cliques]

    # Pairwise Nemenyi p-values (using studentized range on |r_i - r_j| / SE)
    se = math.sqrt(k_models * (k_models + 1) / (6.0 * n_datasets))
    nemenyi_p = [[1.0 if i == j else 0.0 for j in range(k_models)] for i in range(k_models)]
    for i in range(k_models):
        for j in range(i + 1, k_models):
            q_obs = abs(sorted_mean_ranks[i] - sorted_mean_ranks[j]) / se * math.sqrt(2.0)
            try:
                pv = float(studentized_range.sf(q_obs, k_models, np.inf))
            except Exception:
                pv = 1.0 if abs(sorted_mean_ranks[i] - sorted_mean_ranks[j]) < cd else 0.01
            nemenyi_p[i][j] = nemenyi_p[j][i] = pv

    scope_note = None
    if scope == "3xall":
        scope_note = (
            "Bu kapsamda 3 ana doku (N=3) üzerinde tüm modeller birlikte sıralanır. "
            "N=3 blok sayısı küçük olduğundan Nemenyi Kritik Fark (CD) eşiği geniştir; "
            "kesin istatistiksel ayrım için '6 Veri Seti × 6 Ortak Model' kapsamı ve "
            "hücre düzeyindeki ikili McNemar matrisi baz alınmalıdır."
        )
    elif skipped_datasets:
        scope_note = "Dışarıda bırakılan veri seti: " + "; ".join(skipped_datasets)

    metric_labels = {
        "macro_f1": "Makro F1",
        "roc_auc": "Makro OvR ROC-AUC",
        "overall_scib": "scIB Overall",
    }

    scope_labels = {
        "6xall": "6 Veri Seti × Tüm Modeller",
        "6x6": "6 Veri Seti × 6 Ortak Model",
        "3xall": "3 Ana Doku × Tüm Modeller",
    }
    payload = {
        "scope": scope,
        "scope_label": scope_labels[scope],
        "metric": metric,
        "metric_label": metric_labels[metric],
        "classifier": eff_clf,
        "alpha": alpha,
        "n_datasets": int(n_datasets),
        "k_models": int(k_models),
        "datasets": [{"key": k, "label": lbl} for k, lbl, _ in loaded],
        "skipped_datasets": skipped_datasets,
        "models": [
            {
                "name": sorted_models[i],
                "kind": infer_method_kind(sorted_models[i]),
                "mean_rank": sorted_mean_ranks[i],
                "mean_score": sorted_mean_scores[i],
            }
            for i in range(k_models)
        ],
        "score_matrix": sorted_score_mat,
        "rank_matrix": sorted_rank_mat,
        "friedman": {
            "chi2": round(f_stat, 4),
            "p_value": f_pval,
            "stars": sig_stars(f_pval),
            "iman_davenport_f": round(ff_stat, 4) if math.isfinite(ff_stat) else None,
            "iman_davenport_p": ff_pval,
            "iman_davenport_stars": sig_stars(ff_pval),
        },
        "nemenyi": {
            "q_alpha": round(q_alpha, 4),
            "cd": round(cd, 4),
            "se": round(se, 4),
            "cliques": cliques,
            "clique_names": clique_names,
            "p_matrix": nemenyi_p,
        },
        "note": scope_note,
    }
    if use_cache:
        cache_file.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    return payload


def precompute_all():
    print("Precomputing statistical significance caches...")
    for scope in ("6xall", "6x6", "3xall"):
        for metric in ("macro_f1", "roc_auc", "overall_scib"):
            res = compute_friedman_nemenyi(scope=scope, metric=metric, classifier="best", alpha=0.05, use_cache=True)
            fr = res["friedman"]
            nem = res["nemenyi"]
            top = res["models"][0]
            print(
                f"  Friedman [{scope} | {metric}]: N={res['n_datasets']}, k={res['k_models']}, "
                f"chi2={fr['chi2']}, p={fr['p_value']:.4g} ({fr['stars']}), CD={nem['cd']}, "
                f"top={top['name']} (rank={top['mean_rank']})"
            )
    for ds_key in ALL_6_KEYS:
        res = mcnemar_from_builtin(ds_key, classifier="LogReg", correction="holm", use_cache=True)
        s = res["summary"]
        print(
            f"  McNemar [{ds_key} | LogReg]: {s['n_methods']} models, {s['n_pairs']} pairs, "
            f"sig(p<0.05)={s['n_sig_05']}, best={s['best_method']} (F1={s['best_macro_f1']})"
        )


if __name__ == "__main__":
    precompute_all()
