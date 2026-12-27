"""Representation space similarity analysis (Linear CKA & k-NN Jaccard Overlap).

Computes pairwise similarity across all available cell representations without
running any new foundation-model inference:
1. Centered Linear CKA (Kornblith et al., 2019), exact for both dense embeddings
   and high-dimensional sparse matrices (such as unmodified Raw Counts).
2. Cell-wise k-NN neighborhood Jaccard overlap (cosine or euclidean distance,
   k in {10, 15, 30}).
3. Hierarchical clustering (average linkage with optimal leaf ordering) for
   clean heatmap grouping.
4. Summary cards (most similar pairs, strongest complementary fusion candidates)
   and automatic fusion-synergy comparison (CKA vs. Delta Macro-F1) when fusion
   results are available.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy import sparse
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import squareform
from sklearn.neighbors import NearestNeighbors

from stat_significance import BUILTIN_TAG_MAP, infer_method_kind

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "work"
CACHE_DIR = WORK / "cache" / "rep_similarity"
CACHE_DIR.mkdir(parents=True, exist_ok=True)


def stratified_subsample_indices(
    labels: np.ndarray | None,
    n_total: int,
    max_cells: int = 5000,
    seed: int = 42,
) -> np.ndarray:
    """Deterministic stratified subsample preserving class proportions."""
    if max_cells <= 0 or n_total <= max_cells:
        return np.arange(n_total, dtype=np.int64)
    rng = np.random.default_rng(seed)
    if labels is None:
        return np.sort(rng.choice(n_total, size=max_cells, replace=False)).astype(np.int64)

    y = np.asarray(labels, dtype=str)
    classes, counts = np.unique(y, return_counts=True)
    # Allocate at least 1 cell per class (largest remainder for exact total)
    exact = counts * (max_cells / float(n_total))
    alloc = np.maximum(1, np.floor(exact).astype(np.int64))
    alloc = np.minimum(alloc, counts)
    diff = max_cells - int(alloc.sum())
    if diff > 0:
        frac = exact - np.floor(exact)
        for idx in np.argsort(-frac):
            if diff == 0:
                break
            if alloc[idx] < counts[idx]:
                alloc[idx] += 1
                diff -= 1
    elif diff < 0:
        for idx in np.argsort(-alloc):
            if diff == 0:
                break
            if alloc[idx] > 1:
                alloc[idx] -= 1
                diff += 1

    chosen = []
    for cls, take in zip(classes, alloc):
        c_idx = np.where(y == cls)[0]
        chosen.append(rng.choice(c_idx, size=int(take), replace=False))
    return np.sort(np.concatenate(chosen)).astype(np.int64)


def _prepare_cka_rep(mat: Any) -> dict[str, Any]:
    """Prepare a representation for exact centered Linear CKA.

    - Dense matrices with d <= 4096 are column-centered in float64.
    - Sparse or very wide matrices (e.g. Raw Counts with 15k-34k genes) compute
      the centered N x N Gram matrix directly without densifying N x d.
    """
    if sparse.issparse(mat):
        csr = mat.tocsr().astype(np.float64)
        n, d = csr.shape
        if d <= 4096:
            dense = csr.toarray()
            xc = dense - dense.mean(axis=0, keepdims=True)
            norm = float(np.linalg.norm(xc.T @ xc, ord="fro"))
            return {"mode": "dense", "xc": xc, "norm": norm, "dim": int(d)}
        # Sparse high-dim: centered Gram G = H (X X^T) H
        gram = (csr @ csr.T).toarray().astype(np.float64)
        gram -= gram.mean(axis=0, keepdims=True)
        gram -= gram.mean(axis=1, keepdims=True)
        norm = float(np.linalg.norm(gram, ord="fro"))
        return {"mode": "gram", "csr": csr, "gram": gram, "norm": norm, "dim": int(d)}

    arr = np.asarray(mat, dtype=np.float64)
    if arr.ndim != 2:
        raise ValueError(f"Beklenen 2B temsil matrisi, gelen boyut: {arr.shape}")
    n, d = arr.shape
    if d <= 4096:
        xc = arr - arr.mean(axis=0, keepdims=True)
        norm = float(np.linalg.norm(xc.T @ xc, ord="fro"))
        return {"mode": "dense", "xc": xc, "norm": norm, "dim": int(d)}
    xc = arr - arr.mean(axis=0, keepdims=True)
    gram = xc @ xc.T
    norm = float(np.linalg.norm(gram, ord="fro"))
    return {"mode": "gram", "csr": None, "gram": gram, "norm": norm, "dim": int(d)}


def linear_cka_pair(rep_a: dict[str, Any], rep_b: dict[str, Any]) -> float:
    """Exact centered Linear CKA between two prepared representations."""
    na, nb = rep_a["norm"], rep_b["norm"]
    if na <= 1e-15 or nb <= 1e-15:
        return 0.0
    if rep_a["mode"] == "dense" and rep_b["mode"] == "dense":
        cross = rep_a["xc"].T @ rep_b["xc"]
        num = float(np.sum(cross * cross))
    elif rep_a["mode"] == "gram" and rep_b["mode"] == "gram":
        num = float(np.sum(rep_a["gram"] * rep_b["gram"]))
    elif rep_a["mode"] == "gram" and rep_a["csr"] is not None:
        # Since rep_b["xc"] is column-centered, (H X)^T Y_c = X^T Y_c
        cross = rep_a["csr"].T @ rep_b["xc"]
        num = float(np.sum(cross * cross))
    elif rep_b["mode"] == "gram" and rep_b["csr"] is not None:
        cross = rep_b["csr"].T @ rep_a["xc"]
        num = float(np.sum(cross * cross))
    else:
        # Fallback via Gram matrix if one side is huge dense
        gram_a = rep_a["gram"] if rep_a["mode"] == "gram" else rep_a["xc"] @ rep_a["xc"].T
        gram_b = rep_b["gram"] if rep_b["mode"] == "gram" else rep_b["xc"] @ rep_b["xc"].T
        num = float(np.sum(gram_a * gram_b))
    val = num / (na * nb)
    return float(max(0.0, min(1.0, val)))


def compute_linear_cka_matrix(reps: dict[str, Any]) -> tuple[list[str], np.ndarray]:
    """Compute exact symmetric centered Linear CKA matrix in [0, 1]."""
    names = list(reps.keys())
    m = len(names)
    prepared = [_prepare_cka_rep(reps[n]) for n in names]
    mat = np.eye(m, dtype=np.float64)
    for i in range(m):
        for j in range(i + 1, m):
            v = linear_cka_pair(prepared[i], prepared[j])
            mat[i, j] = mat[j, i] = v
    return names, mat


def _knn_indices_sorted(mat: Any, k_max: int, metric: str = "cosine") -> np.ndarray:
    """Return (N, k_max) array of nearest-neighbor indices sorted closest-first (excluding self)."""
    n = mat.shape[0]
    k_eff = min(k_max, max(1, n - 1))
    is_sp = sparse.issparse(mat)
    x = mat.tocsr().astype(np.float32) if is_sp else np.asarray(mat, dtype=np.float32)

    if metric == "cosine" and n <= 5500:
        if is_sp:
            row_sq = np.asarray(x.multiply(x).sum(axis=1)).ravel()
            inv = np.where(row_sq > 1e-24, 1.0 / np.sqrt(np.maximum(row_sq, 1e-24)), 0.0).astype(np.float32)
            xn = sparse.diags(inv) @ x
            sim = (xn @ xn.T).toarray()
        else:
            norms = np.linalg.norm(x, axis=1, keepdims=True)
            norms = np.where(norms > 1e-12, norms, 1.0)
            xn = x / norms
            sim = xn @ xn.T
        np.fill_diagonal(sim, -np.inf)
        top_idx = np.argpartition(-sim, kth=k_eff - 1, axis=1)[:, :k_eff]
        top_sim = np.take_along_axis(sim, top_idx, axis=1)
        order = np.argsort(-top_sim, axis=1)
        return np.take_along_axis(top_idx, order, axis=1).astype(np.int32)

    nn = NearestNeighbors(n_neighbors=k_eff + 1, metric=metric, algorithm="brute", n_jobs=1)
    nn.fit(x)
    _, raw_idx = nn.kneighbors(x)
    n_rows = raw_idx.shape[0]
    out = np.empty((n_rows, k_eff), dtype=np.int32)
    for r in range(n_rows):
        row = raw_idx[r]
        kept = row[row != r]
        out[r] = kept[:k_eff] if len(kept) >= k_eff else row[1 : k_eff + 1]
    return out


def compute_knn_jaccard_multi(
    reps: dict[str, Any],
    k_values: tuple[int, ...] = (10, 15, 30),
    metric: str = "cosine",
) -> tuple[list[str], dict[int, np.ndarray]]:
    """Compute mean cell-wise k-NN Jaccard overlap for multiple k values in one neighbor pass."""
    names = list(reps.keys())
    m = len(names)
    n_cells = next(iter(reps.values())).shape[0]
    k_max = min(max(k_values), max(1, n_cells - 1))
    neighbors = [_knn_indices_sorted(reps[n], k_max=k_max, metric=metric) for n in names]

    mats = {int(k): np.eye(m, dtype=np.float64) for k in k_values}
    for k in k_values:
        k_eff = min(int(k), k_max)
        denom_base = 2.0 * k_eff
        mat = mats[int(k)]
        for i in range(m):
            ni = neighbors[i][:, :k_eff]
            for j in range(i + 1, m):
                nj = neighbors[j][:, :k_eff]
                jacc_sum = 0.0
                chunk = 1000
                for start in range(0, n_cells, chunk):
                    a = ni[start : start + chunk]
                    b = nj[start : start + chunk]
                    inter = (a[:, :, None] == b[:, None, :]).any(axis=2).sum(axis=1).astype(np.float64)
                    jacc_sum += float((inter / np.maximum(1.0, denom_base - inter)).sum())
                val = max(0.0, min(1.0, jacc_sum / n_cells))
                mat[i, j] = mat[j, i] = val
    return names, mats


def compute_knn_jaccard_matrix(
    reps: dict[str, Any],
    k: int = 15,
    metric: str = "cosine",
) -> tuple[list[str], np.ndarray]:
    """Compute mean cell-wise k-NN Jaccard overlap across representations."""
    names, mats = compute_knn_jaccard_multi(reps, k_values=(k,), metric=metric)
    return names, mats[int(k)]


def hierarchical_order(sim_matrix: np.ndarray) -> list[int]:
    """Return optimal-leaf-ordered hierarchical clustering indices from a similarity matrix."""
    m = sim_matrix.shape[0]
    if m <= 2:
        return list(range(m))
    dist = np.clip(1.0 - sim_matrix, 0.0, 2.0)
    dist = 0.5 * (dist + dist.T)
    np.fill_diagonal(dist, 0.0)
    condensed = squareform(dist, checks=False)
    if np.allclose(condensed, 0.0):
        return list(range(m))
    link = linkage(condensed, method="average", optimal_ordering=True)
    return [int(i) for i in leaves_list(link)]


def _extract_builtin_f1_scores(builtin_key: str | None) -> dict[str, float]:
    if not builtin_key or builtin_key not in BUILTIN_TAG_MAP:
        return {}
    tag = BUILTIN_TAG_MAP[builtin_key]["tag"]
    p = WORK / f"{tag}_comprehensive_results.json"
    if not p.exists():
        return {}
    d = json.loads(p.read_text(encoding="utf-8"))
    out = {}
    for m, entry in (d.get("supervised_metrics") or {}).items():
        clfs = entry.get("classifiers") or {}
        vals = [c.get("macro_f1") for c in clfs.values() if c.get("macro_f1") is not None]
        if vals:
            out[m] = round(float(max(vals)), 4)
    return out


def _extract_builtin_fusion_synergy(
    builtin_key: str | None,
    names: list[str],
    cka_mat: np.ndarray,
    f1_scores: dict[str, float],
) -> list[dict[str, Any]]:
    if not builtin_key or builtin_key not in BUILTIN_TAG_MAP:
        return []
    tag = BUILTIN_TAG_MAP[builtin_key]["tag"]
    p = WORK / "novel_analyses_results.json"
    if not p.exists():
        return []
    d = json.loads(p.read_text(encoding="utf-8"))
    fa = (d.get("fusion_analysis") or {}).get(tag)
    if not isinstance(fa, dict):
        return []

    idx_map = {n: i for i, n in enumerate(names)}
    known_combos = {
        "Concat (scFoundation + Geneformer)": ["scFoundation", "Geneformer V2 104M"],
        "Concat (Autoencoder + scFoundation)": ["Autoencoder (64D)", "scFoundation"],
        "Concat (scGPT + Geneformer + scFoundation)": ["scGPT", "Geneformer V2 104M", "scFoundation"],
        "Learnable Weighted Fusion (3 FMs)": ["scGPT", "Geneformer V2 104M", "scFoundation"],
        "Learnable Weighted Fusion (AE + 3 FMs)": ["Autoencoder (64D)", "scGPT", "Geneformer V2 104M", "scFoundation"],
    }
    rows = []
    for fusion_name, comps in known_combos.items():
        if fusion_name not in fa:
            continue
        present = [c for c in comps if c in idx_map]
        if len(present) < 2:
            continue
        pair_ckas = [
            float(cka_mat[idx_map[present[a]], idx_map[present[b]]])
            for a in range(len(present))
            for b in range(a + 1, len(present))
        ]
        mean_cka = float(np.mean(pair_ckas))
        min_cka = float(np.min(pair_ckas))
        fused_f1 = float(fa[fusion_name]["macro_f1"])
        single_f1s = [f1_scores[c] for c in present if c in f1_scores]
        best_single = float(max(single_f1s)) if single_f1s else None
        delta_f1 = round(fused_f1 - best_single, 4) if best_single is not None else None
        rows.append({
            "fusion_name": fusion_name,
            "components": present,
            "mean_pair_cka": round(mean_cka, 4),
            "min_pair_cka": round(min_cka, 4),
            "best_single_f1": round(best_single, 4) if best_single is not None else None,
            "fused_f1": round(fused_f1, 4),
            "delta_f1": delta_f1,
        })
    return rows


def extract_webapp_fusion_synergy(
    fusion_results: list[dict[str, Any]],
    names: list[str],
    cka_mat: np.ndarray,
) -> list[dict[str, Any]]:
    """Link saved webapp fusion runs with pairwise CKA between their components."""
    idx_map = {n: i for i, n in enumerate(names)}
    rows = []
    for res in fusion_results:
        data = res.get("data") or {}
        f_rows = data.get("rows") or []
        singles = {r["name"]: float(r["macro_f1"]) for r in f_rows if r.get("type") == "single" and "macro_f1" in r}
        for r in f_rows:
            if r.get("type") == "single":
                continue
            comps = [c for c in (r.get("models") or []) if c in idx_map]
            if len(comps) < 2:
                continue
            pair_ckas = [
                float(cka_mat[idx_map[comps[a]], idx_map[comps[b]]])
                for a in range(len(comps))
                for b in range(a + 1, len(comps))
            ]
            s_vals = [singles[c] for c in comps if c in singles]
            best_single = max(s_vals) if s_vals else None
            fused_f1 = float(r["macro_f1"])
            rows.append({
                "fusion_name": r["name"],
                "components": comps,
                "mean_pair_cka": round(float(np.mean(pair_ckas)), 4),
                "min_pair_cka": round(float(np.min(pair_ckas)), 4),
                "best_single_f1": round(best_single, 4) if best_single is not None else None,
                "fused_f1": round(fused_f1, 4),
                "delta_f1": round(fused_f1 - best_single, 4) if best_single is not None else None,
            })
    return rows


def analyze_representation_similarity(
    reps: dict[str, Any],
    labels: np.ndarray | None = None,
    method_kinds: dict[str, str] | None = None,
    knn_k_values: tuple[int, ...] = (10, 15, 30),
    knn_metric: str = "cosine",
    max_cells: int = 5000,
    seed: int = 42,
    f1_scores: dict[str, float] | None = None,
    builtin_key: str | None = None,
    webapp_fusion_results: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Compute full Linear CKA + k-NN Jaccard similarity payload for a dataset."""
    if len(reps) < 2:
        raise ValueError("Benzerlik analizi için en az 2 temsil gereklidir.")

    first = next(iter(reps.values()))
    n_total = int(first.shape[0])
    idx = stratified_subsample_indices(labels, n_total, max_cells=max_cells, seed=seed)
    subsampled = len(idx) < n_total

    sub_reps = {}
    dims = {}
    for name, mat in reps.items():
        if mat.shape[0] != n_total:
            raise ValueError(f"Hücre sayısı uyuşmuyor ({name}): {mat.shape[0]} != {n_total}")
        dims[name] = int(mat.shape[1])
        sub_reps[name] = mat[idx] if subsampled else mat

    names, cka_mat = compute_linear_cka_matrix(sub_reps)
    cka_order = hierarchical_order(cka_mat)

    _, j_mats = compute_knn_jaccard_multi(sub_reps, k_values=knn_k_values, metric=knn_metric)
    knn_by_k: dict[str, dict[str, Any]] = {}
    for k in knn_k_values:
        j_mat = j_mats[int(k)]
        j_order = hierarchical_order(j_mat)
        knn_by_k[str(int(k))] = {
            "k": int(k),
            "matrix": [[round(float(v), 4) for v in row] for row in j_mat],
            "cluster_order": j_order,
        }

    kinds = {n: (method_kinds or {}).get(n) or infer_method_kind(n) for n in names}
    eff_f1 = dict(f1_scores or {})
    if not eff_f1 and builtin_key:
        eff_f1 = _extract_builtin_f1_scores(builtin_key)

    # Build pair summary lists
    all_pairs = []
    k_default = str(15 if 15 in knn_k_values else knn_k_values[0])
    j_default_mat = knn_by_k[k_default]["matrix"]
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = names[i], names[j]
            all_pairs.append({
                "method_a": a,
                "method_b": b,
                "kind_a": kinds[a],
                "kind_b": kinds[b],
                "cka": round(float(cka_mat[i, j]), 4),
                "knn_jaccard": j_default_mat[i][j],
                "f1_a": eff_f1.get(a),
                "f1_b": eff_f1.get(b),
            })

    most_similar = sorted(all_pairs, key=lambda r: -r["cka"])[:6]
    least_similar_all = sorted(all_pairs, key=lambda r: r["cka"])[:6]

    # Strong complementary pairs (fusion candidates): exclude Raw Counts and weak models when F1 is known
    def _is_candidate(m: str) -> bool:
        if "raw" in m.lower() or "harmony" in m.lower():
            return False
        if "scbert (mean all)" in m.lower() or "scbert (max)" in m.lower():
            return False
        return True

    cand_models = [n for n in names if _is_candidate(n)]
    if eff_f1:
        cand_f1s = [eff_f1[m] for m in cand_models if m in eff_f1]
        thresh = float(np.median(cand_f1s)) if len(cand_f1s) >= 4 else 0.0
        strong_set = {m for m in cand_models if eff_f1.get(m, 0.0) >= thresh - 0.03}
    else:
        strong_set = set(cand_models)

    complementary_candidates = [
        p for p in all_pairs if p["method_a"] in strong_set and p["method_b"] in strong_set
    ]
    if len(complementary_candidates) < 3:
        complementary_candidates = [
            p for p in all_pairs if _is_candidate(p["method_a"]) and _is_candidate(p["method_b"])
        ]
    complementary_candidates.sort(key=lambda r: r["cka"])
    top_complementary = complementary_candidates[:6]

    # Mean CKA within FMs vs within Baselines vs FM-Baseline cross
    fm_fm, base_base, fm_base = [], [], []
    for p in all_pairs:
        ka, kb = p["kind_a"], p["kind_b"]
        if ka == "foundation" and kb == "foundation":
            fm_fm.append(p["cka"])
        elif ka != "foundation" and kb != "foundation":
            base_base.append(p["cka"])
        else:
            fm_base.append(p["cka"])

    fusion_synergy = []
    if webapp_fusion_results:
        fusion_synergy = extract_webapp_fusion_synergy(webapp_fusion_results, names, cka_mat)
    if not fusion_synergy and builtin_key:
        fusion_synergy = _extract_builtin_fusion_synergy(builtin_key, names, cka_mat, eff_f1)

    return {
        "n_cells_total": n_total,
        "n_cells_used": int(len(idx)),
        "subsampled": bool(subsampled),
        "seed": int(seed),
        "knn_metric": knn_metric,
        "knn_k_values": [int(k) for k in knn_k_values],
        "default_k": int(k_default),
        "methods": [
            {
                "name": n,
                "kind": kinds[n],
                "dim": dims[n],
                "macro_f1": eff_f1.get(n),
            }
            for n in names
        ],
        "cka": {
            "matrix": [[round(float(v), 4) for v in row] for row in cka_mat],
            "cluster_order": cka_order,
        },
        "knn_jaccard": knn_by_k,
        "most_similar": most_similar,
        "top_complementary": top_complementary,
        "least_similar_all": least_similar_all,
        "group_means": {
            "fm_vs_fm": round(float(np.mean(fm_fm)), 4) if fm_fm else None,
            "base_vs_base": round(float(np.mean(base_base)), 4) if base_base else None,
            "fm_vs_base": round(float(np.mean(fm_base)), 4) if fm_base else None,
        },
        "fusion_synergy": fusion_synergy,
    }


def compute_builtin_similarity(
    dataset_key: str,
    knn_k_values: tuple[int, ...] = (10, 15, 30),
    knn_metric: str = "cosine",
    max_cells: int = 5000,
    seed: int = 42,
    use_cache: bool = True,
) -> dict[str, Any]:
    """Compute & cache similarity for a built-in benchmark dataset directly from work/ files."""
    import anndata as ad
    import evaluate_benchmark as eb

    key = dataset_key.replace("builtin_", "")
    if key not in BUILTIN_TAG_MAP:
        raise KeyError(f"Bilinmeyen hazır veri seti: {dataset_key}")
    tag = BUILTIN_TAG_MAP[key]["tag"]
    cache_file = CACHE_DIR / f"sim_{key}_{knn_metric}_{max_cells}_{seed}.json"
    if use_cache and cache_file.exists():
        return json.loads(cache_file.read_text(encoding="utf-8"))

    # Use 10k subset for pbmc68k in fast builtin path if full isn't present
    data_map = {
        "kang": ROOT / "data" / "kang_benchmark_2000.h5ad",
        "pancreas": ROOT / "data" / "pancreas_benchmark_2000.h5ad",
        "lung": ROOT / "data" / "lung_benchmark_2000.h5ad",
        "ts_liver": ROOT / "data" / "ts_liver_benchmark_2000.h5ad",
        "immune_human": ROOT / "data" / "immune_human_benchmark_2000.h5ad",
        "pbmc68k": ROOT / "data" / "pbmc68k_benchmark_10000.h5ad",
    }
    emb_tag_map = {
        "kang": "2000",
        "pancreas": "pancreas_2000",
        "lung": "lung_2000",
        "ts_liver": "ts_liver_2000",
        "immune_human": "immune_human_2000",
        "pbmc68k": "pbmc68k_10000",
    }
    adata = ad.read_h5ad(data_map[key])
    labels = adata.obs["cell_type"].astype(str).to_numpy()
    cell_ids = adata.obs_names.astype(str)

    reps: dict[str, Any] = {}
    reps["Raw Counts"] = adata.X.tocsr() if sparse.issparse(adata.X) else np.asarray(adata.X, dtype=np.float32)
    log1p = eb.normalize_log1p(adata)
    from sklearn.decomposition import PCA, TruncatedSVD
    from sklearn.preprocessing import StandardScaler

    reps["Log1p + SVD (50D)"] = TruncatedSVD(n_components=50, random_state=seed).fit_transform(log1p).astype(np.float32)
    x_hvg = eb.select_hvg_dense(log1p, np.arange(adata.n_obs), n_hvgs=min(2000, adata.n_vars))
    reps["HVG + PCA (50D)"] = PCA(n_components=50, random_state=seed).fit_transform(StandardScaler().fit_transform(x_hvg)).astype(np.float32)

    emb_tag = emb_tag_map[key]
    fm_files = [
        ("scGPT", f"scgpt_local_{emb_tag}_embeddings.h5ad"),
        ("Geneformer V2 104M", f"geneformer_local_{emb_tag}_embeddings.h5ad"),
        ("Geneformer V1 10M", f"geneformer_v1_local_{emb_tag}_embeddings.h5ad"),
        ("scFoundation", f"scfoundation_local_{emb_tag}_embeddings.h5ad"),
        ("CellPLM", f"cellplm_local_{emb_tag}_embeddings.h5ad"),
        ("GenePT", f"genept_local_{emb_tag}_embeddings.h5ad"),
        ("scVI (30D)", f"scvi_local_{emb_tag}_embeddings.h5ad"),
        ("scBERT", f"scbert_local_{emb_tag}_embeddings.h5ad"),
    ]
    for disp, fname in fm_files:
        p = WORK / fname
        if not p.exists():
            continue
        ea = ad.read_h5ad(p)
        ea_ids = ea.obs_names.astype(str)
        if not np.array_equal(ea_ids, cell_ids):
            pos = {cid: idx for idx, cid in enumerate(ea_ids)}
            if not all(cid in pos for cid in cell_ids):
                continue
            order = [pos[cid] for cid in cell_ids]
            ea = ea[order]
        if disp == "scBERT":
            if "X_scbert_mean_detected" in ea.obsm:
                reps["scBERT (mean detected)"] = np.asarray(ea.obsm["X_scbert_mean_detected"], dtype=np.float32)
        else:
            reps[disp] = np.asarray(ea.X, dtype=np.float32)

    res = analyze_representation_similarity(
        reps=reps,
        labels=labels,
        knn_k_values=knn_k_values,
        knn_metric=knn_metric,
        max_cells=max_cells,
        seed=seed,
        builtin_key=key,
    )
    res["dataset_key"] = key
    res["dataset_label"] = BUILTIN_TAG_MAP[key]["label"]
    if use_cache:
        cache_file.write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    return res


if __name__ == "__main__":
    print("Precomputing representation similarity caches for core 3 tissues...")
    for k in ("kang", "pancreas", "lung"):
        r = compute_builtin_similarity(k, use_cache=True)
        ms = r["most_similar"][0]
        tc = r["top_complementary"][0] if r["top_complementary"] else None
        print(
            f"  [{k}] {len(r['methods'])} reps ({r['n_cells_used']} cells) | "
            f"most similar: {ms['method_a']} & {ms['method_b']} (CKA={ms['cka']}) | "
            f"top fusion cand: {tc['method_a']} & {tc['method_b']} (CKA={tc['cka']})" if tc else ""
        )
