"""Strict leakage-free Norman (2019) combinatorial CRISPRa evaluation harness."""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy.stats import pearsonr


def parse_perturbation_genes(pert: str) -> tuple[str, ...]:
    """Return sorted uppercase target gene symbols for a Norman perturbation label."""
    parts = [g.strip().upper() for g in str(pert).replace("+", "_").split("_") if g.strip() and g.strip().lower() != "ctrl"]
    return tuple(sorted(set(parts)))


def build_norman_splits(
    perturbations: list[str],
    seed: int = 42,
    unseen_gene_frac: float = 0.25,
    seen_double_test_frac: float = 0.50,
) -> dict[str, list[str]]:
    """Construct strict perturbation-level holdout splits with ZERO gene/perturbation leakage:
      - `train`: seen single perturbations + (1 - seen_double_test_frac) of both-genes-seen doubles
      - `both_genes_seen`: held-out doubles whose BOTH constituent genes appear in `train` singles
      - `one_gene_seen`: held-out doubles with EXACTLY 1 gene in seen_genes and 1 in unseen_genes
      - `both_genes_unseen`: held-out doubles where BOTH genes are in unseen_genes
      - `unseen_single`: single perturbations of unseen_genes (held out from train; never leaked!)
    """
    rng = np.random.default_rng(seed)
    singles: list[str] = []
    doubles: list[str] = []
    pert_to_genes: dict[str, tuple[str, ...]] = {}
    for p in sorted(set(perturbations)):
        if str(p).lower() == "control":
            continue
        gs = parse_perturbation_genes(p)
        pert_to_genes[p] = gs
        if len(gs) == 1:
            singles.append(p)
        elif len(gs) >= 2:
            doubles.append(p)

    # Identify all unique genes appearing in doubles so unseen_genes produces real both_genes_unseen doubles
    all_genes = sorted({g for gs in pert_to_genes.values() for g in gs})
    perm = list(rng.permutation(all_genes))
    n_unseen = max(6, int(round(len(all_genes) * unseen_gene_frac)))
    unseen_genes = set(perm[:n_unseen])
    seen_genes = set(perm[n_unseen:])

    train_singles = [p for p in singles if pert_to_genes[p][0] in seen_genes]
    unseen_singles = [p for p in singles if pert_to_genes[p][0] in unseen_genes]

    both_seen_all = [p for p in doubles if all(g in seen_genes for g in pert_to_genes[p])]
    one_seen = [p for p in doubles if sum(1 for g in pert_to_genes[p] if g in seen_genes) == 1]
    both_unseen = [p for p in doubles if all(g in unseen_genes for g in pert_to_genes[p])]

    # Split both_seen_all into train vs held-out test deterministically
    idx_perm = rng.permutation(len(both_seen_all))
    n_test_bs = max(1, int(round(len(both_seen_all) * seen_double_test_frac))) if both_seen_all else 0
    both_seen_test = sorted([both_seen_all[i] for i in idx_perm[:n_test_bs]])
    both_seen_train = sorted([both_seen_all[i] for i in idx_perm[n_test_bs:]])

    splits = {
        "train": sorted(train_singles + both_seen_train),
        "both_genes_seen": both_seen_test,
        "one_gene_seen": sorted(one_seen),
        "both_genes_unseen": sorted(both_unseen),
        "unseen_single": sorted(unseen_singles),
    }
    assert_zero_split_leakage(splits)
    return splits


def assert_zero_split_leakage(splits: dict[str, list[str]]) -> None:
    """Hard invariant verifying pairwise split disjointness & zero unseen-gene leakage into train."""
    seen_all: set[str] = set()
    for name, items in splits.items():
        s = set(items)
        if len(s) != len(items):
            raise AssertionError(f"Duplicate perturbation inside split {name}")
        overlap = seen_all & s
        if overlap:
            raise AssertionError(f"Split leakage detected: {sorted(overlap)[:5]} in multiple splits")
        seen_all |= s

    train_genes = {g for p in splits["train"] for g in parse_perturbation_genes(p)}
    for p in splits["both_genes_seen"]:
        gs = parse_perturbation_genes(p)
        if not all(g in train_genes for g in gs):
            raise AssertionError(f"both_genes_seen pert {p} has gene missing from train")
    for p in splits["one_gene_seen"]:
        gs = parse_perturbation_genes(p)
        if sum(1 for g in gs if g in train_genes) != 1:
            raise AssertionError(f"one_gene_seen pert {p} does not have exactly 1 gene in train")
    for p in splits["both_genes_unseen"]:
        gs = parse_perturbation_genes(p)
        if any(g in train_genes for g in gs):
            raise AssertionError(f"both_genes_unseen pert {p} leaks gene into train")


def compute_train_mean_shift(true_deltas: dict[str, np.ndarray], train_perts: list[str]) -> np.ndarray:
    """Compute leakage-free global mean shift strictly from train perturbations ONLY."""
    vecs = [true_deltas[p] for p in train_perts if p in true_deltas]
    if not vecs:
        raise ValueError("Empty train_perts for mean shift")
    return np.mean(np.stack(vecs, axis=0), axis=0).astype(np.float32)


def compute_additive_prediction(
    pert: str,
    train_single_deltas: dict[str, np.ndarray],
    train_mean_delta: np.ndarray,
) -> np.ndarray:
    """Leakage-free additive linear baseline using ONLY train single-gene deltas:
      - both seen: Delta_A + Delta_B
      - one seen:  Delta_seen + train_mean_delta (or 0 for unseen component — note Delta_seen + 0.5*mean is biased;
                   standard leakage-free additive substitutes train_mean_delta for an unseen single gene!)
      - both unseen: train_mean_delta
    """
    gs = parse_perturbation_genes(pert)
    seen_parts = [train_single_deltas[g] for g in gs if g in train_single_deltas]
    if len(seen_parts) == len(gs) and len(seen_parts) > 0:
        return np.sum(seen_parts, axis=0).astype(np.float32)
    if len(seen_parts) == 1 and len(gs) >= 2:
        return (seen_parts[0] + train_mean_delta).astype(np.float32)
    return train_mean_delta.copy()


def pearson_delta(pred_delta: np.ndarray, true_delta: np.ndarray) -> float:
    """Safe Pearson correlation between predicted and true expression shift vectors."""
    if pred_delta.size < 2 or np.std(pred_delta) < 1e-12 or np.std(true_delta) < 1e-12:
        return 0.0
    r, _ = pearsonr(pred_delta, true_delta)
    return float(r) if np.isfinite(r) else 0.0


def top_de_indices(true_delta: np.ndarray, k: int = 20) -> np.ndarray:
    return np.argsort(np.abs(true_delta))[::-1][:k]


def evaluate_prediction_dict(
    perts: list[str],
    pred_deltas: dict[str, np.ndarray],
    true_deltas: dict[str, np.ndarray],
    de_k: int = 20,
) -> dict[str, Any]:
    """Compute Pearson Delta (all + top-20 DE), MSE (all + top-20 DE), and directional accuracy (top-20 DE)."""
    rows = []
    for p in perts:
        if p not in pred_deltas or p not in true_deltas:
            continue
        pd = pred_deltas[p]
        td = true_deltas[p]
        de_idx = top_de_indices(td, k=de_k)
        r_all = pearson_delta(pd, td)
        r_de = pearson_delta(pd[de_idx], td[de_idx])
        mse_all = float(np.mean((pd - td) ** 2))
        mse_de = float(np.mean((pd[de_idx] - td[de_idx]) ** 2))
        dir_acc = float(np.mean(np.sign(pd[de_idx]) == np.sign(td[de_idx])))
        rows.append({
            "perturbation": p,
            "pearson_all": round(r_all, 5),
            "pearson_de20": round(r_de, 5),
            "mse_all": round(mse_all, 6),
            "mse_de20": round(mse_de, 6),
            "dir_acc_de20": round(dir_acc, 4),
        })
    if not rows:
        return {"n": 0, "pearson_all": None, "pearson_de20": None, "mse_all": None, "mse_de20": None, "dir_acc_de20": None, "per_pert": []}
    return {
        "n": len(rows),
        "pearson_all": round(float(np.mean([r["pearson_all"] for r in rows])), 4),
        "pearson_all_se": round(float(np.std([r["pearson_all"] for r in rows]) / np.sqrt(len(rows))), 4),
        "pearson_de20": round(float(np.mean([r["pearson_de20"] for r in rows])), 4),
        "mse_all": round(float(np.mean([r["mse_all"] for r in rows])), 6),
        "mse_de20": round(float(np.mean([r["mse_de20"] for r in rows])), 5),
        "dir_acc_de20": round(float(np.mean([r["dir_acc_de20"] for r in rows])), 4),
        "per_pert": rows,
    }
