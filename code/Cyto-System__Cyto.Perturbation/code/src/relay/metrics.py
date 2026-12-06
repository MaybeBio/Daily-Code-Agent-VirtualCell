"""Evaluation metrics, gene-prior baseline, paired bootstrap CIs, and MSE decomposition.

Implements the complete evaluation framework from:
  "Transferring Dense Response Contrasts to Distinguish Unseen Perturbations"
  - Section 3.1: Global Macro-F1, support-weighted within-gene balanced accuracy
    (WG-BAcc, Equation 2), unweighted pgBAcc, and per-gene AUROC (pgAUROC).
  - Section 3.4: Continuous response-profile orthogonal MSE decomposition (Equation 3).
  - Section 5.3 / Table 5: Joint three-class evaluation (non-DE / down / up).
  - Appendix D.1: Training-only gene prior baseline and 2,000-replicate paired
    bootstrap confidence intervals (gene-level, perturbation-cluster, and
    shared-compound protocols).
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from typing import Mapping, Sequence

import numpy as np
from sklearn.metrics import f1_score, roc_auc_score


@dataclass(frozen=True)
class GenePrior:
    """Empirical training-only gene prior (Section 3.1 / Appendix D.1)."""

    gene_positive_rate: dict[str, float]
    pooled_rate: float
    fallback_label: int

    def predict(self, genes: Sequence[str]) -> tuple[np.ndarray, np.ndarray]:
        """Return ``(scores, binary_predictions)`` for a sequence of target genes.

        Rules matching Appendix D.1:
        - Predict positive (1) iff ``pi(g) > 0.5``, negative (0) iff ``pi(g) < 0.5``.
        - Exact ties (``pi(g) == 0.5``) and unseen genes fall back to ``fallback_label``
          (majority label of pooled cell-line training rate ``pi_bar``).
        """
        n = len(genes)
        scores = np.empty(n, dtype=np.float64)
        preds = np.empty(n, dtype=np.int8)
        rates = self.gene_positive_rate
        fb_score = self.pooled_rate
        fb_label = self.fallback_label
        for idx, gene in enumerate(genes):
            key = str(gene).strip().upper()
            rate = rates.get(key)
            if rate is None:
                scores[idx] = fb_score
                preds[idx] = fb_label
            else:
                scores[idx] = rate
                if rate > 0.5:
                    preds[idx] = 1
                elif rate < 0.5:
                    preds[idx] = 0
                else:
                    preds[idx] = fb_label
        return scores, preds


def fit_gene_prior(train_genes: Sequence[str], train_labels: Sequence[int]) -> GenePrior:
    """Fit the training-only empirical gene prior for one cell line and task."""
    y = np.asarray(train_labels, dtype=np.int8)
    if len(y) == 0 or len(y) != len(train_genes):
        raise ValueError("train_genes and train_labels must be nonempty and aligned")
    pooled_rate = float(np.mean(y))
    fallback_label = 1 if pooled_rate > 0.5 else 0

    pos_counts: dict[str, int] = defaultdict(int)
    tot_counts: dict[str, int] = defaultdict(int)
    for gene, label in zip(train_genes, y):
        key = str(gene).strip().upper()
        tot_counts[key] += 1
        if int(label) == 1:
            pos_counts[key] += 1

    rates = {gene: pos_counts[gene] / total for gene, total in tot_counts.items()}
    return GenePrior(
        gene_positive_rate=rates,
        pooled_rate=pooled_rate,
        fallback_label=fallback_label,
    )


def _fast_binary_auroc(y_true: np.ndarray, scores: np.ndarray) -> float:
    """Exact AUROC matching ``sklearn.metrics.roc_auc_score`` (mid-rank ties = 0.5)."""
    return float(roc_auc_score(y_true, scores))


def _per_gene_binary_records(
    y_true: np.ndarray,
    scores: np.ndarray,
    preds: np.ndarray,
    genes: Sequence[str],
) -> tuple[list[str], np.ndarray, np.ndarray, np.ndarray, int]:
    """Compute per-mixed-gene ``(gene_names, weights, baccs, aurocs, mixed_query_count)``."""
    by_gene: dict[str, list[int]] = defaultdict(list)
    for idx, gene in enumerate(genes):
        by_gene[str(gene)].append(idx)

    gene_names: list[str] = []
    weights: list[float] = []
    baccs: list[float] = []
    aurocs: list[float] = []
    mixed_queries = 0

    for gene in sorted(by_gene):
        idxs = np.asarray(by_gene[gene], dtype=np.int64)
        yg = y_true[idxs]
        n_pos = int(np.sum(yg == 1))
        n_neg = int(len(yg) - n_pos)
        if n_pos == 0 or n_neg == 0:
            continue
        pg = preds[idxs]
        sg = scores[idxs]
        tpr = float(np.sum((yg == 1) & (pg == 1))) / n_pos
        tnr = float(np.sum((yg == 0) & (pg == 0))) / n_neg
        gene_names.append(gene)
        # Equation 2: w_g = n_g^+ * n_g^- / (n_g^+ + n_g^-)
        weights.append((n_pos * n_neg) / (n_pos + n_neg))
        baccs.append(0.5 * (tpr + tnr))
        aurocs.append(_fast_binary_auroc(yg, sg))
        mixed_queries += len(idxs)

    return (
        gene_names,
        np.asarray(weights, dtype=np.float64),
        np.asarray(baccs, dtype=np.float64),
        np.asarray(aurocs, dtype=np.float64),
        mixed_queries,
    )


def compute_binary_metrics(
    y_true: Sequence[int] | np.ndarray,
    scores: Sequence[float] | np.ndarray,
    preds: Sequence[int] | np.ndarray,
    genes: Sequence[str] | np.ndarray,
    *,
    return_gene_details: bool = False,
) -> dict[str, object]:
    """Compute global and within-gene binary metrics for DE or DIR (Section 3.1).

    Primary metrics:
      - ``macro_f1``: Global Macro-F1 across all evaluated queries.
      - ``wg_bacc``: Support-weighted within-gene balanced accuracy (Equation 2).

    Secondary / diagnostic metrics:
      - ``pg_bacc``: Unweighted mean within-gene balanced accuracy over mixed-label genes.
      - ``pg_auroc``: Unweighted mean per-gene AUROC over mixed-label genes.
      - ``accuracy``, ``balanced_accuracy``, ``pooled_auroc``, ``tpr``, ``tnr``.
    """
    y = np.asarray(y_true, dtype=np.int8)
    s = np.asarray(scores, dtype=np.float64)
    p = np.asarray(preds, dtype=np.int8)
    gene_list = [str(g) for g in genes]
    if not (len(y) == len(s) == len(p) == len(gene_list)) or len(y) == 0:
        raise ValueError("y_true, scores, preds, and genes must be nonempty and aligned")

    n_pos_all = int(np.sum(y == 1))
    n_neg_all = int(len(y) - n_pos_all)
    tp = int(np.sum((y == 1) & (p == 1)))
    tn = int(np.sum((y == 0) & (p == 0)))
    tpr = tp / n_pos_all if n_pos_all > 0 else float("nan")
    tnr = tn / n_neg_all if n_neg_all > 0 else float("nan")
    accuracy = float(np.mean(y == p))
    balanced_acc = 0.5 * (tpr + tnr) if (n_pos_all > 0 and n_neg_all > 0) else float("nan")
    macro_f1 = float(f1_score(y, p, average="macro", zero_division=0))
    pooled_auroc = _fast_binary_auroc(y, s) if (n_pos_all > 0 and n_neg_all > 0) else float("nan")

    gene_names, weights, baccs, aurocs, mixed_queries = _per_gene_binary_records(
        y, s, p, gene_list
    )
    if len(weights) > 0:
        wg_bacc = float(np.sum(weights * baccs) / np.sum(weights))
        pg_bacc = float(np.mean(baccs))
        pg_auroc = float(np.mean(aurocs))
    else:
        wg_bacc = float("nan")
        pg_bacc = float("nan")
        pg_auroc = float("nan")

    result: dict[str, object] = {
        "macro_f1": macro_f1,
        "wg_bacc": wg_bacc,
        "pg_bacc": pg_bacc,
        "pg_auroc": pg_auroc,
        "accuracy": accuracy,
        "balanced_accuracy": balanced_acc,
        "pooled_auroc": pooled_auroc,
        "tpr": tpr,
        "tnr": tnr,
        "rows": int(len(y)),
        "positives": n_pos_all,
        "evaluable_genes": int(len(gene_names)),
        "mixed_queries": int(mixed_queries),
    }
    if return_gene_details:
        result["gene_details"] = {
            "genes": gene_names,
            "weights": weights,
            "bacc": baccs,
            "auroc": aurocs,
        }
    return result


def compute_three_class_metrics(
    y_true: Sequence[int] | np.ndarray,
    y_pred: Sequence[int] | np.ndarray,
) -> dict[str, object]:
    """Compute joint three-class metrics (0=non_de, 1=down, 2=up; Table 2 & Table 5)."""
    y = np.asarray(y_true, dtype=np.int8)
    p = np.asarray(y_pred, dtype=np.int8)
    if len(y) == 0 or len(y) != len(p):
        raise ValueError("y_true and y_pred must be nonempty and aligned")

    class_names = {0: "non_de", 1: "down", 2: "up"}
    per_class: dict[str, dict[str, float | int]] = {}
    f1s: list[float] = []
    recalls: list[float] = []
    for cls_id, name in class_names.items():
        tp = int(np.sum((y == cls_id) & (p == cls_id)))
        fp = int(np.sum((y != cls_id) & (p == cls_id)))
        fn = int(np.sum((y == cls_id) & (p != cls_id)))
        support = tp + fn
        prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
        rec = tp / support if support > 0 else 0.0
        f1 = (2.0 * prec * rec / (prec + rec)) if (prec + rec) > 0 else 0.0
        per_class[name] = {
            "f1": float(f1),
            "precision": float(prec),
            "recall": float(rec),
            "support": int(support),
        }
        f1s.append(f1)
        if support > 0:
            recalls.append(rec)

    return {
        "macro_f1": float(np.mean(f1s)),
        "accuracy": float(np.mean(y == p)),
        "balanced_accuracy": float(np.mean(recalls)) if recalls else float("nan"),
        "per_class": per_class,
        "rows": int(len(y)),
    }


def _macro_f1_from_confusion(
    tp: np.ndarray, fp: np.ndarray, tn: np.ndarray, fn: np.ndarray
) -> np.ndarray:
    """Vectorized binary Macro-F1 from confusion-matrix counts."""
    denom_pos = 2.0 * tp + fp + fn
    denom_neg = 2.0 * tn + fn + fp
    f1_pos = np.where(denom_pos > 0, (2.0 * tp) / np.maximum(denom_pos, 1.0), 0.0)
    f1_neg = np.where(denom_neg > 0, (2.0 * tn) / np.maximum(denom_neg, 1.0), 0.0)
    return 0.5 * (f1_pos + f1_neg)


def _perturbation_confusion_table(
    perturbations: Sequence[str],
    y_true: np.ndarray,
    y_pred: np.ndarray,
) -> tuple[list[str], np.ndarray]:
    """Aggregate ``(tp, fp, tn, fn)`` per unique perturbation (sorted)."""
    by_pert: dict[str, list[int]] = defaultdict(list)
    for idx, pert in enumerate(perturbations):
        by_pert[str(pert)].append(idx)
    pert_names = sorted(by_pert)
    counts = np.zeros((len(pert_names), 4), dtype=np.float64)
    for row_idx, pert in enumerate(pert_names):
        idxs = np.asarray(by_pert[pert], dtype=np.int64)
        yt = y_true[idxs]
        yp = y_pred[idxs]
        counts[row_idx, 0] = np.sum((yt == 1) & (yp == 1))
        counts[row_idx, 1] = np.sum((yt == 0) & (yp == 1))
        counts[row_idx, 2] = np.sum((yt == 0) & (yp == 0))
        counts[row_idx, 3] = np.sum((yt == 1) & (yp == 0))
    return pert_names, counts


def paired_bootstrap_perturbqa(
    cells_data: Mapping[str, Mapping[str, object]],
    *,
    n_replicates: int = 2000,
    seed: int = 17,
) -> dict[str, dict[str, float]]:
    """Compute paired bootstrap 95% CIs for ``method_a - method_b`` (Appendix D.1).

    Each entry in ``cells_data[cell]`` must contain aligned arrays:
      - ``perturbations``: sequence of perturbation identifiers
      - ``genes``: sequence of target gene symbols
      - ``y_true``: binary ground-truth labels ``{0, 1}``
      - ``scores_a``, ``preds_a``: method A continuous scores and binary predictions
      - ``scores_b``, ``preds_b``: method B continuous scores and binary predictions

    Protocol (Appendix D.1):
      - Within-gene metrics (``wg_bacc``, ``pg_bacc``, ``pg_auroc``): resample
        mixed-label target genes within each cell line, carrying each gene's
        metric value and support weight ``w_g``, then average equally across cells.
      - Global metrics (``macro_f1``, ``accuracy``): resample query perturbations
        within each cell line (carrying all rows of each perturbation together),
        then average equally across cells.

    Returns a mapping ``metric -> {delta, ci_low, ci_high, delta_pp, ci_low_pp, ci_high_pp}``.
    """
    rng = np.random.default_rng(seed)
    cells = sorted(cells_data)
    if not cells:
        raise ValueError("cells_data must be nonempty")

    # Accumulators across cells for equal-cell mean
    deltas = {
        key: np.zeros(n_replicates, dtype=np.float64)
        for key in ("macro_f1", "accuracy", "wg_bacc", "pg_bacc", "pg_auroc")
    }
    point_diff = {key: 0.0 for key in deltas}

    for cell in cells:
        rec = cells_data[cell]
        perts = [str(p) for p in rec["perturbations"]]  # type: ignore[index]
        genes = [str(g) for g in rec["genes"]]  # type: ignore[index]
        y = np.asarray(rec["y_true"], dtype=np.int8)
        sa = np.asarray(rec["scores_a"], dtype=np.float64)
        pa = np.asarray(rec["preds_a"], dtype=np.int8)
        sb = np.asarray(rec["scores_b"], dtype=np.float64)
        pb = np.asarray(rec["preds_b"], dtype=np.int8)

        # 1. Global perturbation-cluster bootstrap
        p_names_a, conf_a = _perturbation_confusion_table(perts, y, pa)
        p_names_b, conf_b = _perturbation_confusion_table(perts, y, pb)
        assert p_names_a == p_names_b
        n_perts = len(p_names_a)

        tot_a = conf_a.sum(axis=0)
        tot_b = conf_b.sum(axis=0)
        pt_f1_a = float(_macro_f1_from_confusion(tot_a[0:1], tot_a[1:2], tot_a[2:3], tot_a[3:4])[0])
        pt_f1_b = float(_macro_f1_from_confusion(tot_b[0:1], tot_b[1:2], tot_b[2:3], tot_b[3:4])[0])
        pt_acc_a = float((tot_a[0] + tot_a[2]) / np.sum(tot_a))
        pt_acc_b = float((tot_b[0] + tot_b[2]) / np.sum(tot_b))
        point_diff["macro_f1"] += pt_f1_a - pt_f1_b
        point_diff["accuracy"] += pt_acc_a - pt_acc_b

        # Sample multinomial perturbation counts (n_replicates, n_perts)
        pert_weights = rng.multinomial(
            n_perts, np.full(n_perts, 1.0 / n_perts), size=n_replicates
        ).astype(np.float64)
        boot_a = pert_weights @ conf_a
        boot_b = pert_weights @ conf_b
        boot_f1_a = _macro_f1_from_confusion(boot_a[:, 0], boot_a[:, 1], boot_a[:, 2], boot_a[:, 3])
        boot_f1_b = _macro_f1_from_confusion(boot_b[:, 0], boot_b[:, 1], boot_b[:, 2], boot_b[:, 3])
        boot_acc_a = (boot_a[:, 0] + boot_a[:, 2]) / np.maximum(boot_a.sum(axis=1), 1.0)
        boot_acc_b = (boot_b[:, 0] + boot_b[:, 2]) / np.maximum(boot_b.sum(axis=1), 1.0)
        deltas["macro_f1"] += boot_f1_a - boot_f1_b
        deltas["accuracy"] += boot_acc_a - boot_acc_b

        # 2. Within-gene mixed-label gene bootstrap
        g_a, w_a, bacc_a, auroc_a, _ = _per_gene_binary_records(y, sa, pa, genes)
        g_b, w_b, bacc_b, auroc_b, _ = _per_gene_binary_records(y, sb, pb, genes)
        assert g_a == g_b
        n_genes = len(g_a)
        if n_genes == 0:
            raise ValueError(f"Cell {cell!r} has no mixed-label genes for within-gene bootstrap")

        point_diff["wg_bacc"] += float(np.sum(w_a * (bacc_a - bacc_b)) / np.sum(w_a))
        point_diff["pg_bacc"] += float(np.mean(bacc_a - bacc_b))
        point_diff["pg_auroc"] += float(np.mean(auroc_a - auroc_b))

        gene_mult = rng.multinomial(
            n_genes, np.full(n_genes, 1.0 / n_genes), size=n_replicates
        ).astype(np.float64)
        wg_denom = gene_mult @ w_a
        deltas["wg_bacc"] += (gene_mult @ (w_a * (bacc_a - bacc_b))) / wg_denom
        deltas["pg_bacc"] += (gene_mult @ (bacc_a - bacc_b)) / n_genes
        deltas["pg_auroc"] += (gene_mult @ (auroc_a - auroc_b)) / n_genes

    n_cells = float(len(cells))
    summary: dict[str, dict[str, float]] = {}
    for metric, boot_arr in deltas.items():
        boot_mean = boot_arr / n_cells
        pt = point_diff[metric] / n_cells
        lo, hi = np.percentile(boot_mean, [2.5, 97.5])
        summary[metric] = {
            "delta": float(pt),
            "ci_low": float(lo),
            "ci_high": float(hi),
            "delta_pp": float(pt * 100.0),
            "ci_low_pp": float(lo * 100.0),
            "ci_high_pp": float(hi * 100.0),
        }
    return summary


def paired_bootstrap_shared_compounds(
    cells_data: Mapping[str, Mapping[str, object]],
    *,
    n_replicates: int = 2000,
    seed: int = 17,
) -> dict[str, dict[str, float]]:
    """Shared-compound cluster paired bootstrap across cell lines (GeneTAK, Appendix D.1).

    Resamples the shared held-out compounds once per replicate (seed 17) with
    identical compound multiplicities across all cell lines, recomputing global
    Macro-F1 and within-gene eligibility & support weights ``w_g`` per replicate.
    """
    rng = np.random.default_rng(seed)
    cells = sorted(cells_data)
    if not cells:
        raise ValueError("cells_data must be nonempty")

    # Build shared compound universe across cells
    compound_set: set[str] = set()
    for cell in cells:
        compound_set.update(str(p) for p in cells_data[cell]["perturbations"])  # type: ignore[index]
    compounds = sorted(compound_set)
    comp_to_idx = {c: i for i, c in enumerate(compounds)}
    n_comp = len(compounds)

    # Precompute point differences
    point_diff = {"macro_f1": 0.0, "wg_bacc": 0.0, "pg_bacc": 0.0, "pg_auroc": 0.0}
    cell_pre: dict[str, dict[str, object]] = {}

    for cell in cells:
        rec = cells_data[cell]
        perts = [str(p) for p in rec["perturbations"]]  # type: ignore[index]
        genes = [str(g) for g in rec["genes"]]  # type: ignore[index]
        y = np.asarray(rec["y_true"], dtype=np.int8)
        sa = np.asarray(rec["scores_a"], dtype=np.float64)
        pa = np.asarray(rec["preds_a"], dtype=np.int8)
        sb = np.asarray(rec["scores_b"], dtype=np.float64)
        pb = np.asarray(rec["preds_b"], dtype=np.int8)

        ma = compute_binary_metrics(y, sa, pa, genes)
        mb = compute_binary_metrics(y, sb, pb, genes)
        for key in point_diff:
            point_diff[key] += float(ma[key]) - float(mb[key])

        comp_ids = np.asarray([comp_to_idx[p] for p in perts], dtype=np.int64)
        # Per-compound global confusion matrix
        conf_a = np.zeros((n_comp, 4), dtype=np.float64)
        conf_b = np.zeros((n_comp, 4), dtype=np.float64)
        for cid in range(n_comp):
            mask = comp_ids == cid
            if not np.any(mask):
                continue
            yt, ya, yb = y[mask], pa[mask], pb[mask]
            conf_a[cid] = [
                np.sum((yt == 1) & (ya == 1)),
                np.sum((yt == 0) & (ya == 1)),
                np.sum((yt == 0) & (ya == 0)),
                np.sum((yt == 1) & (ya == 0)),
            ]
            conf_b[cid] = [
                np.sum((yt == 1) & (yb == 1)),
                np.sum((yt == 0) & (yb == 1)),
                np.sum((yt == 0) & (yb == 0)),
                np.sum((yt == 1) & (yb == 0)),
            ]

        # Per-gene compact arrays for fast weighted recomputation
        by_gene: dict[str, list[int]] = defaultdict(list)
        for idx, g in enumerate(genes):
            by_gene[g].append(idx)
        gene_blocks = []
        for g in sorted(by_gene):
            idxs = np.asarray(by_gene[g], dtype=np.int64)
            yg = y[idxs]
            if np.all(yg == 0) or np.all(yg == 1):
                continue
            gene_blocks.append(
                (
                    comp_ids[idxs],
                    yg,
                    sa[idxs],
                    pa[idxs],
                    sb[idxs],
                    pb[idxs],
                )
            )

        cell_pre[cell] = {
            "conf_a": conf_a,
            "conf_b": conf_b,
            "gene_blocks": gene_blocks,
        }

    # Shared compound draws across all cell lines
    comp_draws = rng.multinomial(
        n_comp, np.full(n_comp, 1.0 / n_comp), size=n_replicates
    ).astype(np.float64)

    deltas = {key: np.zeros(n_replicates, dtype=np.float64) for key in point_diff}

    for cell in cells:
        pre = cell_pre[cell]
        boot_a = comp_draws @ pre["conf_a"]  # type: ignore[operator]
        boot_b = comp_draws @ pre["conf_b"]  # type: ignore[operator]
        deltas["macro_f1"] += _macro_f1_from_confusion(
            boot_a[:, 0], boot_a[:, 1], boot_a[:, 2], boot_a[:, 3]
        ) - _macro_f1_from_confusion(
            boot_b[:, 0], boot_b[:, 1], boot_b[:, 2], boot_b[:, 3]
        )

        # Vectorized gene-level weighted BAcc and weighted AUROC per replicate
        gene_blocks = pre["gene_blocks"]
        # Accumulators over eligible genes for each replicate
        wg_num = np.zeros(n_replicates, dtype=np.float64)
        wg_den = np.zeros(n_replicates, dtype=np.float64)
        pg_bacc_sum = np.zeros(n_replicates, dtype=np.float64)
        pg_auroc_sum = np.zeros(n_replicates, dtype=np.float64)
        pg_cnt = np.zeros(n_replicates, dtype=np.float64)

        for cids, yg, sag, pag, sbg, pbg in gene_blocks:  # type: ignore[attr-defined]
            # Multiplicity of each row in every replicate: shape (n_replicates, m)
            row_w = comp_draws[:, cids]
            pos_mask = yg == 1
            neg_mask = ~pos_mask
            n_pos = row_w[:, pos_mask].sum(axis=1)
            n_neg = row_w[:, neg_mask].sum(axis=1)
            elig = (n_pos > 0) & (n_neg > 0)
            if not np.any(elig):
                continue

            tp_a = row_w[:, pos_mask & (pag == 1)].sum(axis=1)
            tn_a = row_w[:, neg_mask & (pag == 0)].sum(axis=1)
            tp_b = row_w[:, pos_mask & (pbg == 1)].sum(axis=1)
            tn_b = row_w[:, neg_mask & (pbg == 0)].sum(axis=1)

            bacc_diff = np.zeros(n_replicates, dtype=np.float64)
            bacc_diff[elig] = 0.5 * (
                (tp_a[elig] - tp_b[elig]) / n_pos[elig]
                + (tn_a[elig] - tn_b[elig]) / n_neg[elig]
            )
            w_g = np.zeros(n_replicates, dtype=np.float64)
            w_g[elig] = (n_pos[elig] * n_neg[elig]) / (n_pos[elig] + n_neg[elig])
            wg_num += w_g * bacc_diff
            wg_den += w_g
            pg_bacc_sum += bacc_diff
            pg_cnt += elig.astype(np.float64)

            # Pairwise Mann-Whitney U matrix for exact weighted AUROC diff:
            # C_ij = 1 if s_pos_i > s_neg_j, 0.5 if equal, 0 otherwise
            sa_p, sa_n = sag[pos_mask], sag[neg_mask]
            sb_p, sb_n = sbg[pos_mask], sbg[neg_mask]
            cmp_a = (sa_p[:, None] > sa_n[None, :]).astype(np.float64) + 0.5 * (
                sa_p[:, None] == sa_n[None, :]
            )
            cmp_b = (sb_p[:, None] > sb_n[None, :]).astype(np.float64) + 0.5 * (
                sb_p[:, None] == sb_n[None, :]
            )
            cmp_diff = cmp_a - cmp_b  # shape (m_pos, m_neg)
            wp = row_w[:, pos_mask]
            wn = row_w[:, neg_mask]
            # (wp @ cmp_diff * wn).sum(axis=1) / (n_pos * n_neg)
            num_auc = np.sum((wp @ cmp_diff) * wn, axis=1)
            auc_diff = np.zeros(n_replicates, dtype=np.float64)
            auc_diff[elig] = num_auc[elig] / (n_pos[elig] * n_neg[elig])
            pg_auroc_sum += auc_diff

        deltas["wg_bacc"] += np.where(wg_den > 0, wg_num / np.maximum(wg_den, 1e-12), 0.0)
        deltas["pg_bacc"] += np.where(pg_cnt > 0, pg_bacc_sum / np.maximum(pg_cnt, 1.0), 0.0)
        deltas["pg_auroc"] += np.where(pg_cnt > 0, pg_auroc_sum / np.maximum(pg_cnt, 1.0), 0.0)

    n_cells = float(len(cells))
    summary: dict[str, dict[str, float]] = {}
    for metric, boot_arr in deltas.items():
        boot_mean = boot_arr / n_cells
        pt = point_diff[metric] / n_cells
        lo, hi = np.percentile(boot_mean, [2.5, 97.5])
        summary[metric] = {
            "delta": float(pt),
            "ci_low": float(lo),
            "ci_high": float(hi),
            "delta_pp": float(pt * 100.0),
            "ci_low_pp": float(lo * 100.0),
            "ci_high_pp": float(hi * 100.0),
        }
    return summary


def _mean_axis_pearson(a: np.ndarray, b: np.ndarray, *, axis: int) -> float:
    """Mean Pearson r along ``axis``, excluding constant vectors (Table 4)."""
    a_c = a - np.mean(a, axis=axis, keepdims=True)
    b_c = b - np.mean(b, axis=axis, keepdims=True)
    num = np.sum(a_c * b_c, axis=axis)
    den = np.sqrt(np.sum(a_c * a_c, axis=axis) * np.sum(b_c * b_c, axis=axis))
    valid = den > 1e-12
    if not np.any(valid):
        return float("nan")
    return float(np.mean(num[valid] / den[valid]))


def compute_profile_decomposition(
    observed: np.ndarray,
    predicted: np.ndarray,
    *,
    train_gene_means: np.ndarray | None = None,
) -> dict[str, float]:
    """Exact orthogonal decomposition of held-out profile MSE (Section 3.4, Eq. 3).

    Args:
        observed: Ground-truth test response matrix ``R`` of shape ``(P, G)``.
        predicted: Predicted test response matrix ``R_hat`` of shape ``(P, G)``.
        train_gene_means: Optional training gene means ``mu`` of shape ``(G,)``
            used to compute the gene-component regression slope (Table 5) and
            mean-restored diagnostic MSE. If omitted, test gene means ``m`` are
            used as the reference axis for ``slope``.

    Returns:
        Dictionary verifying ``mse == gene_level_error + unexplained_error + amplitude_error``
        alongside ``mae``, ``per_perturbation_r``, ``per_gene_r``, ``slope``, ``rho``,
        ``eta``, ``eta_over_rho``, and counterfactual mean-restored / oracle-rescaled MSEs.
    """
    obs = np.asarray(observed, dtype=np.float64)
    pred = np.asarray(predicted, dtype=np.float64)
    if obs.ndim != 2 or obs.shape != pred.shape:
        raise ValueError(f"Expected matching 2D matrices, got {obs.shape} and {pred.shape}")
    if not (np.isfinite(obs).all() and np.isfinite(pred).all()):
        raise ValueError("observed and predicted matrices must be finite")

    diff = pred - obs
    mse = float(np.mean(diff * diff))
    mae = float(np.mean(np.abs(diff)))

    m_obs = np.mean(obs, axis=0)
    m_pred = np.mean(pred, axis=0)
    delta_obs = obs - m_obs[None, :]
    delta_pred = pred - m_pred[None, :]

    gene_level_error = float(np.mean((m_pred - m_obs) ** 2))
    sigma_delta_sq = float(np.mean(delta_obs * delta_obs))
    sigma_pred_sq = float(np.mean(delta_pred * delta_pred))

    if sigma_delta_sq > 0.0 and sigma_pred_sq > 0.0:
        eta = float(np.sqrt(sigma_pred_sq / sigma_delta_sq))
        rho = float(np.mean(delta_pred * delta_obs) / np.sqrt(sigma_pred_sq * sigma_delta_sq))
    else:
        eta = 0.0
        rho = 0.0

    unexplained_error = float(sigma_delta_sq * (1.0 - rho * rho))
    amplitude_error = float(sigma_delta_sq * ((eta - rho) ** 2))
    decomp_residual = abs(mse - (gene_level_error + unexplained_error + amplitude_error))

    ref_means = m_obs if train_gene_means is None else np.asarray(train_gene_means, dtype=np.float64)
    if ref_means.shape != m_obs.shape:
        raise ValueError("train_gene_means must match gene dimension G")
    ref_centered = ref_means - np.mean(ref_means)
    ref_var = float(np.sum(ref_centered * ref_centered))
    if ref_var > 1e-12:
        slope = float(np.sum(ref_centered * (m_pred - np.mean(m_pred))) / ref_var)
    else:
        slope = float("nan")

    # Counterfactual diagnostics (Section 3.4): restore training gene means & oracle amplitude
    restored = ref_means[None, :] + delta_pred
    mse_mean_restored = float(np.mean((restored - obs) ** 2))
    if eta > 1e-12:
        oracle_scaled = ref_means[None, :] + (rho / eta) * delta_pred
        mse_mean_and_oracle_amplitude = float(np.mean((oracle_scaled - obs) ** 2))
    else:
        mse_mean_and_oracle_amplitude = float(np.mean((ref_means[None, :] - obs) ** 2))

    return {
        "mse": mse,
        "mse_x1e3": mse * 1e3,
        "mae": mae,
        "mae_x1e2": mae * 1e2,
        "gene_level_error": gene_level_error,
        "gene_level_error_x1e3": gene_level_error * 1e3,
        "amplitude_error": amplitude_error,
        "amplitude_error_x1e3": amplitude_error * 1e3,
        "unexplained_error": unexplained_error,
        "unexplained_error_x1e3": unexplained_error * 1e3,
        "decomposition_residual": decomp_residual,
        "sigma_delta_sq": sigma_delta_sq,
        "slope": slope,
        "rho": rho,
        "eta": eta,
        "eta_over_rho": (eta / rho) if abs(rho) > 1e-12 else float("nan"),
        "per_perturbation_r": _mean_axis_pearson(obs, pred, axis=1),
        "per_gene_r": _mean_axis_pearson(obs, pred, axis=0),
        "mse_mean_restored_x1e3": mse_mean_restored * 1e3,
        "mse_mean_and_oracle_amplitude_x1e3": mse_mean_and_oracle_amplitude * 1e3,
    }


def equal_cell_mean(
    per_cell: Mapping[str, Mapping[str, object]],
    keys: Sequence[str],
) -> dict[str, float]:
    """Average selected scalar metrics equally across cell lines."""
    cells = list(per_cell)
    if not cells:
        raise ValueError("per_cell mapping must be nonempty")
    return {
        key: float(np.mean([float(per_cell[c][key]) for c in cells]))
        for key in keys
        if all(key in per_cell[c] for c in cells)
    }
