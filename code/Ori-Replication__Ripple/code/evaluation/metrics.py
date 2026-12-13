"""
DEG 预测任务评估指标（v2 修正版）
=================================

核心修复（对比 v1）：
1. 规范化：全部基因名统一 `.strip().upper()` 并保序去重。
2. 交错截断（Interleaved @K）：Layer 1 与 Layer 2 共享完全一致的 up/down 交替截断策略
   (`up[0], down[0], up[1], down[1], ...`)，严格保证 `Dir-Metric@K <= Metric@K` 恒成立，
   消除旧版把所有 up 排在 down 之前导致 `Dir-F1@20 > F1@20` 的数学悖论。
3. 防跨方向冲突刷分：对同时出现在 `upregulated` 和 `downregulated` 的冲突基因 `conflicts`，
   在所有方向敏感指标中视为“方向无效”（不计入 `tp` 分子，同时在 `Dir-Precision` 分母计两次）。
4. 平滑 IDF 特异性权重：废除旧版 `1 / (freq + 1e-6)`（单个 OOV 基因权重暴涨 50,000x 的缺陷），
   改用平滑 IDF `log((1 + eps) / (freq + eps)) + 1.0`（权重平滑落在 ~[1, 9]），并新增
   抗频率坍塌黄金指标 `Dir-SWR` 与 `Dir-IDF-F1`。
5. 标准步进式 AP：修正旧版 `auprc()` 在 PR 空间插入 (0, 1) 并做梯形积分导致的系统偏差。
6. 统计显著性工具：内置 Paired Bootstrap 95% CI 与 Wilcoxon 符号秩检验。
"""

from __future__ import annotations

import math
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

PredDict = Dict[str, List[str]]
_K_LIST = [20, 50, 100]
_DEFAULT_IDF_N_DOCS = 3000


# ---------------------------------------------------------------------------
# 规范化与统一交错排序
# ---------------------------------------------------------------------------

def _dedup_norm(items: Iterable[object]) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for raw in items:
        g = str(raw).strip().upper()
        if not g or g in seen:
            continue
        seen.add(g)
        out.append(g)
    return out


def _parse_pred(pred: PredDict) -> tuple[list[str], list[str]]:
    up = _dedup_norm(pred.get("upregulated", []))
    down = _dedup_norm(pred.get("downregulated", []))
    return up, down


def _parse_gt(gt: PredDict) -> tuple[set[str], set[str]]:
    gt_up = set(_dedup_norm(gt.get("upregulated", [])))
    gt_down = set(_dedup_norm(gt.get("downregulated", []))) - gt_up
    return gt_up, gt_down


def _interleaved_items(pred_up: list[str], pred_down: list[str]) -> list[tuple[str, str]]:
    """按 up[0], down[0], up[1], down[1], ... 交替生成带方向条目（保留跨方向冲突条目以便惩罚）。"""
    out: list[tuple[str, str]] = []
    max_len = max(len(pred_up), len(pred_down))
    for i in range(max_len):
        if i < len(pred_up):
            out.append((pred_up[i], "up"))
        if i < len(pred_down):
            out.append((pred_down[i], "down"))
    return out


def _ranked_list(pred_up: list[str], pred_down: list[str]) -> list[str]:
    """按 up/down 交替顺序生成去重后的单一基因排名列表。"""
    seen: set[str] = set()
    result: list[str] = []
    for g, _ in _interleaved_items(pred_up, pred_down):
        if g not in seen:
            seen.add(g)
            result.append(g)
    return result


def _topk_directed_sets(
    pred_up: list[str],
    pred_down: list[str],
    k: Optional[int],
) -> tuple[set[str], set[str], set[str]]:
    """返回前 K 个交错槽位对应的 (up_set, down_set, conflict_set)。

    - 当 `k is None` 时，返回全量集合。
    - 当 `k` 为整数时，按交错顺序取至多 `k` 个**唯一基因**对应的方向指派，确保与 Layer 1
      `_ranked_list(pred_up, pred_down)[:k]` 覆盖完全一致的候选基因集合；若某基因在进入前 K
      的同时在两个方向均出现（冲突），记入 `conflict_set` 并在方向正确分子中剔除。
    """
    full_conflicts = set(pred_up) & set(pred_down)
    if k is None:
        return set(pred_up), set(pred_down), full_conflicts

    selected_genes = set(_ranked_list(pred_up, pred_down)[:k])
    top_up = set(pred_up) & selected_genes
    top_down = set(pred_down) & selected_genes
    return top_up, top_down, top_up & top_down


def cross_conflict_count(pred: PredDict) -> int:
    pred_up, pred_down = _parse_pred(pred)
    return len(set(pred_up) & set(pred_down))


# ---------------------------------------------------------------------------
# 层 1：标准集合检索指标（不区分方向）
# ---------------------------------------------------------------------------

def recall_at_k(pred: PredDict, gt: PredDict, k: int) -> float:
    pred_up, pred_down = _parse_pred(pred)
    gt_up, gt_down = _parse_gt(gt)
    gt_all = gt_up | gt_down
    if not gt_all:
        return float("nan")
    ranked = _ranked_list(pred_up, pred_down)[:k]
    return len(set(ranked) & gt_all) / len(gt_all)


def precision_at_k(pred: PredDict, gt: PredDict, k: int) -> float:
    pred_up, pred_down = _parse_pred(pred)
    gt_up, gt_down = _parse_gt(gt)
    gt_all = gt_up | gt_down
    ranked = _ranked_list(pred_up, pred_down)[:k]
    if not ranked:
        return 0.0
    return len(set(ranked) & gt_all) / len(ranked)


def f1_at_k(pred: PredDict, gt: PredDict, k: int) -> float:
    r = recall_at_k(pred, gt, k)
    p = precision_at_k(pred, gt, k)
    if np.isnan(r) or np.isnan(p):
        return float("nan")
    return 0.0 if (r + p) == 0 else 2.0 * p * r / (p + r)


def recall_full(pred: PredDict, gt: PredDict) -> float:
    pred_up, pred_down = _parse_pred(pred)
    gt_up, gt_down = _parse_gt(gt)
    gt_all = gt_up | gt_down
    if not gt_all:
        return float("nan")
    pred_all = set(pred_up) | set(pred_down)
    return len(pred_all & gt_all) / len(gt_all)


def precision_full(pred: PredDict, gt: PredDict) -> float:
    pred_up, pred_down = _parse_pred(pred)
    gt_up, gt_down = _parse_gt(gt)
    gt_all = gt_up | gt_down
    pred_all = set(pred_up) | set(pred_down)
    if not pred_all:
        return 0.0
    return len(pred_all & gt_all) / len(pred_all)


def f1_full(pred: PredDict, gt: PredDict) -> float:
    r = recall_full(pred, gt)
    p = precision_full(pred, gt)
    if np.isnan(r) or np.isnan(p):
        return float("nan")
    return 0.0 if (r + p) == 0 else 2.0 * p * r / (p + r)


def jaccard(pred: PredDict, gt: PredDict) -> float:
    pred_up, pred_down = _parse_pred(pred)
    gt_up, gt_down = _parse_gt(gt)
    pred_all = set(pred_up) | set(pred_down)
    gt_all = gt_up | gt_down
    if not pred_all and not gt_all:
        return 1.0
    if not pred_all or not gt_all:
        return 0.0
    return len(pred_all & gt_all) / len(pred_all | gt_all)


def average_precision(pred: PredDict, gt: PredDict) -> float:
    """标准步进式 Average Precision（基于 up/down 交错排名，无 PR 梯形插值偏误）。"""
    pred_up, pred_down = _parse_pred(pred)
    gt_up, gt_down = _parse_gt(gt)
    gt_all = gt_up | gt_down
    ranked = _ranked_list(pred_up, pred_down)
    if not gt_all or not ranked:
        return 0.0
    tp = 0
    ap_sum = 0.0
    for idx, g in enumerate(ranked, start=1):
        if g in gt_all:
            tp += 1
            ap_sum += tp / idx
    return ap_sum / len(gt_all)


def auprc(pred: PredDict, gt: PredDict) -> float:
    """兼容别名：转发至标准步进式 `average_precision`（修复旧版 PR 梯形误差）。"""
    return average_precision(pred, gt)


# ---------------------------------------------------------------------------
# 层 2：方向感知指标（严格抗双列表冲突 + 与 Layer 1 同源交错截断）
# ---------------------------------------------------------------------------

def _directed_counts(
    pred: PredDict,
    gt: PredDict,
    k: Optional[int] = None,
) -> tuple[int, int, int]:
    """返回 (tp_directed_clean, pred_directed_denom, gt_total)。

    规则：
    - 同时出现在 up 与 down 的冲突基因 `conflicts` 视为方向无效，从 `tp` 分子中剔除；
    - `pred_directed_denom = len(top_up) + len(top_down)`（冲突基因在分母计两次，明确惩罚矛盾）。
    """
    pred_up, pred_down = _parse_pred(pred)
    gt_up, gt_down = _parse_gt(gt)
    gt_total = len(gt_up) + len(gt_down)
    top_up, top_down, conflicts = _topk_directed_sets(pred_up, pred_down, k)
    clean_up = top_up - conflicts
    clean_down = top_down - conflicts
    tp = len(clean_up & gt_up) + len(clean_down & gt_down)
    denom = len(top_up) + len(top_down)
    return tp, denom, gt_total


def direction_recall_at_k(pred: PredDict, gt: PredDict, k: int) -> float:
    tp, _, gt_total = _directed_counts(pred, gt, k=k)
    if gt_total == 0:
        return float("nan")
    return tp / gt_total


def direction_precision_at_k(pred: PredDict, gt: PredDict, k: int) -> float:
    tp, denom, _ = _directed_counts(pred, gt, k=k)
    if denom == 0:
        return 0.0
    return tp / denom


def directional_f1_at_k(pred: PredDict, gt: PredDict, k: int) -> float:
    r = direction_recall_at_k(pred, gt, k)
    p = direction_precision_at_k(pred, gt, k)
    if np.isnan(r) or np.isnan(p):
        return float("nan")
    return 0.0 if (r + p) == 0 else 2.0 * p * r / (p + r)


def direction_recall_full(pred: PredDict, gt: PredDict) -> float:
    tp, _, gt_total = _directed_counts(pred, gt, k=None)
    if gt_total == 0:
        return float("nan")
    return tp / gt_total


def direction_precision_full(pred: PredDict, gt: PredDict) -> float:
    tp, denom, _ = _directed_counts(pred, gt, k=None)
    if denom == 0:
        return 0.0
    return tp / denom


def directional_f1_full(pred: PredDict, gt: PredDict) -> float:
    r = direction_recall_full(pred, gt)
    p = direction_precision_full(pred, gt)
    if np.isnan(r) or np.isnan(p):
        return float("nan")
    return 0.0 if (r + p) == 0 else 2.0 * p * r / (p + r)


def direction_accuracy(pred: PredDict, gt: PredDict) -> float:
    """在 `pred ∩ gt` 命中基因中，无矛盾且方向预测正确的比例。"""
    pred_up, pred_down = _parse_pred(pred)
    gt_up, gt_down = _parse_gt(gt)
    pred_up_s, pred_down_s = set(pred_up), set(pred_down)
    conflicts = pred_up_s & pred_down_s
    gt_all = gt_up | gt_down
    hit = (pred_up_s | pred_down_s) & gt_all
    if not hit:
        return 0.0
    correct = len((pred_up_s - conflicts) & gt_up) + len((pred_down_s - conflicts) & gt_down)
    return correct / len(hit)


def recall_up_at_k(pred: PredDict, gt: PredDict, k: int) -> float:
    pred_up, _ = _parse_pred(pred)
    gt_up, _ = _parse_gt(gt)
    if not gt_up:
        return float("nan")
    return len(set(pred_up[:k]) & gt_up) / len(gt_up)


def recall_down_at_k(pred: PredDict, gt: PredDict, k: int) -> float:
    _, pred_down = _parse_pred(pred)
    _, gt_down = _parse_gt(gt)
    if not gt_down:
        return float("nan")
    return len(set(pred_down[:k]) & gt_down) / len(gt_down)


# ---------------------------------------------------------------------------
# 层 3：平滑 IDF 特异性加权指标（抗高频基因坍塌）
# ---------------------------------------------------------------------------

def gene_idf_weight(
    gene: str,
    gene_freq: dict[str, float],
    *,
    n_ref_docs: int = _DEFAULT_IDF_N_DOCS,
) -> float:
    """平滑逆文档频率权重：freq=0.5 -> ~1.69, freq=0.05 -> ~3.99, OOV -> ~9.01。"""
    g = str(gene).strip().upper()
    eps = 1.0 / max(int(n_ref_docs), 100)
    f = min(max(float(gene_freq.get(g, 0.0)), 0.0), 1.0)
    return math.log((1.0 + eps) / (f + eps)) + 1.0


def specificity_weighted_recall(
    pred: PredDict,
    gt: PredDict,
    gene_freq: dict[str, float],
    k: Optional[int] = None,
    *,
    n_ref_docs: int = _DEFAULT_IDF_N_DOCS,
) -> float:
    """平滑 IDF 加权召回率（无方向）。"""
    pred_up, pred_down = _parse_pred(pred)
    gt_up, gt_down = _parse_gt(gt)
    gt_all = gt_up | gt_down
    if not gt_all:
        return float("nan")
    ranked = _ranked_list(pred_up, pred_down)
    if k is not None:
        ranked = ranked[:k]
    pred_set = set(ranked)
    denom = sum(gene_idf_weight(g, gene_freq, n_ref_docs=n_ref_docs) for g in gt_all)
    if denom <= 0.0:
        return float("nan")
    numer = sum(gene_idf_weight(g, gene_freq, n_ref_docs=n_ref_docs) for g in (pred_set & gt_all))
    return numer / denom


def directional_swr(
    pred: PredDict,
    gt: PredDict,
    gene_freq: dict[str, float],
    k: Optional[int] = None,
    *,
    n_ref_docs: int = _DEFAULT_IDF_N_DOCS,
) -> float:
    """方向敏感平滑 IDF 加权召回率（Dir-SWR）。"""
    pred_up, pred_down = _parse_pred(pred)
    gt_up, gt_down = _parse_gt(gt)
    gt_all = gt_up | gt_down
    if not gt_all:
        return float("nan")
    top_up, top_down, conflicts = _topk_directed_sets(pred_up, pred_down, k)
    clean_hits = ((top_up - conflicts) & gt_up) | ((top_down - conflicts) & gt_down)
    denom = sum(gene_idf_weight(g, gene_freq, n_ref_docs=n_ref_docs) for g in gt_all)
    if denom <= 0.0:
        return float("nan")
    numer = sum(gene_idf_weight(g, gene_freq, n_ref_docs=n_ref_docs) for g in clean_hits)
    return numer / denom


def directional_idf_f1(
    pred: PredDict,
    gt: PredDict,
    gene_freq: dict[str, float],
    k: Optional[int] = None,
    *,
    n_ref_docs: int = _DEFAULT_IDF_N_DOCS,
) -> float:
    """方向敏感平滑 IDF 加权 F1（Dir-IDF-F1）：精准抑制高频核糖体偷懒刷分。"""
    pred_up, pred_down = _parse_pred(pred)
    gt_up, gt_down = _parse_gt(gt)
    gt_all = gt_up | gt_down
    if not gt_all:
        return float("nan")
    top_up, top_down, conflicts = _topk_directed_sets(pred_up, pred_down, k)
    if not top_up and not top_down:
        return 0.0
    clean_hits = ((top_up - conflicts) & gt_up) | ((top_down - conflicts) & gt_down)
    tp_w = sum(gene_idf_weight(g, gene_freq, n_ref_docs=n_ref_docs) for g in clean_hits)
    gt_w = sum(gene_idf_weight(g, gene_freq, n_ref_docs=n_ref_docs) for g in gt_all)
    pred_w = (
        sum(gene_idf_weight(g, gene_freq, n_ref_docs=n_ref_docs) for g in top_up)
        + sum(gene_idf_weight(g, gene_freq, n_ref_docs=n_ref_docs) for g in top_down)
    )
    if gt_w <= 0.0 or pred_w <= 0.0 or tp_w <= 0.0:
        return 0.0
    rec = tp_w / gt_w
    prec = tp_w / pred_w
    return 2.0 * prec * rec / (prec + rec)


def frequency_bias(
    pred: PredDict,
    gt: PredDict,
    gene_freq: dict[str, float],
) -> float:
    pred_up, pred_down = _parse_pred(pred)
    gt_up, gt_down = _parse_gt(gt)
    gt_all = gt_up | gt_down
    pred_all = set(pred_up) | set(pred_down)
    hits = pred_all & gt_all
    if not hits:
        return 0.0
    return float(np.mean([gene_freq.get(g, 0.0) for g in hits]))


def hgnc_valid_rate(pred: PredDict, hgnc_upper: frozenset[str]) -> float:
    pred_up, pred_down = _parse_pred(pred)
    pred_all = set(pred_up) | set(pred_down)
    if not pred_all or not hgnc_upper:
        return float("nan")
    return len(pred_all & hgnc_upper) / len(pred_all)


# ---------------------------------------------------------------------------
# 预算截断辅助（改为交错截断，不再泄露 up/down 比例）
# ---------------------------------------------------------------------------

def merged_pred_size(pred: PredDict) -> int:
    pred_up, pred_down = _parse_pred(pred)
    return len(_ranked_list(pred_up, pred_down))


def truncate_pred_merged_budget(pred: PredDict, budget: int) -> PredDict:
    """按 up/down 交错去重顺序保留前 `budget` 个唯一基因并还原双列表。"""
    if budget <= 0:
        return {"upregulated": [], "downregulated": []}
    pred_up, pred_down = _parse_pred(pred)
    seen: set[str] = set()
    new_u: list[str] = []
    new_d: list[str] = []
    for g, d in _interleaved_items(pred_up, pred_down):
        if g in seen:
            continue
        seen.add(g)
        if d == "up":
            new_u.append(g)
        else:
            new_d.append(g)
        if len(seen) >= budget:
            break
    return {"upregulated": new_u, "downregulated": new_d}


def matched_merged_budget(pred_a: PredDict, pred_b: PredDict) -> int:
    return min(merged_pred_size(pred_a), merged_pred_size(pred_b))


# ---------------------------------------------------------------------------
# 批量计算与统计显著性检验
# ---------------------------------------------------------------------------

def compute_sample_metrics(
    pred: PredDict,
    gt: PredDict,
    gene_freq: Optional[dict[str, float]] = None,
    *,
    hgnc_upper: Optional[frozenset[str]] = None,
    n_ref_docs: int = _DEFAULT_IDF_N_DOCS,
) -> dict[str, float]:
    metrics: dict[str, float] = {}

    # --- 层 1 ---
    for k in _K_LIST:
        metrics[f"Recall@{k}"] = recall_at_k(pred, gt, k)
        metrics[f"Precision@{k}"] = precision_at_k(pred, gt, k)
        metrics[f"F1@{k}"] = f1_at_k(pred, gt, k)
    metrics["Recall-Full"] = recall_full(pred, gt)
    metrics["Precision-Full"] = precision_full(pred, gt)
    metrics["F1-Full"] = f1_full(pred, gt)
    metrics["AP"] = average_precision(pred, gt)
    metrics["AUPRC"] = metrics["AP"]
    metrics["Jaccard"] = jaccard(pred, gt)
    metrics["PredSize"] = float(merged_pred_size(pred))
    metrics["CrossConflict"] = float(cross_conflict_count(pred))

    # --- 层 2 ---
    for k in _K_LIST:
        metrics[f"Dir-Recall@{k}"] = direction_recall_at_k(pred, gt, k)
        metrics[f"Dir-Precision@{k}"] = direction_precision_at_k(pred, gt, k)
        metrics[f"Dir-F1@{k}"] = directional_f1_at_k(pred, gt, k)
        metrics[f"Recall_up@{k}"] = recall_up_at_k(pred, gt, k)
        metrics[f"Recall_down@{k}"] = recall_down_at_k(pred, gt, k)
    metrics["Dir-Recall-Full"] = direction_recall_full(pred, gt)
    metrics["Dir-Precision-Full"] = direction_precision_full(pred, gt)
    metrics["Dir-F1-Full"] = directional_f1_full(pred, gt)
    metrics["Dir-Accuracy"] = direction_accuracy(pred, gt)

    # --- 层 3 ---
    if gene_freq is not None:
        metrics["SWR"] = specificity_weighted_recall(pred, gt, gene_freq, n_ref_docs=n_ref_docs)
        metrics["Dir-SWR"] = directional_swr(pred, gt, gene_freq, n_ref_docs=n_ref_docs)
        metrics["Dir-IDF-F1"] = directional_idf_f1(pred, gt, gene_freq, n_ref_docs=n_ref_docs)
        for k in _K_LIST:
            metrics[f"SWR@{k}"] = specificity_weighted_recall(pred, gt, gene_freq, k=k, n_ref_docs=n_ref_docs)
            metrics[f"Dir-IDF-F1@{k}"] = directional_idf_f1(pred, gt, gene_freq, k=k, n_ref_docs=n_ref_docs)
        metrics["Freq-Bias"] = frequency_bias(pred, gt, gene_freq)

    if hgnc_upper:
        metrics["HGNCRate"] = hgnc_valid_rate(pred, hgnc_upper)

    return metrics


def compute_corpus_metrics(
    preds: Sequence[PredDict],
    gts: Sequence[PredDict],
    gene_freq: Optional[dict[str, float]] = None,
    meta: Optional[Sequence[dict]] = None,
    *,
    hgnc_upper: Optional[frozenset[str]] = None,
    n_ref_docs: int = _DEFAULT_IDF_N_DOCS,
) -> pd.DataFrame:
    rows: list[dict] = []
    for i, (pred, gt) in enumerate(zip(preds, gts)):
        row = compute_sample_metrics(
            pred, gt, gene_freq, hgnc_upper=hgnc_upper, n_ref_docs=n_ref_docs
        )
        if meta is not None and i < len(meta):
            row.update(meta[i])
        rows.append(row)

    df = pd.DataFrame(rows)
    numeric_cols = df.select_dtypes(include="number").columns
    mean_row = df[numeric_cols].mean(numeric_only=True).to_dict()
    if meta is not None and meta:
        for key in meta[0].keys():
            if key not in numeric_cols:
                mean_row[key] = "__mean__"
    mean_df = pd.DataFrame([mean_row])
    return pd.concat([df, mean_df], ignore_index=True)


def build_gene_freq(
    train_gts: Sequence[PredDict],
    *,
    dedup_keys: Optional[Sequence[Tuple[str, str]]] = None,
) -> dict[str, float]:
    """从训练集真值列表构建大写规范化基因频率字典；若提供 `dedup_keys` 则先按 `(cell_line, gene_target)` 去重。"""
    items: list[PredDict] = []
    if dedup_keys is not None:
        seen_keys: set[Tuple[str, str]] = set()
        for key, gt in zip(dedup_keys, train_gts):
            norm_key = (str(key[0]).strip().upper(), str(key[1]).strip().upper())
            if norm_key in seen_keys:
                continue
            seen_keys.add(norm_key)
            items.append(gt)
    else:
        items = list(train_gts)

    n = len(items)
    if n == 0:
        return {}
    counts: dict[str, int] = {}
    for gt in items:
        gt_up, gt_down = _parse_gt(gt)
        for g in (gt_up | gt_down):
            counts[g] = counts.get(g, 0) + 1
    return {g: c / n for g, c in counts.items()}


def paired_bootstrap_ci(
    scores_a: Sequence[float],
    scores_b: Optional[Sequence[float]] = None,
    *,
    n_resamples: int = 2000,
    alpha: float = 0.05,
    seed: int = 42,
) -> dict[str, float]:
    """计算单模型均值或两模型配对差值 (A - B) 的 Bootstrap 置信区间。"""
    a = np.asarray(scores_a, dtype=float)
    if scores_b is not None:
        b = np.asarray(scores_b, dtype=float)
        mask = (~np.isnan(a)) & (~np.isnan(b))
        vals = a[mask] - b[mask]
    else:
        vals = a[~np.isnan(a)]
    n = len(vals)
    if n == 0:
        return {"mean": float("nan"), "ci_low": float("nan"), "ci_high": float("nan"), "n": 0}
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_resamples, n))
    boot_means = vals[idx].mean(axis=1)
    return {
        "mean": float(vals.mean()),
        "ci_low": float(np.quantile(boot_means, alpha / 2.0)),
        "ci_high": float(np.quantile(boot_means, 1.0 - alpha / 2.0)),
        "n": int(n),
    }


def paired_wilcoxon_test(
    scores_a: Sequence[float],
    scores_b: Sequence[float],
) -> dict[str, float]:
    """双侧配对 Wilcoxon 符号秩检验（A vs B）。"""
    from scipy.stats import wilcoxon

    a = np.asarray(scores_a, dtype=float)
    b = np.asarray(scores_b, dtype=float)
    mask = (~np.isnan(a)) & (~np.isnan(b))
    diff = a[mask] - b[mask]
    if len(diff) == 0 or np.allclose(diff, 0.0):
        return {"statistic": 0.0, "p_value": 1.0, "n": int(len(diff))}
    stat, pval = wilcoxon(diff, alternative="two-sided", zero_method="wilcox")
    return {"statistic": float(stat), "p_value": float(pval), "n": int(len(diff))}


def format_metrics_table(
    df: pd.DataFrame,
    key_metrics: Optional[list[str]] = None,
) -> pd.DataFrame:
    if key_metrics is not None:
        cols = [c for c in key_metrics if c in df.columns]
    else:
        cols = df.select_dtypes(include="number").columns.tolist()
    return df[cols].round(4)
