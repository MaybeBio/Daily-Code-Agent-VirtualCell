"""Unified Specificity-Aware & Direction-Balanced Reward v5 for MechCell RL (verl).

Upgrades reward_v3.py to directly address the four empirically diagnosed gaps vs GPT-6.2-Astra
while preserving strict `<think>...</think>` + JSON schema and high CoT-JSON consistency:
  1. Explicit Perturbation-Specific Reward (`spec_dir_f1`, freq < 0.10) to prevent RL collapse
     onto ubiquitous cell-cycle/stress hubs (S100A6, CENPF, MCM3/5/7).
  2. Explicit Upregulated-Direction IDF-F1 Bonus (`up_idf_f1`) to lift upregulated pathway GO ORA
     (ATF4/ISR, UPR, NRF2, SREBF2, NFE2L1, TFEB, nuclear receptors) alongside downregulated axes.
  3. Rank-Aware `dir_ndcg_at20` replacing raw unweighted `prec_at20` so strongest true DEGs rank first.
  4. Gentle anti-hub `freq_bias` ceiling and list-conciseness hinge (keeping lists in the 22-34
     precision-recall sweet spot) plus raised CoT-JSON grounding floor (0.80).
"""

from __future__ import annotations

from functools import lru_cache
import json
import math
import os
from pathlib import Path
import re
import sys
from typing import Any

ROOT_DIR = Path(__file__).resolve().parents[1]
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from evaluation.metrics import (  # noqa: E402
    direction_accuracy,
    direction_precision_at_k,
    directional_f1_at_k,
    directional_f1_full,
    directional_idf_f1,
    frequency_bias,
    hgnc_valid_rate,
)
from src.hgnc import load_hgnc_upper_symbols  # noqa: E402
from src.parsing import parse_deg_output  # noqa: E402

_GENE_FREQ_DEFAULT = ROOT_DIR / "data/metadata/v3_gene_freq_clean.json"
_DRUG_FREQ_DEFAULT = ROOT_DIR / "data/metadata/v3_drug_gene_freq_clean.json"
_GENE_TOKEN_RE = re.compile(r"\b[A-Z][A-Z0-9-]{1,14}\b")


@lru_cache(maxsize=8)
def _load_gene_freq(freq_path_str: str) -> tuple[dict[str, float], int]:
    path = Path(freq_path_str)
    if not path.exists():
        return {}, 3000
    data = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(data, dict) and "gene_freq" in data:
        return dict(data["gene_freq"]), int(data.get("n_unique_perturbations", 3000))
    if isinstance(data, dict):
        return {str(k).upper(): float(v) for k, v in data.items()}, 3000
    return {}, 3000


def _compute_cot_grounding(solution_str: str, pred_genes: set[str], hgnc_upper: frozenset[str]) -> float:
    if not pred_genes or "</think>" not in solution_str:
        return 0.0
    before = solution_str.split("</think>", 1)[0]
    if "<think>" in before:
        before = before.split("<think>", 1)[1]
    think_genes = set(_GENE_TOKEN_RE.findall(before.upper())) & hgnc_upper
    return len(pred_genes & think_genes) / len(pred_genes)


def _idf_weight(g: str, gene_freq: dict[str, float]) -> float:
    return 1.0 / math.log2(2.0 + 50.0 * float(gene_freq.get(g, 0.0)))


def _compute_spec_dir_f1(
    pred_up: list[str],
    pred_dn: list[str],
    gt_up: list[str],
    gt_dn: list[str],
    gene_freq: dict[str, float],
    max_freq: float = 0.10,
) -> float:
    pu = {g for g in pred_up if float(gene_freq.get(g, 0.0)) < max_freq}
    pd = {g for g in pred_dn if float(gene_freq.get(g, 0.0)) < max_freq}
    gu = {g for g in gt_up if float(gene_freq.get(g, 0.0)) < max_freq}
    gd = {g for g in gt_dn if float(gene_freq.get(g, 0.0)) < max_freq}
    denom = len(pu) + len(pd) + len(gu) + len(gd)
    if denom == 0:
        return 0.0
    hits = len(pu & gu) + len(pd & gd)
    return 2.0 * hits / denom


def _compute_single_dir_idf_f1(
    pred_list: list[str],
    gt_list: list[str],
    gene_freq: dict[str, float],
) -> float:
    ps, gs = set(pred_list), set(gt_list)
    if not ps and not gs:
        return 0.0
    den = sum(_idf_weight(g, gene_freq) for g in ps) + sum(_idf_weight(g, gene_freq) for g in gs)
    if den <= 1e-9:
        return 0.0
    num = sum(_idf_weight(g, gene_freq) for g in (ps & gs))
    return 2.0 * num / den


def _compute_dir_ndcg_at_k(
    pred_up: list[str],
    pred_dn: list[str],
    gt_up: list[str],
    gt_dn: list[str],
    k: int = 20,
) -> float:
    gt_u_rank = {g: i for i, g in enumerate(gt_up)}
    gt_d_rank = {g: i for i, g in enumerate(gt_dn)}
    # Interleaved top-k predictions
    inter: list[tuple[str, str]] = []
    for i in range(max(len(pred_up), len(pred_dn))):
        if i < len(pred_up):
            inter.append(("up", pred_up[i]))
        if i < len(pred_dn):
            inter.append(("dn", pred_dn[i]))
        if len(inter) >= k:
            break
    top_k = inter[:k]
    dcg = 0.0
    for pos, (d, g) in enumerate(top_k):
        r = gt_u_rank.get(g) if d == "up" else gt_d_rank.get(g)
        if r is not None:
            rel = 1.0 / math.log2(2.0 + r)
            dcg += rel / math.log2(2.0 + pos)

    # Ideal interleaved relevance
    ideal_rels = sorted(
        [1.0 / math.log2(2.0 + i) for i in range(len(gt_up))]
        + [1.0 / math.log2(2.0 + i) for i in range(len(gt_dn))],
        reverse=True,
    )[:k]
    idcg = sum(rel / math.log2(2.0 + pos) for pos, rel in enumerate(ideal_rels))
    return (dcg / idcg) if idcg > 1e-9 else 0.0


def compute_score(
    data_source: str,
    solution_str: str,
    ground_truth: str,
    extra_info: dict[str, Any] | None = None,
    *,
    require_think_close: bool = True,
    format_fail_penalty: float = -0.20,
    w_dir_idf_f1: float = 1.35,
    w_spec_f1: float = 0.90,
    w_up_idf_f1: float = 0.35,
    w_dir_f1: float = 0.30,
    w_ndcg_at20: float = 0.35,
    drug_scale: float = 3.0,
    w_non_hgnc: float = 0.30,
    w_cross_conflict: float = 0.40,
    w_intra_dup: float = 0.20,
    w_self_target: float = 0.10,
    w_think_fence: float = 0.10,
    cot_grounding_floor: float = 0.80,
    w_cot_ungrounded: float = 0.08,
    w_freq_bias_hinge: float = 0.15,
    w_len_hinge: float = 0.004,
    len_ceiling: int = 36,
) -> dict[str, float]:
    extra = extra_info or {}
    ds_low = str(data_source or "").lower()
    is_drug = ("drug" in ds_low) or ("tahoe" in ds_low) or (str(extra.get("modality", "")).lower() == "drug_small_molecule")
    gene_target = "" if is_drug else str(extra.get("gene_target", "")).strip().upper()

    freq_path = (
        os.environ.get("DEG_V3_DRUG_FREQ_FILE", str(_DRUG_FREQ_DEFAULT))
        if is_drug
        else os.environ.get("DEG_V2_GENE_FREQ_FILE", str(_GENE_FREQ_DEFAULT))
    )
    gene_freq, n_ref_docs = _load_gene_freq(freq_path)
    hgnc_upper = load_hgnc_upper_symbols()

    gt = parse_deg_output(ground_truth, strip_think=False, normalize_upper=True).to_pred_dict()
    parsed = parse_deg_output(
        solution_str,
        require_think_close=require_think_close,
        strip_think=True,
        normalize_upper=True,
    )

    if not parsed.parse_ok:
        return {
            "score": float(format_fail_penalty),
            "parse_ok": 0.0,
            "pred_size": 0.0,
            "dir_f1": 0.0,
            "dir_idf_f1": 0.0,
            "spec_dir_f1": 0.0,
            "up_idf_f1": 0.0,
            "dir_ndcg_at20": 0.0,
            "dir_prec_at20": 0.0,
            "dir_acc": 0.0,
            "hgnc_rate": 0.0,
            "freq_bias": 0.0,
            "cot_grounding": 0.0,
        }

    pred = parsed.to_pred_dict()
    pred_up, pred_dn = pred["upregulated"], pred["downregulated"]
    gt_up, gt_dn = gt["upregulated"], gt["downregulated"]
    pred_genes = set(pred_up) | set(pred_dn)
    pred_n = len(pred_genes)
    raw_total_n = max(parsed.raw_up_count + parsed.raw_down_count, 1)

    dir_f1 = float(directional_f1_full(pred, gt) or 0.0)
    dir_prec_20 = float(direction_precision_at_k(pred, gt, 20) or 0.0)
    dir_acc = float(direction_accuracy(pred, gt) or 0.0)
    dir_ndcg_20 = _compute_dir_ndcg_at_k(pred_up, pred_dn, gt_up, gt_dn, k=20)

    if gene_freq:
        dir_idf = float(directional_idf_f1(pred, gt, gene_freq, n_ref_docs=n_ref_docs) or 0.0)
        spec_f1 = _compute_spec_dir_f1(pred_up, pred_dn, gt_up, gt_dn, gene_freq, max_freq=0.10)
        up_idf = _compute_single_dir_idf_f1(pred_up, gt_up, gene_freq)
        fb = float(frequency_bias(pred, gt, gene_freq) or 0.0)
    else:
        dir_idf = spec_f1 = up_idf = dir_f1
        fb = 0.0

    hgnc_r = float(hgnc_valid_rate(pred, hgnc_upper)) if (pred_n > 0 and hgnc_upper) else (1.0 if pred_n == 0 else 0.0)
    non_hgnc_ratio = 1.0 - hgnc_r
    cot_g = _compute_cot_grounding(solution_str, pred_genes, hgnc_upper) if (pred_n > 0 and hgnc_upper) else 0.0
    cot_gap = max(0.0, cot_grounding_floor - cot_g) if pred_n > 0 else 0.0

    # Gentle anti-hub frequency-bias ceiling and conciseness hinge
    fb_ceiling = 0.16 if is_drug else 0.18
    fb_excess = max(0.0, fb - fb_ceiling)
    len_excess = max(0, pred_n - len_ceiling)

    core_bio = (
        (w_dir_idf_f1 * dir_idf)
        + (w_spec_f1 * spec_f1)
        + (w_up_idf_f1 * up_idf)
        + (w_dir_f1 * dir_f1)
    )
    if is_drug:
        bio_score = (drug_scale * core_bio) + (w_ndcg_at20 * dir_ndcg_20)
    else:
        bio_score = core_bio + (w_ndcg_at20 * dir_ndcg_20)

    penalties = (
        (w_non_hgnc * non_hgnc_ratio)
        + (w_cross_conflict * (len(parsed.cross_conflicts) / max(pred_n, 1)))
        + (w_intra_dup * (parsed.intra_duplicates / raw_total_n))
        + (w_self_target * (1.0 if (gene_target and gene_target in pred_genes) else 0.0))
        + (w_think_fence * (1.0 if parsed.think_has_fence else 0.0))
        + (w_cot_ungrounded * cot_gap)
        + (w_freq_bias_hinge * fb_excess)
        + (w_len_hinge * len_excess)
    )

    return {
        "score": float(bio_score - penalties),
        "parse_ok": 1.0,
        "pred_size": float(pred_n),
        "dir_f1": dir_f1,
        "dir_idf_f1": dir_idf,
        "spec_dir_f1": spec_f1,
        "up_idf_f1": up_idf,
        "dir_ndcg_at20": dir_ndcg_20,
        "dir_prec_at20": dir_prec_20,
        "dir_acc": dir_acc,
        "hgnc_rate": hgnc_r,
        "freq_bias": fb,
        "cot_grounding": cot_g,
    }
