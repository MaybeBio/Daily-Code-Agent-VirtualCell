"""Publication-Grade Full-Census (N = 3,045) Statistical Evaluator for MechCell-9B v5.

Evaluates ALL non-LLM baselines, v4 open-weight LLM ladder, v5 MechCell-9B ladder
(Stage-2 SFT, RL step 40, RL step 60), v3 4B aligned references, closed-source
GPT-6.2-Astra aligned references, and multi-seed/greedy decoding stability runs
across all 6 Full-Census tracks (N = 3,045 perturbations, 12 cell lines, 2 modalities).

Includes Up/Down directional breakdown (up_idf_f1, dn_idf_f1, up_prec, dn_prec,
up_size, dn_size) in addition to all v4 publication metrics.
"""

from __future__ import annotations

import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.hgnc import load_hgnc_upper_symbols

CENSUS_DIR = ROOT / "data/benchmark"
PROC_V3 = ROOT / "data/metadata"
FULL_V4 = ROOT / "evaluation/results/full_census_v4"
FULL_V5 = ROOT / "evaluation/results/full_census_v5"
V3_RES = ROOT / "evaluation/results/v3_denoised_leaderboard"
OUT_DIR = FULL_V5 / "analysis"

SUITES = [
    ("val_hct116_120", "gene", PROC_V3 / "v3_gene_freq_clean.json"),
    ("test_hct116_160", "gene", PROC_V3 / "v3_gene_freq_clean.json"),
    ("ood_rpe1_full_903", "gene", PROC_V3 / "v3_gene_freq_clean.json"),
    ("ood_jurkat_full_878", "gene", PROC_V3 / "v3_gene_freq_clean.json"),
    ("drug_unseen_full_400", "drug", PROC_V3 / "v3_drug_gene_freq_clean.json"),
    ("drug_ood_cl_full_584", "drug", PROC_V3 / "v3_drug_gene_freq_clean.json"),
]

V3_SUITE_MAP = {
    "val_hct116_120": "val_hct116_120",
    "test_hct116_160": "test_hct116_160",
    "ood_rpe1_full_903": "ood_rpe1_120",
    "ood_jurkat_full_878": "ood_jurkat_120",
    "drug_unseen_full_400": "drug_unseen_150",
    "drug_ood_cl_full_584": "drug_ood_cl_150",
}

GPT_SUITES = {
    "val_hct116_120": V3_RES / "gpt62_val_hct116_120/predictions.jsonl",
    "test_hct116_160": V3_RES / "gpt62_test_hct116_160/predictions.jsonl",
    "ood_rpe1_full_903": V3_RES / "gpt62_ood_rpe1_60/predictions.jsonl",
    "drug_unseen_full_400": V3_RES / "gpt62_drug_unseen_60/predictions.jsonl",
}


def load_jsonl(p: Path) -> list[dict[str, Any]]:
    return [json.loads(l) for l in p.read_text(encoding="utf-8").splitlines() if l.strip()]


def load_freq(p: Path) -> tuple[dict[str, float], int]:
    d = json.loads(p.read_text(encoding="utf-8"))
    return d["gene_freq"], int(d.get("n_unique_perturbations", 1000))


def parse_pred_json(raw: str) -> tuple[bool, list[str], list[str], str]:
    if not raw:
        return False, [], [], ""
    think_text = ""
    after = raw
    if "</think>" in raw:
        parts = raw.split("</think>", 1)
        think_text = parts[0].replace("<think>", "").strip()
        after = parts[1]
    candidates = re.findall(r"```(?:json)?\s*(\{[\s\S]*?\})\s*```", after, flags=re.IGNORECASE)
    if not candidates:
        m = re.search(r"\{[\s\S]*\}", after)
        if m:
            candidates = [m.group(0)]
    if not candidates:
        m = re.search(r"\{[\s\S]*\}", raw)
        if m:
            candidates = [m.group(0)]

    for cand in reversed(candidates):
        try:
            obj = json.loads(cand)
            if isinstance(obj, dict) and ("upregulated" in obj or "downregulated" in obj):
                raw_up = obj.get("upregulated") or []
                raw_dn = obj.get("downregulated") or []
                if not isinstance(raw_up, list) or not isinstance(raw_dn, list):
                    continue
                up: list[str] = []
                dn: list[str] = []
                seen: set[str] = set()
                for g in raw_up:
                    if isinstance(g, str):
                        gu = g.strip().upper()
                        if gu and gu not in seen:
                            seen.add(gu)
                            up.append(gu)
                for g in raw_dn:
                    if isinstance(g, str):
                        gu = g.strip().upper()
                        if gu and gu not in seen:
                            seen.add(gu)
                            dn.append(gu)
                return True, up, dn, think_text
        except Exception:
            continue
    return False, [], [], think_text


def interleave_top_k(up: list[str], dn: list[str], k: int = 20) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    i = 0
    while len(out) < k and (i < len(up) or i < len(dn)):
        if i < len(up):
            out.append((up[i], "up"))
        if len(out) < k and i < len(dn):
            out.append((dn[i], "down"))
        i += 1
    return out[:k]


def score_single(
    gt_up_list: list[str],
    gt_dn_list: list[str],
    raw: str,
    gene_freq: dict[str, float],
    hgnc: set[str],
    precomputed_cot: float | None = None,
) -> dict[str, Any]:
    ok, pu_list, pd_list, think = parse_pred_json(raw)
    pu_set = set(pu_list)
    pd_set = set(pd_list)
    gu_set = set(gt_up_list)
    gd_set = set(gt_dn_list)

    pred_all = pu_set | pd_set
    gt_all = gu_set | gd_set
    pred_size = len(pred_all)
    gt_size = len(gt_all)

    hgnc_rate = (sum(1 for g in pred_all if g in hgnc) / pred_size) if pred_size > 0 else 0.0

    tp_up = pu_set & gu_set
    tp_dn = pd_set & gd_set
    tp = len(tp_up) + len(tp_dn)
    opp = len((pu_set & gd_set) | (pd_set & gu_set))
    dir_f1 = (2.0 * tp / (pred_size + gt_size)) if (pred_size + gt_size) > 0 else 0.0
    prec = (tp / pred_size) if pred_size > 0 else 0.0
    dir_acc = (tp / (tp + opp)) if (tp + opp) > 0 else np.nan

    def idf_w(g: str) -> float:
        return 1.0 / math.log2(2.0 + 50.0 * gene_freq.get(g, 0.0))

    w_tp_up = sum(idf_w(g) for g in tp_up)
    w_tp_dn = sum(idf_w(g) for g in tp_dn)
    w_pu = sum(idf_w(g) for g in pu_set)
    w_pd = sum(idf_w(g) for g in pd_set)
    w_gu = sum(idf_w(g) for g in gu_set)
    w_gd = sum(idf_w(g) for g in gd_set)

    w_tp = w_tp_up + w_tp_dn
    w_pred = w_pu + w_pd
    w_gt = w_gu + w_gd
    dir_idf_f1 = (2.0 * w_tp / (w_pred + w_gt)) if (w_pred + w_gt) > 0 else 0.0
    up_idf_f1 = (2.0 * w_tp_up / (w_pu + w_gu)) if (w_pu + w_gu) > 0 else 0.0
    dn_idf_f1 = (2.0 * w_tp_dn / (w_pd + w_gd)) if (w_pd + w_gd) > 0 else 0.0
    up_prec = (len(tp_up) / len(pu_set)) if pu_set else 0.0
    dn_prec = (len(tp_dn) / len(pd_set)) if pd_set else 0.0

    pu_spec = {g for g in pu_set if gene_freq.get(g, 0.0) < 0.10}
    pd_spec = {g for g in pd_set if gene_freq.get(g, 0.0) < 0.10}
    gu_spec = {g for g in gu_set if gene_freq.get(g, 0.0) < 0.10}
    gd_spec = {g for g in gd_set if gene_freq.get(g, 0.0) < 0.10}
    tp_spec = len(pu_spec & gu_spec) + len(pd_spec & gd_spec)
    p_spec_sz = len(pu_spec) + len(pd_spec)
    g_spec_sz = len(gu_spec) + len(gd_spec)
    spec_dir_f1 = (2.0 * tp_spec / (p_spec_sz + g_spec_sz)) if (p_spec_sz + g_spec_sz) > 0 else 0.0
    spec_prec = (tp_spec / p_spec_sz) if p_spec_sz > 0 else 0.0

    freq_bias = (sum(gene_freq.get(g, 0.0) for g in pred_all) / pred_size) if pred_size > 0 else 0.0

    top20 = interleave_top_k(pu_list, pd_list, k=20)
    tp20 = sum(1 for g, d in top20 if (d == "up" and g in gu_set) or (d == "down" and g in gd_set))
    prec20 = (tp20 / len(top20)) if top20 else 0.0
    f1_20 = (2.0 * tp20 / (len(top20) + gt_size)) if (len(top20) + gt_size) > 0 else 0.0

    gt_rel_up = {g: 1.0 / math.log2(2.0 + r) for r, g in enumerate(gt_up_list)}
    gt_rel_dn = {g: 1.0 / math.log2(2.0 + r) for r, g in enumerate(gt_dn_list)}
    dcg = 0.0
    hits_so_far = 0
    ap_sum = 0.0
    for idx, (g, d) in enumerate(top20):
        rel = gt_rel_up.get(g, 0.0) if d == "up" else gt_rel_dn.get(g, 0.0)
        if rel > 0.0:
            dcg += rel / math.log2(2.0 + idx)
            hits_so_far += 1
            ap_sum += hits_so_far / (idx + 1.0)
    all_gt_rels = sorted(list(gt_rel_up.values()) + list(gt_rel_dn.values()), reverse=True)[:20]
    idcg = sum(rel / math.log2(2.0 + idx) for idx, rel in enumerate(all_gt_rels))
    ndcg20 = (dcg / idcg) if idcg > 0 else 0.0
    ap20 = (ap_sum / min(20, gt_size)) if gt_size > 0 else 0.0

    cot_grounding = np.nan
    if precomputed_cot is not None:
        cot_grounding = float(precomputed_cot)
    elif think and pred_size > 0:
        think_u = think.upper()
        think_tokens = set(re.findall(r"[A-Z0-9][A-Z0-9\-]*", think_u))
        grounded = sum(1 for g in pred_all if g in think_tokens)
        cot_grounding = grounded / pred_size

    return {
        "parse_ok": 1.0 if ok else 0.0,
        "pred_size": float(pred_size),
        "up_size": float(len(pu_set)),
        "dn_size": float(len(pd_set)),
        "hgnc_rate": float(hgnc_rate),
        "dir_f1": float(dir_f1),
        "dir_idf_f1": float(dir_idf_f1),
        "up_idf_f1": float(up_idf_f1),
        "dn_idf_f1": float(dn_idf_f1),
        "up_prec": float(up_prec),
        "dn_prec": float(dn_prec),
        "spec_dir_f1": float(spec_dir_f1),
        "spec_prec": float(spec_prec),
        "dir_f1_at20": float(f1_20),
        "precision": float(prec),
        "precision_at20": float(prec20),
        "dir_ndcg_at20": float(ndcg20),
        "dir_ap_at20": float(ap20),
        "dir_acc": float(dir_acc) if not np.isnan(dir_acc) else None,
        "freq_bias": float(freq_bias),
        "cot_grounding": float(cot_grounding) if not np.isnan(cot_grounding) else None,
        "_pred_set": sorted(pred_all),
    }


def compute_suite_diversity(items: list[dict[str, Any]], max_pairs: int = 2000, seed: int = 42) -> tuple[float, int]:
    sets = [set(x.get("_pred_set") or []) for x in items if x.get("_pred_set")]
    if not sets:
        return 0.0, 0
    uniq = len(set().union(*sets))
    n = len(sets)
    if n < 2:
        return 0.0, uniq
    rng = np.random.default_rng(seed)
    j_vals = []
    if n * (n - 1) // 2 <= max_pairs:
        for i in range(n):
            si = sets[i]
            for j in range(i + 1, n):
                sj = sets[j]
                u = len(si | sj)
                j_vals.append(len(si & sj) / u if u else 0.0)
    else:
        for _ in range(max_pairs):
            i, j = rng.integers(0, n, size=2)
            if i == j:
                continue
            si, sj = sets[i], sets[j]
            u = len(si | sj)
            j_vals.append(len(si & sj) / u if u else 0.0)
    return round(float(1.0 - np.mean(j_vals)), 4), int(uniq)


def aggregate_scores(items: list[dict[str, Any]]) -> dict[str, Any]:
    if not items:
        return {"n": 0}
    keys = [
        "parse_ok", "pred_size", "up_size", "dn_size", "hgnc_rate",
        "dir_f1", "dir_idf_f1", "up_idf_f1", "dn_idf_f1", "up_prec", "dn_prec",
        "spec_dir_f1", "spec_prec",
        "dir_f1_at20", "precision", "precision_at20", "dir_ndcg_at20",
        "dir_ap_at20", "dir_acc", "freq_bias", "cot_grounding",
    ]
    out: dict[str, Any] = {"n": len(items)}
    for k in keys:
        vals = [x[k] for x in items if x.get(k) is not None]
        out[k] = round(float(np.mean(vals)), 5) if vals else None
    div, uniq = compute_suite_diversity(items)
    out["pred_diversity"] = div
    out["unique_genes_emitted"] = uniq
    return out


def paired_test(vals_a: np.ndarray, vals_b: np.ndarray, n_boot: int = 2000, seed: int = 42) -> dict[str, Any]:
    diff = vals_a - vals_b
    rng = np.random.default_rng(seed)
    n = len(diff)
    idx = rng.integers(0, n, size=(n_boot, n))
    boot_means = diff[idx].mean(axis=1)
    ci_lo, ci_hi = np.percentile(boot_means, [2.5, 97.5])
    nz = diff[diff != 0]
    if len(nz) >= 5:
        _, pval = wilcoxon(nz, zero_method="wilcox", alternative="two-sided")
        pval = float(pval)
    else:
        pval = 1.0
    wins = int(np.sum(diff > 1e-12))
    losses = int(np.sum(diff < -1e-12))
    ties = int(n - wins - losses)
    return {
        "n": int(n),
        "mean_a": round(float(vals_a.mean()), 5),
        "mean_b": round(float(vals_b.mean()), 5),
        "delta": round(float(diff.mean()), 5),
        "ci95": [round(float(ci_lo), 5), round(float(ci_hi), 5)],
        "wilcoxon_p": float(f"{pval:.4g}"),
        "w_t_l": f"{wins}/{ties}/{losses}",
    }


def holm_bonferroni(pvals: list[float]) -> list[float]:
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    adj = [1.0] * m
    running_max = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, pvals[idx] * (m - rank))
        running_max = max(running_max, val)
        adj[idx] = float(f"{running_max:.4g}")
    return adj


def discover_models() -> list[tuple[str, str, dict[str, Path]]]:
    models: list[tuple[str, str, dict[str, Path]]] = []

    base_dir = FULL_V4 / "baselines"
    baseline_order = [
        ("Random-Prior", "baseline_stat", "random_prior"),
        ("Global-Freq-TopK", "baseline_stat", "global_freq_topk"),
        ("CellLine-Freq-TopK", "baseline_stat", "cellline_freq_topk"),
        ("GO/MoA-Semantic-kNN", "baseline_bio", "bio_semantic_knn"),
        ("SMILES-FP-kNN", "baseline_chem", "smiles_fp_knn"),
        ("Ridge-Linear", "baseline_ml", "ridge_linear"),
        ("IDF-Ridge-Linear", "baseline_ml", "idf_ridge_linear"),
        ("CrossCL-SameTarget-Oracle", "baseline_oracle", "cross_cl_same_target_oracle"),
    ]
    for label, cat, dname in baseline_order:
        smap = {s: base_dir / dname / s / "predictions.jsonl" for s, _, _ in SUITES if (base_dir / dname / s / "predictions.jsonl").exists()}
        if smap:
            models.append((label, cat, smap))

    llm_v4 = FULL_V4 / "llms"
    v4_order = [
        ("Qwen3-4B-Instruct (ZS)", "llm_zs", "qwen3_4b_instruct_zs"),
        ("Qwen3.5-9B Base (ZS)", "llm_zs", "qwen35_9b_base_zs"),
        ("9B-SFT-NoKD (498)", "llm_sft", "qwen35_9b_nokd_sft498"),
        ("9B-BioKD-SFT v4", "llm_sft", "qwen35_9b_biokd_sft_v4"),
        ("9B-UniDAPO v4 (s40)", "llm_rl", "qwen35_9b_unidapo_v4_s40"),
        ("9B-UniDAPO v4 (s60)", "llm_rl", "qwen35_9b_unidapo_v4_s60"),
    ]
    for label, cat, dname in v4_order:
        smap = {s: llm_v4 / dname / s / "predictions.jsonl" for s, _, _ in SUITES if (llm_v4 / dname / s / "predictions.jsonl").exists()}
        if smap:
            models.append((label, cat, smap))

    llm_v5 = FULL_V5 / "llms"
    v5_order = [
        ("MechCell-9B v5 (SFT)", "llm_sft_v5", "mechcell_9b_v5_sft"),
        ("MechCell-9B v5 (s40)", "llm_rl_v5", "mechcell_9b_v5_s40"),
        ("MechCell-9B v5 (s60)", "llm_rl_v5", "mechcell_9b_v5_s60"),
    ]
    for label, cat, dname in v5_order:
        smap = {s: llm_v5 / dname / s / "predictions.jsonl" for s, _, _ in SUITES if (llm_v5 / dname / s / "predictions.jsonl").exists()}
        if smap:
            models.append((label, cat, smap))

    v3_order = [
        ("4B-Base (v3-sub)", "v3_ref", "base_qwen35_4b"),
        ("4B-SFT-498 (v3-sub)", "v3_ref", "sft_qwen35_4b_gpt62_498"),
        ("4B-GeneDAPO-v3 (v3-sub)", "v3_ref", "gene_dapo_v3_step60"),
        ("4B-DrugDAPO-v3 (v3-sub)", "v3_ref", "drug_dapo_v3_step20"),
    ]
    for label, cat, dname in v3_order:
        smap = {s: V3_RES / dname / V3_SUITE_MAP[s] / "predictions.jsonl" for s, _, _ in SUITES if (V3_RES / dname / V3_SUITE_MAP[s] / "predictions.jsonl").exists()}
        if smap:
            models.append((label, cat, smap))

    gpt_smap = {s: p for s, p in GPT_SUITES.items() if p.exists()}
    if gpt_smap:
        models.append(("GPT-6.2-Astra (API)", "frontier_api", gpt_smap))

    return models


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    hgnc = load_hgnc_upper_symbols()

    gt_by_suite: dict[str, dict[tuple[str, str], dict[str, Any]]] = {}
    freq_by_suite: dict[str, dict[str, float]] = {}
    for sname, mod, fpath in SUITES:
        rows = load_jsonl(CENSUS_DIR / f"{sname}.jsonl")
        gt_by_suite[sname] = {(r["cell_line"], r.get("gene_target", r.get("drug_name", ""))): r for r in rows}
        freq_by_suite[sname], _ = load_freq(fpath)

    models = discover_models()
    print(f"Discovered {len(models)} models for Full-Census v5 Evaluation.")

    per_sample: dict[str, dict[str, dict[tuple[str, str], dict[str, Any]]]] = defaultdict(dict)
    summary: dict[str, Any] = {
        "by_suite": defaultdict(dict),
        "quadrant_2x2_gene": {},
        "quadrant_2x2_drug": {},
        "kd_ablation": defaultdict(dict),
        "size_bucket_breakdown": defaultdict(dict),
        "moa_breakdown": defaultdict(dict),
        "paired_significance": defaultdict(list),
        "aligned_gpt_comparison": {},
        "aligned_v3_4b_comparison": {},
        "decoding_stability": {},
    }

    for label, cat, smap in models:
        gene_quad_items: dict[str, list[dict[str, Any]]] = defaultdict(list)
        drug_quad_items: dict[str, list[dict[str, Any]]] = defaultdict(list)

        for sname, mod, _ in SUITES:
            if sname not in smap:
                continue
            gt_map = gt_by_suite[sname]
            freq = freq_by_suite[sname]
            preds = load_jsonl(smap[sname])
            sc_map: dict[tuple[str, str], dict[str, Any]] = {}
            by_quad: dict[str, list[dict[str, Any]]] = defaultdict(list)
            by_bucket: dict[str, list[dict[str, Any]]] = defaultdict(list)
            kd_unseen: dict[bool, list[dict[str, Any]]] = defaultdict(list)
            by_moa: dict[str, list[dict[str, Any]]] = defaultdict(list)

            for pr in preds:
                key = (pr["cell_line"], pr.get("gene_target", pr.get("drug_name", "")))
                if key not in gt_map:
                    continue
                gt_row = gt_map[key]
                gt_obj = json.loads(gt_row["ground_truth_json"])
                sc = score_single(
                    gt_obj["upregulated"],
                    gt_obj["downregulated"],
                    pr.get("raw_content", ""),
                    freq,
                    hgnc,
                    precomputed_cot=pr.get("precomputed_cot_grounding"),
                )
                sc_map[key] = sc
                q = gt_row["generalization_quadrant"]
                by_quad[q].append(sc)
                by_bucket[gt_row["size_bucket"]].append(sc)
                if q in ("id_unseen", "double_ood") or sname.startswith("ood_"):
                    kd_unseen[bool(gt_row["in_kd"])].append(sc)
                if mod == "drug":
                    mb = gt_row.get("moa_broad") or "other"
                    by_moa[mb].append(sc)
                if sname != "val_hct116_120":
                    if mod == "gene":
                        gene_quad_items[q].append(sc)
                    else:
                        drug_quad_items[q].append(sc)

            per_sample[label][sname] = sc_map
            summary["by_suite"][sname][label] = {
                "category": cat,
                "overall": aggregate_scores(list(sc_map.values())),
                "by_quadrant": {k: aggregate_scores(v) for k, v in sorted(by_quad.items())},
            }
            summary["size_bucket_breakdown"][sname][label] = {
                k: aggregate_scores(v) for k, v in sorted(by_bucket.items())
            }
            if kd_unseen:
                summary["kd_ablation"][sname][label] = {
                    "kd_covered": aggregate_scores(kd_unseen[True]),
                    "no_kd_control": aggregate_scores(kd_unseen[False]),
                }
            if mod == "drug" and by_moa:
                summary["moa_breakdown"][sname][label] = {
                    k: aggregate_scores(v) for k, v in sorted(by_moa.items(), key=lambda x: -len(x[1]))
                }

        if cat not in ("v3_ref", "frontier_api"):
            if gene_quad_items:
                summary["quadrant_2x2_gene"][label] = {
                    k: aggregate_scores(v) for k, v in sorted(gene_quad_items.items())
                }
            if drug_quad_items:
                summary["quadrant_2x2_drug"][label] = {
                    k: aggregate_scores(v) for k, v in sorted(drug_quad_items.items())
                }

    primary_pairs = [
        ("MechCell-9B v5 (s40)", "9B-UniDAPO v4 (s40)"),
        ("MechCell-9B v5 (s60)", "9B-UniDAPO v4 (s40)"),
        ("MechCell-9B v5 (s60)", "MechCell-9B v5 (s40)"),
        ("MechCell-9B v5 (SFT)", "9B-BioKD-SFT v4"),
        ("MechCell-9B v5 (s40)", "MechCell-9B v5 (SFT)"),
        ("MechCell-9B v5 (s60)", "MechCell-9B v5 (SFT)"),
        ("MechCell-9B v5 (s40)", "GPT-6.2-Astra (API)"),
        ("MechCell-9B v5 (s60)", "GPT-6.2-Astra (API)"),
        ("MechCell-9B v5 (s40)", "IDF-Ridge-Linear"),
        ("MechCell-9B v5 (s60)", "IDF-Ridge-Linear"),
        ("MechCell-9B v5 (s40)", "GO/MoA-Semantic-kNN"),
        ("MechCell-9B v5 (s60)", "GO/MoA-Semantic-kNN"),
        ("MechCell-9B v5 (s40)", "9B-SFT-NoKD (498)"),
        ("MechCell-9B v5 (s60)", "9B-SFT-NoKD (498)"),
        ("MechCell-9B v5 (s40)", "Qwen3.5-9B Base (ZS)"),
        ("MechCell-9B v5 (s60)", "Qwen3.5-9B Base (ZS)"),
        ("MechCell-9B v5 (s40)", "4B-GeneDAPO-v3 (v3-sub)"),
        ("MechCell-9B v5 (s60)", "4B-DrugDAPO-v3 (v3-sub)"),
    ]
    metric_keys = ["dir_f1", "dir_idf_f1", "up_idf_f1", "spec_dir_f1", "precision_at20", "dir_ndcg_at20"]
    for sname, _, _ in SUITES:
        suite_tests = []
        for ma, mb in primary_pairs:
            sa = per_sample.get(ma, {}).get(sname, {})
            sb = per_sample.get(mb, {}).get(sname, {})
            common = sorted(set(sa.keys()) & set(sb.keys()))
            if len(common) < 10:
                continue
            res = {"pair": f"{ma} vs {mb}", "n_common": len(common), "metrics": {}}
            for mkey in metric_keys:
                va = np.array([sa[k][mkey] for k in common], dtype=float)
                vb = np.array([sb[k][mkey] for k in common], dtype=float)
                res["metrics"][mkey] = paired_test(va, vb)
            suite_tests.append(res)
        for mkey in metric_keys:
            raw_ps = [t["metrics"][mkey]["wilcoxon_p"] for t in suite_tests]
            adj_ps = holm_bonferroni(raw_ps)
            for t, ap in zip(suite_tests, adj_ps):
                t["metrics"][mkey]["holm_p"] = ap
        summary["paired_significance"][sname] = suite_tests

    # Exact aligned GPT-6.2-Astra comparison
    gpt_label = "GPT-6.2-Astra (API)"
    if gpt_label in per_sample:
        for sname, gpt_map in per_sample[gpt_label].items():
            gkeys = sorted(gpt_map.keys())
            comp = {"n_aligned": len(gkeys), "models": {}}
            for mlabel in [
                "GPT-6.2-Astra (API)",
                "MechCell-9B v5 (s60)",
                "MechCell-9B v5 (s40)",
                "MechCell-9B v5 (SFT)",
                "9B-UniDAPO v4 (s40)",
                "9B-UniDAPO v4 (s60)",
                "9B-BioKD-SFT v4",
                "9B-SFT-NoKD (498)",
                "Qwen3.5-9B Base (ZS)",
                "4B-GeneDAPO-v3 (v3-sub)",
                "4B-DrugDAPO-v3 (v3-sub)",
                "GO/MoA-Semantic-kNN",
                "IDF-Ridge-Linear",
            ]:
                mm = per_sample.get(mlabel, {}).get(sname, {})
                aligned_items = [mm[k] for k in gkeys if k in mm]
                if len(aligned_items) == len(gkeys):
                    comp["models"][mlabel] = aggregate_scores(aligned_items)
            summary["aligned_gpt_comparison"][sname] = comp

    # Exact aligned v3-subset 4B vs 9B comparison
    for sname, _, _ in SUITES:
        v3_keys = sorted(k for k, r in gt_by_suite[sname].items() if r.get("in_v3_subset"))
        comp = {"n_aligned": len(v3_keys), "models": {}}
        for mlabel in [
            "4B-Base (v3-sub)",
            "4B-SFT-498 (v3-sub)",
            "4B-GeneDAPO-v3 (v3-sub)",
            "4B-DrugDAPO-v3 (v3-sub)",
            "9B-SFT-NoKD (498)",
            "9B-BioKD-SFT v4",
            "9B-UniDAPO v4 (s40)",
            "MechCell-9B v5 (SFT)",
            "MechCell-9B v5 (s40)",
            "MechCell-9B v5 (s60)",
        ]:
            mm = per_sample.get(mlabel, {}).get(sname, {})
            aligned_items = [mm[k] for k in v3_keys if k in mm]
            if len(aligned_items) == len(v3_keys):
                comp["models"][mlabel] = aggregate_scores(aligned_items)
        summary["aligned_v3_4b_comparison"][sname] = comp

    # Decoding Stability for v5 s40 and s60
    llm_v5 = FULL_V5 / "llms"
    for tag in ["s40", "s60"]:
        stab_runs = [
            ("seed42_T0.6", llm_v5 / f"mechcell_9b_v5_{tag}"),
            ("seed43_T0.6", llm_v5 / f"mechcell_9b_v5_{tag}_seed43"),
            ("seed44_T0.6", llm_v5 / f"mechcell_9b_v5_{tag}_seed44"),
            ("greedy_T0.0", llm_v5 / f"mechcell_9b_v5_{tag}_greedy"),
        ]
        summary["decoding_stability"][f"v5_{tag}"] = {}
        for sname in ["test_hct116_160", "drug_unseen_full_400"]:
            gt_map = gt_by_suite[sname]
            freq = freq_by_suite[sname]
            run_aggs = {}
            for rname, rdir in stab_runs:
                p = rdir / sname / "predictions.jsonl"
                if not p.exists():
                    continue
                items = []
                for pr in load_jsonl(p):
                    key = (pr["cell_line"], pr.get("gene_target", pr.get("drug_name", "")))
                    if key not in gt_map:
                        continue
                    gt_obj = json.loads(gt_map[key]["ground_truth_json"])
                    items.append(
                        score_single(
                            gt_obj["upregulated"],
                            gt_obj["downregulated"],
                            pr.get("raw_content", ""),
                            freq,
                            hgnc,
                            precomputed_cot=pr.get("precomputed_cot_grounding"),
                        )
                    )
                run_aggs[rname] = aggregate_scores(items)
            if run_aggs:
                seed_runs = [run_aggs[k] for k in ["seed42_T0.6", "seed43_T0.6", "seed44_T0.6"] if k in run_aggs]
                mean_std = {}
                if len(seed_runs) >= 2:
                    for mk in ["dir_f1", "dir_idf_f1", "spec_dir_f1", "precision_at20", "dir_ndcg_at20", "cot_grounding"]:
                        vals = [r[mk] for r in seed_runs if r.get(mk) is not None]
                        if vals:
                            mean_std[mk] = {
                                "mean": round(float(np.mean(vals)), 5),
                                "std": round(float(np.std(vals, ddof=1)), 5),
                            }
                summary["decoding_stability"][f"v5_{tag}"][sname] = {
                    "runs": run_aggs,
                    "sampling_k3_mean_std": mean_std,
                }

    out_json = OUT_DIR / "full_census_analysis_v5.json"
    out_json.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nSaved full v5 analysis -> {out_json}")

    print("\n================ FULL-CENSUS (N = 3,045) V5 LEADERBOARD ================")
    for sname, _, _ in SUITES:
        print(f"\n[{sname}]")
        for mlabel, info in summary["by_suite"][sname].items():
            if info["category"] in ("v3_ref", "frontier_api"):
                continue
            ov = info["overall"]
            cot_s = f"{ov['cot_grounding']:.3f}" if ov["cot_grounding"] is not None else "  -  "
            print(
                f"  {mlabel:<26} | n={ov['n']:3d} Sz={ov['pred_size']:4.1f} "
                f"F1={ov['dir_f1']:.4f} IDF={ov['dir_idf_f1']:.4f} UP={ov['up_idf_f1']:.4f} "
                f"Spec={ov['spec_dir_f1']:.4f} P20={ov['precision_at20']:.4f} NDCG={ov['dir_ndcg_at20']:.4f} "
                f"Div={ov['pred_diversity']:.3f} FB={ov['freq_bias']:.3f} CoT={cot_s}"
            )

    print("\n================ ALIGNED GPT-6.2-ASTRA HEAD-TO-HEAD ================")
    for sname, comp in summary["aligned_gpt_comparison"].items():
        print(f"\n[{sname} (n={comp['n_aligned']})]")
        for mlabel, ov in comp["models"].items():
            cot_s = f"{ov['cot_grounding']:.3f}" if ov["cot_grounding"] is not None else "  -  "
            print(
                f"  {mlabel:<26} | Sz={ov['pred_size']:4.1f} "
                f"F1={ov['dir_f1']:.4f} IDF={ov['dir_idf_f1']:.4f} UP={ov['up_idf_f1']:.4f} "
                f"Spec={ov['spec_dir_f1']:.4f} P20={ov['precision_at20']:.4f} NDCG={ov['dir_ndcg_at20']:.4f} "
                f"FB={ov['freq_bias']:.3f} CoT={cot_s}"
            )


if __name__ == "__main__":
    main()
