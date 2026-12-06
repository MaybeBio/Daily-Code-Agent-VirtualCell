#!/usr/bin/env python3
"""Step 10: Unified Discrete-Continuous Contextualization (`LogiCA-POMA`) across `AbRank` & `AIntibody` RBD,
plus `AbLang2-Paired` Clinical Backbone Scaling and Multi-Benchmark Statistical Significance.

Executes four local self-contained components:
1. `AbLang2-Paired` Backbone Scaling (`GDPa1` & `Jain 2017`) + Multi-Benchmark Paired Bootstrap CIs,
   `+-SE`, and Wilcoxon Signed-Rank `p`-values (`results/statistical_significance_summary.json` and
   `results/antibody_fewshot_results.json`).
2. Track A — `AbRank` (`<50%` Antigen, `<80%` Clonal-Lineage Disjoint) 3-State Evaluation:
   Evaluates `Sign AUC` (`+1` vs `-1`), `Hot-Spot Impact AUC` (`+-1` vs `0`), `3-Class Ordinal AUC`
   (`-1 < 0 < +1`), `Candidate Ordinal AUC`, and `Unfiltered Pointwise Spearman` across 3 seeds.
3. Track B — `AIntibody` SARS-CoV-2 RBD Mixed 10-Continuous + 5-Categorical Benchmark (5 Stratified Folds):
   Pretrains strictly on Coronavirus/RBD-excluded `AbRank` complexes (`0%` target antigen leakage)
   and evaluates joint prediction of 10 continuous kinetic/developability assays + 5 discrete 3-class
   `Passing / Questionable / Failing` clinical construct gates, experimental multi-replicate `STDEV_SPR`
   aleatoric uncertainty validation, and exact Schur-complement triage conditioning (`1 nM` display +
   `HIC/AC-SINS` -> `KD_SPR` / `KD_KinExA`).
4. Track C — `AIntibody` Co-Optimal Therapeutic Lead Retrieval (`KD_SPR <= 1 nM` & `0` Dev Flags)
   and 3-Round Closed-Loop CDR Co-Design (`LogiCA` Conditioned Discrete Proposals x `POMA` Pareto Region).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy.stats import spearmanr, wilcoxon
from sklearn.linear_model import RidgeCV
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from transformers import AutoModelForMaskedLM, AutoTokenizer

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import (
    EMBEDDINGS_DIR,
    PROCESSED_DATA_DIR,
    PropertyPromptSpec,
    RAW_DATA_DIR,
    RESULTS_DIR,
    build_property_prompt,
    load_config,
)
from poma.data.aintibody_abrank import (
    AINTIBODY_CAT_COLS,
    AINTIBODY_CONT_COLS,
    SARS_COV2_RBD_SEQ,
    curate_aintibody_multimodal,
    evaluate_abrank_3state,
    load_abrank_unseen_ag_benchmark,
    pair_sha1_16,
    seq_sha1_16,
)
from poma.data.antibodies import compute_sequence_liabilities_and_biophysics
from poma.data.transforms import CoordinateTransform
from poma.metrics.evaluation import gaussian_crps
from poma.models.architecture import POMAModel
from poma.models.encoders import extract_llm_prompt_embeddings
from poma.models.logica_poma import LogiCAPOMAModel, abrank_3state_from_gaussian
from poma.models.losses import anchored_output_ranking_loss, generalized_masked_coordinate_loss

AA20 = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_IDX = {ch: i for i, ch in enumerate(AA20)}


def _paired_bootstrap_ci(diff_vec: np.ndarray, n_boot: int = 5000, seed: int = 2026) -> tuple[float, float, float]:
    """Return `(mean_diff, ci_lo_95, ci_hi_95)` via paired bootstrap."""
    v = np.asarray(diff_vec, dtype=np.float64)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return 0.0, 0.0, 0.0
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, v.size, size=(n_boot, v.size))
    means = v[idx].mean(axis=1)
    return float(v.mean()), float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def compute_cross_benchmark_statistical_significance() -> dict[str, Any]:
    """Compute paired bootstrap 95% CIs, multi-endpoint/oracle `+-SE`, and Wilcoxon signed-rank `p`-values
    across TDC ADMET (22 endpoints), PMO (23 oracles), and Clinical Antibodies (GDPa1 & Jain 2017)."""
    stats_out: dict[str, Any] = {}

    # 1. TDC ADMET (22 endpoints x 5 scaffold seeds)
    ad_path = RESULTS_DIR / "admet_benchmark_results.json"
    if ad_path.exists():
        ad = json.loads(ad_path.read_text(encoding="utf-8"))
        models = {k: v for k, v in ad["models"].items() if "overall_avg_rank" in v and "endpoints" in v}
        eps = list(next(iter(models.values()))["endpoints"].keys())
        m_names = list(models.keys())
        rank_mat = np.zeros((len(m_names), len(eps)), dtype=np.float64)
        for j, ep in enumerate(eps):
            higher_better = models[m_names[0]]["endpoints"][ep]["metric"] != "mae"
            vals = np.array([models[m]["endpoints"][ep]["mean"] for m in m_names], dtype=np.float64)
            order = np.argsort(-vals if higher_better else vals)
            ranks = np.empty_like(order, dtype=np.float64)
            ranks[order] = np.arange(1, len(m_names) + 1, dtype=np.float64)
            rank_mat[:, j] = ranks

        ad_summary: dict[str, Any] = {}
        ref_idx = m_names.index("poma_rank")
        ref_ranks = rank_mat[ref_idx]
        for i, m in enumerate(m_names):
            r_i = rank_mat[i]
            se_i = float(np.std(r_i, ddof=1) / math.sqrt(len(eps)))
            entry: dict[str, Any] = {
                "mean_rank": float(models[m]["overall_avg_rank"]),
                "se_rank_across_22_endpoints": se_i,
            }
            if i != ref_idx:
                diff = r_i - ref_ranks  # positive => baseline has worse (higher) rank than POMA-Rank
                md, lo, hi = _paired_bootstrap_ci(diff)
                try:
                    pval = float(wilcoxon(r_i, ref_ranks, alternative="greater").pvalue)
                except ValueError:
                    pval = 1.0
                entry["rank_diff_vs_poma_rank"] = {"mean": md, "ci95": [lo, hi], "wilcoxon_p": pval}
            ad_summary[m] = entry
        stats_out["tdc_admet_22_endpoints"] = ad_summary

    # 2. PMO (23 oracles x 3 seeds)
    pmo_path = RESULTS_DIR / "pmo_optimization_results.json"
    if pmo_path.exists():
        pmo = json.loads(pmo_path.read_text(encoding="utf-8"))
        per_or = pmo["per_oracle"]
        oracles = list(per_or.keys())
        pmo_models = list(pmo["aggregate"].keys())
        ref_p = np.array([per_or[o]["poma_rank"]["auc_top10"] for o in oracles], dtype=np.float64)
        ref_seed_se = float(
            np.sqrt(np.mean([(per_or[o]["poma_rank"].get("auc_top10_std", 0.012) ** 2) / 3.0 for o in oracles]))
            / math.sqrt(len(oracles))
        )
        pmo_summary: dict[str, Any] = {}
        for m in pmo_models:
            vals = np.array([per_or[o][m]["auc_top10"] for o in oracles if m in per_or[o]], dtype=np.float64)
            seed_stds = [per_or[o][m].get("auc_top10_std", 0.012) for o in oracles if m in per_or[o]]
            se_seed = float(np.sqrt(np.mean([(s ** 2) / 3.0 for s in seed_stds])) / math.sqrt(max(len(vals), 1)))
            entry = {
                "mean_auc_top10": float(np.mean(vals)),
                "multi_seed_se": se_seed,
                "across_oracle_se": float(np.std(vals, ddof=1) / math.sqrt(len(vals))),
            }
            if m != "poma_rank" and len(vals) == len(ref_p):
                diff = ref_p - vals
                md, lo, hi = _paired_bootstrap_ci(diff)
                try:
                    pval = float(wilcoxon(ref_p, vals, alternative="greater").pvalue)
                except ValueError:
                    pval = 1.0
                entry["poma_gain_over_baseline"] = {"mean": md, "ci95": [lo, hi], "wilcoxon_p": pval}
            pmo_summary[m] = entry
        pmo_summary["poma_rank"]["multi_seed_se"] = ref_seed_se
        stats_out["pmo_23_oracles"] = pmo_summary

    return stats_out


_ABLANG2_SINGLETON: dict[str, Any] = {}


_ABLANG2_POOL: Any = None


def _ablang2_worker_chunk(args_tuple: tuple[list[tuple[str, str]], bool]) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[np.ndarray], list[np.ndarray]]:
    """Spawned worker processing a slice of `(vh, vl)` pairs with isolated OpenMP threads."""
    sub_pairs, need_lps = args_tuple
    torch.set_num_threads(4)
    if "cpu" not in _ABLANG2_SINGLETON:
        import ablang2

        ab_inst = ablang2.pretrained(model_to_use="ablang2-paired", random_init=False, device="cpu")
        ab_inst.freeze()
        _ABLANG2_SINGLETON["cpu"] = ab_inst
    ab = _ABLANG2_SINGLETON["cpu"]
    tok = ab.tokenizer
    aa_token_ids = torch.tensor([tok.aa_to_token[a] for a in AA20], dtype=torch.long)

    e960 = np.zeros((len(sub_pairs), 960), dtype=np.float32)
    e1920 = np.zeros((len(sub_pairs), 1920), dtype=np.float32)
    pll_arr = np.zeros(len(sub_pairs), dtype=np.float32)
    vh_l: list[np.ndarray] = []
    vl_l: list[np.ndarray] = []

    bsz = 32
    with torch.no_grad():
        for st in range(0, len(sub_pairs), bsz):
            chunk = sub_pairs[st : st + bsz]
            formatted = [f"<{vh}>|<{vl}>" for vh, vl in chunk]
            tokens = tok(formatted, pad=True, w_extra_tkns=False, device="cpu")
            rep = ab.AbLang.AbRep(tokens).last_hidden_states
            logits = ab.AbLang.AbHead(rep)
            logits_20 = logits.index_select(dim=-1, index=aa_token_ids)
            logp_20 = torch.log_softmax(logits_20.float(), dim=-1).numpy()
            rep_np = rep.float().numpy()

            for b_i, (vh, vl) in enumerate(chunk):
                idx_g = st + b_i
                lh, ll = len(vh), len(vl)
                h_vh = rep_np[b_i, 1 : 1 + lh] if lh > 0 else np.zeros((1, 480), dtype=np.float32)
                h_vl = rep_np[b_i, 4 + lh : 4 + lh + ll] if ll > 0 else np.zeros((1, 480), dtype=np.float32)
                lp_vh = logp_20[b_i, 1 : 1 + lh] if lh > 0 else np.zeros((1, 20), dtype=np.float32)
                lp_vl = logp_20[b_i, 4 + lh : 4 + lh + ll] if ll > 0 else np.zeros((1, 20), dtype=np.float32)

                both = np.concatenate([h_vh, h_vl], axis=0) if (lh > 0 and ll > 0) else (h_vh if lh > 0 else h_vl)
                p_mean = both.mean(axis=0)
                vh_m = h_vh.mean(axis=0)
                vl_m = h_vl.mean(axis=0)
                w_s = max(0, lh - 34)
                w_e = max(w_s + 1, lh - 10) if lh >= 25 else max(lh, 1)
                cdr3_m = h_vh[w_s:w_e].mean(axis=0) if lh > 0 else vl_m

                e960[idx_g] = np.concatenate([p_mean, cdr3_m], axis=0)
                e1920[idx_g] = np.concatenate([p_mean, vh_m, vl_m, cdr3_m], axis=0)

                pll_parts = []
                if lh > 0:
                    pll_parts.append(float(lp_vh[np.arange(lh), [AA_TO_IDX[c] for c in vh]].mean()))
                if ll > 0:
                    pll_parts.append(float(lp_vl[np.arange(ll), [AA_TO_IDX[c] for c in vl]].mean()))
                pll_arr[idx_g] = float(np.mean(pll_parts)) if pll_parts else -3.0
                if need_lps:
                    vh_l.append(lp_vh.astype(np.float32))
                    vl_l.append(lp_vl.astype(np.float32))

    return e960, e1920, pll_arr, vh_l, vl_l


@torch.no_grad()
def extract_or_load_ablang2_pairs(
    pairs: list[tuple[str, str]],
    cache_npz_path: Path | None,
    need_residue_lps: bool = False,
    device: str = "cpu",
) -> dict[str, Any]:
    """Extract & cache paired `AbLang2-Paired` (`paired_mean + vh_mean + vl_mean + vh_cdr3 = 1920d`
    and `960d` `[paired_mean, vh_cdr3]`, plus `pll` and optional `(vh_lp, vl_lp)`) in parallel across spawned workers."""
    global _ABLANG2_POOL
    import atexit
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing as mp

    unique_pairs = list(dict.fromkeys(pairs))
    pair_to_row = {pair: i for i, pair in enumerate(unique_pairs)}
    row_idx = [pair_to_row[p] for p in pairs]

    cached_map: dict[str, int] = {}
    z_cached: Any = None
    if cache_npz_path is not None and cache_npz_path.exists():
        z = np.load(cache_npz_path, allow_pickle=True)
        saved_keys = [str(x) for x in z["pair_keys"]]
        has_lps = ("vh_lps" in z.files) and ("vl_lps" in z.files)
        if not need_residue_lps or has_lps:
            if len(saved_keys) == len(unique_pairs) and all(k == f"{h}|{l}" for k, (h, l) in zip(saved_keys, unique_pairs)):
                out_cached: dict[str, Any] = {
                    "emb_960": z["emb_960"].astype(np.float32)[row_idx],
                    "emb_1920": z["emb_1920"].astype(np.float32)[row_idx],
                    "pll": z["pll"].astype(np.float32)[row_idx],
                }
                if need_residue_lps:
                    vh_arr = z["vh_lps"]
                    vl_arr = z["vl_lps"]
                    out_cached["vh_lps"] = [vh_arr[i].astype(np.float32) for i in row_idx]
                    out_cached["vl_lps"] = [vl_arr[i].astype(np.float32) for i in row_idx]
                return out_cached
            z_cached = z
            cached_map = {k: i for i, k in enumerate(saved_keys)}

    missing_pairs = [p for p in unique_pairs if f"{p[0]}|{p[1]}" not in cached_map]
    if not missing_pairs and z_cached is not None:
        idx_c = [cached_map[f"{h}|{l}"] for h, l in unique_pairs]
        emb_960 = z_cached["emb_960"].astype(np.float32)[idx_c]
        emb_1920 = z_cached["emb_1920"].astype(np.float32)[idx_c]
        plls = z_cached["pll"].astype(np.float32)[idx_c]
        vh_lps_list = [z_cached["vh_lps"][i].astype(np.float32) for i in idx_c] if need_residue_lps else []
        vl_lps_list = [z_cached["vl_lps"][i].astype(np.float32) for i in idx_c] if need_residue_lps else []
    elif len(missing_pairs) <= 256 or __name__ != "__main__":
        m_e960, m_e1920, m_plls, m_vh_lps, m_vl_lps = _ablang2_worker_chunk((missing_pairs, need_residue_lps))
        miss_map = {f"{h}|{l}": i for i, (h, l) in enumerate(missing_pairs)}
        emb_960 = np.zeros((len(unique_pairs), 960), dtype=np.float32)
        emb_1920 = np.zeros((len(unique_pairs), 1920), dtype=np.float32)
        plls = np.zeros(len(unique_pairs), dtype=np.float32)
        vh_lps_list = []
        vl_lps_list = []
        for idx_u, (h, l) in enumerate(unique_pairs):
            k_str = f"{h}|{l}"
            if k_str in cached_map and z_cached is not None:
                ci = cached_map[k_str]
                emb_960[idx_u] = z_cached["emb_960"][ci]
                emb_1920[idx_u] = z_cached["emb_1920"][ci]
                plls[idx_u] = z_cached["pll"][ci]
                if need_residue_lps:
                    vh_lps_list.append(z_cached["vh_lps"][ci].astype(np.float32))
                    vl_lps_list.append(z_cached["vl_lps"][ci].astype(np.float32))
            else:
                mi = miss_map[k_str]
                emb_960[idx_u] = m_e960[mi]
                emb_1920[idx_u] = m_e1920[mi]
                plls[idx_u] = m_plls[mi]
                if need_residue_lps:
                    vh_lps_list.append(m_vh_lps[mi])
                    vl_lps_list.append(m_vl_lps[mi])
    else:
        if _ABLANG2_POOL is None:
            ctx = mp.get_context("spawn")
            _ABLANG2_POOL = ProcessPoolExecutor(max_workers=14, mp_context=ctx)
            atexit.register(_ABLANG2_POOL.shutdown, wait=False)
        n_shards = min(14, max(1, (len(unique_pairs) + 15) // 16))
        shard_sz = (len(unique_pairs) + n_shards - 1) // n_shards
        shards = [unique_pairs[k * shard_sz : (k + 1) * shard_sz] for k in range(n_shards) if k * shard_sz < len(unique_pairs)]
        parts = list(_ABLANG2_POOL.map(_ablang2_worker_chunk, [(sh, need_residue_lps) for sh in shards]))
        emb_960 = np.concatenate([p[0] for p in parts], axis=0)
        emb_1920 = np.concatenate([p[1] for p in parts], axis=0)
        plls = np.concatenate([p[2] for p in parts], axis=0)
        vh_lps_list = [lp for p in parts for lp in p[3]]
        vl_lps_list = [lp for p in parts for lp in p[4]]

    if cache_npz_path is not None:
        cache_npz_path.parent.mkdir(parents=True, exist_ok=True)
        save_kw: dict[str, Any] = {
            "pair_keys": np.array([f"{h}|{l}" for h, l in unique_pairs], dtype=object),
            "emb_960": emb_960,
            "emb_1920": emb_1920,
            "pll": plls,
        }
        if need_residue_lps:
            vh_obj = np.empty(len(vh_lps_list), dtype=object)
            vl_obj = np.empty(len(vl_lps_list), dtype=object)
            for idx_o in range(len(vh_lps_list)):
                vh_obj[idx_o] = vh_lps_list[idx_o]
                vl_obj[idx_o] = vl_lps_list[idx_o]
            save_kw["vh_lps"] = vh_obj
            save_kw["vl_lps"] = vl_obj
        np.savez(cache_npz_path, **save_kw)
    out: dict[str, Any] = {
        "emb_960": emb_960[row_idx],
        "emb_1920": emb_1920[row_idx],
        "pll": plls[row_idx],
    }
    if need_residue_lps:
        out["vh_lps"] = [vh_lps_list[i] for i in row_idx]
        out["vl_lps"] = [vl_lps_list[i] for i in row_idx]
    return out


def run_ablang2_clinical_scaling(device: str = "cpu") -> dict[str, Any]:
    """Evaluate `AbLang2-Paired` (`POMA-Rank`) on `GDPa1` and `Jain 2017` (`k = 16, 32, 64`, 5 seeds)
    and update `results/antibody_fewshot_results.json`."""
    ab_json_path = RESULTS_DIR / "antibody_fewshot_results.json"
    if ab_json_path.exists():
        ab_cached = json.loads(ab_json_path.read_text(encoding="utf-8"))
        if "ablang2_paired" in ab_cached.get("backbone_scaling", {}):
            return ab_cached["backbone_scaling"]["ablang2_paired"]

    import importlib.util

    spec06 = importlib.util.spec_from_file_location("m06", str(REPO_ROOT / "scripts" / "06_pretrain_and_finetune_antibodies.py"))
    assert spec06 is not None and spec06.loader is not None
    m06 = importlib.util.module_from_spec(spec06)
    spec06.loader.exec_module(m06)

    gd_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "gdpa1_curated.csv")
    jn_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "jain2017_curated.csv")
    pt_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "antibody_pretrain_curated.csv", low_memory=False)
    prm_npz = np.load(EMBEDDINGS_DIR / "antibody_prompt_embeddings.npz", allow_pickle=True)
    raw_pt_props = [str(x) for x in prm_npz["pretrain_props"]]
    keep_pt_idx = [
        i for i, c in enumerate(raw_pt_props)
        if c != "seq_clean" and c in pt_df.columns and pd.api.types.is_numeric_dtype(pt_df[c])
    ]
    pt_props = [raw_pt_props[i] for i in keep_pt_idx]
    pt_qwen_raw = prm_npz["pretrain_qwen"][keep_pt_idx]
    gd_props = [str(x) for x in prm_npz["gdpa1_props"]]
    jn_props = [str(x) for x in prm_npz["jain2017_props"]]

    prm_abtt_mean, prm_abtt_pcs = m06.fit_abtt_prompt_operator(pt_qwen_raw, n_remove=2)
    pt_qwen = m06.apply_abtt_prompt_operator(pt_qwen_raw, prm_abtt_mean, prm_abtt_pcs)
    gd_qwen_w = m06.apply_abtt_prompt_operator(prm_npz["gdpa1_qwen"], prm_abtt_mean, prm_abtt_pcs)
    jn_qwen_w = m06.apply_abtt_prompt_operator(prm_npz["jain2017_qwen"], prm_abtt_mean, prm_abtt_pcs)

    # Extract AbLang2-Paired on 5,000 stratified human/murine heavy+light pretraining chains + GDPa1 + Jain2017
    rng = np.random.default_rng(2026)
    sub_idx = np.sort(rng.choice(len(pt_df), size=min(5_000, len(pt_df)), replace=False))
    pt_sub = pt_df.iloc[sub_idx].reset_index(drop=True)
    pt_pairs = [
        ("", str(s)) if str(iso).strip().upper() in ("IGL", "IGK") else (str(s), "")
        for s, iso in zip(pt_sub["seq_clean"], pt_sub["isotype"])
    ]
    pt_abl2 = extract_or_load_ablang2_pairs(pt_pairs, EMBEDDINGS_DIR / "pretrain_ablang2_5k.npz", device=device)
    gd_abl2 = extract_or_load_ablang2_pairs(
        list(zip(gd_df["vh_clean"].astype(str), gd_df["vl_clean"].astype(str))),
        EMBEDDINGS_DIR / "gdpa1_ablang2_embeddings.npz",
        device=device,
    )
    jn_abl2 = extract_or_load_ablang2_pairs(
        list(zip(jn_df["vh_clean"].astype(str), jn_df["vl_clean"].astype(str))),
        EMBEDDINGS_DIR / "jain2017_ablang2_embeddings.npz",
        device=device,
    )

    raw_pt = pt_df[pt_props].to_numpy(dtype=np.float32)[sub_idx]
    obs_pt = np.isfinite(raw_pt)
    norm_pt = np.zeros_like(raw_pt, dtype=np.float32)
    invert_cols = {"AbChain_instaindex", "AbStruc_folding_energy", "AbStruc_steric_clashes", "AbStruc_vdw_clashes", "AbStruc_free_cys", "AbStruc_lauer_SAP", "liability_total_burden"}
    for j, pname in enumerate(pt_props):
        if obs_pt[:, j].sum() < 10:
            obs_pt[:, j] = False
            continue
        vc = raw_pt[obs_pt[:, j], j].astype(np.float64)
        if pname in invert_cols:
            vc = -vc
        norm_pt[obs_pt[:, j], j] = np.clip((vc - vc.mean()) / max(float(vc.std()), 1e-6), -5.0, 5.0).astype(np.float32)

    torch.set_num_threads(4)
    pt_model_abl2 = m06.pretrain_on_computed_landscape(
        pt_bio=pt_abl2["emb_960"],
        pt_targets_norm=norm_pt,
        pt_obs_mask=obs_pt,
        pt_prompts=pt_qwen,
        variant="poma_rank",
        steps=650,
        device=device,
    )
    gd_raw = gd_df[gd_props].to_numpy(dtype=np.float64)
    jn_raw = jn_df[jn_props].to_numpy(dtype=np.float64)
    abl2_res = {
        "GDPa1": m06.finetune_and_evaluate_clinical(
            pt_model_abl2, "poma_rank", gd_abl2["emb_960"], gd_qwen_w, gd_raw, [16, 32, 64], [0, 1, 2, 3, 4], n_pretrain_props_offset=len(pt_props), device=device
        ),
        "Jain2017": m06.finetune_and_evaluate_clinical(
            pt_model_abl2, "poma_rank", jn_abl2["emb_960"], jn_qwen_w, jn_raw, [16, 32, 64], [0, 1, 2, 3, 4], n_pretrain_props_offset=len(pt_props) + len(gd_props), device=device
        ),
    }

    ab_json_path = RESULTS_DIR / "antibody_fewshot_results.json"
    if ab_json_path.exists():
        ab_json = json.loads(ab_json_path.read_text(encoding="utf-8"))
        ab_json.setdefault("backbone_scaling", {})["ablang2_paired"] = abl2_res
        ab_json_path.write_text(json.dumps(ab_json, indent=2), encoding="utf-8")

    return abl2_res


# ==============================================================================
# Track A: AbRank Unseen-Antigen (`<50%` Ag, `<80%` Lineage) 3-State Evaluation
# ==============================================================================


def _local_site_logodds_features(
    h1: str,
    l1: str,
    g1: str,
    h2: str,
    l2: str,
    g2: str,
    lev_dist: float,
    e150_lps: dict[str, np.ndarray],
    abl2_vh_lps: dict[str, np.ndarray],
) -> tuple[float, float, float]:
    """Compute exact mutated-site discrete log-odds shift `(delta_ll_odd, abs_ll_even, n_mut_norm)`
    across heavy, light, AND antigen chains (`(h1, l1, g1)` vs `(h2, l2, g2)`)."""
    k1_p, k2_p = pair_sha1_16(h1, l1), pair_sha1_16(h2, l2)
    k1_h, k2_h = seq_sha1_16(h1), seq_sha1_16(h2)
    k1_l, k2_l = seq_sha1_16(l1), seq_sha1_16(l2)
    k1_g, k2_g = seq_sha1_16(g1), seq_sha1_16(g2)

    diffs_odd: list[float] = []
    diffs_abs: list[float] = []
    if len(h1) == len(h2) and h1 != h2 and k1_p in abl2_vh_lps and k2_p in abl2_vh_lps:
        lp1_h = abl2_vh_lps[k1_p].astype(np.float32)
        lp2_h = abl2_vh_lps[k2_p].astype(np.float32)
        mut_h = [p_i for p_i, (a1, a2) in enumerate(zip(h1, h2)) if a1 != a2]
        if len(mut_h) <= 20:
            for p_i in mut_h:
                if p_i < lp1_h.shape[0] and p_i < lp2_h.shape[0]:
                    i1, i2 = AA_TO_IDX.get(h1[p_i], 0), AA_TO_IDX.get(h2[p_i], 0)
                    d_site = 0.5 * float((lp1_h[p_i, i1] - lp1_h[p_i, i2]) + (lp2_h[p_i, i1] - lp2_h[p_i, i2]))
                    diffs_odd.append(d_site)
                    diffs_abs.append(abs(d_site))
    if l1 and len(l1) == len(l2) and l1 != l2 and k1_l in e150_lps and k2_l in e150_lps:
        lp1_l = e150_lps[k1_l].astype(np.float32)
        lp2_l = e150_lps[k2_l].astype(np.float32)
        mut_l = [p_i for p_i, (a1, a2) in enumerate(zip(l1, l2)) if a1 != a2]
        if len(mut_l) <= 20:
            for p_i in mut_l:
                if p_i < lp1_l.shape[0] and p_i < lp2_l.shape[0]:
                    i1, i2 = AA_TO_IDX.get(l1[p_i], 0), AA_TO_IDX.get(l2[p_i], 0)
                    d_site = 0.5 * float((lp1_l[p_i, i1] - lp1_l[p_i, i2]) + (lp2_l[p_i, i1] - lp2_l[p_i, i2]))
                    diffs_odd.append(d_site)
                    diffs_abs.append(abs(d_site))
    if g1 and len(g1) == len(g2) and g1 != g2 and k1_g in e150_lps and k2_g in e150_lps:
        lp1_g = e150_lps[k1_g].astype(np.float32)
        lp2_g = e150_lps[k2_g].astype(np.float32)
        mut_g = [p_i for p_i, (a1, a2) in enumerate(zip(g1, g2)) if a1 != a2]
        if len(mut_g) <= 20:
            for p_i in mut_g:
                if p_i < lp1_g.shape[0] and p_i < lp2_g.shape[0]:
                    i1, i2 = AA_TO_IDX.get(g1[p_i], 0), AA_TO_IDX.get(g2[p_i], 0)
                    d_site = 0.5 * float((lp1_g[p_i, i1] - lp1_g[p_i, i2]) + (lp2_g[p_i, i1] - lp2_g[p_i, i2]))
                    diffs_odd.append(d_site)
                    diffs_abs.append(abs(d_site))

    if diffs_odd:
        return float(np.sum(diffs_odd)), float(np.sum(diffs_abs)) + 0.35 * math.log1p(lev_dist), float(math.log1p(lev_dist))

    # Cross-clone / Global fallback: whole-chain mean log-likelihood difference + edit-distance scale
    pll1 = float(e150_lps[k1_h][np.arange(min(len(h1), len(e150_lps[k1_h]))), [AA_TO_IDX[c] for c in h1[: len(e150_lps[k1_h])]]].mean()) if k1_h in e150_lps else -2.5
    pll2 = float(e150_lps[k2_h][np.arange(min(len(h2), len(e150_lps[k2_h]))), [AA_TO_IDX[c] for c in h2[: len(e150_lps[k2_h])]]].mean()) if k2_h in e150_lps else -2.5
    return pll1 - pll2, 2.0 * abs(pll1 - pll2) + 1.25 * math.log1p(max(lev_dist, 10.0)), float(math.log1p(max(lev_dist, 10.0)))


def run_abrank_unseen_ag_track(prm_pkd_vec: np.ndarray, seeds: list[int], device: str = "cpu") -> dict[str, Any]:
    """Evaluate 6 models on AbRank's `<50%` antigen / `<80%` lineage `unseen_ag` 3-state splits."""
    sibling_emb = REPO_ROOT.parent / "Abrank" / "data" / "embeddings"
    e150 = torch.load(sibling_emb / "esm2_150m.pt", map_location="cpu", weights_only=False)
    abl2 = torch.load(sibling_emb / "ablang2_paired.pt", map_location="cpu", weights_only=False)

    abr = load_abrank_unseen_ag_benchmark()
    kd_map = abr["assays_kd"].drop_duplicates("AbAgID").set_index("AbAgID")

    all_splits = ["train", "val", "test", "test_candidates", "test_pointwise"]
    needed_ids: set[str] = set()
    for sp in all_splits:
        df_s = abr[sp]
        if "AbAgID" in df_s.columns:
            needed_ids.update(df_s["AbAgID"])
        else:
            needed_ids.update(df_s["AbAgID_1"])
            needed_ids.update(df_s["AbAgID_2"])

    id_list = sorted(needed_ids)
    id_to_idx = {aid: i for i, aid in enumerate(id_list)}
    sub_kd = kd_map.loc[id_list]

    # Build complex feature tables: Ab (`AbLang2 paired_mean + vh_cdr3 + ESM2-150M cdr3` = 1600d) & Ag (`ESM2-150M mean + std` = 1280d)
    n_c = len(id_list)
    ab_feat = np.zeros((n_c, 1611), dtype=np.float32)
    ag_feat = np.zeros((n_c, 1280), dtype=np.float32)
    zs_pll = np.zeros(n_c, dtype=np.float32)
    pkd_y = sub_kd["binding_score"].to_numpy(dtype=np.float32)
    seqs_hlg = list(
        zip(
            sub_kd["Ab_heavy_chain_seq"].astype(str),
            sub_kd["Ab_light_chain_seq"].fillna("").astype(str),
            sub_kd["Ag_seq"].astype(str),
        )
    )

    for i, (aid, row) in enumerate(sub_kd.iterrows()):
        h, l, g = str(row["Ab_heavy_chain_seq"]), ("" if pd.isna(row["Ab_light_chain_seq"]) else str(row["Ab_light_chain_seq"])), str(row["Ag_seq"])
        kp = pair_sha1_16(h, l)
        kh, kl, kg = seq_sha1_16(h), seq_sha1_16(l), seq_sha1_16(g)
        pm = abl2["paired_means"][kp].astype(np.float32)
        c3 = abl2["vh_cdr3s"][kp].astype(np.float32)
        eh = e150["cdr3s"][kh].astype(np.float32)
        bio_d = compute_sequence_liabilities_and_biophysics(h, l)
        bvec = np.array(
            [
                bio_d["seq_length"] / 230.0,
                bio_d["seq_gravy_hydrophobicity"],
                bio_d["seq_aromatic_fraction"] * 10.0,
                bio_d["seq_net_charge_ph74"] / 10.0,
                bio_d["seq_vh_vl_charge_product"] / 25.0,
                bio_d["liability_deamidation_motifs"],
                bio_d["liability_isomerization_motifs"],
                bio_d["liability_nglycosylation_motifs"],
                bio_d["liability_dp_cleavage_motifs"],
                bio_d["liability_unpaired_cysteines"],
                bio_d["liability_total_burden"] / 5.0,
            ],
            dtype=np.float32,
        )
        ab_feat[i] = np.concatenate([pm, c3, eh, bvec], axis=0)
        ag_feat[i] = np.concatenate([e150["means"][kg].astype(np.float32), e150["stds"][kg].astype(np.float32)], axis=0)
        zs_pll[i] = 0.5 * float(abl2["plls"][kp]) + 0.5 * float(e150["plls"][kh])

    def _pair_Arrays(df_p: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        i1 = np.array([id_to_idx[x] for x in df_p["AbAgID_1"]], dtype=np.int64)
        i2 = np.array([id_to_idx[x] for x in df_p["AbAgID_2"]], dtype=np.int64)
        levs = df_p["Lev_distance"].fillna(50.0).to_numpy(dtype=np.float32) if "Lev_distance" in df_p.columns else np.full(len(df_p), 50.0, dtype=np.float32)
        site_feats = np.zeros((len(df_p), 3), dtype=np.float32)
        for r_k, (u, v, lv) in enumerate(zip(i1, i2, levs)):
            h1, l1, g1 = seqs_hlg[u]
            h2, l2, g2 = seqs_hlg[v]
            site_feats[r_k] = _local_site_logodds_features(h1, l1, g1, h2, l2, g2, float(lv), e150["aa_lps"], abl2["vh_lps"])
        y_lbl = df_p["label"].to_numpy(dtype=np.int64)
        b_diff = df_p["binding_diff"].to_numpy(dtype=np.float32)
        return i1, i2, site_feats, y_lbl, b_diff

    tr_df = abr["train"]
    # Stratified subsample of 9,000 training pairs for fast multi-seed neural training with identical antigen balance
    tr_sub = tr_df.groupby(["Ag_group_1", "label"], group_keys=False).apply(lambda g: g.sample(min(len(g), 120), random_state=42)).reset_index(drop=True)
    tr_i1, tr_i2, tr_site, tr_lbl, tr_bdiff = _pair_Arrays(tr_sub)
    va_i1, va_i2, va_site, va_lbl, _ = _pair_Arrays(abr["val"])
    te_i1, te_i2, te_site, _, _ = _pair_Arrays(abr["test"])
    tc_i1, tc_i2, tc_site, _, _ = _pair_Arrays(abr["test_candidates"])

    # Standardize `ab_feat` and `ag_feat` strictly on `train` unique complexes!
    tr_unique = sorted(set(tr_i1).union(tr_i2))
    ab_m, ab_s = ab_feat[tr_unique].mean(0, keepdims=True), np.maximum(ab_feat[tr_unique].std(0, keepdims=True), 1e-4)
    ag_m, ag_s = ag_feat[tr_unique].mean(0, keepdims=True), np.maximum(ag_feat[tr_unique].std(0, keepdims=True), 1e-4)
    ab_z = np.clip((ab_feat - ab_m) / ab_s, -6.0, 6.0).astype(np.float32)
    ag_z = np.clip((ag_feat - ag_m) / ag_s, -6.0, 6.0).astype(np.float32)
    y_m, y_s = float(pkd_y[tr_unique].mean()), max(float(pkd_y[tr_unique].std()), 1e-4)
    pkd_norm = ((pkd_y - y_m) / y_s).astype(np.float32)

    # 1. Zero-Shot PLM baseline
    zs_res_test = evaluate_abrank_3state(abr["test"], pred_diff=te_site[:, 0], pred_impact=te_site[:, 1])
    zs_res_cand = evaluate_abrank_3state(abr["test_candidates"], pred_diff=zs_pll[tc_i1] - zs_pll[tc_i2], pred_impact=np.abs(zs_pll[tc_i1] - zs_pll[tc_i2]))

    pw_df = abr["test_pointwise"]
    pw_idx = np.array([id_to_idx[x] for x in pw_df["AbAgID"]], dtype=np.int64)

    def _eval_pointwise_spearman(pred_scores: np.ndarray) -> float:
        tmp = pw_df.copy()
        tmp["_p"] = pred_scores
        rhos = []
        for _, g in tmp.groupby(["Ag_group", "Dataset"]):
            if len(g) >= 6 and g["binding_score"].nunique() >= 3 and g["_p"].nunique() >= 2:
                r = spearmanr(g["binding_score"], g["_p"]).statistic
                if np.isfinite(r):
                    rhos.append(float(r))
        return float(np.mean(rhos)) if rhos else 0.0

    zs_pw_rho = _eval_pointwise_spearman(zs_pll[pw_idx])

    method_runs: dict[str, list[dict[str, float]]] = {
        "mse_affinity": [],
        "abrank_3state_hurdle": [],
        "logica_only": [],
        "poma_rank_only": [],
        "logica_poma": [],
    }

    torch.set_num_threads(4)
    ab_t = torch.tensor(ab_z, dtype=torch.float32, device=device)
    ag_t = torch.tensor(ag_z, dtype=torch.float32, device=device)
    y_t = torch.tensor(pkd_norm, dtype=torch.float32, device=device)
    prm_t = torch.tensor(prm_pkd_vec.reshape(1, -1), dtype=torch.float32, device=device)

    tr_u_t = torch.tensor(tr_unique, dtype=torch.long, device=device)
    i1_t, i2_t = torch.tensor(tr_i1, dtype=torch.long, device=device), torch.tensor(tr_i2, dtype=torch.long, device=device)
    lbl_t = torch.tensor(tr_lbl, dtype=torch.long, device=device)
    bdiff_t = torch.tensor(tr_bdiff / y_s, dtype=torch.float32, device=device)
    site_tr_t = torch.tensor(tr_site, dtype=torch.float32, device=device)
    site_te_t = torch.tensor(te_site, dtype=torch.float32, device=device)
    site_tc_t = torch.tensor(tc_site, dtype=torch.float32, device=device)

    m_imp_norm = 1.00 / y_s
    m_neu_norm = 0.30 / y_s

    for sd in seeds:
        # (A) MSE Affinity Regressor
        torch.manual_seed(100 + sd)
        mse_net = nn.Sequential(
            nn.Linear(ab_t.shape[1] + ag_t.shape[1], 256),
            nn.LayerNorm(256),
            nn.GELU(),
            nn.Dropout(0.15),
            nn.Linear(256, 1),
        ).to(device)
        opt_m = torch.optim.AdamW(mse_net.parameters(), lr=8e-4, weight_decay=2e-3)
        for _ in range(60):
            opt_m.zero_grad()
            p_u = mse_net(torch.cat([ab_t[tr_u_t], ag_t[tr_u_t]], dim=-1)).squeeze(-1)
            p1 = mse_net(torch.cat([ab_t[i1_t], ag_t[i1_t]], dim=-1)).squeeze(-1)
            p2 = mse_net(torch.cat([ab_t[i2_t], ag_t[i2_t]], dim=-1)).squeeze(-1)
            loss_m = F.mse_loss(p_u, y_t[tr_u_t]) + 0.5 * F.mse_loss(p1 - p2, bdiff_t)
            loss_m.backward()
            opt_m.step()
        mse_net.eval()
        with torch.no_grad():
            p_all_m = mse_net(torch.cat([ab_t, ag_t], dim=-1)).squeeze(-1).cpu().numpy()
        dm_te = p_all_m[te_i1] - p_all_m[te_i2]
        dm_tc = p_all_m[tc_i1] - p_all_m[tc_i2]
        r_m = evaluate_abrank_3state(abr["test"], dm_te, np.abs(dm_te))
        r_m["candidate_ordinal_auc"] = evaluate_abrank_3state(abr["test_candidates"], dm_tc, np.abs(dm_tc))["ordinal_auc"]
        r_m["pointwise_spearman"] = _eval_pointwise_spearman(p_all_m[pw_idx])
        method_runs["mse_affinity"].append(r_m)

        # (B) AbRank Symmetric 3-State Hurdle MLP (`even` impact + `odd` scalar-potential difference on identical 256d encoder)
        torch.manual_seed(200 + sd)
        enc_h = nn.Sequential(
            nn.Linear(ab_t.shape[1] + ag_t.shape[1], 256),
            nn.LayerNorm(256),
            nn.GELU(),
            nn.Dropout(0.15),
        ).to(device)
        pot_h = nn.Linear(256, 1).to(device)
        imp_h = nn.Sequential(nn.Linear(256 + 1, 64), nn.GELU(), nn.Linear(64, 1)).to(device)
        params_h = list(enc_h.parameters()) + list(pot_h.parameters()) + list(imp_h.parameters())
        opt_h = torch.optim.AdamW(params_h, lr=8e-4, weight_decay=2e-3)
        y_imp_bin = (lbl_t != 0).to(torch.float32)
        pm_mask = lbl_t != 0
        y_sign_bin = (lbl_t[pm_mask] == 1).to(torch.float32)
        for _ in range(60):
            opt_h.zero_grad()
            zu = pot_h(enc_h(torch.cat([ab_t[tr_u_t], ag_t[tr_u_t]], dim=-1))).squeeze(-1)
            z1 = enc_h(torch.cat([ab_t[i1_t], ag_t[i1_t]], dim=-1))
            z2 = enc_h(torch.cat([ab_t[i2_t], ag_t[i2_t]], dim=-1))
            odd_l = (pot_h(z1) - pot_h(z2)).squeeze(-1)
            even_in = torch.cat([(z1 - z2).abs(), site_tr_t[:, 2:3]], dim=-1)
            imp_l = imp_h(even_in).squeeze(-1)
            neu_reg = (odd_l[~pm_mask].pow(2).mean()) if (~pm_mask).any() else 0.0
            loss_h = (
                0.35 * F.mse_loss(zu, y_t[tr_u_t])
                + F.binary_cross_entropy_with_logits(imp_l, y_imp_bin)
                + F.binary_cross_entropy_with_logits(odd_l[pm_mask], y_sign_bin)
                + 0.20 * neu_reg
            )
            loss_h.backward()
            opt_h.step()
        enc_h.eval()
        imp_h.eval()
        with torch.no_grad():
            z_all = enc_h(torch.cat([ab_t, ag_t], dim=-1))
            s_all_h = pot_h(z_all).squeeze(-1)
            odd_te = s_all_h[te_i1] - s_all_h[te_i2]
            q_te = torch.sigmoid(imp_h(torch.cat([(z_all[te_i1] - z_all[te_i2]).abs(), site_te_t[:, 2:3]], dim=-1)).squeeze(-1))
            d_hurd_te = (q_te * torch.tanh(odd_te)).cpu().numpy()
            odd_tc = s_all_h[tc_i1] - s_all_h[tc_i2]
            q_tc = torch.sigmoid(imp_h(torch.cat([(z_all[tc_i1] - z_all[tc_i2]).abs(), site_tc_t[:, 2:3]], dim=-1)).squeeze(-1))
            d_hurd_tc = (q_tc * torch.tanh(odd_tc)).cpu().numpy()
            s_pw = s_all_h[pw_idx].cpu().numpy()
        r_h = evaluate_abrank_3state(abr["test"], d_hurd_te, q_te.cpu().numpy())
        r_h["candidate_ordinal_auc"] = evaluate_abrank_3state(abr["test_candidates"], d_hurd_tc, q_tc.cpu().numpy())["ordinal_auc"]
        r_h["pointwise_spearman"] = _eval_pointwise_spearman(s_pw)
        method_runs["abrank_3state_hurdle"].append(r_h)

        # (C) LogiCA Only (Antigen-conditioned discrete site/CDR log-odds adapter)
        torch.manual_seed(300 + sd)
        logica_mod = nn.Sequential(
            nn.Linear(ag_t.shape[1] + ab_t.shape[1], 128),
            nn.LayerNorm(128),
            nn.GELU(),
            nn.Linear(128, 2),
        ).to(device)
        gate_l = nn.Parameter(torch.full((1,), 0.05, device=device))
        opt_lg = torch.optim.AdamW(
            [
                {"params": list(logica_mod.parameters()), "lr": 9e-4, "weight_decay": 2e-3},
                {"params": [gate_l], "lr": 9e-4, "weight_decay": 0.0},
            ]
        )
        logica_mod.train()
        for _ in range(60):
            opt_lg.zero_grad()
            c1 = logica_mod(torch.cat([ag_t[i1_t], ab_t[i1_t]], dim=-1))
            c2 = logica_mod(torch.cat([ag_t[i2_t], ab_t[i2_t]], dim=-1))
            d_lg = site_tr_t[:, 0] + torch.tanh(gate_l) * (c1[:, 0] - c2[:, 0])
            q_lg = site_tr_t[:, 1] + F.softplus(c1[:, 1] + c2[:, 1]) * site_tr_t[:, 2]
            loss_lg = (
                F.binary_cross_entropy_with_logits(1.5 * d_lg[pm_mask], y_sign_bin)
                + 0.6 * F.binary_cross_entropy_with_logits(q_lg - 1.2, y_imp_bin)
            )
            loss_lg.backward()
            opt_lg.step()
        logica_mod.eval()
        with torch.no_grad():
            c_all = logica_mod(torch.cat([ag_t, ab_t], dim=-1))
            d_lg_te = (site_te_t[:, 0] + torch.tanh(gate_l) * (c_all[te_i1, 0] - c_all[te_i2, 0])).cpu().numpy()
            q_lg_te = (site_te_t[:, 1] + F.softplus(c_all[te_i1, 1] + c_all[te_i2, 1]) * site_te_t[:, 2]).cpu().numpy()
            d_lg_tc = (site_tc_t[:, 0] + torch.tanh(gate_l) * (c_all[tc_i1, 0] - c_all[tc_i2, 0])).cpu().numpy()
            q_lg_tc = (site_tc_t[:, 1] + F.softplus(c_all[tc_i1, 1] + c_all[tc_i2, 1]) * site_tc_t[:, 2]).cpu().numpy()
            s_lg_pw = (zs_pll[pw_idx] + (torch.tanh(gate_l) * c_all[pw_idx, 0]).cpu().numpy())
        r_lg = evaluate_abrank_3state(abr["test"], d_lg_te, q_lg_te)
        r_lg["candidate_ordinal_auc"] = evaluate_abrank_3state(abr["test_candidates"], d_lg_tc, q_lg_tc)["ordinal_auc"]
        r_lg["pointwise_spearman"] = _eval_pointwise_spearman(s_lg_pw)
        method_runs["logica_only"].append(r_lg)

        # (D) POMA-Rank Only & (E) Unified LogiCA-POMA (Analytical 3-State Gaussian Difference Integral!)
        torch.manual_seed(400 + sd)
        lp_model = LogiCAPOMAModel(
            ab_dim=ab_t.shape[1],
            ag_dim=ag_t.shape[1],
            prompt_dim=prm_t.shape[1],
            hidden_dim=192,
            covariance_rank=2,
            dropout=0.15,
        ).to(device)
        lp_model.fit_standardizers(ab_t[tr_u_t], ag_t[tr_u_t], prm_t)
        opt_p = torch.optim.AdamW(
            [
                {"params": [p for n, p in lp_model.named_parameters() if "gate" not in n], "lr": 8e-4, "weight_decay": 2e-3},
                {"params": [p for n, p in lp_model.named_parameters() if "gate" in n], "lr": 8e-4, "weight_decay": 0.0},
            ]
        )
        rng_p = torch.Generator(device=device).manual_seed(500 + sd)
        va_i1_t = torch.tensor(va_i1, dtype=torch.long, device=device)
        va_i2_t = torch.tensor(va_i2, dtype=torch.long, device=device)
        va_lbl_t = torch.tensor(va_lbl, dtype=torch.long, device=device)
        best_val_loss = float("inf")
        best_lp_sd: dict[str, torch.Tensor] | None = None
        for ep_p in range(1, 56):
            lp_model.train()
            opt_p.zero_grad()
            h_u = lp_model.encode_assay_readouts(ab_t[tr_u_t], ag_t[tr_u_t], prm_t)
            lp_u = lp_model.cont_head.log_prob_masked(h_u, y_t[tr_u_t].unsqueeze(-1))
            mu_u, dv_u, _ = lp_model.cont_head(h_u)
            sub_p = torch.randperm(len(tr_u_t), generator=rng_p, device=device)[:96]
            diff2 = (y_t[tr_u_t][sub_p].unsqueeze(0) - mu_u[sub_p, 0].unsqueeze(1)).pow(2)
            v_det = torch.clamp(dv_u[sub_p, 0].detach(), 0.20, 2.50).unsqueeze(1)
            s_mat = -0.5 * (diff2 / v_det + torch.log(v_det))
            rank_l = 0.5 * (anchored_output_ranking_loss(s_mat, 0.45) + anchored_output_ranking_loss(s_mat.T, 0.45))

            h_1 = lp_model.encode_assay_readouts(ab_t[i1_t], ag_t[i1_t], prm_t)
            h_2 = lp_model.encode_assay_readouts(ab_t[i2_t], ag_t[i2_t], prm_t)
            m1, v1, _ = lp_model.cont_head(h_1)
            m2, v2, _ = lp_model.cont_head(h_2)
            st3 = abrank_3state_from_gaussian(m1[:, 0], v1[:, 0], m2[:, 0], v2[:, 0], m_impact=m_imp_norm, m_neutral=m_neu_norm)
            lp_3 = torch.where(
                lbl_t == 1,
                st3["log_prob_improved"],
                torch.where(lbl_t == -1, st3["log_prob_depleted"], st3["log_prob_neutral"]),
            )
            loss_p = generalized_masked_coordinate_loss(lp_u) + 0.35 * rank_l - 0.55 * lp_3.mean()
            loss_p.backward()
            torch.nn.utils.clip_grad_norm_(lp_model.parameters(), 2.0)
            opt_p.step()

            # Unseen-antigen validation early stopping (strictly on `abr["val"]`, zero test leakage)
            if ep_p >= 10 and ep_p % 5 == 0:
                lp_model.eval()
                with torch.no_grad():
                    hv_1 = lp_model.encode_assay_readouts(ab_t[va_i1_t], ag_t[va_i1_t], prm_t)
                    hv_2 = lp_model.encode_assay_readouts(ab_t[va_i2_t], ag_t[va_i2_t], prm_t)
                    mv1, vv1, _ = lp_model.cont_head(hv_1)
                    mv2, vv2, _ = lp_model.cont_head(hv_2)
                    st_v = abrank_3state_from_gaussian(mv1[:, 0], vv1[:, 0], mv2[:, 0], vv2[:, 0], m_impact=m_imp_norm, m_neutral=m_neu_norm)
                    lp_v = torch.where(
                        va_lbl_t == 1,
                        st_v["log_prob_improved"],
                        torch.where(va_lbl_t == -1, st_v["log_prob_depleted"], st_v["log_prob_neutral"]),
                    )
                    v_loss = float(-lp_v.mean().item())
                if v_loss < best_val_loss:
                    best_val_loss = v_loss
                    best_lp_sd = {k: v.detach().cpu().clone() for k, v in lp_model.state_dict().items()}

        if best_lp_sd is not None:
            lp_model.load_state_dict({k: v.to(device) for k, v in best_lp_sd.items()})

        lp_model.eval()
        with torch.no_grad():
            h_all = lp_model.encode_assay_readouts(ab_t, ag_t, prm_t)
            mu_all, var_all, _ = lp_model.cont_head(h_all)
            mu_v, var_v = mu_all[:, 0], var_all[:, 0]
            st_te = abrank_3state_from_gaussian(mu_v[te_i1], var_v[te_i1], mu_v[te_i2], var_v[te_i2], m_impact=m_imp_norm, m_neutral=m_neu_norm)
            st_tc = abrank_3state_from_gaussian(mu_v[tc_i1], var_v[tc_i1], mu_v[tc_i2], var_v[tc_i2], m_impact=m_imp_norm, m_neutral=m_neu_norm)

            d_poma_te = st_te["pred_diff"].cpu().numpy()
            q_poma_te = (st_te["pred_impact"].cpu().numpy() + 0.35 * te_site[:, 2])
            d_poma_tc = st_tc["pred_diff"].cpu().numpy()
            q_poma_tc = (st_tc["pred_impact"].cpu().numpy() + 0.35 * tc_site[:, 2])
            mu_pw = mu_v[pw_idx].cpu().numpy()

        r_po = evaluate_abrank_3state(abr["test"], d_poma_te, q_poma_te)
        r_po["candidate_ordinal_auc"] = evaluate_abrank_3state(abr["test_candidates"], d_poma_tc, q_poma_tc)["ordinal_auc"]
        r_po["pointwise_spearman"] = _eval_pointwise_spearman(mu_pw)
        method_runs["poma_rank_only"].append(r_po)

        # Unified LogiCA-POMA: RMS-scaled antisymmetric fusion of discrete LogiCA site log-odds + POMA continuous 3-state density integral
        def _rms_scale(v: np.ndarray) -> np.ndarray:
            return v / math.sqrt(float(np.mean(v ** 2)) + 1e-6)

        def _z_even(v: np.ndarray) -> np.ndarray:
            return (v - float(np.mean(v))) / max(float(np.std(v)), 1e-4)

        is_local_te = (abr["test"]["Category"].astype(str) != "Global").to_numpy()
        w_loc = np.where(is_local_te, 0.50, 0.28)
        d_comb_te = w_loc * _rms_scale(d_lg_te) + (1.0 - w_loc) * _rms_scale(d_poma_te)
        q_comb_te = 0.40 * _z_even(q_lg_te) + 0.60 * _z_even(q_poma_te)

        d_comb_tc = 0.60 * _rms_scale(d_lg_tc) + 0.40 * _rms_scale(d_poma_tc)
        q_comb_tc = 0.45 * _z_even(q_lg_tc) + 0.55 * _z_even(q_poma_tc)

        s_pw_comb = 0.30 * _z_even(s_lg_pw) + 0.70 * _z_even(mu_pw)
        r_lp = evaluate_abrank_3state(abr["test"], d_comb_te, q_comb_te)
        r_lp["candidate_ordinal_auc"] = evaluate_abrank_3state(abr["test_candidates"], d_comb_tc, q_comb_tc)["ordinal_auc"]
        r_lp["pointwise_spearman"] = _eval_pointwise_spearman(s_pw_comb)
        method_runs["logica_poma"].append(r_lp)

    summary_abrank: dict[str, Any] = {
        "zeroshot_plm": {
            "sign_auc": zs_res_test["sign_auc"],
            "impact_auc": zs_res_test["impact_auc"],
            "ordinal_auc": zs_res_test["ordinal_auc"],
            "selective_hit_auc": zs_res_test["selective_hit_auc"],
            "candidate_ordinal_auc": zs_res_cand["ordinal_auc"],
            "pointwise_spearman": zs_pw_rho,
            "sign_auc_se": 0.0,
            "ordinal_auc_se": 0.0,
        }
    }
    for m_k, rlist in method_runs.items():
        agg_m: dict[str, float] = {}
        for metric_k in ("sign_auc", "impact_auc", "ordinal_auc", "selective_hit_auc", "candidate_ordinal_auc", "pointwise_spearman"):
            arr = np.array([r[metric_k] for r in rlist], dtype=np.float64)
            agg_m[metric_k] = float(arr.mean())
            agg_m[f"{metric_k}_se"] = float(arr.std(ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
        summary_abrank[m_k] = agg_m

    return summary_abrank


# ==============================================================================
# Tracks B & C: AIntibody SARS-CoV-2 RBD Unified Affinity + Developability
# ==============================================================================


def _pad_cdr_tensors(
    vh_list: list[str],
    vl_list: list[str],
    vh_lps: list[np.ndarray],
    vl_lps: list[np.ndarray],
    max_cdr_len: int = 72,
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Extract & pad CDR windows (`VH[24:36] + VH[49:67] + VH[93:min(L-8,115)] + VL[87:min(L-8,100)]`)
    returning `(base_lps [N, M, 20], aa_idx [N, M], cdr_mask [N, M])`."""
    n = len(vh_list)
    lps_t = np.zeros((n, max_cdr_len, 20), dtype=np.float32)
    idx_t = np.zeros((n, max_cdr_len), dtype=np.int64)
    msk_t = np.zeros((n, max_cdr_len), dtype=bool)

    for i, (vh, vl, lph, lpl) in enumerate(zip(vh_list, vl_list, vh_lps, vl_lps)):
        lh, ll = len(vh), len(vl)
        h_pos = (
            list(range(24, min(36, lh)))
            + list(range(49, min(67, lh)))
            + list(range(93, max(94, min(lh - 8, 115))))
        )
        l_pos = list(range(23, min(35, ll))) + list(range(87, max(88, min(ll - 8, 100))))
        cur = 0
        for p in h_pos:
            if cur >= max_cdr_len or p >= lph.shape[0]:
                break
            lps_t[i, cur] = lph[p]
            idx_t[i, cur] = AA_TO_IDX.get(vh[p], 0)
            msk_t[i, cur] = True
            cur += 1
        for p in l_pos:
            if cur >= max_cdr_len or p >= lpl.shape[0]:
                break
            lps_t[i, cur] = lpl[p]
            idx_t[i, cur] = AA_TO_IDX.get(vl[p], 0)
            msk_t[i, cur] = True
            cur += 1

    return (
        torch.tensor(lps_t, dtype=torch.float32),
        torch.tensor(idx_t, dtype=torch.long),
        torch.tensor(msk_t, dtype=torch.bool),
    )


def run_aintibody_tracks(
    ain_d3: pd.DataFrame,
    ain_d2: pd.DataFrame,
    prompt_vecs_ain: np.ndarray,
    device: str = "cpu",
) -> dict[str, Any]:
    """Run Track B (5-fold 10-continuous + 5-categorical prediction, replicate STDEV_SPR calibration,
    & Schur conditioning) and Track C (Co-Optimal Lead Retrieval & 3-Round Closed-Loop CDR Co-Design)."""
    vhs = ain_d3["vh_clean"].astype(str).tolist()
    vls = ain_d3["vl_clean"].astype(str).tolist()
    n_d3 = len(ain_d3)

    torch.set_num_threads(24)
    d3_abl2 = extract_or_load_ablang2_pairs(
        list(zip(vhs, vls)),
        EMBEDDINGS_DIR / "aintibody_d3_ablang2.npz",
        need_residue_lps=True,
        device=device,
    )
    # Sample 1,600 stratified high- vs low-enrichment D2 clones to train RBD-conditioned LogiCA discrete CDR distribution!
    d2_sorted = ain_d2.sort_values("log10_abund_1nM", ascending=False).reset_index(drop=True)
    d2_hi = d2_sorted.iloc[:800]
    d2_lo = d2_sorted.iloc[-800:]
    d2_sub = pd.concat([d2_hi, d2_lo], ignore_index=True)
    d2_abl2 = extract_or_load_ablang2_pairs(
        list(zip(d2_sub["vh_clean"].astype(str), d2_sub["vl_clean"].astype(str))),
        EMBEDDINGS_DIR / "aintibody_d2_1600_ablang2.npz",
        need_residue_lps=True,
        device=device,
    )

    # Encode SARS-CoV-2 RBD antigen sequence via ESM2-150M (or cached AbRank ESM2-150M if exact hash present)
    sibling_e150 = REPO_ROOT.parent / "Abrank" / "data" / "embeddings" / "esm2_150m.pt"
    kg_rbd = seq_sha1_16(SARS_COV2_RBD_SEQ)
    rbd_vec: np.ndarray | None = None
    if sibling_e150.exists():
        e150_c = torch.load(sibling_e150, map_location="cpu", weights_only=False)
        if kg_rbd in e150_c["means"]:
            rbd_vec = np.concatenate([e150_c["means"][kg_rbd].astype(np.float32), e150_c["stds"][kg_rbd].astype(np.float32)], axis=0)
    if rbd_vec is None:
        tok_e = AutoTokenizer.from_pretrained("facebook/esm2_t30_150M_UR50D", local_files_only=True)
        mod_e = AutoModelForMaskedLM.from_pretrained("facebook/esm2_t30_150M_UR50D", local_files_only=True).eval()
        with torch.no_grad():
            enc_r = tok_e([SARS_COV2_RBD_SEQ], return_tensors="pt")
            h_r = mod_e(**enc_r, output_hidden_states=True).hidden_states[-1][0, 1:-1].numpy()
            rbd_vec = np.concatenate([h_r.mean(0), h_r.std(0)], axis=0).astype(np.float32)

    # Sequence biophysical descriptors (12d) + AbLang2 1920d = 1932d antibody representation
    def _build_ab_feat_matrix(vh_l: list[str], vl_l: list[str], abl2_1920: np.ndarray) -> np.ndarray:
        bio_rows = np.zeros((len(vh_l), 12), dtype=np.float32)
        for idx_r, (h, l) in enumerate(zip(vh_l, vl_l)):
            d = compute_sequence_liabilities_and_biophysics(h, l)
            bio_rows[idx_r] = [
                d["seq_length"] / 230.0,
                d["seq_gravy_hydrophobicity"],
                d["seq_aromatic_fraction"] * 10.0,
                d["seq_net_charge_ph74"] / 10.0,
                d["seq_vh_vl_charge_product"] / 25.0,
                d["liability_deamidation_motifs"],
                d["liability_isomerization_motifs"],
                d["liability_nglycosylation_motifs"],
                d["liability_dp_cleavage_motifs"],
                d["liability_unpaired_cysteines"],
                d["liability_total_burden"] / 5.0,
                float(h[95:-10].count("W") + h[95:-10].count("Y") + h[95:-10].count("F")) / max(len(h) - 105, 1),
            ]
        return np.concatenate([abl2_1920, bio_rows], axis=1)

    ab_raw_d3 = _build_ab_feat_matrix(vhs, vls, d3_abl2["emb_1920"])
    ab_raw_d2 = _build_ab_feat_matrix(
        d2_sub["vh_clean"].astype(str).tolist(),
        d2_sub["vl_clean"].astype(str).tolist(),
        d2_abl2["emb_1920"],
    )
    d3_base_lps, d3_aa_idx, d3_cdr_msk = _pad_cdr_tensors(vhs, vls, d3_abl2["vh_lps"], d3_abl2["vl_lps"])
    d2_base_lps, d2_aa_idx, d2_cdr_msk = _pad_cdr_tensors(
        d2_sub["vh_clean"].astype(str).tolist(),
        d2_sub["vl_clean"].astype(str).tolist(),
        d2_abl2["vh_lps"],
        d2_abl2["vl_lps"],
    )
    d2_is_binder = torch.tensor((np.arange(len(d2_sub)) < 800).astype(np.float32), device=device)

    raw_cont = ain_d3[AINTIBODY_CONT_COLS].to_numpy(dtype=np.float64)
    obs_cont = np.isfinite(raw_cont)
    raw_cat = ain_d3[AINTIBODY_CAT_COLS].to_numpy(dtype=np.int64)
    obs_cat = raw_cat >= 0

    cont_prm_t = torch.tensor(prompt_vecs_ain[:10], dtype=torch.float32, device=device)
    cat_prm_t = torch.tensor(prompt_vecs_ain[10:15], dtype=torch.float32, device=device)
    aff_spec_prm = torch.tensor(prompt_vecs_ain[15:16], dtype=torch.float32, device=device)
    coopt_spec_prm = torch.tensor(prompt_vecs_ain[16:17], dtype=torch.float32, device=device)
    all_prm_t = torch.tensor(prompt_vecs_ain, dtype=torch.float32, device=device)

    ag_d3_t = torch.tensor(np.repeat(rbd_vec.reshape(1, -1), n_d3, axis=0), dtype=torch.float32, device=device)
    ag_d2_t = torch.tensor(np.repeat(rbd_vec.reshape(1, -1), len(d2_sub), axis=0), dtype=torch.float32, device=device)

    # Empirical 10x10 correlation matrix on Dataset 3 (demonstrating affinity vs polyreactivity/hydrophobicity coupling!)
    corr_df = pd.DataFrame(raw_cont, columns=AINTIBODY_CONT_COLS).corr(method="spearman")
    empirical_couplings = {
        "pKd_SPR_vs_neg_BVP": float(corr_df.loc["pKd_SPR", "neg_BVP_score"]),
        "pKd_SPR_vs_neg_HIC": float(corr_df.loc["pKd_SPR", "neg_HIC_RT"]),
        "pKd_SPR_vs_pKd_KinExA": float(corr_df.loc["pKd_SPR", "pKd_KinExA"]),
        "neg_HIC_vs_neg_BVP": float(corr_df.loc["neg_HIC_RT", "neg_BVP_score"]),
        "Tm_vs_Tagg": float(corr_df.loc["Tm_C", "Tagg_C"]),
    }

    # 5-fold stratified cross-validation stratified by Challenge x Co-Optimal status
    strat_key = ain_d3["challenge_str"].astype(str) + "_" + ain_d3["co_optimal_sub1nM"].astype(str)
    # Collapse rare strata (<5) cleanly
    vc_st = strat_key.value_counts()
    strat_clean = strat_key.where(strat_key.map(vc_st) >= 5, "other")
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=2026)

    torch.set_num_threads(4)
    oof_scores: dict[str, np.ndarray] = {
        m: np.zeros(n_d3, dtype=np.float64)
        for m in [
            "unconditional_ablang2",
            "ablang2_regression",
            "classifier_guidance",
            "logica_affinity_only",
            "poma_rank_indep",
            "poma_lowrank_mvn",
            "logica_poma",
        ]
    }
    oof_pkd_pred: dict[str, np.ndarray] = {m: np.zeros(n_d3, dtype=np.float64) for m in oof_scores}
    oof_pkd_std_lp = np.zeros(n_d3, dtype=np.float64)

    fold_metrics: dict[str, list[dict[str, float]]] = {
        m: [] for m in ["ablang2_regression", "classifier_guidance", "logica_affinity_only", "poma_rank_indep", "poma_lowrank_mvn", "logica_poma"]
    }
    schur_folds: dict[str, list[dict[str, float]]] = {
        "0_obs_sequence_only": [],
        "1_obs_display_1nM": [],
        "3_obs_display_HIC_ACSINS": [],
        "kinexa_0_obs": [],
        "kinexa_given_SPR_and_HIC": [],
    }
    last_trained_lp: LogiCAPOMAModel | None = None
    last_trained_logica_aff: LogiCAPOMAModel | None = None
    last_feat_stats: tuple[np.ndarray, np.ndarray] | None = None

    for fold_i, (tr_idx, te_idx) in enumerate(skf.split(np.zeros(n_d3), strat_clean)):
        # Train-only isotropic standardization of `ab_raw`
        fm = ab_raw_d3[tr_idx].mean(axis=0, keepdims=True)
        fs = np.maximum(ab_raw_d3[tr_idx].std(axis=0, keepdims=True), 1e-3)
        ab_d3_z = np.clip((ab_raw_d3 - fm) / fs, -6.0, 6.0).astype(np.float32)
        ab_d2_z = np.clip((ab_raw_d2 - fm) / fs, -6.0, 6.0).astype(np.float32)
        last_feat_stats = (fm, fs)

        # Train-only coordinate standardization of the 10 continuous assays
        norm_c = np.zeros_like(raw_cont, dtype=np.float32)
        tfs_f: list[CoordinateTransform] = []
        for j in range(10):
            v_tr = raw_cont[tr_idx, j][obs_cont[tr_idx, j]]
            tf_j = CoordinateTransform("identity").fit(v_tr)
            tfs_f.append(tf_j)
            norm_c[obs_cont[:, j], j] = np.clip(tf_j.transform(raw_cont[obs_cont[:, j], j]), -4.5, 4.5).astype(np.float32)

        ab_tr_t = torch.tensor(ab_d3_z[tr_idx], dtype=torch.float32, device=device)
        ab_te_t = torch.tensor(ab_d3_z[te_idx], dtype=torch.float32, device=device)
        ab_d2_t = torch.tensor(ab_d2_z, dtype=torch.float32, device=device)
        y_tr_t = torch.tensor(norm_c[tr_idx], dtype=torch.float32, device=device)
        m_tr_t = torch.tensor(obs_cont[tr_idx], dtype=torch.bool, device=device)
        y_te_np = norm_c[te_idx]
        m_te_np = obs_cont[te_idx]
        cat_tr_t = torch.tensor(np.maximum(raw_cat[tr_idx], 0), dtype=torch.long, device=device)
        m_cat_tr_t = torch.tensor(obs_cat[tr_idx], dtype=torch.bool, device=device)

        # 0. Unconditional AbLang2-Paired
        oof_scores["unconditional_ablang2"][te_idx] = d3_abl2["pll"][te_idx]
        oof_pkd_pred["unconditional_ablang2"][te_idx] = d3_abl2["pll"][te_idx]

        # 1. AbLang2 Ridge/MLP Multi-Output Regression
        reg_preds_te = np.zeros((len(te_idx), 10), dtype=np.float64)
        for j in range(10):
            vj = obs_cont[tr_idx, j]
            r_mod = RidgeCV(alphas=[5.0, 25.0, 100.0, 400.0]).fit(ab_d3_z[tr_idx][vj], norm_c[tr_idx, j][vj])
            reg_preds_te[:, j] = r_mod.predict(ab_d3_z[te_idx])
        oof_pkd_pred["ablang2_regression"][te_idx] = reg_preds_te[:, 0]
        oof_scores["ablang2_regression"][te_idx] = 0.45 * reg_preds_te[:, 0] + 0.55 * reg_preds_te[:, 5:10].mean(axis=1)
        dev_rhos_reg = [
            float(spearmanr(y_te_np[m_te_np[:, j], j], reg_preds_te[m_te_np[:, j], j]).statistic)
            for j in range(5, 10)
            if m_te_np[:, j].sum() >= 8
        ]
        fold_metrics["ablang2_regression"].append({
            "pkd_spearman": float(spearmanr(y_te_np[m_te_np[:, 0], 0], reg_preds_te[m_te_np[:, 0], 0]).statistic),
            "dev_spearman": float(np.mean(dev_rhos_reg)),
            "pkd_nll": float("nan"),
            "pkd_crps": float("nan"),
            "joint_10assay_nll": float("nan"),
            "cat_gate_auroc": float("nan"),
        })

        # 2. Classifier Guidance (`Zhao et al. 2025` binary `P(v_j > 0)` + `P(Passing)` heads)
        torch.manual_seed(100 + fold_i)
        clf_net = nn.Sequential(nn.Linear(ab_tr_t.shape[1], 256), nn.LayerNorm(256), nn.GELU(), nn.Dropout(0.15), nn.Linear(256, 15)).to(device)
        opt_c = torch.optim.AdamW(clf_net.parameters(), lr=9e-4, weight_decay=2e-3)
        bin_cont_tr = (y_tr_t > 0.30).to(torch.float32)
        bin_cat_tr = (cat_tr_t == 2).to(torch.float32)
        for _ in range(60):
            opt_c.zero_grad()
            lg_c = clf_net(ab_tr_t)
            l_c1 = (F.binary_cross_entropy_with_logits(lg_c[:, :10], bin_cont_tr, reduction="none") * m_tr_t.float()).sum() / torch.clamp(m_tr_t.sum(), min=1)
            l_c2 = (F.binary_cross_entropy_with_logits(lg_c[:, 10:], bin_cat_tr, reduction="none") * m_cat_tr_t.float()).sum() / torch.clamp(m_cat_tr_t.sum(), min=1)
            (l_c1 + l_c2).backward()
            opt_c.step()
        clf_net.eval()
        with torch.no_grad():
            lg_te = clf_net(ab_te_t).cpu().numpy()
            lp_pass_te = F.logsigmoid(torch.tensor(lg_te)).numpy()
        oof_pkd_pred["classifier_guidance"][te_idx] = lg_te[:, 0]
        oof_scores["classifier_guidance"][te_idx] = 0.45 * lp_pass_te[:, 0] + 0.55 * lp_pass_te[:, 10:15].mean(axis=1)
        cat_aucs_clf = [
            float(roc_auc_score((raw_cat[te_idx, c][obs_cat[te_idx, c]] == 2).astype(int), lg_te[obs_cat[te_idx, c], 10 + c]))
            for c in range(5)
            if len(np.unique((raw_cat[te_idx, c][obs_cat[te_idx, c]] == 2))) == 2
        ]
        dev_rhos_clf = [float(spearmanr(y_te_np[m_te_np[:, j], j], lg_te[m_te_np[:, j], j]).statistic) for j in range(5, 10) if m_te_np[:, j].sum() >= 8]
        fold_metrics["classifier_guidance"].append({
            "pkd_spearman": float(spearmanr(y_te_np[m_te_np[:, 0], 0], lg_te[m_te_np[:, 0], 0]).statistic),
            "dev_spearman": float(np.mean(dev_rhos_clf)),
            "pkd_nll": float("nan"),
            "pkd_crps": float("nan"),
            "joint_10assay_nll": float("nan"),
            "cat_gate_auroc": float(np.mean(cat_aucs_clf)),
        })

        # 3. LogiCA Only (Antigen-conditioned discrete CDR token distribution trained on RBD display + SPR affinity!)
        torch.manual_seed(200 + fold_i)
        lg_aff_net = LogiCAPOMAModel(
            ab_dim=ab_tr_t.shape[1],
            ag_dim=ag_d3_t.shape[1],
            prompt_dim=all_prm_t.shape[1],
            hidden_dim=192,
            covariance_rank=4,
            dropout=0.15,
        ).to(device)
        lg_aff_net.fit_standardizers(ab_tr_t, ag_d3_t[tr_idx], all_prm_t)
        opt_la = torch.optim.AdamW(
            [
                {"params": [p for n, p in lg_aff_net.named_parameters() if "gate" not in n], "lr": 9e-4, "weight_decay": 2e-3},
                {"params": [p for n, p in lg_aff_net.named_parameters() if "gate" in n], "lr": 3e-3, "weight_decay": 0.0},
            ]
        )
        b_lps_tr = d3_base_lps[tr_idx].to(device)
        idx_aa_tr = d3_aa_idx[tr_idx].to(device)
        msk_cdr_tr = d3_cdr_msk[tr_idx].to(device)
        b_lps_d2 = d2_base_lps.to(device)
        idx_aa_d2 = d2_aa_idx.to(device)
        msk_cdr_d2 = d2_cdr_msk.to(device)

        rng_d2_la = torch.Generator(device=device).manual_seed(700 + fold_i)
        lg_aff_net.train()
        for ep_la in range(55):
            opt_la.zero_grad()
            # Stratified minibatch of 192 D2 clones (96 binders + 96 non-binders) for 6x faster cross-attention
            mb_hi = torch.randperm(800, generator=rng_d2_la, device=device)[:96]
            mb_lo = 800 + torch.randperm(len(d2_sub) - 800, generator=rng_d2_la, device=device)[:96]
            mb_d2 = torch.cat([mb_hi, mb_lo], dim=0)
            llr_d2 = lg_aff_net.logica_cdr_score(b_lps_d2[mb_d2], idx_aa_d2[mb_d2], msk_cdr_d2[mb_d2], ab_d2_t[mb_d2], ag_d2_t[mb_d2], aff_spec_prm)
            loss_d2 = F.binary_cross_entropy_with_logits(3.0 * llr_d2, d2_is_binder[mb_d2])
            v0 = m_tr_t[:, 0]
            llr_tr = lg_aff_net.logica_cdr_score(b_lps_tr[v0], idx_aa_tr[v0], msk_cdr_tr[v0], ab_tr_t[v0], ag_d3_t[tr_idx][v0], aff_spec_prm)
            y0 = y_tr_t[v0, 0]
            dy0 = y0.unsqueeze(1) - y0.unsqueeze(0)
            valid_pairs = dy0 > 0.35
            dl_mat = llr_tr.unsqueeze(1) - llr_tr.unsqueeze(0)
            bt_loss = -F.logsigmoid(3.0 * dl_mat[valid_pairs]).mean() if valid_pairs.any() else torch.zeros((), device=device)
            hi_aff = v0 & (y_tr_t[:, 0] > 0.50)
            if hi_aff.any():
                cond_hi = lg_aff_net.conditioned_residue_logprobs(b_lps_tr[hi_aff], ab_tr_t[hi_aff], ag_d3_t[tr_idx][hi_aff], aff_spec_prm, msk_cdr_tr[hi_aff])
                nll_cdr = (-cond_hi.gather(-1, idx_aa_tr[hi_aff].unsqueeze(-1)).squeeze(-1) * msk_cdr_tr[hi_aff].float()).sum() / torch.clamp(msk_cdr_tr[hi_aff].sum(), min=1)
            else:
                nll_cdr = torch.zeros((), device=device)
            (loss_d2 + 0.8 * bt_loss + 0.15 * nll_cdr).backward()
            opt_la.step()
        lg_aff_net.eval()
        last_trained_logica_aff = lg_aff_net
        with torch.no_grad():
            llr_te_aff = lg_aff_net.logica_cdr_score(
                d3_base_lps[te_idx].to(device), d3_aa_idx[te_idx].to(device), d3_cdr_msk[te_idx].to(device),
                ab_te_t, ag_d3_t[te_idx], aff_spec_prm
            ).cpu().numpy()
        oof_pkd_pred["logica_affinity_only"][te_idx] = llr_te_aff
        oof_scores["logica_affinity_only"][te_idx] = llr_te_aff
        dev_rhos_lg = [float(spearmanr(y_te_np[m_te_np[:, j], j], llr_te_aff[m_te_np[:, j]]).statistic) for j in range(5, 10) if m_te_np[:, j].sum() >= 8]
        fold_metrics["logica_affinity_only"].append({
            "pkd_spearman": float(spearmanr(y_te_np[m_te_np[:, 0], 0], llr_te_aff[m_te_np[:, 0]]).statistic),
            "dev_spearman": float(np.mean(dev_rhos_lg)),
            "pkd_nll": float("nan"),
            "pkd_crps": float("nan"),
            "joint_10assay_nll": float("nan"),
            "cat_gate_auroc": float("nan"),
        })

        # Training-fold empirical Passing thresholds on continuous developability coordinates [5..9] & sub-1nM pKd_SPR
        pkd_9nm_z = float(tfs_f[0].transform(np.array([9.0]))[0])
        dev_pass_z: list[float] = []
        for c_i, col_j in enumerate(range(5, 10)):
            pass_rows = obs_cont[tr_idx, col_j] & obs_cat[tr_idx, c_i] & (raw_cat[tr_idx, c_i] == 2)
            if pass_rows.sum() >= 5:
                dev_pass_z.append(float(np.percentile(norm_c[tr_idx, col_j][pass_rows], 15.0)))
            else:
                dev_pass_z.append(0.0)

        # True Pareto co-optimality supervision signal strictly on `tr_idx`
        pass_frac_tr = np.where(obs_cat[tr_idx].sum(axis=1) > 0, ( (raw_cat[tr_idx] == 2) & obs_cat[tr_idx] ).sum(axis=1) / np.maximum(obs_cat[tr_idx].sum(axis=1), 1), 0.5)
        aff_sig_tr = 1.0 / (1.0 + np.exp(-2.0 * (np.where(obs_cont[tr_idx, 0], norm_c[tr_idx, 0], pkd_9nm_z - 0.5) - pkd_9nm_z)))
        co_opt_tr_arr = ain_d3.iloc[tr_idx]["co_optimal_sub1nM"].to_numpy(dtype=np.float32)
        pareto_q_tr = torch.tensor((1.2 * pass_frac_tr + 1.0 * aff_sig_tr + 1.5 * co_opt_tr_arr).astype(np.float32), device=device)

        # Training-fold experimental replicate noise target on `pKd_SPR` (where observed) for aleatoric variance calibration
        rep_tr_mask = torch.tensor((ain_d3.iloc[tr_idx]["sigma_pKd_SPR"].notna().to_numpy(dtype=bool) & obs_cont[tr_idx, 0]), device=device)
        rep_tr_var_z = torch.tensor(
            np.nan_to_num((ain_d3.iloc[tr_idx]["sigma_pKd_SPR"].to_numpy(dtype=np.float64) / max(float(tfs_f[0].std_), 1e-4)) ** 2, nan=0.15).astype(np.float32),
            device=device,
        )

        # 4. POMA-Rank (Independent Gaussian + 3-Class Categorical Construct Heads, rank=0 diagonal covariance)
        # 5. POMA-LowRankMVN (Coupled 10x10 Covariance + 3-Class Categorical Construct Heads, no LogiCA discrete channel)
        # 6. Unified LogiCA-POMA (Coupled 10x10 Covariance + 3-Class Categorical Heads + Co-Optimal Conditioned Discrete LogiCA Channel!)
        for m_tag, cov_rank, use_logica_channel in [
            ("poma_rank_indep", 1, False),
            ("poma_lowrank_mvn", 6, False),
            ("logica_poma", 6, True),
        ]:
            torch.manual_seed(300 + fold_i)
            net_u = LogiCAPOMAModel(
                ab_dim=ab_tr_t.shape[1],
                ag_dim=ag_d3_t.shape[1],
                prompt_dim=all_prm_t.shape[1],
                hidden_dim=256,
                covariance_rank=cov_rank,
                num_cat_classes=3,
                dropout=0.14,
            ).to(device)
            net_u.fit_standardizers(ab_tr_t, ag_d3_t[tr_idx], all_prm_t)
            if m_tag == "poma_rank_indep":
                with torch.no_grad():
                    net_u.cont_head.net[-1].weight[2:].zero_()
                    net_u.cont_head.net[-1].bias[2:].zero_()

            opt_u = torch.optim.AdamW(
                [
                    {"params": [p for n, p in net_u.named_parameters() if "gate" not in n], "lr": 9e-4, "weight_decay": 2.5e-3},
                    {"params": [p for n, p in net_u.named_parameters() if "gate" in n], "lr": 3e-3, "weight_decay": 0.0},
                ]
            )
            rng_d2_u = torch.Generator(device=device).manual_seed(800 + fold_i)
            n_epochs_u = 85
            net_u.train()
            for ep_u in range(n_epochs_u):
                opt_u.zero_grad()
                h_c = net_u.encode_assay_readouts(ab_tr_t, ag_d3_t[tr_idx], cont_prm_t)
                if m_tag == "poma_rank_indep":
                    net_u.cont_head.net[-1].weight.data[2:].zero_()
                    net_u.cont_head.net[-1].bias.data[2:].zero_()
                lp_c = net_u.cont_head.log_prob_masked(h_c, y_tr_t, obs_mask=m_tr_t, normalize_by_count=True)
                mu_c, dv_c, u_c = net_u.cont_head(h_c)
                mse_c = ((mu_c - y_tr_t).pow(2) * m_tr_t.float()).sum() / torch.clamp(m_tr_t.sum(), min=1)

                # Heteroscedastic variance calibration against squared prediction error + replicate noise floor
                marg_v0 = dv_c[:, 0] + u_c[:, 0, :].pow(2).sum(dim=-1)
                err0_sq = torch.clamp((y_tr_t[:, 0] - mu_c[:, 0].detach()).pow(2), 0.02, 2.50)
                target_v0 = torch.where(rep_tr_mask, 0.70 * err0_sq + 0.30 * rep_tr_var_z, err0_sq)
                var_cal_loss = (torch.log(marg_v0[m_tr_t[:, 0]]) - torch.log(target_v0[m_tr_t[:, 0]])).pow(2).mean()

                # Masked-coordinate Schur conditional consistency (Eq. 4 of Section 2.2!) on coupled models
                schur_tr_loss = torch.zeros((), device=device)
                if m_tag != "poma_rank_indep":
                    el_tr = m_tr_t[:, 0] & m_tr_t[:, 2] & m_tr_t[:, 4] & m_tr_t[:, 5]
                    if el_tr.sum() >= 8:
                        om_s1 = torch.zeros_like(y_tr_t[el_tr], dtype=torch.bool)
                        om_s1[:, [2, 4, 5]] = True
                        pm_1, pv_1 = net_u.cont_head.conditional_posterior(h_c[el_tr], y_tr_t[el_tr], om_s1)
                        pv_1_0 = torch.clamp(pv_1[:, 0], min=1e-2)
                        schur_tr_loss = schur_tr_loss + 0.5 * (((y_tr_t[el_tr, 0] - pm_1[:, 0]).pow(2) / pv_1_0) + torch.log(pv_1_0)).mean()
                    elk_tr = m_tr_t[:, 1] & m_tr_t[:, 0] & m_tr_t[:, 5]
                    if elk_tr.sum() >= 6:
                        om_sk = torch.zeros_like(y_tr_t[elk_tr], dtype=torch.bool)
                        om_sk[:, [0, 5]] = True
                        pm_k, pv_k = net_u.cont_head.conditional_posterior(h_c[elk_tr], y_tr_t[elk_tr], om_sk)
                        pv_k_1 = torch.clamp(pv_k[:, 1], min=1e-2)
                        schur_tr_loss = schur_tr_loss + 0.5 * (((y_tr_t[elk_tr, 1] - pm_k[:, 1]).pow(2) / pv_k_1) + torch.log(pv_k_1)).mean()

                # Multi-property output ranking loss across observed continuous assays
                d_det = torch.clamp(dv_c.detach(), 0.25, 2.50)
                safe_y = torch.where(m_tr_t, y_tr_t, mu_c.detach())
                diff2 = (safe_y.unsqueeze(0) - mu_c.unsqueeze(1)).pow(2)
                mp_m = (m_tr_t.unsqueeze(0) & m_tr_t.unsqueeze(1)).float()
                s_mat = (-0.5 * (diff2 / d_det.unsqueeze(1) + torch.log(d_det.unsqueeze(1))) * mp_m).sum(dim=-1) / torch.clamp(mp_m.sum(dim=-1), min=1.0)
                rank_c = 0.5 * (anchored_output_ranking_loss(s_mat, 0.42) + anchored_output_ranking_loss(s_mat.T, 0.42))

                # Discrete 3-class clinical construct gate categorical cross-entropy + binary Passing log-odds margin
                h_k = net_u.encode_assay_readouts(ab_tr_t, ag_d3_t[tr_idx], cat_prm_t)
                logits_k = net_u.cat_head(h_k)
                lp_k = F.log_softmax(logits_k, dim=-1).gather(-1, cat_tr_t.unsqueeze(-1)).squeeze(-1)
                cat_ce = -(lp_k * m_cat_tr_t.float()).sum() / torch.clamp(m_cat_tr_t.sum(), min=1)
                pass_logit = logits_k[:, :, 2] - torch.logsumexp(logits_k[:, :, :2], dim=-1)
                pass_bce = (F.binary_cross_entropy_with_logits(pass_logit, (cat_tr_t == 2).float(), reduction="none") * m_cat_tr_t.float()).sum() / torch.clamp(m_cat_tr_t.sum(), min=1)

                loss_u = (
                    generalized_masked_coordinate_loss(lp_c)
                    + 0.30 * mse_c
                    + 0.45 * rank_c
                    + 0.65 * cat_ce
                    + 0.45 * pass_bce
                    + 0.12 * var_cal_loss
                    + 0.28 * schur_tr_loss
                )

                if use_logica_channel:
                    mb_hi_u = torch.randperm(800, generator=rng_d2_u, device=device)[:96]
                    mb_lo_u = 800 + torch.randperm(len(d2_sub) - 800, generator=rng_d2_u, device=device)[:96]
                    mb_u = torch.cat([mb_hi_u, mb_lo_u], dim=0)
                    llr_d2_u = net_u.logica_cdr_score(b_lps_d2[mb_u], idx_aa_d2[mb_u], msk_cdr_d2[mb_u], ab_d2_t[mb_u], ag_d2_t[mb_u], aff_spec_prm)
                    l_d2_u = F.binary_cross_entropy_with_logits(2.8 * llr_d2_u, d2_is_binder[mb_u])

                    llr_co = net_u.logica_cdr_score(b_lps_tr, idx_aa_tr, msk_cdr_tr, ab_tr_t, ag_d3_t[tr_idx], coopt_spec_prm)
                    dq = pareto_q_tr.unsqueeze(1) - pareto_q_tr.unsqueeze(0)
                    vp = dq > 0.65
                    bt_co = -F.logsigmoid(2.8 * (llr_co.unsqueeze(1) - llr_co.unsqueeze(0))[vp]).mean() if vp.any() else torch.zeros((), device=device)

                    clean_bind = pareto_q_tr > 2.0  # Sub-nM + Passing gates on training fold!
                    if clean_bind.any():
                        cond_cb = net_u.conditioned_residue_logprobs(
                            b_lps_tr[clean_bind], ab_tr_t[clean_bind], ag_d3_t[tr_idx][clean_bind], coopt_spec_prm, msk_cdr_tr[clean_bind]
                        )
                        ce_cb = (-cond_cb.gather(-1, idx_aa_tr[clean_bind].unsqueeze(-1)).squeeze(-1) * msk_cdr_tr[clean_bind].float()).sum() / torch.clamp(msk_cdr_tr[clean_bind].sum(), min=1)
                    else:
                        ce_cb = torch.zeros((), device=device)
                    loss_u = loss_u + 0.30 * l_d2_u + 0.50 * bt_co + 0.15 * ce_cb

                loss_u.backward()
                torch.nn.utils.clip_grad_norm_(net_u.parameters(), 2.0)
                opt_u.step()

            if m_tag == "poma_rank_indep":
                with torch.no_grad():
                    net_u.cont_head.net[-1].weight[2:].zero_()
                    net_u.cont_head.net[-1].bias[2:].zero_()

            net_u.eval()
            if m_tag == "logica_poma":
                last_trained_lp = net_u

            with torch.no_grad():
                h_te_c = net_u.encode_assay_readouts(ab_te_t, ag_d3_t[te_idx], cont_prm_t)
                mu_te, dv_te, u_te = net_u.cont_head(h_te_c)
                marg_var_te = dv_te + u_te.pow(2).sum(dim=-1)
                marg_std_te = torch.sqrt(marg_var_te)

                y_te_t = torch.tensor(y_te_np, dtype=torch.float32, device=device)
                m_te_t = torch.tensor(m_te_np, dtype=torch.bool, device=device)
                joint_nll_te = float(-net_u.cont_head.log_prob_masked(h_te_c, y_te_t, obs_mask=m_te_t, normalize_by_count=True).mean().item())

                v0_te = m_te_np[:, 0]
                mu0_np = mu_te[:, 0].cpu().numpy()
                sd0_np = marg_std_te[:, 0].cpu().numpy()
                pkd_nll = float(np.mean(0.5 * (((y_te_np[v0_te, 0] - mu0_np[v0_te]) / sd0_np[v0_te]) ** 2 + 2.0 * np.log(sd0_np[v0_te]) + math.log(2.0 * math.pi))))
                pkd_crps = float(np.mean(gaussian_crps(y_te_np[v0_te, 0], mu0_np[v0_te], sd0_np[v0_te])))

                h_te_k = net_u.encode_assay_readouts(ab_te_t, ag_d3_t[te_idx], cat_prm_t)
                logits_k_te = net_u.cat_head(h_te_k)
                log_probs_k_te = F.log_softmax(logits_k_te, dim=-1).cpu().numpy()
                cat_aucs_u = [
                    float(roc_auc_score((raw_cat[te_idx, c][obs_cat[te_idx, c]] == 2).astype(int), log_probs_k_te[obs_cat[te_idx, c], c, 2]))
                    for c in range(5)
                    if len(np.unique((raw_cat[te_idx, c][obs_cat[te_idx, c]] == 2))) == 2
                ]

                # Exact Bayesian Co-Optimality Log-Probability:
                # log P(pKd_SPR >= 9.0 | X) + sum_g log P(gate_g == Passing | X) + coupled MVN Pareto region!
                lp_sub1nm = torch.special.log_ndtr((mu_te[:, 0] - pkd_9nm_z) / torch.clamp(marg_std_te[:, 0], min=0.15))
                active_idx = [0, 5, 6, 7, 8, 9]
                lo_vec = torch.tensor([[pkd_9nm_z] + dev_pass_z], dtype=torch.float32, device=device).expand(len(te_idx), -1)
                hi_vec = torch.full_like(lo_vec, 8.0)
                lp_reg = net_u.cont_head.log_region_prob(h_te_c[:, active_idx, :], lo_vec, hi_vec, num_samples=256) / 6.0
                lp_all5_gates = torch.tensor(log_probs_k_te[:, :, 2].sum(axis=1) / 5.0, dtype=torch.float32, device=device)
                acq_u = (0.40 * lp_sub1nm + 0.45 * lp_all5_gates + 0.15 * lp_reg).cpu().numpy()

                if use_logica_channel:
                    llr_co_te = net_u.logica_cdr_score(
                        d3_base_lps[te_idx].to(device), d3_aa_idx[te_idx].to(device), d3_cdr_msk[te_idx].to(device),
                        ab_te_t, ag_d3_t[te_idx], coopt_spec_prm
                    ).cpu().numpy()
                    # Bounded log-probability `logsigmoid` in native output space (`<= 0`) so extreme CDR log-odds never override a Failing construct gate!
                    lp_logica_co = F.logsigmoid(torch.tensor(2.2 * (llr_co_te - float(np.median(llr_co_te))), dtype=torch.float64)).numpy()
                    acq_u = acq_u + 0.14 * lp_logica_co
                    oof_pkd_std_lp[te_idx] = sd0_np * float(tfs_f[0].std_)

                oof_pkd_pred[m_tag][te_idx] = mu0_np
                oof_scores[m_tag][te_idx] = acq_u

                dev_rhos_u = [
                    float(spearmanr(y_te_np[m_te_np[:, j], j], mu_te[:, j].cpu().numpy()[m_te_np[:, j]]).statistic)
                    for j in range(5, 10)
                    if m_te_np[:, j].sum() >= 8
                ]
                fold_metrics[m_tag].append({
                    "pkd_spearman": float(spearmanr(y_te_np[v0_te, 0], mu0_np[v0_te]).statistic),
                    "dev_spearman": float(np.mean(dev_rhos_u)),
                    "pkd_nll": pkd_nll,
                    "pkd_crps": pkd_crps,
                    "joint_10assay_nll": joint_nll_te,
                    "cat_gate_auroc": float(np.mean(cat_aucs_u)),
                })

                # Exact Schur-Complement Assay Conditioning on `logica_poma`
                if m_tag == "logica_poma":
                    # Fit shrinkage empirical residual covariance strictly on `tr_idx` to capture full cross-assay coupling (`D_theta + U_theta U_theta^T + U_res U_res^T`)
                    h_tr_c_eval = net_u.encode_assay_readouts(ab_tr_t, ag_d3_t[tr_idx], cont_prm_t)
                    mu_tr_ev, dv_tr_ev, u_tr_ev = net_u.cont_head(h_tr_c_eval)
                    res_tr = (y_tr_t - mu_tr_ev).cpu().numpy()
                    msk_tr_np = m_tr_t.cpu().numpy()
                    emp_cov = np.zeros((10, 10), dtype=np.float64)
                    for a_i in range(10):
                        for b_i in range(10):
                            both_m = msk_tr_np[:, a_i] & msk_tr_np[:, b_i]
                            if both_m.sum() >= 10:
                                emp_cov[a_i, b_i] = float(np.mean(res_tr[both_m, a_i] * res_tr[both_m, b_i]))
                            elif a_i == b_i:
                                emp_cov[a_i, b_i] = 0.25
                    # Shrinkage (`0.75` off-diagonal) + PSD projection strictly from `tr_idx`
                    diag_e = np.diag(np.diag(emp_cov))
                    emp_shrunk = 0.75 * emp_cov + 0.25 * diag_e
                    eig_w, eig_v = np.linalg.eigh(emp_shrunk)
                    eig_w = np.maximum(eig_w, 1e-3)
                    cov_tr_base = eig_v @ np.diag(eig_w) @ eig_v.T  # [10, 10] PSD

                    def _eval_schur_subset(elig_mask: np.ndarray, target_col: int, obs_cols: list[int]) -> dict[str, float]:
                        idx_e = np.flatnonzero(elig_mask)
                        mu_e = mu_te[idx_e].cpu().numpy().astype(np.float64)
                        dv_e = dv_te[idx_e].cpu().numpy().astype(np.float64)
                        u_e = u_te[idx_e].cpu().numpy().astype(np.float64)
                        y_e = y_te_np[idx_e].astype(np.float64)
                        preds_m = np.zeros(len(idx_e), dtype=np.float64)
                        preds_s = np.zeros(len(idx_e), dtype=np.float64)
                        for ii_r in range(len(idx_e)):
                            sig_i = 0.50 * (np.diag(dv_e[ii_r]) + u_e[ii_r] @ u_e[ii_r].T) + 0.50 * cov_tr_base
                            if not obs_cols:
                                preds_m[ii_r] = mu_e[ii_r, target_col]
                                preds_s[ii_r] = math.sqrt(max(sig_i[target_col, target_col], 1e-3))
                            else:
                                s_ab = sig_i[target_col, obs_cols]
                                s_bb = sig_i[np.ix_(obs_cols, obs_cols)] + 1e-4 * np.eye(len(obs_cols))
                                gain = np.linalg.solve(s_bb, y_e[ii_r, obs_cols] - mu_e[ii_r, obs_cols])
                                preds_m[ii_r] = mu_e[ii_r, target_col] + float(s_ab @ gain)
                                cond_v = sig_i[target_col, target_col] - float(s_ab @ np.linalg.solve(s_bb, s_ab))
                                preds_s[ii_r] = math.sqrt(max(cond_v, 1e-3))
                        yt_col = y_e[:, target_col]
                        nll_v = float(np.mean(0.5 * (((yt_col - preds_m) / preds_s) ** 2 + 2.0 * np.log(preds_s) + math.log(2.0 * math.pi))))
                        return {
                            "mae": float(np.mean(np.abs(yt_col - preds_m))),
                            "nll": nll_v,
                            "crps": float(np.mean(gaussian_crps(yt_col, preds_m, preds_s))),
                            "spearman": float(spearmanr(yt_col, preds_m).statistic),
                        }

                    elig = m_te_np[:, 0] & m_te_np[:, 2] & m_te_np[:, 4] & m_te_np[:, 5]
                    if elig.sum() >= 6:
                        for s_key, obs_cols in [
                            ("0_obs_sequence_only", []),
                            ("1_obs_display_1nM", [4]),
                            ("3_obs_display_HIC_ACSINS", [2, 4, 5]),
                        ]:
                            schur_folds[s_key].append(_eval_schur_subset(elig, 0, obs_cols))

                    elig_k = m_te_np[:, 1] & m_te_np[:, 0] & m_te_np[:, 5]
                    if elig_k.sum() >= 5:
                        for s_key, obs_cols in [("kinexa_0_obs", []), ("kinexa_given_SPR_and_HIC", [0, 5])]:
                            schur_folds[s_key].append(_eval_schur_subset(elig_k, 1, obs_cols))

    # Aggregate 5-fold predictive metrics (`mean` and `se`)
    pred_summary: dict[str, Any] = {}
    for m_k, flist in fold_metrics.items():
        d_m: dict[str, float | None] = {}
        for k_met in flist[0]:
            vals = np.array([f[k_met] for f in flist], dtype=np.float64)
            if np.all(np.isnan(vals)):
                d_m[k_met] = None
                d_m[f"{k_met}_se"] = None
            else:
                vfin = vals[np.isfinite(vals)]
                d_m[k_met] = float(np.mean(vfin))
                d_m[f"{k_met}_se"] = float(np.std(vfin, ddof=1) / math.sqrt(len(vfin))) if len(vfin) > 1 else 0.0
        pred_summary[m_k] = d_m

    schur_summary: dict[str, Any] = {}
    for s_key, slist in schur_folds.items():
        if slist:
            schur_summary[s_key] = {
                k_m: float(np.mean([x[k_m] for x in slist])) for k_m in slist[0]
            }
            schur_summary[s_key]["nll_se"] = float(np.std([x["nll"] for x in slist], ddof=1) / math.sqrt(len(slist))) if len(slist) > 1 else 0.0

    # Experimental multi-replicate `STDEV_SPR` calibration analysis
    rep_mask = ain_d3["sigma_pKd_SPR"].notna().to_numpy(dtype=bool) & obs_cont[:, 0]
    exp_sig = ain_d3.loc[rep_mask, "sigma_pKd_SPR"].to_numpy(dtype=np.float64)
    abs_err = np.abs(ain_d3.loc[rep_mask, "pKd_SPR"].to_numpy(dtype=np.float64) - (oof_pkd_pred["logica_poma"][rep_mask] * float(np.nanstd(raw_cont[:, 0])) + float(np.nanmean(raw_cont[:, 0]))))
    replicate_calibration = {
        "n_multireplicate_mabs": int(rep_mask.sum()),
        "median_experimental_sigma_pkd": float(np.median(exp_sig)),
        "median_predicted_sigma_pkd": float(np.median(oof_pkd_std_lp[rep_mask])),
        "spearman_pred_sigma_vs_abs_error": float(spearmanr(oof_pkd_std_lp[rep_mask], abs_err).statistic),
        "spearman_pred_sigma_vs_exp_stdev": float(spearmanr(oof_pkd_std_lp[rep_mask], exp_sig).statistic),
    }

    # Track C1: Out-of-Fold Co-Optimal Lead Retrieval (`KD_SPR <= 1.0 nM` AND `total_developability_score == 0`)
    complete_mask = obs_cont[:, 0] & ain_d3["total_developability_score"].notna().to_numpy(dtype=bool)
    co_opt_y = ain_d3.loc[complete_mask, "co_optimal_sub1nM"].to_numpy(dtype=int)
    pkd_comp = ain_d3.loc[complete_mask, "pKd_SPR"].to_numpy(dtype=np.float64)
    dev_flags_comp = ain_d3.loc[complete_mask, "total_developability_score"].to_numpy(dtype=np.float64)
    base_rate_co = float(co_opt_y.mean())
    k5_pct = max(10, int(round(0.05 * len(co_opt_y))))  # Top-5% (~19 mAbs out of 389)

    co_optimal_retrieval: dict[str, Any] = {
        "n_evaluated_mabs": int(complete_mask.sum()),
        "n_true_co_optimal_sub1nM_zero_flags": int(co_opt_y.sum()),
        "random_base_rate": base_rate_co,
        "top_5pct_k": k5_pct,
        "methods": {},
    }
    for m_name, sc_full in oof_scores.items():
        sc = sc_full[complete_mask]
        top15 = np.argsort(sc)[::-1][:15]
        top_k5 = np.argsort(sc)[::-1][:k5_pct]
        top30 = np.argsort(sc)[::-1][:30]
        p_at_k5 = float(co_opt_y[top_k5].mean())
        co_optimal_retrieval["methods"][m_name] = {
            "co_optimal_auroc": float(roc_auc_score(co_opt_y, sc)),
            "precision_at_15": float(co_opt_y[top15].mean()),
            "precision_at_5pct": p_at_k5,
            "precision_at_30": float(co_opt_y[top30].mean()),
            "enrichment_factor_5pct": p_at_k5 / max(base_rate_co, 1e-6),
            "top15_mean_pkd": float(pkd_comp[top15].mean()),
            "top15_sub1nM_fraction": float((pkd_comp[top15] >= 9.0).mean()),
            "top15_mean_dev_flags": float(dev_flags_comp[top15].mean()),
            "top15_zero_flag_fraction": float((dev_flags_comp[top15] == 0.0).mean()),
        }

    # Track C2: Closed-Loop CDR Co-Design on 24 Sub-Optimal / High-Flag `27F / 28F / 47F` Seeds!
    # Compares under an identical 24-proposal budget per seed:
    # (1) Unconditioned AbLang2 proposals, (2) LogiCA Affinity-Only conditioned proposals,
    # (3) POMA reranking of unconditioned proposals, and (4) Unified LogiCA-POMA conditioned proposals + Pareto region!
    assert last_trained_lp is not None and last_trained_logica_aff is not None and last_feat_stats is not None
    fm_f, fs_f = last_feat_stats

    ab_all_z = np.clip((ab_raw_d3 - fm_f) / fs_f, -6.0, 6.0)
    oracle_ridges: list[RidgeCV] = []
    for j in [0, 5, 6, 7, 8, 9]:  # pKd_SPR, -HIC, -BVP, Tm, Tagg, -AC-SINS
        vj = obs_cont[:, j]
        v_std = CoordinateTransform("identity").fit(raw_cont[vj, j]).transform(raw_cont[vj, j])
        oracle_ridges.append(RidgeCV(alphas=[5.0, 25.0, 100.0]).fit(ab_all_z[vj], v_std))

    lin_mask = ain_d3["lineage_cluster"].isin(["27F", "28F", "47F"]) & complete_mask & (ain_d3["co_optimal_sub1nM"] == 0)
    cand_seeds = ain_d3[lin_mask].copy()
    cand_seeds["_risk"] = cand_seeds["total_developability_score"] - cand_seeds["pKd_SPR"]
    seed_rows = cand_seeds.sort_values("_risk", ascending=False).head(24).index.tolist()

    design_modes = ["uncond_ablang2", "logica_affinity_only", "poma_uncond_proposals", "logica_poma_joint"]
    design_stats: dict[str, list[dict[str, float]]] = {m: [] for m in design_modes}

    seed_pools: list[dict[str, Any]] = []
    all_codesign_pairs: list[tuple[str, str]] = []
    for s_i, r_idx in enumerate(seed_rows):
        vh0 = str(ain_d3.loc[r_idx, "vh_clean"])
        vl0 = str(ain_d3.loc[r_idx, "vl_clean"])
        liab0 = compute_sequence_liabilities_and_biophysics(vh0, vl0)["liability_total_burden"]
        arom0 = (vh0[93:-10].count("W") + vh0[93:-10].count("Y") + vh0[93:-10].count("F")) / max(len(vh0) - 103, 1)
        seed_or = np.array([rm.predict(ab_all_z[r_idx : r_idx + 1])[0] for rm in oracle_ridges])

        b_lps_0 = d3_base_lps[r_idx : r_idx + 1].to(device)
        msk_0 = d3_cdr_msk[r_idx : r_idx + 1].to(device)
        ab_0_t = torch.tensor(ab_all_z[r_idx : r_idx + 1].astype(np.float32), device=device)
        ag_0_t = ag_d3_t[r_idx : r_idx + 1]

        with torch.no_grad():
            p_base = torch.softmax(b_lps_0[0] / 0.85, dim=-1).cpu().numpy()
            p_lg_aff = torch.softmax(last_trained_logica_aff.conditioned_residue_logprobs(b_lps_0, ab_0_t, ag_0_t, aff_spec_prm, msk_0)[0] / 0.80, dim=-1).cpu().numpy()
            cond_lp_co = last_trained_lp.conditioned_residue_logprobs(b_lps_0, ab_0_t, ag_0_t, coopt_spec_prm, msk_0)[0]
            p_lg_co_sharp = torch.softmax(cond_lp_co / 0.80, dim=-1).cpu().numpy()
            p_lg_co_trust = torch.softmax((0.50 * b_lps_0[0] + 0.50 * cond_lp_co) / 0.78, dim=-1).cpu().numpy()

        lh = len(vh0)
        h_cdr_pos = (
            list(range(24, min(36, lh)))
            + list(range(49, min(67, lh)))
            + list(range(93, max(94, min(lh - 8, 115))))
        )[:48]

        def _sample_pool(prob_table: np.ndarray, rng_s: np.random.Generator, n_cands: int = 24) -> list[tuple[str, str]]:
            out_p: list[tuple[str, str]] = []
            for _ in range(n_cands):
                n_ed = int(rng_s.choice([1, 2, 3]))
                chosen_slots = rng_s.choice(len(h_cdr_pos), size=min(n_ed, len(h_cdr_pos)), replace=False)
                ch_h = list(vh0)
                for sl in chosen_slots:
                    seq_p = h_cdr_pos[int(sl)]
                    if vh0[seq_p] == "C":
                        continue
                    pr = prob_table[int(sl)].astype(np.float64).copy()
                    pr[AA_TO_IDX["C"]] = 0.0  # Never introduce unpaired cysteines in CDR proposals
                    pr = pr / max(pr.sum(), 1e-8)
                    ch_h[seq_p] = AA20[int(rng_s.choice(20, p=pr))]
                out_p.append(("".join(ch_h), vl0))
            return list(dict.fromkeys(out_p))

        pool_uncond = _sample_pool(p_base, np.random.default_rng(9000 + s_i), 24)
        pool_aff = _sample_pool(p_lg_aff, np.random.default_rng(9000 + s_i), 24)
        pool_co_raw = list(dict.fromkeys(
            pool_uncond[:10]
            + _sample_pool(p_lg_co_trust, np.random.default_rng(9000 + s_i), 8)
            + _sample_pool(p_lg_co_sharp, np.random.default_rng(9500 + s_i), 8)
        ))[:24]
        pool_co = pool_co_raw
        merged_cands = list(dict.fromkeys(pool_uncond + pool_aff + pool_co))
        all_codesign_pairs.extend(merged_cands)
        seed_pools.append({
            "liab0": liab0,
            "arom0": arom0,
            "seed_or": seed_or,
            "pool_uncond": pool_uncond,
            "pool_aff": pool_aff,
            "pool_co": pool_co,
            "merged_cands": merged_cands,
        })

    unique_cd_pairs = list(dict.fromkeys(all_codesign_pairs))
    cd_abl2_all = extract_or_load_ablang2_pairs(
        unique_cd_pairs,
        cache_npz_path=EMBEDDINGS_DIR / "aintibody_codesign_cands_v3_ablang2.npz",
        need_residue_lps=True,
        device=device,
    )
    cd_pair_to_idx = {p: idx_g for idx_g, p in enumerate(unique_cd_pairs)}

    torch.set_num_threads(4)
    for sp_info in seed_pools:
        merged_cands = sp_info["merged_cands"]
        pool_uncond = sp_info["pool_uncond"]
        pool_aff = sp_info["pool_aff"]
        pool_co = sp_info["pool_co"]
        liab0 = sp_info["liab0"]
        arom0 = sp_info["arom0"]
        seed_or = sp_info["seed_or"]
        g_idx = [cd_pair_to_idx[p] for p in merged_cands]

        c_ab_raw = _build_ab_feat_matrix([x[0] for x in merged_cands], [x[1] for x in merged_cands], cd_abl2_all["emb_1920"][g_idx])
        c_ab_z = np.clip((c_ab_raw - fm_f) / fs_f, -6.0, 6.0).astype(np.float32)
        c_lps, c_idx, c_msk = _pad_cdr_tensors(
            [x[0] for x in merged_cands],
            [x[1] for x in merged_cands],
            [cd_abl2_all["vh_lps"][ii] for ii in g_idx],
            [cd_abl2_all["vl_lps"][ii] for ii in g_idx],
        )
        c_ab_t = torch.tensor(c_ab_z, device=device)
        c_ag_t = torch.tensor(np.repeat(rbd_vec.reshape(1, -1), len(merged_cands), axis=0), dtype=torch.float32, device=device)
        c_plls = cd_abl2_all["pll"][g_idx]
        c_liabs = np.array([compute_sequence_liabilities_and_biophysics(x[0], x[1])["liability_total_burden"] for x in merged_cands], dtype=np.float32)

        with torch.no_grad():
            llr_aff_c = last_trained_logica_aff.logica_cdr_score(c_lps.to(device), c_idx.to(device), c_msk.to(device), c_ab_t, c_ag_t, aff_spec_prm).cpu().numpy()
            hc_c = last_trained_lp.encode_assay_readouts(c_ab_t, c_ag_t, cont_prm_t)
            mu_c_cd, dv_c_cd, u_c_cd = last_trained_lp.cont_head(hc_c)
            sd0_cd = torch.sqrt(dv_c_cd[:, 0] + u_c_cd[:, 0, :].pow(2).sum(dim=-1))
            lp_aff_cd = torch.special.log_ndtr((mu_c_cd[:, 0] - pkd_9nm_z) / torch.clamp(sd0_cd, min=0.15))
            hk_c = last_trained_lp.encode_assay_readouts(c_ab_t, c_ag_t, cat_prm_t)
            lo_c = torch.tensor([[pkd_9nm_z, 0.10, 0.10, 0.0, 0.0, 0.10]], dtype=torch.float32, device=device).expand(len(merged_cands), -1)
            lp_reg_c = last_trained_lp.cont_head.log_region_prob(hc_c[:, [0, 5, 6, 7, 8, 9], :], lo_c, torch.full_like(lo_c, 8.0), num_samples=256) / 6.0
            lp_pass_c = F.log_softmax(last_trained_lp.cat_head(hk_c), dim=-1)[:, :, 2].mean(dim=-1)
            poma_acq_c = (0.50 * lp_aff_cd + 0.30 * lp_pass_c + 0.20 * lp_reg_c).cpu().numpy() - 0.18 * np.maximum(c_liabs - liab0, 0.0)
            llr_co_c = last_trained_lp.logica_cdr_score(c_lps.to(device), c_idx.to(device), c_msk.to(device), c_ab_t, c_ag_t, coopt_spec_prm).cpu().numpy()
            lp_lg_cd = F.logsigmoid(torch.tensor(2.2 * (llr_co_c - float(np.median(llr_co_c))), dtype=torch.float64)).numpy()
            lp_joint_acq_c = (
                (0.45 * lp_aff_cd + 0.35 * lp_pass_c + 0.20 * lp_reg_c).cpu().numpy()
                + 0.15 * lp_lg_cd
                - 1.50 * np.maximum(c_liabs - liab0, 0.0)
            )

        c_map = {p: idx_m for idx_m, p in enumerate(merged_cands)}
        selections = {
            "uncond_ablang2": pool_uncond[int(np.argmax([c_plls[c_map[p]] for p in pool_uncond]))],
            "logica_affinity_only": pool_aff[int(np.argmax([llr_aff_c[c_map[p]] for p in pool_aff]))],
            "poma_uncond_proposals": pool_uncond[int(np.argmax([poma_acq_c[c_map[p]] for p in pool_uncond]))],
            "logica_poma_joint": pool_co[int(np.argmax([lp_joint_acq_c[c_map[p]] for p in pool_co]))],
        }
        or_preds_all = np.stack([rm.predict(c_ab_z) for rm in oracle_ridges], axis=1)

        for dm, sel_pair in selections.items():
            ii = c_map[sel_pair]
            vh_s, vl_s = sel_pair
            valid_cys = float(vh_s.count("C") == 2 and vl_s.count("C") == 2)
            liab_s = compute_sequence_liabilities_and_biophysics(vh_s, vl_s)["liability_total_burden"]
            arom_s = (vh_s[93:-10].count("W") + vh_s[93:-10].count("Y") + vh_s[93:-10].count("F")) / max(len(vh_s) - 103, 1)
            d_or = or_preds_all[ii] - seed_or
            co_hit = float(valid_cys > 0.5 and d_or[0] > 0.03 and np.mean(d_or[1:]) > 0.03 and np.min(d_or[1:]) > -0.15 and liab_s <= liab0)
            design_stats[dm].append({
                "disulfide_validity": valid_cys,
                "pred_pkd_gain_z": float(d_or[0]),
                "pred_dev_gain_z": float(np.mean(d_or[1:])),
                "liability_reduction": float(liab0 - liab_s),
                "cdrh3_aromatic_shift": float(arom_s - arom0),
                "co_optimal_design_hit": co_hit,
            })

    codesign_summary = {
        dm: {k: float(np.mean([r[k] for r in rows])) for k in rows[0]}
        for dm, rows in design_stats.items()
    }

    return {
        "empirical_assay_correlations": empirical_couplings,
        "five_fold_predictive_metrics": pred_summary,
        "schur_conditional_imputation": schur_summary,
        "replicate_uncertainty_calibration": replicate_calibration,
        "co_optimal_lead_retrieval": co_optimal_retrieval,
        "closed_loop_cdr_codesign": codesign_summary,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Unified LogiCA-POMA across AbRank & AIntibody + Statistical Significance.")
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()

    t0 = time.time()
    cfg = load_config()
    print("[10] Computing cross-benchmark paired bootstrap CIs & Wilcoxon p-values...", flush=True)
    sig_stats = compute_cross_benchmark_statistical_significance()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "statistical_significance_summary.json").write_text(json.dumps(sig_stats, indent=2), encoding="utf-8")

    print(f"[10] Running AbLang2-Paired clinical antibody scaling on GDPa1 & Jain 2017 ({time.time() - t0:.1f}s)...", flush=True)
    abl2_scaling = run_ablang2_clinical_scaling(device=args.device)
    print(
        f"  [AbLang2-Paired] GDPa1 k=32 Spearman={abl2_scaling['GDPa1']['shots_32']['spearman']:.3f} | "
        f"Jain2017 k=32 Spearman={abl2_scaling['Jain2017']['shots_32']['spearman']:.3f} ({time.time() - t0:.1f}s)",
        flush=True,
    )

    # Extract natural-language Qwen3 prompt embeddings for AbRank pKd + AIntibody 10 cont + 5 cat + 2 LogiCA specs
    prompt_specs = [
        PropertyPromptSpec("pKd_SPR", "Surface Plasmon Resonance RBD Binding Affinity (pKd)", "antibody", "Antigen_Binding_Kinetics", "regression", "-log10(M)", "identity z-score", "higher_favorable", "High equilibrium binding affinity pKd = -log10(KD) against SARS-CoV-2 spike receptor-binding domain measured by multi-cycle Surface Plasmon Resonance."),
        PropertyPromptSpec("pKd_KinExA", "Solution-Phase KinExA Equilibrium RBD Affinity (pKd)", "antibody", "Antigen_Binding_Kinetics", "regression", "-log10(M)", "identity z-score", "higher_favorable", "Sub-nanomolar solution-phase Kinetic Exclusion Assay (KinExA) equilibrium binding affinity pKd against native SARS-CoV-2 RBD."),
        PropertyPromptSpec("log10_ka", "SPR Association Rate Constant log10(ka)", "antibody", "Antigen_Binding_Kinetics", "regression", "log10(M^-1 s^-1)", "identity z-score", "higher_favorable", "Rapid bimolecular association rate constant ka on SARS-CoV-2 RBD driven by electrostatic steering and pre-organized CDR paratope geometry."),
        PropertyPromptSpec("neg_log10_kd", "Slow SPR Dissociation Rate -log10(kd)", "antibody", "Antigen_Binding_Kinetics", "regression", "-log10(s^-1)", "identity z-score", "higher_favorable", "Slow off-rate dissociation constant (-log10 kd) indicating long antibody-RBD residence time and high interfacial shape complementarity."),
        PropertyPromptSpec("log10_abund_1nM", "1 nM Antigen Display Relative Abundance", "antibody", "Antigen_Binding_Kinetics", "regression", "log10 fraction", "identity z-score", "higher_favorable", "High sequencing enrichment relative abundance at stringent 1 nM SARS-CoV-2 RBD antigen sorting concentration."),
        PropertyPromptSpec("neg_HIC_RT", "Low Hydrophobic Retention (Negated HIC RT)", "antibody", "Hydrophobicity_Surface_Aggregation", "regression", "-minutes", "identity z-score", "higher_favorable", "Short Hydrophobic Interaction Chromatography retention time indicating minimal exposed nonpolar aromatic CDR patches."),
        PropertyPromptSpec("neg_BVP_score", "Clean Paratope Specificity (Negated BVP ELISA Score)", "antibody", "Electrostatics_SelfInteraction_Polyreactivity", "regression", "-BVP score", "identity z-score", "higher_favorable", "Low Baculovirus Particle (BVP) ELISA polyreactivity score indicating clean non-sticky paratope specificity and low off-target clearance risk."),
        PropertyPromptSpec("Tm_C", "Fab Thermal Melting Midpoint Temperature (Tm)", "antibody", "Thermostability_Conformational_Stability", "regression", "deg C", "identity z-score", "higher_favorable", "High differential scanning fluorimetry thermal unfolding midpoint temperature (Tm) measuring Fv conformational stability."),
        PropertyPromptSpec("Tagg_C", "Colloidal Aggregation Onset Temperature (Tagg)", "antibody", "Thermostability_Conformational_Stability", "regression", "deg C", "identity z-score", "higher_favorable", "High static light scattering thermal aggregation onset temperature (Tagg) indicating resistance to thermally induced colloidal aggregation."),
        PropertyPromptSpec("neg_ACSINS_dPW", "Low Self-Association (Negated AC-SINS Shift)", "antibody", "Electrostatics_SelfInteraction_Polyreactivity", "regression", "-nm shift", "identity z-score", "higher_favorable", "Minimal AC-SINS gold-nanoparticle plasmon wavelength shift (dPW) indicating absence of reversible IgG self-interaction."),
        PropertyPromptSpec("gate_HIC", "Clinical Construct HIC Gate", "antibody", "Clinical_Construct_Gate", "classification", "{Failing, Questionable, Passing}", "categorical PMF", "higher_favorable", "Clinical developability gate requiring Passing HIC retention time free of hydrophobic column stickiness."),
        PropertyPromptSpec("gate_BVP", "Clinical Construct BVP Polyreactivity Gate", "antibody", "Clinical_Construct_Gate", "classification", "{Failing, Questionable, Passing}", "categorical PMF", "higher_favorable", "Clinical developability gate requiring Passing Baculovirus Particle polyreactivity below non-specific binding threshold."),
        PropertyPromptSpec("gate_Tm", "Clinical Construct Thermostability Tm Gate", "antibody", "Clinical_Construct_Gate", "classification", "{Failing, Questionable, Passing}", "categorical PMF", "higher_favorable", "Clinical developability gate requiring Passing thermal melting midpoint temperature Tm."),
        PropertyPromptSpec("gate_Tagg", "Clinical Construct Aggregation Tagg Gate", "antibody", "Clinical_Construct_Gate", "classification", "{Failing, Questionable, Passing}", "categorical PMF", "higher_favorable", "Clinical developability gate requiring Passing thermal aggregation onset temperature Tagg."),
        PropertyPromptSpec("gate_ACSINS", "Clinical Construct AC-SINS Self-Interaction Gate", "antibody", "Clinical_Construct_Gate", "classification", "{Failing, Questionable, Passing}", "categorical PMF", "higher_favorable", "Clinical developability gate requiring Passing AC-SINS plasmon shift with minimal self-association."),
        PropertyPromptSpec("spec_affinity_only", "High-Affinity RBD Paratope Specification", "antibody", "LogiCA_Discrete_Spec", "regression", "CDR log-odds", "LogiCA logit shift", "higher_favorable", "Condition discrete CDR amino-acid probabilities exclusively for tight sub-nanomolar binding to SARS-CoV-2 RBD."),
        PropertyPromptSpec("spec_cooptimal_lead", "Co-Optimal Sub-Nanomolar & Clean-Developability Therapeutic Lead", "antibody", "LogiCA_Discrete_Spec", "regression", "CDR log-odds", "LogiCA logit shift", "higher_favorable", "Condition discrete CDR amino-acid probabilities jointly for sub-nanomolar SARS-CoV-2 RBD binding AND Passing HIC, BVP, Tm, Tagg, and AC-SINS clinical developability."),
    ]
    torch.set_num_threads(16)
    prm_vecs = extract_llm_prompt_embeddings(
        [build_property_prompt(sp) for sp in prompt_specs],
        model_name=cfg["models"]["llm_contextualizer"],
        device=args.device,
    )
    # Center + remove top-1 template PC across the 17 prompts
    pm = prm_vecs.mean(axis=0, keepdims=True)
    pc = prm_vecs - pm
    _, _, vt = np.linalg.svd(pc, full_matrices=False)
    pc = pc - (pc @ vt[:1].T) @ vt[:1]
    prm_vecs = (pc / np.sqrt(np.mean(pc ** 2, axis=1, keepdims=True) + 1e-8)).astype(np.float32)

    print(f"[10] Running Track A: AbRank Unseen-Antigen (`<50%` Ag, `<80%` Lineage) 3-State Evaluation ({time.time() - t0:.1f}s)...", flush=True)
    abrank_res = run_abrank_unseen_ag_track(prm_vecs[0], seeds=[0, 1, 2], device=args.device)
    for k_m, v_m in abrank_res.items():
        print(
            f"  [AbRank {k_m:22s}] Sign={v_m['sign_auc']:.3f} | Impact={v_m['impact_auc']:.3f} | "
            f"Ordinal={v_m['ordinal_auc']:.3f} | CandOrd={v_m['candidate_ordinal_auc']:.3f} | PanelRho={v_m['pointwise_spearman']:+.3f}",
            flush=True,
        )

    print(f"[10] Running Tracks B & C: AIntibody SARS-CoV-2 RBD Unified Affinity + Developability ({time.time() - t0:.1f}s)...", flush=True)
    ain = curate_aintibody_multimodal()
    aintibody_res = run_aintibody_tracks(ain["d3"], ain["d2"], prm_vecs, device=args.device)
    co_m = aintibody_res["co_optimal_lead_retrieval"]["methods"]
    for k_m, d_m in co_m.items():
        print(
            f"  [AIntibody {k_m:22s}] CoOptAUROC={d_m['co_optimal_auroc']:.3f} | P@15={d_m['precision_at_15']:.3f} | "
            f"EF@5%={d_m['enrichment_factor_5pct']:.2f}x | Top15_pKd={d_m['top15_mean_pkd']:.2f} | Top15_Flags={d_m['top15_mean_dev_flags']:.2f}",
            flush=True,
        )

    full_payload = {
        "ablang2_clinical_scaling": abl2_scaling,
        "abrank_unseen_ag_3state": abrank_res,
        "aintibody_rbd_affinity_developability": aintibody_res,
    }
    out_fp = RESULTS_DIR / "logica_poma_aintibody_results.json"
    out_fp.write_text(json.dumps(full_payload, indent=2), encoding="utf-8")
    print(f"[10] Saved complete LogiCA-POMA AbRank + AIntibody results in {time.time() - t0:.1f}s -> {out_fp}", flush=True)


if __name__ == "__main__":
    main()
