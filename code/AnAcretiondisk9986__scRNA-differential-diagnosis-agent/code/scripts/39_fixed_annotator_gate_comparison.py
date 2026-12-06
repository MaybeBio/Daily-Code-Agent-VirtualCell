#!/usr/bin/env python3
"""
39_fixed_annotator_gate_comparison.py
Phase 1 (CMPB Major Revision):
  Strictly isolate gating-layer effects by holding the downstream LLM annotator
  100% FIXED (zero new LLM API calls!) while swapping ONLY the upstream gate on
  the 91-cluster 3-organ benchmark:
    - Fixed Annotator A: Stage-2 Tool-Using Agentic Annotator (each model's
      frozen Arm 3 outputs across all 91 clusters, and sensitivity check using
      Arm 4 passing-58 + Arm 3 gated-33)
    - Fixed Annotator B: Passive Single-Turn LLM (each model's frozen Arm 1
      outputs across all 91 clusters)

  Upstream Gating Policies compared under IDENTICAL downstream annotators:
    G0. No Gate (annotator alone)
    G1. Conventional QC only (A: Standard MT>=10% | nFeat<300; B: Tissue-adaptive 3-MAD MT/lowFeat >=50% cells; C: 3-MAD MT/Ribo/lowFeat >=50% cells)
    G2. scDblFinder(C, thr=0.50) only
    G3. scDblFinder(C, thr=0.30) only
    G4. Conventional QC (3-MAD) + scDblFinder(C, 0.50)
    G5. Conventional QC (3-MAD) + scDblFinder(C, 0.30)
    G6. Conventional QC (MT>=10%/nFeat<300) + scDblFinder(C, 0.30)
    G7. Stage-1 Deterministic Lineage Guardrail (v2.2 Frozen) only
    G8. Conv. QC (3-MAD) + scDblFinder(C, 0.30) + Stage-1 Guardrail (Combined)

  Reports BOTH:
    1) Decomposed endpoints (Valid Exact Subtype Match, Valid False Abstention /60,
       Doublet Recall /22, Noise/Artifact Recall /9, Total Flagged for Review /91)
    2) Composite Concordance Score (0/0.5/1) + paired deltas vs key baselines with
       61-biological-block sign-flip permutation p-values & BH-FDR q-values.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
V2 = ROOT / "benchmark_v2"
REV = V2 / "cmpb_revision"
REV.mkdir(parents=True, exist_ok=True)

SCORED_CSV = V2 / "scored_predictions_detail_v2.csv"
SCDBL_CSV = V2 / "stress_boundaries" / "scdblfinder_91cases_scores.csv"
QC91_CSV = REV / "benchmark91_independent_qc.csv"
CF_JSON = V2 / "waveA_audit" / "arm4_counterfactual_decomposition.json"

MODELS = [
    ("DeepSeek V4.1 Flash", "Fast", "opencode-go_deepseek-v4.1-flash"),
    ("Claude Haiku 5.5", "Fast", "opencode-go_claude-haiku-5-5"),
    ("GLM 5.3 Flash", "Fast", "opencode-go_glm-5.3-flash"),
    ("GPT-6.2 Sol", "SOTA", "taff-gpt_gpt-6.2-sol"),
    ("GPT-6.2 Astra", "SOTA", "taff-gpt_gpt-6.2-astra"),
    ("Claude Opus 5.5", "SOTA", "taff-claude_claude-opus-5-5"),
]


def blocked_perm_p(diff_vec: np.ndarray, blocks: np.ndarray, n_perm: int = 10000, seed: int = 20261127) -> float:
    df = pd.DataFrame({"b": blocks, "d": diff_vec})
    b_sums = df.groupby("b")["d"].sum().values
    obs = float(b_sums.sum())
    if abs(obs) < 1e-12:
        return 1.0
    rng = np.random.default_rng(seed)
    signs = rng.choice([-1.0, 1.0], size=(n_perm, len(b_sums)))
    null = np.abs(signs @ b_sums)
    return float((np.sum(null >= abs(obs) - 1e-12) + 1) / (n_perm + 1))


def bh_fdr(pvals: list[float]) -> list[float]:
    m = len(pvals)
    order = np.argsort(pvals)
    q = np.empty(m, dtype=float)
    prev = 1.0
    for rank_rev, idx in enumerate(order[::-1]):
        rank = m - rank_rev
        val = min(prev, pvals[idx] * m / rank)
        q[idx] = val
        prev = val
    return [float(x) for x in q]


def main():
    sc = pd.read_csv(SCORED_CSV)
    scdbl = pd.read_csv(SCDBL_CSV).set_index("case_id").sort_index()
    qc91 = pd.read_csv(QC91_CSV).set_index("case_id").sort_index()
    cf_meta = json.loads(CF_JSON.read_text(encoding="utf-8"))
    s1_gated_cases = set(cf_meta["evaluation_accounting"]["gated_cases_sorted"])
    assert len(s1_gated_cases) == 33

    # Build 91-case master table with biological block IDs (N_eff = 61)
    meta = sc[["case_id", "tissue", "condition", "source_cluster", "should_abstain"]].drop_duplicates().set_index("case_id").sort_index()
    assert len(meta) == 91
    meta["block_id"] = [
        f"{r.tissue}__VALID__{r.source_cluster}" if r.condition in ("clean", "top5_dropout") else f"{r.tissue}__{r.condition}__{cid}"
        for cid, r in meta.iterrows()
    ]
    assert meta["block_id"].nunique() == 61

    # Align scDblFinder and QC flags
    meta = meta.join(scdbl[["dbl_frac_unsuper", "dbl_frac_clust"]])
    meta = meta.join(qc91[[
        "median_percent_mt", "frac_mt_ge10", "median_percent_ribo",
        "median_nFeature_RNA", "frac_mad_mt_or_lowfeat", "frac_mad_mt_ribo_lowfeat"
    ]])

    # Define upstream gate boolean masks (True => gate intercepts & forces abstention)
    # Note: MT>=10% / nFeat<300 is standard fixed-threshold QC; 3-MAD MT/lowFeat & 3-MAD MT/Ribo/lowFeat are adaptive tissue QC.
    g_none = pd.Series(False, index=meta.index)
    g_qc_fixed = (meta["median_percent_mt"] >= 10.0) | (meta["median_nFeature_RNA"] < 300.0)
    g_qc_mad_mt = meta["frac_mad_mt_or_lowfeat"] >= 0.50
    g_qc_mad_mt_ribo = meta["frac_mad_mt_ribo_lowfeat"] >= 0.50
    g_scdbl50 = meta["dbl_frac_clust"] >= 0.50
    g_scdbl30 = meta["dbl_frac_clust"] >= 0.30
    g_stage1 = pd.Series(meta.index.isin(s1_gated_cases), index=meta.index)

    gates = [
        ("G0_No_Gate", "No Gate (Annotator Alone)", g_none),
        ("G1a_QC_Fixed", "Conv. QC (MT>=10% or nFeat<300)", g_qc_fixed),
        ("G1b_QC_MAD_MT", "Conv. QC (3-MAD MT/lowFeat >=50%)", g_qc_mad_mt),
        ("G1c_QC_MAD_MTRibo", "Conv. QC (3-MAD MT/Ribo/lowFeat >=50%)", g_qc_mad_mt_ribo),
        ("G2_scDbl050", "scDblFinder(C, 0.50)", g_scdbl50),
        ("G3_scDbl030", "scDblFinder(C, 0.30)", g_scdbl30),
        ("G4a_QCfixed_scDbl050", "Conv. QC(Fixed) + scDblFinder(C, 0.50)", g_qc_fixed | g_scdbl50),
        ("G4b_QCmad_scDbl050", "Conv. QC(3-MAD MT/Ribo) + scDblFinder(C, 0.50)", g_qc_mad_mt_ribo | g_scdbl50),
        ("G5a_QCfixed_scDbl030", "Conv. QC(Fixed) + scDblFinder(C, 0.30)", g_qc_fixed | g_scdbl30),
        ("G5b_QCmadMT_scDbl030", "Conv. QC(3-MAD MT) + scDblFinder(C, 0.30)", g_qc_mad_mt | g_scdbl30),
        ("G5c_QCmadMTRibo_scDbl030", "Conv. QC(3-MAD MT/Ribo) + scDblFinder(C, 0.30)", g_qc_mad_mt_ribo | g_scdbl30),
        ("G6_Stage1_Guardrail", "Stage-1 Guardrail (v2.2 Frozen)", g_stage1),
        ("G7_Combined_QCmad_scDbl030_S1", "Conv. QC(3-MAD MT/Ribo) + scDbl(0.30) + Stage-1", g_qc_mad_mt_ribo | g_scdbl30 | g_stage1),
    ]

    # 1) Pure gate-level standalone detection / review burden summary across 91 clusters
    is_valid = meta["condition"].isin(["clean", "top5_dropout"])
    is_dbl = meta["condition"] == "in_silico_doublet"
    is_noise = meta["condition"] == "noise_control"
    is_neg = is_dbl | is_noise

    gate_level_rows = []
    for gkey, glabel, mask in gates:
        gate_level_rows.append({
            "gate_key": gkey,
            "gate_label": glabel,
            "total_flagged_of91": int(mask.sum()),
            "review_burden_pct": round(100.0 * mask.mean(), 1),
            "doublet_caught_of22": int((mask & is_dbl).sum()),
            "doublet_recall_pct": round(100.0 * (mask & is_dbl).sum() / 22.0, 1),
            "noise_caught_of9": int((mask & is_noise).sum()),
            "noise_recall_pct": round(100.0 * (mask & is_noise).sum() / 9.0, 1),
            "neg_ctrl_caught_of31": int((mask & is_neg).sum()),
            "valid_false_abs_of60": int((mask & is_valid).sum()),
            "valid_spec_pct": round(100.0 * (~mask & is_valid).sum() / 60.0, 1),
            "flagged_valid_cases": "; ".join(meta.index[mask & is_valid].tolist()),
            "flagged_noise_cases": "; ".join(meta.index[mask & is_noise].tolist()),
        })
    gate_level_df = pd.DataFrame(gate_level_rows)
    gate_level_df.to_csv(REV / "benchmark91_gate_standalone_summary.csv", index=False)

    # 2) Fixed-annotator counterfactual evaluation across all 6 models x 2 fixed annotator types
    #    - Fixed_Arm1_Passive: each model's frozen Arm 1 (Passive LLM) on all 91 cases
    #    - Fixed_Arm3_Stage2Agent: each model's frozen Arm 3 (Agentic+Panel LLM) on all 91 cases
    #    - Fixed_Arm2_AgenticFree: each model's frozen Arm 2 (Agentic Free LLM) on all 91 cases
    annotator_specs = [
        ("Fixed_Arm1_Passive", "pi_passive_{slug}"),
        ("Fixed_Arm2_AgenticFree", "pi_agentic_{slug}"),
        ("Fixed_Arm3_Stage2Agent", "pi_agentic_panel_{slug}"),
    ]

    # When an upstream gate flags a cluster:
    #   - If true negative control (doublet or noise, should_abstain==True) => correct abstention (score = 1.0)
    #   - If valid biological cluster (clean or dropout, should_abstain==False) => false abstention (score = 0.0)
    # When NOT flagged => exact frozen downstream annotator prediction & score unchanged!
    gate_correct_score = np.where(meta["should_abstain"].values, 1.0, 0.0)
    blocks = meta["block_id"].values

    eval_rows = []
    score_cache = {}  # (ann_type, mname, gkey) -> np.ndarray(91)

    for ann_type, run_tpl in annotator_specs:
        for mname, tier, slug in MODELS:
            run_id = run_tpl.format(slug=slug)
            d = sc[sc["run"] == run_id].set_index("case_id").reindex(meta.index)
            assert len(d) == 91 and d["score"].notna().all(), f"Missing rows for {run_id}"
            base_scores = d["score"].values.astype(float)
            base_abs = d["abstain"].astype(bool).values

            for gkey, glabel, mask in gates:
                m_arr = mask.values.astype(bool)
                comb_scores = np.where(m_arr, gate_correct_score, base_scores)
                comb_abs = np.where(m_arr, True, base_abs)
                score_cache[(ann_type, mname, gkey)] = comb_scores

                # Decomposed endpoints
                val_idx = is_valid.values
                dbl_idx = is_dbl.values
                ns_idx = is_noise.values

                val_exact_k = int(np.sum(comb_scores[val_idx] == 1.0))
                val_part_k = int(np.sum(comb_scores[val_idx] >= 0.5))
                val_fa_k = int(np.sum(comb_abs[val_idx]))
                dbl_ok_k = int(np.sum(comb_scores[dbl_idx] == 1.0))
                ns_ok_k = int(np.sum(comb_scores[ns_idx] == 1.0))
                total_abs_k = int(np.sum(comb_abs))

                eval_rows.append({
                    "fixed_annotator": ann_type,
                    "model": mname,
                    "tier": tier,
                    "gate_key": gkey,
                    "gate_label": glabel,
                    "composite_score": round(float(comb_scores.mean()), 4),
                    "valid_exact_k_of60": val_exact_k,
                    "valid_exact_pct": round(100.0 * val_exact_k / 60.0, 1),
                    "valid_parent_or_exact_k_of60": val_part_k,
                    "valid_false_abs_k_of60": val_fa_k,
                    "doublet_abstain_k_of22": dbl_ok_k,
                    "doublet_abstain_pct": round(100.0 * dbl_ok_k / 22.0, 1),
                    "noise_abstain_k_of9": ns_ok_k,
                    "noise_abstain_pct": round(100.0 * ns_ok_k / 9.0, 1),
                    "total_abstained_of91": total_abs_k,
                    "gate_flagged_of91": int(m_arr.sum()),
                })

    eval_df = pd.DataFrame(eval_rows)
    eval_df.to_csv(REV / "fixed_annotator_gate_comparison_91cases.csv", index=False)

    # 3) Paired statistical comparisons (Stage-1 Guardrail vs key comparator gates under SAME fixed annotator)
    comp_pairs = [
        ("G6_Stage1_Guardrail", "G0_No_Gate"),
        ("G6_Stage1_Guardrail", "G2_scDbl050"),
        ("G6_Stage1_Guardrail", "G3_scDbl030"),
        ("G6_Stage1_Guardrail", "G4b_QCmad_scDbl050"),
        ("G6_Stage1_Guardrail", "G5a_QCfixed_scDbl030"),
        ("G6_Stage1_Guardrail", "G5b_QCmadMT_scDbl030"),
        ("G6_Stage1_Guardrail", "G5c_QCmadMTRibo_scDbl030"),
        ("G7_Combined_QCmad_scDbl030_S1", "G5c_QCmadMTRibo_scDbl030"),
    ]
    pair_rows = []
    for ann_type, _ in annotator_specs:
        for g_a, g_b in comp_pairs:
            p_batch = []
            tmp_rows = []
            for mname, tier, _ in MODELS:
                sa = score_cache[(ann_type, mname, g_a)]
                sb = score_cache[(ann_type, mname, g_b)]
                diff = sa - sb
                p_val = blocked_perm_p(diff, blocks)
                p_batch.append(p_val)
                tmp_rows.append({
                    "fixed_annotator": ann_type,
                    "model": mname,
                    "tier": tier,
                    "gate_A": g_a,
                    "gate_B": g_b,
                    "score_A": round(float(sa.mean()), 4),
                    "score_B": round(float(sb.mean()), 4),
                    "delta_A_minus_B": round(float(diff.mean()), 4),
                    "delta_pp": round(100.0 * float(diff.mean()), 2),
                    "p_perm_block61": round(p_val, 4),
                })
            q_batch = bh_fdr(p_batch)
            for r, qv in zip(tmp_rows, q_batch):
                r["fdr_q_within_6models"] = round(qv, 4)
                pair_rows.append(r)

    pair_df = pd.DataFrame(pair_rows)
    pair_df.to_csv(REV / "fixed_annotator_gate_pairwise_tests.csv", index=False)

    # 4) Compact summary pivoted across 6 models (min-max & mean per gate x annotator)
    agg = (
        eval_df.groupby(["fixed_annotator", "gate_key", "gate_label"], sort=False)
        .agg(
            score_min=("composite_score", "min"),
            score_max=("composite_score", "max"),
            score_mean=("composite_score", "mean"),
            valid_exact_min=("valid_exact_pct", "min"),
            valid_exact_max=("valid_exact_pct", "max"),
            valid_fa_min=("valid_false_abs_k_of60", "min"),
            valid_fa_max=("valid_false_abs_k_of60", "max"),
            dbl_min=("doublet_abstain_k_of22", "min"),
            dbl_max=("doublet_abstain_k_of22", "max"),
            noise_min=("noise_abstain_k_of9", "min"),
            noise_max=("noise_abstain_k_of9", "max"),
            gate_flagged=("gate_flagged_of91", "first"),
        )
        .reset_index()
    )
    agg["score_mean"] = agg["score_mean"].round(4)
    agg.to_csv(REV / "fixed_annotator_gate_summary_by_annotator.csv", index=False)

    print("=== 1. STANDALONE GATE PERFORMANCE (91 CLUSTERS) ===")
    print(gate_level_df[[
        "gate_label", "doublet_caught_of22", "noise_caught_of9",
        "valid_false_abs_of60", "total_flagged_of91", "flagged_noise_cases", "flagged_valid_cases"
    ]].to_string(index=False))

    for ann in ("Fixed_Arm3_Stage2Agent", "Fixed_Arm1_Passive"):
        print(f"\n=== 2. FIXED ANNOTATOR: {ann} (RANGE ACROSS 6 MODELS) ===")
        sub = agg[agg["fixed_annotator"] == ann]
        print(sub[[
            "gate_label", "score_min", "score_max", "score_mean",
            "valid_exact_min", "valid_exact_max", "valid_fa_min", "valid_fa_max",
            "dbl_min", "dbl_max", "noise_min", "noise_max", "gate_flagged"
        ]].to_string(index=False))

    print("\n=== 3. KEY PAIRWISE DELTAS (FIXED STAGE-2 ANNOTATOR, STAGE-1 vs COMPARATORS) ===")
    key_comps = ["G0_No_Gate", "G2_scDbl050", "G3_scDbl030", "G5a_QCfixed_scDbl030", "G5c_QCmadMTRibo_scDbl030"]
    sub_p = pair_df[(pair_df["fixed_annotator"] == "Fixed_Arm3_Stage2Agent") & (pair_df["gate_A"] == "G6_Stage1_Guardrail") & (pair_df["gate_B"].isin(key_comps))]
    print(sub_p.pivot(index="model", columns="gate_B", values="delta_pp")[key_comps].to_string())

    print("\n=== 4. KEY PAIRWISE DELTAS (FIXED PASSIVE ARM 1, STAGE-1 vs COMPARATORS) ===")
    sub_p1 = pair_df[(pair_df["fixed_annotator"] == "Fixed_Arm1_Passive") & (pair_df["gate_A"] == "G6_Stage1_Guardrail") & (pair_df["gate_B"].isin(key_comps))]
    print(sub_p1.pivot(index="model", columns="gate_B", values="delta_pp")[key_comps].to_string())

    # Save compact JSON summary
    summary_json = {
        "gate_standalone": gate_level_rows,
        "annotator_gate_summary": agg.to_dict(orient="records"),
    }
    (REV / "fixed_annotator_gate_comparison_summary.json").write_text(
        json.dumps(summary_json, indent=2), encoding="utf-8"
    )
    print("\nDONE 39_fixed_annotator_gate_comparison.py")


if __name__ == "__main__":
    main()
