#!/usr/bin/env python3
"""
v2.3.1 Reproducible Audit Script:
1. Incremental value & manual-review cost of adding Stage-1 symbolic gating
   on top of cluster-aggregated scDblFinder (thr = 0.30 and 0.50) across all
   30 unsupervised Seurat res = 0.80 real wet-lab PBMC clusters
   (GSE96583 Demuxlet n = 17 + GSE108313 Cell Hashing n = 13).
2. Fixed-output counterfactual decomposition of Arm 4 (Neuro-Symbolic Guardrail)
   across all 6 LLM backbones: separating pure deterministic hard-gating gain
   (applying Stage-1 rules to the 33 alerted cases while keeping Arm 3's exact
   original outputs on the 58 passing cases) from the observed score change
   after re-invocation on the 58 passing cases, plus exact accounting of the 2,184
   model x architecture x cluster evaluations (1,986 live LLM + 198 rule-gated).
"""

import glob
import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
PBMC_CSV = ROOT / "benchmark_v2" / "waveB_real_doublets" / "real_evalA_unsupervised_clusters.csv"
SCORED_CSV = ROOT / "benchmark_v2" / "scored_predictions_detail_v2.csv"
OUT_PBMC_CSV = ROOT / "benchmark_v2" / "waveB_real_doublets" / "real_evalA_incremental_value.csv"
OUT_PBMC_JSON = ROOT / "benchmark_v2" / "waveB_real_doublets" / "real_evalA_incremental_value.json"
OUT_CF_CSV = ROOT / "benchmark_v2" / "waveA_audit" / "arm4_counterfactual_decomposition.csv"
OUT_CF_JSON = ROOT / "benchmark_v2" / "waveA_audit" / "arm4_counterfactual_decomposition.json"


def audit_pbmc_incremental():
    df = pd.read_csv(PBMC_CSV)
    sub = df[df["eval_group"] == "EvalA_std_res0.80"].copy()
    assert len(sub) == 30, f"Expected 30 res=0.80 clusters, got {len(sub)}"

    # Boolean alert indicators
    sub["al_scdbl50"] = sub["scdbl_clust_frac"] >= 0.50
    sub["al_scdbl30"] = sub["scdbl_clust_frac"] >= 0.30
    sub["al_stage1"] = sub["guard_any_alert"].astype(str).str.upper() == "TRUE"
    sub["al_union30"] = sub["al_scdbl30"] | sub["al_stage1"]
    sub["al_union50"] = sub["al_scdbl50"] | sub["al_stage1"]

    strata = [
        ("real_doublet_enriched_ge50", "Doublets >=50%"),
        ("real_doublet_enriched_25_50", "Doublets 25-50%"),
        ("real_negative_lowqual_artifact", "HTO-Neg / MT Artifacts"),
        ("real_mixed_cluster_stdres", "Std-Res Mixed Clusters"),
        ("other_cluster", "Intermediate (15-24% Dbl)"),
        ("pure_real_singlet", "Singlet-Dominated Clusters"),
    ]

    rows = []
    detail = {}
    for gt_key, label in strata:
        g = sub[sub["gt_class"] == gt_key]
        n = len(g)
        c_s50 = int(g["al_scdbl50"].sum())
        c_s30 = int(g["al_scdbl30"].sum())
        c_g1 = int(g["al_stage1"].sum())
        c_u30 = int(g["al_union30"].sum())
        c_u50 = int(g["al_union50"].sum())
        added_over_30 = g[g["al_stage1"] & ~g["al_scdbl30"]]
        missed_vs_30 = g[~g["al_stage1"] & g["al_scdbl30"]]
        both_30 = g[g["al_stage1"] & g["al_scdbl30"]]
        added_over_50 = g[g["al_stage1"] & ~g["al_scdbl50"]]

        rows.append({
            "stratum_key": gt_key,
            "stratum_label": label,
            "n_clusters": n,
            "scdbl_clust_050_alerts": c_s50,
            "scdbl_clust_030_alerts": c_s30,
            "stage1_guardrail_alerts": c_g1,
            "either_scdbl030_or_stage1_alerts": c_u30,
            "incremental_over_scdbl030": c_u30 - c_s30,
            "stage1_only_vs_scdbl030": len(added_over_30),
            "scdbl030_only_vs_stage1": len(missed_vs_30),
            "both_scdbl030_and_stage1": len(both_30),
            "either_scdbl050_or_stage1_alerts": c_u50,
            "incremental_over_scdbl050": c_u50 - c_s50,
            "added_cluster_ids_over_030": "; ".join(
                f"{r.cohort.split('_')[0]}:{r.cluster_id}" for r in added_over_30.itertuples()
            ),
            "scdbl030_only_cluster_ids": "; ".join(
                f"{r.cohort.split('_')[0]}:{r.cluster_id}" for r in missed_vs_30.itertuples()
            ),
            "both_030_cluster_ids": "; ".join(
                f"{r.cohort.split('_')[0]}:{r.cluster_id}" for r in both_30.itertuples()
            ),
        })
        detail[gt_key] = rows[-1]

    # Total row across all 30 clusters
    tot = {
        "stratum_key": "ALL_30_CLUSTERS",
        "stratum_label": "Total Flagged for Review (All 30)",
        "n_clusters": len(sub),
        "scdbl_clust_050_alerts": int(sub["al_scdbl50"].sum()),
        "scdbl_clust_030_alerts": int(sub["al_scdbl30"].sum()),
        "stage1_guardrail_alerts": int(sub["al_stage1"].sum()),
        "either_scdbl030_or_stage1_alerts": int(sub["al_union30"].sum()),
        "incremental_over_scdbl030": int(sub["al_union30"].sum() - sub["al_scdbl30"].sum()),
        "stage1_only_vs_scdbl030": int((sub["al_stage1"] & ~sub["al_scdbl30"]).sum()),
        "scdbl030_only_vs_stage1": int((~sub["al_stage1"] & sub["al_scdbl30"]).sum()),
        "both_scdbl030_and_stage1": int((sub["al_stage1"] & sub["al_scdbl30"]).sum()),
        "either_scdbl050_or_stage1_alerts": int(sub["al_union50"].sum()),
        "incremental_over_scdbl050": int(sub["al_union50"].sum() - sub["al_scdbl50"].sum()),
        "added_cluster_ids_over_030": "; ".join(
            f"{r.cohort.split('_')[0]}:{r.cluster_id}"
            for r in sub[sub["al_stage1"] & ~sub["al_scdbl30"]].itertuples()
        ),
        "scdbl030_only_cluster_ids": "; ".join(
            f"{r.cohort.split('_')[0]}:{r.cluster_id}"
            for r in sub[~sub["al_stage1"] & sub["al_scdbl30"]].itertuples()
        ),
        "both_030_cluster_ids": "; ".join(
            f"{r.cohort.split('_')[0]}:{r.cluster_id}"
            for r in sub[sub["al_stage1"] & sub["al_scdbl30"]].itertuples()
        ),
    }
    rows.append(tot)

    # Also summarize singlet-dominated cluster label proportions
    sng = sub[sub["gt_class"] == "pure_real_singlet"]
    sng_stats = {
        "n": len(sng),
        "real_dbl_frac_called_min": round(float(sng["real_dbl_frac_called"].min()), 4),
        "real_dbl_frac_called_max": round(float(sng["real_dbl_frac_called"].max()), 4),
        "dom_singlet_frac_min": round(float(sng["dom_singlet_frac"].min()), 4),
        "dom_singlet_frac_max": round(float(sng["dom_singlet_frac"].max()), 4),
        "scdbl030_flagged_singlet_ids": [
            f"{r.cohort.split('_')[0]}:{r.cluster_id}" for r in sng[sng["al_scdbl30"]].itertuples()
        ],
        "stage1_flagged_singlet_ids": [
            f"{r.cohort.split('_')[0]}:{r.cluster_id}" for r in sng[sng["al_stage1"]].itertuples()
        ],
    }

    out_df = pd.DataFrame(rows)
    out_df.to_csv(OUT_PBMC_CSV, index=False)
    OUT_PBMC_JSON.write_text(
        json.dumps({"incremental_table": rows, "singlet_dominated_stats": sng_stats}, indent=2),
        encoding="utf-8",
    )
    return out_df, sng_stats


def audit_arm4_counterfactual():
    # 1. Verify exact rule-generated vs live LLM evaluation count from JSONL traces
    jsonl_files = sorted(glob.glob(str(ROOT / "benchmark_v2" / "runs" / "pi_*.jsonl")))
    n_total_evals = 0
    n_rule_gated = 0
    n_live_llm = 0
    gated_case_sets = []
    for jf in jsonl_files:
        recs = [json.loads(line) for line in Path(jf).read_text(encoding="utf-8").splitlines() if line.strip()]
        n_total_evals += len(recs)
        if "agentic_guardrail" in Path(jf).name:
            gated = {r["case_id"] for r in recs if r.get("guardrail_triggered") in ("doublet_conflict_alert", "no_specific_lineage_alert")}
            gated_case_sets.append(gated)
            n_rule_gated += len(gated)
            n_live_llm += len(recs) - len(gated)
        else:
            n_live_llm += len(recs)

    assert len(gated_case_sets) == 6, f"Expected 6 guardrail JSONL files, found {len(gated_case_sets)}"
    gated_cases = gated_case_sets[0]
    for s in gated_case_sets[1:]:
        assert s == gated_cases, "Stage-1 gated cases must be identical across all 6 models!"
    assert len(gated_cases) == 33, f"Expected 33 gated cases, got {len(gated_cases)}"

    # 2. Load scored predictions detail
    sc = pd.read_csv(SCORED_CSV)
    # Build biological cluster block mapping (N_eff = 61)
    cases_meta = sc[["case_id", "tissue", "condition", "source_cluster"]].drop_duplicates().copy()
    cases_meta["block_id"] = cases_meta.apply(
        lambda r: f"{r.tissue}__VALID__{r.source_cluster}"
        if r.condition in ("clean", "top5_dropout")
        else f"{r.tissue}__{r.condition}__{r.case_id}",
        axis=1,
    )
    block_map = dict(zip(cases_meta["case_id"], cases_meta["block_id"]))
    assert len(set(block_map.values())) == 61

    models = [
        ("DeepSeek V4.1 Flash", "Fast", "pi_agentic_panel_opencode-go_deepseek-v4.1-flash", "pi_agentic_guardrail_opencode-go_deepseek-v4.1-flash"),
        ("Claude Haiku 5.5", "Fast", "pi_agentic_panel_opencode-go_claude-haiku-5-5", "pi_agentic_guardrail_opencode-go_claude-haiku-5-5"),
        ("GLM 5.3 Flash", "Fast", "pi_agentic_panel_opencode-go_glm-5.3-flash", "pi_agentic_guardrail_opencode-go_glm-5.3-flash"),
        ("GPT-6.2 Sol", "SOTA", "pi_agentic_panel_taff-gpt_gpt-6.2-sol", "pi_agentic_guardrail_taff-gpt_gpt-6.2-sol"),
        ("GPT-6.2 Astra", "SOTA", "pi_agentic_panel_taff-gpt_gpt-6.2-astra", "pi_agentic_guardrail_taff-gpt_gpt-6.2-astra"),
        ("Claude Opus 5.5", "SOTA", "pi_agentic_panel_taff-claude_claude-opus-5-5", "pi_agentic_guardrail_taff-claude_claude-opus-5-5"),
    ]

    rng = np.random.default_rng(20261127)
    cf_rows = []
    case_diffs = {}

    for mname, tier, arm3_run, arm4_run in models:
        d3 = sc[sc["run"] == arm3_run].set_index("case_id").sort_index()
        d4 = sc[sc["run"] == arm4_run].set_index("case_id").sort_index()
        assert len(d3) == 91 and len(d4) == 91

        is_gated = d3.index.isin(gated_cases)
        # Counterfactual Arm 4: Stage-1 deterministic score on 33 gated cases, Arm 3 fixed score on 58 passing cases
        cf_score = np.where(is_gated, d4["score"].values, d3["score"].values)

        s3 = float(d3["score"].mean())
        s_cf = float(cf_score.mean())
        s4 = float(d4["score"].mean())

        # Exact decomposition on 33 gated cases (31 neg controls + 2 valid false abstentions)
        neg_mask = d3["condition"].isin(["in_silico_doublet", "noise_control"]).values
        val_gated_mask = is_gated & ~neg_mask
        assert neg_mask.sum() == 31 and val_gated_mask.sum() == 2

        gain_neg = float((d4["score"].values[neg_mask] - d3["score"].values[neg_mask]).sum() / 91.0)
        cost_val_fa = float((d4["score"].values[val_gated_mask] - d3["score"].values[val_gated_mask]).sum() / 91.0)
        delta_gate = s_cf - s3
        delta_reinv = s4 - s_cf
        delta_total = s4 - s3

        # Passing 58 cases score shifts between Arm 3 and Arm 4
        pass_idx = d3.index[~is_gated]
        diff_pass = d4.loc[pass_idx, "score"] - d3.loc[pass_idx, "score"]
        n_improved = int((diff_pass > 0).sum())
        n_regressed = int((diff_pass < 0).sum())
        changed_cases = [
            f"{cid}({d3.loc[cid,'score']}->{d4.loc[cid,'score']})"
            for cid in pass_idx[diff_pass != 0]
        ]
        case_diffs[mname] = changed_cases

        # Blocked sign-flip permutation p-value (10,000 perms) for Counterfactual Arm 4 vs Arm 3
        diff_cf_3 = cf_score - d3["score"].values
        tmp = pd.DataFrame({"block": [block_map[c] for c in d3.index], "d": diff_cf_3})
        b_sums = tmp.groupby("block")["d"].sum().values
        obs = b_sums.sum()
        signs = rng.choice([-1.0, 1.0], size=(10000, len(b_sums)))
        null = np.abs(signs @ b_sums)
        p_perm_cf = float((np.sum(null >= abs(obs) - 1e-12) + 1) / 10001)

        cf_rows.append({
            "model": mname,
            "tier": tier,
            "arm3_actual": round(s3, 4),
            "arm4_counterfactual_fixed_58": round(s_cf, 4),
            "arm4_actual_rerun_58": round(s4, 4),
            "delta_pure_hard_gate": round(delta_gate, 4),
            "gate_gain_31_neg_controls": round(gain_neg, 4),
            "gate_cost_2_valid_false_abs": round(cost_val_fa, 4),
            "delta_llm_reinvocation_58": round(delta_reinv, 4),
            "delta_total_arm4_minus_arm3": round(delta_total, 4),
            "p_perm_counterfactual_vs_arm3": round(p_perm_cf, 4),
            "passing58_n_improved": n_improved,
            "passing58_n_regressed": n_regressed,
            "passing58_changed_cases": "; ".join(changed_cases) if changed_cases else "None",
        })

    cf_df = pd.DataFrame(cf_rows)
    cf_df.to_csv(OUT_CF_CSV, index=False)

    eval_accounting = {
        "total_model_x_arch_x_case_evaluations": n_total_evals,
        "live_llm_evaluations": n_live_llm,
        "rule_generated_stage1_abstentions": n_rule_gated,
        "gated_cases_n": len(gated_cases),
        "gated_cases_sorted": sorted(gated_cases),
        "gated_valid_false_abstentions": sorted(
            cases_meta[cases_meta["case_id"].isin(gated_cases) & cases_meta["condition"].isin(["clean", "top5_dropout"])]["case_id"].tolist()
        ),
        "passing_cases_n": 91 - len(gated_cases),
    }
    OUT_CF_JSON.write_text(
        json.dumps({"evaluation_accounting": eval_accounting, "counterfactual_table": cf_rows, "passing58_diffs": case_diffs}, indent=2),
        encoding="utf-8",
    )
    return cf_df, eval_accounting


if __name__ == "__main__":
    pbmc_df, sng_stats = audit_pbmc_incremental()
    cf_df, acct = audit_arm4_counterfactual()

    print("=== 1. PBMC res=0.80 INCREMENTAL VALUE (30 CLUSTERS) ===")
    print(pbmc_df[["stratum_label", "n_clusters", "scdbl_clust_050_alerts", "scdbl_clust_030_alerts",
                   "stage1_guardrail_alerts", "either_scdbl030_or_stage1_alerts", "incremental_over_scdbl030",
                   "added_cluster_ids_over_030", "scdbl030_only_cluster_ids"]].to_string(index=False))
    print("\nSINGLET-DOMINATED STATS:", json.dumps(sng_stats))

    print("\n=== 2. EVALUATION ACCOUNTING ===")
    print(json.dumps(acct, indent=2))

    print("\n=== 3. ARM 4 FIXED-OUTPUT COUNTERFACTUAL DECOMPOSITION (6 MODELS) ===")
    print(cf_df[["model", "arm3_actual", "arm4_counterfactual_fixed_58", "arm4_actual_rerun_58",
                 "delta_pure_hard_gate", "gate_gain_31_neg_controls", "gate_cost_2_valid_false_abs",
                 "delta_llm_reinvocation_58", "p_perm_counterfactual_vs_arm3", "passing58_changed_cases"]].to_string(index=False))
