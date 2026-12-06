"""
35_cmpb_tool5_joint_and_complexity.py
Zero-cost deterministic CMPB pre-submission audits:
  1. Post-hoc mechanistic sensitivity analysis of joint Tool #5 criteria
     (amb_cond_max >= 0.40 AND Spearman rho > rho_min) across synthetic,
     real solid-organ Louvain, and real wet-lab PBMC datasets.
  2. Exact n=91 amortized vs n=58 per-live-call latency and token audit from
     raw JSONL traces (verifying exact Table S6 & manuscript denominators and
     Arm 3 -> Arm 4 latency/token % deltas).
  3. Runtime & peak memory profiling of Stage-1 panel mining and cluster
     screening across all 91 clusters (CMPB software complexity metrics).
  4. Exact Arm 4 minus Arm 1d percentage-point gap verification.

Outputs written to benchmark_v2/cmpb_audit/.
"""
import importlib
import json
import os
import sqlite3
import statistics
import sys
import time
import tracemalloc
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
BENCH_V2 = ROOT / "benchmark_v2"
OUT_DIR = BENCH_V2 / "cmpb_audit"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def _eval_joint(cmax_s: pd.Series, rho_s: pd.Series, rmin: float | None) -> pd.Series:
    if rmin is None:
        return cmax_s >= 0.40
    return (cmax_s >= 0.40) & (rho_s > rmin)


def audit_tool5_joint():
    """Evaluate post-hoc joint (amb_cond_max >= 0.40 AND rho > rho_min) rules."""
    # 1. Synthetic (n=194 Stage-1 flagged: 144 PHYSICAL_DOUBLET, 50 UNDER_CLUSTERED_MIXTURE)
    synth_df = pd.read_csv(BENCH_V2 / "stress_boundaries" / "coexpr_doublet_vs_undercluster_detail.csv")
    synth_flagged = synth_df[synth_df["cluster_conflict_alert"] == True].copy()
    synth_is_dbl = synth_flagged["ground_truth_mechanism"] == "PHYSICAL_DOUBLET"
    synth_is_mix = ~synth_is_dbl

    # 2. Real solid-organ Louvain Stage-1 flagged (n=4 under-clustered mixtures)
    louv_csv = BENCH_V2 / "waveA_audit" / "real_underclustering_tool5_detail.csv"
    louv_df = pd.read_csv(louv_csv)
    louv_flagged = louv_df[louv_df["stage1_doublet_alert"] == True].copy()

    # 3 & 4. Real wet-lab PBMC symmetric detail (dedup_keep==True: 14 doublets + 10 mixtures;
    #        Stage-1 flagged subset: 13 doublets + 1 mixture)
    real_df = pd.read_csv(BENCH_V2 / "waveB_real_doublets" / "real_tool5_v23_symmetric_detail.csv")
    real_dedup = real_df[real_df["dedup_keep"] == True].copy()

    r_s1 = real_dedup[real_dedup["stage1_doublet_alert"] == True]
    r_s1_dbl = r_s1[r_s1["t5_class"] == "POSITIVE_REAL_DOUBLET"]
    r_s1_mix = r_s1[r_s1["t5_class"] != "POSITIVE_REAL_DOUBLET"]

    r_b_dbl = real_dedup[real_dedup["t5_class"] == "POSITIVE_REAL_DOUBLET"]
    r_b_mix = real_dedup[real_dedup["t5_class"] != "POSITIVE_REAL_DOUBLET"]

    # Sanity checks on expected cohort denominators
    assert len(synth_flagged) == 194 and int(synth_is_dbl.sum()) == 144 and int(synth_is_mix.sum()) == 50
    assert len(louv_flagged) == 4
    assert len(r_s1_dbl) == 13 and len(r_s1_mix) == 1
    assert len(r_b_dbl) == 14 and len(r_b_mix) == 10

    thresholds: list[float | None] = [None, -0.35, -0.30, -0.25, -0.20, -0.15, -0.10, 0.0]
    rows = []

    for rmin in thresholds:
        label = "cmax>=0.40 only" if rmin is None else f"cmax>=0.40 & rho>{rmin:.2f}"

        # 1. Synthetic (144 dbl + 50 mix)
        s_pred = _eval_joint(synth_flagged["amb_cond_max"], synth_flagged["mod_spearman_r"], rmin)
        s_tp = int((s_pred & synth_is_dbl).sum())
        s_dn = int(synth_is_dbl.sum())
        s_tn = int(((~s_pred) & synth_is_mix).sum())
        s_mn = int(synth_is_mix.sum())

        # 2. Real solid-organ Louvain (4 mixtures)
        l_pred = _eval_joint(louv_flagged["tool5_amb_cond_max"], louv_flagged["tool5_spearman_r"], rmin)
        l_tn = int((~l_pred).sum())
        l_mn = int(len(louv_flagged))

        # 3. Real PBMC Stage-1 flagged (13 dbl + 1 mix)
        r_s1_tp = int(_eval_joint(r_s1_dbl["stage1_t5_cmax"], r_s1_dbl["stage1_t5_spearman"], rmin).sum())
        r_s1_tn = int((~_eval_joint(r_s1_mix["stage1_t5_cmax"], r_s1_mix["stage1_t5_spearman"], rmin)).sum())

        # 4. Real PBMC blind unconditional (14 dbl + 10 dedup mix)
        r_b_tp = int(_eval_joint(r_b_dbl["blind_t5_cmax"], r_b_dbl["blind_t5_spearman"], rmin).sum())
        r_b_tn = int((~_eval_joint(r_b_mix["blind_t5_cmax"], r_b_mix["blind_t5_spearman"], rmin)).sum())

        rows.append({
            "rule": label,
            "rho_min": rmin,
            "synth_dbl_tp": s_tp,
            "synth_dbl_n": s_dn,
            "synth_dbl_sens": f"{s_tp}/{s_dn} ({100.0 * s_tp / s_dn:.1f}%)",
            "synth_mix_tn": s_tn,
            "synth_mix_n": s_mn,
            "synth_mix_spec": f"{s_tn}/{s_mn} ({100.0 * s_tn / s_mn:.1f}%)",
            "synth_acc": round((s_tp + s_tn) / (s_dn + s_mn), 4),
            "solid_louv_tn": l_tn,
            "solid_louv_n": l_mn,
            "solid_louv_spec": f"{l_tn}/{l_mn} ({100.0 * l_tn / l_mn:.1f}%)",
            "pbmc_s1_dbl_tp": r_s1_tp,
            "pbmc_s1_dbl_n": len(r_s1_dbl),
            "pbmc_s1_dbl_sens": f"{r_s1_tp}/{len(r_s1_dbl)} ({100.0 * r_s1_tp / len(r_s1_dbl):.1f}%)",
            "pbmc_s1_mix_tn": r_s1_tn,
            "pbmc_s1_mix_n": len(r_s1_mix),
            "pbmc_s1_mix_spec": f"{r_s1_tn}/{len(r_s1_mix)} ({100.0 * r_s1_tn / len(r_s1_mix):.1f}%)",
            "pbmc_blind_dbl_tp": r_b_tp,
            "pbmc_blind_dbl_n": len(r_b_dbl),
            "pbmc_blind_dbl_sens": f"{r_b_tp}/{len(r_b_dbl)} ({100.0 * r_b_tp / len(r_b_dbl):.1f}%)",
            "pbmc_blind_mix_tn": r_b_tn,
            "pbmc_blind_mix_n": len(r_b_mix),
            "pbmc_blind_mix_spec": f"{r_b_tn}/{len(r_b_mix)} ({100.0 * r_b_tn / len(r_b_mix):.1f}%)",
        })

    out_df = pd.DataFrame(rows)
    out_df.to_csv(OUT_DIR / "tool5_joint_rho_sensitivity.csv", index=False)
    return rows


def audit_latency_and_tokens():
    """Compute exact n=91 amortized vs n=58 per-live-LLM latency and tokens from raw JSONL."""
    runs_dir = BENCH_V2 / "runs"
    models = [
        ("DeepSeek V4.1 Flash", "opencode-go_deepseek-v4.1-flash"),
        ("Claude Haiku 5.5", "opencode-go_claude-haiku-5-5"),
        ("GLM 5.3 Flash", "opencode-go_glm-5.3-flash"),
        ("GPT-6.2 Sol", "taff-gpt_gpt-6.2-sol"),
        ("GPT-6.2 Astra", "taff-gpt_gpt-6.2-astra"),
        ("Claude Opus 5.5", "taff-claude_claude-opus-5-5"),
    ]
    rows = []
    for m_label, slug in models:
        rec: dict = {"model": m_label, "slug": slug}
        for arm_name, prefix in [
            ("arm1", "pi_passive"),
            ("arm3", "pi_agentic_panel"),
            ("arm4", "pi_agentic_guardrail"),
        ]:
            p = runs_dir / f"{prefix}_{slug}.jsonl"
            items = [json.loads(ln) for ln in p.read_text(encoding="utf-8").splitlines() if ln.strip()]
            secs_all: list[float] = []
            toks_all: list[int] = []
            prompt_all: list[int] = []
            comp_all: list[int] = []
            live_secs: list[float] = []
            live_toks: list[int] = []
            gated_secs: list[float] = []
            n_gated_dbl = 0
            n_gated_nol = 0

            for x in items:
                sec = float(x.get("elapsed_sec", 0.0) or 0.0)
                pt = int(x.get("prompt_tokens", 0) or 0)
                ct = int(x.get("completion_tokens", 0) or 0)
                t = pt + ct
                secs_all.append(sec)
                prompt_all.append(pt)
                comp_all.append(ct)
                toks_all.append(t)

                gt_val = x.get("guardrail_triggered")
                is_gated = gt_val in ("doublet_conflict_alert", "no_specific_lineage_alert")
                if is_gated:
                    gated_secs.append(sec)
                    if gt_val == "doublet_conflict_alert":
                        n_gated_dbl += 1
                    else:
                        n_gated_nol += 1
                else:
                    live_secs.append(sec)
                    live_toks.append(t)

            n_all = len(items)
            n_live = len(live_secs)
            n_gated = len(gated_secs)
            assert n_all == 91
            if arm_name == "arm4":
                assert n_live == 58 and n_gated == 33 and n_gated_dbl == 23 and n_gated_nol == 10
            else:
                assert n_live == 91 and n_gated == 0

            rec[f"{arm_name}_n_all"] = n_all
            rec[f"{arm_name}_n_live"] = n_live
            rec[f"{arm_name}_n_gated"] = n_gated
            rec[f"{arm_name}_mean_sec_all"] = round(sum(secs_all) / n_all, 2)
            rec[f"{arm_name}_mean_sec_live"] = round(sum(live_secs) / n_live, 2) if n_live else 0.0
            if arm_name == "arm4":
                rec["arm4_mean_sec_gated"] = round(sum(gated_secs) / n_gated, 3) if n_gated else 0.0
                rec["arm4_n_gated_doublet"] = n_gated_dbl
                rec["arm4_n_gated_no_lineage"] = n_gated_nol
            rec[f"{arm_name}_total_tok"] = sum(toks_all)
            rec[f"{arm_name}_mean_prompt_tok_all"] = round(sum(prompt_all) / n_all, 1)
            rec[f"{arm_name}_mean_comp_tok_all"] = round(sum(comp_all) / n_all, 1)
            rec[f"{arm_name}_mean_tok_all"] = round(sum(toks_all) / n_all, 1)
            rec[f"{arm_name}_mean_tok_live"] = round(sum(live_toks) / n_live, 1) if n_live else 0.0

        # Exact Arm 3 -> Arm 4 % deltas (negative = reduction)
        rec["arm3_to_arm4_sec_all_pct_delta"] = round(
            (rec["arm4_mean_sec_all"] - rec["arm3_mean_sec_all"]) / rec["arm3_mean_sec_all"] * 100.0, 2
        )
        rec["arm3_to_arm4_sec_live_pct_delta"] = round(
            (rec["arm4_mean_sec_live"] - rec["arm3_mean_sec_live"]) / rec["arm3_mean_sec_live"] * 100.0, 2
        )
        rec["arm3_to_arm4_tok_all_pct_delta"] = round(
            (rec["arm4_total_tok"] - rec["arm3_total_tok"]) / rec["arm3_total_tok"] * 100.0, 2
        )
        rec["arm3_to_arm4_tok_live_pct_delta"] = round(
            (rec["arm4_mean_tok_live"] - rec["arm3_mean_tok_live"]) / rec["arm3_mean_tok_live"] * 100.0, 2
        )
        rows.append(rec)

    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / "latency_token_amortized_vs_live.csv", index=False)
    return rows


def profile_stage1_complexity():
    """Profile Stage-1 panel mining and cluster screening runtime and peak memory."""
    sys.path.insert(0, str(ROOT / "tools"))
    os.environ["BIO_SANDBOX_DB"] = str(BENCH_V2 / "bio_sandbox_v2.sqlite")
    os.environ["BIO_BLINDED_JSON"] = str(BENCH_V2 / "benchmark_cases_blinded.json")
    import bio_tools
    importlib.reload(bio_tools)

    cases = json.loads((BENCH_V2 / "benchmark_cases_blinded.json").read_text(encoding="utf-8"))
    case_ids = [c["case_id"] for c in cases]

    tracemalloc.start()
    t0 = time.perf_counter()

    # Profile uncached panel mining across all 5 supported organs
    mine_times: dict[str, float] = {}
    panel_sizes: dict[str, dict[str, int]] = {}
    conn = sqlite3.connect(bio_tools.DB_PATH)
    for organ in ["Blood", "Pancreas", "Liver", "Lung", "Kidney"]:
        ts = time.perf_counter()
        panel = bio_tools.auto_extract_lineage_panel(conn, organ, top_n=10)
        mine_times[organ] = round((time.perf_counter() - ts) * 1000.0, 2)
        panel_sizes[organ] = {
            "n_compartments": len(panel),
            "n_unique_genes": len({g for gl in panel.values() for g in gl}),
        }
    conn.close()

    # Screen all 91 cases end-to-end via bio_tools.cmd_screen_lineage
    screen_times_ms: list[float] = []
    doublet_alerts = 0
    no_lineage_alerts = 0
    mt_alerts = 0
    for cid in case_ids:
        ts = time.perf_counter()
        out_obj = bio_tools.cmd_screen_lineage(cid, tissue="auto")
        screen_times_ms.append((time.perf_counter() - ts) * 1000.0)
        if out_obj.get("doublet_conflict_alert"):
            doublet_alerts += 1
        if out_obj.get("no_specific_lineage_alert"):
            no_lineage_alerts += 1
        if out_obj.get("mt_stress_alert"):
            mt_alerts += 1

    total_ms = round((time.perf_counter() - t0) * 1000.0, 2)
    _, peak_mem = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    assert doublet_alerts == 23 and no_lineage_alerts == 10

    profile = {
        "n_cases": len(case_ids),
        "panel_mining_ms": mine_times,
        "panel_sizes": panel_sizes,
        "screen_91_total_ms": round(sum(screen_times_ms), 2),
        "total_profiled_wall_ms": total_ms,
        "screen_per_case_mean_ms": round(statistics.mean(screen_times_ms), 2),
        "screen_per_case_median_ms": round(statistics.median(screen_times_ms), 2),
        "screen_per_case_p95_ms": round(float(np.percentile(screen_times_ms, 95)), 2),
        "screen_per_case_min_ms": round(min(screen_times_ms), 2),
        "screen_per_case_max_ms": round(max(screen_times_ms), 2),
        "doublet_alerts_count": doublet_alerts,
        "no_specific_lineage_alerts_count": no_lineage_alerts,
        "mt_stress_alerts_count": mt_alerts,
        "total_gated_count": doublet_alerts + no_lineage_alerts,
        "total_routed_live_count": len(case_ids) - (doublet_alerts + no_lineage_alerts),
        "peak_python_heap_mb": round(peak_mem / (1024 * 1024), 2),
        "sqlite_db_size_mb": round((BENCH_V2 / "bio_sandbox_v2.sqlite").stat().st_size / (1024 * 1024), 2),
    }
    (OUT_DIR / "stage1_runtime_memory_profile.json").write_text(json.dumps(profile, indent=2), encoding="utf-8")
    return profile


def verify_arm4_vs_arm1d_gaps():
    df = pd.read_csv(BENCH_V2 / "scored_predictions_detail_v2.csv")
    means = df.groupby("arm")["score"].mean()
    pairs = []
    for arm_label in sorted(means.index):
        if arm_label.startswith("4. Guardrail ["):
            model_tag = arm_label.split("[", 1)[1].rstrip("]")
            cand_1d = [k for k in means.index if k.startswith("1d. ") and f"[{model_tag}]" in k]
            if cand_1d:
                arm4_val = float(means[arm_label])
                arm1d_val = float(means[cand_1d[0]])
                gap_pp = (arm4_val - arm1d_val) * 100.0
                pairs.append({
                    "model": model_tag,
                    "arm4_label": arm_label,
                    "arm1d_label": cand_1d[0],
                    "arm4": round(arm4_val, 4),
                    "arm1d": round(arm1d_val, 4),
                    "gap_pp": round(gap_pp, 2),
                })
    assert len(pairs) == 6
    pooled_arm4 = round(statistics.mean(p["arm4"] for p in pairs), 4)
    pooled_arm1d = round(statistics.mean(p["arm1d"] for p in pairs), 4)
    pooled_gap_pp = round((statistics.mean(p["gap_pp"] for p in pairs)), 2)
    payload = {
        "per_model": pairs,
        "pooled_6model_mean": {
            "arm4": pooled_arm4,
            "arm1d": pooled_arm1d,
            "gap_pp": pooled_gap_pp,
            "min_gap_pp": min(p["gap_pp"] for p in pairs),
            "max_gap_pp": max(p["gap_pp"] for p in pairs),
        },
    }
    (OUT_DIR / "arm4_vs_arm1d_gaps.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return payload


def main():
    t5 = audit_tool5_joint()
    lat = audit_latency_and_tokens()
    prof = profile_stage1_complexity()
    gaps = verify_arm4_vs_arm1d_gaps()
    summary = {
        "tool5_joint_sensitivity": t5,
        "latency_tokens": lat,
        "stage1_profile": prof,
        "arm4_vs_arm1d_gaps": gaps,
    }
    (OUT_DIR / "cmpb_audit_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("=== TOOL #5 JOINT RHO SENSITIVITY ===")
    for r in t5:
        print(
            f"  {r['rule']:24s} | synth_sens={r['synth_dbl_sens']:15s} | "
            f"synth_spec={r['synth_mix_spec']:13s} | acc={r['synth_acc']:.4f} | "
            f"solid_louv={r['solid_louv_spec']:11s} | "
            f"pbmc_s1={r['pbmc_s1_dbl_sens']} / {r['pbmc_s1_mix_spec']} | "
            f"pbmc_blind={r['pbmc_blind_dbl_sens']} / {r['pbmc_blind_mix_spec']}"
        )

    print("\n=== LATENCY & TOKENS (AMORTIZED n=91 vs LIVE n=58) ===")
    for r in lat:
        print(
            f"  {r['model']:20s} | Arm4 live={r['arm4_n_live']} gated={r['arm4_n_gated']} | "
            f"A3_sec={r['arm3_mean_sec_all']:5.2f}s -> A4_sec_all={r['arm4_mean_sec_all']:5.2f}s ({r['arm3_to_arm4_sec_all_pct_delta']:+.2f}%) "
            f"A4_sec_live={r['arm4_mean_sec_live']:5.2f}s ({r['arm3_to_arm4_sec_live_pct_delta']:+.2f}%) | "
            f"A3_tok={r['arm3_mean_tok_all']:7.1f} -> A4_tok_all={r['arm4_mean_tok_all']:7.1f} ({r['arm3_to_arm4_tok_all_pct_delta']:+.2f}%) "
            f"A4_tok_live={r['arm4_mean_tok_live']:7.1f} ({r['arm3_to_arm4_tok_live_pct_delta']:+.2f}%)"
        )

    print("\n=== STAGE-1 RUNTIME & MEMORY PROFILE ===")
    print(json.dumps(prof, indent=2))

    print("\n=== ARM 4 vs ARM 1d EXACT GAPS (pp) ===")
    for g in gaps["per_model"]:
        print(f"  {g['model']:32s}: Arm4={g['arm4']:.4f}, Arm1d={g['arm1d']:.4f}, gap={g['gap_pp']:+.2f} pp")
    pm = gaps["pooled_6model_mean"]
    print(f"  {'POOLED 6-MODEL MEAN':32s}: Arm4={pm['arm4']:.4f}, Arm1d={pm['arm1d']:.4f}, gap={pm['gap_pp']:+.2f} pp (range {pm['min_gap_pp']:+.2f} to {pm['max_gap_pp']:+.2f} pp)")


if __name__ == "__main__":
    main()
