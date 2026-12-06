#!/usr/bin/env python3
"""Step 4 (Local Mac): Run mandatory OOD baselines, score CellGemma Phase 1 & rank Phase 2 Pareto front."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

from cisprotect.config import load_config, resolve_path
from cisprotect.evaluation.baselines import evaluate_mean_shift_baseline, evaluate_ridge_baseline
from cisprotect.evaluation.metrics import evaluate_stage1_against_ground_truth
from cisprotect.evaluation.pareto import rank_dual_compartment_candidates
from cisprotect.prompts.cellgemma_prompt import parse_residual_genes


def load_jsonl(path: Path) -> pd.DataFrame:
    rows = [json.loads(line) for line in path.open("r", encoding="utf-8") if line.strip()]
    return pd.DataFrame(rows)


def plot_pareto_frontier(pareto_df: pd.DataFrame, out_png: Path) -> None:
    """Save publication-ready Dual-Compartment Pareto Frontier scatter plot."""
    if pareto_df.empty:
        return
    fig, ax = plt.subplots(figsize=(8, 6), dpi=200)
    safe = pareto_df["passes_oncology_safety"]
    pareto = pareto_df["is_pareto_optimal"]

    ax.scatter(
        pareto_df.loc[~safe, "composite_kidney_protection"],
        pareto_df.loc[~safe, "tumor_killing_retention"],
        color="#d95f02",
        alpha=0.55,
        label="Rejected (Tumor Antagonism)",
        s=36,
    )
    ax.scatter(
        pareto_df.loc[safe & ~pareto, "composite_kidney_protection"],
        pareto_df.loc[safe & ~pareto, "tumor_killing_retention"],
        color="#386cb0",
        alpha=0.70,
        label="Oncology-Safe Candidates",
        s=42,
    )
    ax.scatter(
        pareto_df.loc[pareto, "composite_kidney_protection"],
        pareto_df.loc[pareto, "tumor_killing_retention"],
        color="#1b9e77",
        edgecolor="black",
        linewidth=0.8,
        label="Pareto-Optimal Frontier",
        s=80,
        zorder=5,
    )
    for row in pareto_df.loc[pareto].head(10).itertuples(index=False):
        ax.annotate(
            row.candidate_drug,
            (row.composite_kidney_protection, row.tumor_killing_retention),
            xytext=(5, 4),
            textcoords="offset points",
            fontsize=8,
            fontweight="bold",
        )
    ax.axhline(0.0, color="gray", linestyle="--", linewidth=0.9)
    ax.axvline(0.0, color="gray", linestyle="--", linewidth=0.9)
    ax.set_xlabel("Composite Human Renal Protection Score (Kidney Compartment)")
    ax.set_ylabel("Tumor Cisplatin Killing Retention (Oncology Compartment)")
    ax.set_title("CisProtect Dual-Compartment Pareto Frontier (CellGemma Stage 1)")
    ax.legend(frameon=True, fontsize=8)
    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Evaluate OOD baselines, Phase 1 benchmark, and Phase 2 Pareto front.")
    parser.add_argument("--config", type=str, default=None)
    parser.add_argument("--phase1-preds", type=str, default=None, help="Path to phase1 predictions JSONL")
    parser.add_argument("--phase2-preds", type=str, default=None, help="Path to phase2 predictions JSONL")
    args = parser.parse_args()

    cfg = load_config(args.config)
    proc_dir = resolve_path(cfg, "data_processed")
    pred_dir = resolve_path(cfg, "predictions_dir")
    res_dir = resolve_path(cfg, "results_dir")

    # 1. Always compute mandatory baselines on GSE145085 empirical cisplatin ground truth
    deg_df = pd.read_csv(proc_dir / "gse145085_cisplatin_deg.csv")
    genes = deg_df["gene"].astype(str).tolist()
    true_deltas = dict(zip(genes, deg_df["delta_log1p"].astype(float)))

    baseline_rows = [
        evaluate_ridge_baseline(
            ctrl_expr=deg_df["ctrl_log1p"].to_numpy(),
            true_delta=deg_df["delta_log1p"].to_numpy(),
        )
    ]
    mean_deltas_path = proc_dir / "tahoe_mean_deltas.json"
    mean_deltas = json.loads(mean_deltas_path.read_text(encoding="utf-8")) if mean_deltas_path.exists() else None
    if mean_deltas:
        baseline_rows.append(evaluate_mean_shift_baseline(genes, mean_deltas, true_deltas))

    base_df = pd.DataFrame(baseline_rows)
    base_df.to_csv(res_dir / "phase1_mandatory_baselines.csv", index=False)
    print("=== Mandatory OOD Baselines on Human Cisplatin Organoids (GSE145085) ===")
    print(base_df.to_string(index=False))

    # 2. Score Phase 1 CellGemma predictions if available
    p1_path = Path(args.phase1_preds) if args.phase1_preds else (pred_dir / "phase1_ood_benchmark_preds.jsonl")
    if p1_path.exists():
        p1_df = load_jsonl(p1_path)
        eval_rows = []
        for row in p1_df.itertuples(index=False):
            up, down = parse_residual_genes(str(row.generated_text))
            raw_m = evaluate_stage1_against_ground_truth(up, down, true_deltas, mean_shift_deltas=None)
            deconf_m = evaluate_stage1_against_ground_truth(up, down, true_deltas, mean_shift_deltas=mean_deltas)
            eval_rows.append(
                {
                    "prompt_id": row.prompt_id,
                    "profile_id": row.profile_id,
                    "concentration_um": getattr(row, "concentration_um", None),
                    "raw_spearman_r": raw_m["spearman_r"],
                    "raw_dir_acc": raw_m["directional_accuracy"],
                    "deconf_spearman_r": deconf_m["spearman_r"],
                    "deconf_dir_acc": deconf_m["directional_accuracy"],
                    "top200_up_recall": raw_m["top_k_up_recall"],
                    "top200_down_recall": raw_m["top_k_down_recall"],
                }
            )
        p1_eval = pd.DataFrame(eval_rows)
        p1_eval.to_csv(res_dir / "phase1_cellgemma_ood_eval.csv", index=False)
        print("\n=== Phase 1 CellGemma Stage 1 OOD Benchmark Summary ===")
        print(p1_eval.mean(numeric_only=True).to_string())
    else:
        print(f"\n[Info] Phase 1 predictions not found yet at {p1_path}. Run Colab notebook first.")

    # 3. Rank Phase 2 Dual-Compartment Pareto candidates if available
    p2_path = Path(args.phase2_preds) if args.phase2_preds else (pred_dir / "phase2_dual_compartment_pilot_preds.jsonl")
    if p2_path.exists():
        p2_df = load_jsonl(p2_path)
        pareto_df = rank_dual_compartment_candidates(
            predictions_df=p2_df,
            signatures=cfg["signatures"],
            pareto_weights=cfg["pareto_weights"],
        )
        pareto_df.to_csv(res_dir / "phase2_pareto_rankings.csv", index=False)
        plot_pareto_frontier(pareto_df, res_dir / "pareto_frontier.png")
        print("\n=== Top 15 Dual-Compartment Pareto Candidates ===")
        print(pareto_df.head(15).to_string(index=False))
    else:
        print(f"[Info] Phase 2 predictions not found yet at {p2_path}. Run Colab notebook first.")


if __name__ == "__main__":
    main()
