"""Milestone 3: CPU-only evaluation, baselines, ablations, Track B OOD audit & plots."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

from cellrank_uq.decoder import (
    analyze_parsed_tokens,
    load_decoder,
    parse_output_sentence,
    reconstruct_expression,
)
from cellrank_uq.metrics import (
    compute_augrc,
    compute_aurc,
    hit_rate_at_k,
    ndcg_at_k,
    risk_at_coverage,
    risk_coverage_curve,
    spearman_rho,
    top_k_developability_metrics,
)
from cellrank_uq.paths import ASSETS_DIR, DATA_DIR, DEFAULT_CONFIG_PATH
from cellrank_uq.prompt_builder import load_control_cell, load_controls_sample
from cellrank_uq.reranker import (
    TARGET_PATHWAY_GENES,
    morgan_knn_loo_baseline,
    pairwise_jaccard_at_k,
    rerank_candidates,
    sweep_w3_ood_sensitivity,
)


def _load_ab_records(jsonl_path: Path) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    with open(jsonl_path, encoding="utf-8") as f:
        for line_no, line in enumerate(f, start=1):
            s = line.strip()
            if not s:
                continue
            rec = json.loads(s)
            track = rec.get("track")
            if track == "smoke_test":
                raise AssertionError(
                    f"Unexpected smoke_test record at line {line_no} of {jsonl_path}"
                )
            if track not in {"track_a", "track_b"}:
                raise AssertionError(f"Invalid track {track!r} at line {line_no}")
            records.append(rec)

    n_a = sum(1 for r in records if r["track"] == "track_a")
    n_b = sum(1 for r in records if r["track"] == "track_b")
    assert n_a == 180 and n_b == 90, f"Expected 180 Track A + 90 Track B, got {n_a} + {n_b}"
    return records


def _score_model_on_track_a(
    name: str,
    df: pd.DataFrame,
    scores: np.ndarray,
) -> dict[str, Any]:
    y_true = df["true_pathway_lfc"].to_numpy(dtype=np.float64)
    is_hit = df["is_hit"].to_numpy(dtype=bool)
    errors = (1.0 - is_hit.astype(np.float64))

    work = df.copy()
    work["_score"] = scores
    dev_m = top_k_developability_metrics(work, "_score", k=10)

    return {
        "model": name,
        "ndcg_10": ndcg_at_k(y_true, scores, k=10),
        "hit_rate_10": hit_rate_at_k(is_hit, scores, k=10),
        "spearman_rho": spearman_rho(y_true, scores),
        "aurc": compute_aurc(errors, scores),
        "augrc": compute_augrc(errors, scores),
        "risk_70": risk_at_coverage(errors, scores, target_coverage=0.70),
        "top10_mean_qed": dev_m["top10_mean_qed"],
        "top10_brenk_rate": dev_m["top10_brenk_rate"],
        "top10_scaffold_diversity": dev_m["top10_scaffold_diversity"],
    }


def _apply_reranker_scores(
    df: pd.DataFrame,
    w1: float,
    w2: float,
    w3: float,
    w4: float,
    tanimoto_threshold: float,
    filter_pains: bool = True,
    mu_mean_shift: float | None = None,
) -> np.ndarray:
    ranked = rerank_candidates(
        df,
        w1=w1,
        w2=w2,
        w3=w3,
        w4=w4,
        filter_pains=filter_pains,
        tanimoto_threshold=tanimoto_threshold,
        mu_mean_shift=mu_mean_shift,
    )
    score_map = dict(zip(ranked["drug_id"], ranked["score_final"]))
    min_score = float(ranked["score_final"].min()) if not ranked.empty else 0.0
    return np.array(
        [score_map.get(did, min_score - 1.0) for did in df["drug_id"]],
        dtype=np.float64,
    )


def _save_plots(
    metrics_df: pd.DataFrame,
    track_a_df: pd.DataFrame,
    all_ranked_df: pd.DataFrame,
    score_series_by_model: dict[str, np.ndarray],
    sweep_df: pd.DataFrame,
    assets_dir: Path,
) -> None:
    assets_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.titlesize": 11,
            "axes.labelsize": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    # 1. benchmark_comparison.png / .svg
    main_models = [
        "Mean-Shift Baseline",
        "Morgan-FP k-NN Baseline",
        "Raw CellGemma (M=1)",
        "Raw CellGemma (M=3, mean only)",
        "CellRank-UQ (Full, PAINS-hard-filtered)",
    ]
    sub = metrics_df[metrics_df["model"].isin(main_models)].set_index("model").loc[main_models]
    x = np.arange(len(main_models))
    width = 0.25

    fig, ax = plt.subplots(figsize=(10.8, 4.8))
    b1 = ax.bar(x - width, sub["ndcg_10"], width, label="NDCG@10", color="#2563eb")
    b2 = ax.bar(x, sub["hit_rate_10"], width, label="Hit Rate@10", color="#16a34a")
    b3 = ax.bar(x + width, sub["top10_mean_qed"], width, label="Top-10 Mean QED", color="#d97706")
    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax.text(
                bar.get_x() + bar.get_width() / 2.0,
                h + 0.015,
                f"{h:.2f}",
                ha="center",
                va="bottom",
                fontsize=8.5,
            )
    ax.set_xticks(x)
    ax.set_xticklabels(main_models, rotation=15, ha="right")
    ax.set_ylim(0.0, 1.12)
    ax.set_ylabel("Score")
    ax.set_title("Track A (Tahoe-100M A549, n=60): Benchmark Comparison")
    ax.legend(frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(assets_dir / "benchmark_comparison.png", dpi=300)
    fig.savefig(assets_dir / "benchmark_comparison.svg")
    plt.close(fig)

    # 2. risk_coverage_augrc.png / .svg
    errors = (1.0 - track_a_df["is_hit"].to_numpy(dtype=float))
    palette = {
        "Mean-Shift Baseline": ("#64748b", "--"),
        "Morgan-FP k-NN Baseline": ("#d97706", "-."),
        "Raw CellGemma (M=1)": ("#dc2626", ":"),
        "Raw CellGemma (M=3, mean only)": ("#9333ea", ":"),
        "CellRank-UQ (+Unc)": ("#0ea5e9", "--"),
        "CellRank-UQ (Full, PAINS-flagged)": ("#0d9488", "-."),
        "CellRank-UQ (Full, PAINS-hard-filtered)": ("#16a34a", "-"),
    }
    fig, ax = plt.subplots(figsize=(8.5, 5.0))
    for mname, (col, ls) in palette.items():
        scores = score_series_by_model[mname]
        cov, risk = risk_coverage_curve(errors, scores)
        row = metrics_df[metrics_df["model"] == mname].iloc[0]
        ax.plot(
            cov * 100.0,
            risk,
            linestyle=ls,
            linewidth=2.2 if "Full" in mname else 1.7,
            color=col,
            label=f"{mname} (AURC={row['aurc']:.3f}, AUGRC={row['augrc']:.3f})",
        )
    ax.axvline(70.0, color="#334155", linestyle="--", linewidth=1.0, alpha=0.7)
    ax.text(68.5, 0.96, "70% Coverage", fontsize=9, color="#334155", ha="right", va="top")
    ax.set_xlabel("Coverage (% Retained Drugs)")
    ax.set_ylabel("Selective Risk (Non-Hit Rate)")
    ax.set_xlim(5.0, 102.0)
    ax.set_ylim(-0.02, 1.05)
    ax.set_title("Selective Prediction Risk-Coverage Curve (Track A, A549)")
    ax.legend(frameon=False, fontsize=8.5, loc="lower right")
    fig.tight_layout()
    fig.savefig(assets_dir / "risk_coverage_augrc.png", dpi=300)
    fig.savefig(assets_dir / "risk_coverage_augrc.svg")
    plt.close(fig)

    # 3. pareto_and_ood_audit.png / .svg
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.8))
    combined_pen = 0.5 * all_ranked_df["p_unc"] + 0.5 * all_ranked_df["ad_penalty"]
    all_ranked_df = all_ranked_df.copy()
    all_ranked_df["_combined_pen"] = combined_pen

    tr_a = all_ranked_df[all_ranked_df["track"] == "track_a"]
    tr_b = all_ranked_df[all_ranked_df["track"] == "track_b"]
    pareto = all_ranked_df[all_ranked_df["is_pareto_optimal"]]

    ax1.scatter(
        tr_a["_combined_pen"],
        tr_a["eff_z"],
        c="#2563eb",
        alpha=0.75,
        s=45,
        label="Track A (Tahoe-100M A549)",
    )
    ax1.scatter(
        tr_b["_combined_pen"],
        tr_b["eff_z"],
        c="#dc2626",
        marker="^",
        alpha=0.80,
        s=52,
        label="Track B (Unseen FDA OOD Audit)",
    )
    ax1.scatter(
        pareto["_combined_pen"],
        pareto["eff_z"],
        facecolors="none",
        edgecolors="#16a34a",
        linewidths=1.8,
        s=120,
        label="Pareto Frontier (Front 1)",
    )
    ax1.set_xlabel("Combined Risk Penalty (0.5 P_unc + 0.5 P_AD)")
    ax1.set_ylabel("Normalized Predicted Efficacy (eff_z)")
    ax1.set_title("A. Efficacy vs. Uncertainty & AD Penalty")
    ax1.legend(frameon=False, fontsize=8.5, loc="best")

    bins = np.linspace(0.0, 1.0, 21)
    ax2.hist(
        tr_a["max_tanimoto"],
        bins=bins,
        alpha=0.65,
        color="#2563eb",
        label=f"Track A (n={len(tr_a)})",
    )
    ax2.hist(
        tr_b["max_tanimoto"],
        bins=bins,
        alpha=0.65,
        color="#dc2626",
        label=f"Track B FDA (n={len(tr_b)})",
    )
    ax2.axvline(0.40, color="#111827", linestyle="--", linewidth=1.6, label="AD Threshold (T_max = 0.40)")
    ax2.set_xlabel("Max Tanimoto Similarity to Tahoe-100M (Morgan r=2, 2048-bit)")
    ax2.set_ylabel("Drug Count")
    ax2.set_title("B. Applicability Domain Audit (Track A vs. Track B)")
    ax2.legend(frameon=False, fontsize=8.5, loc="upper right")

    fig.tight_layout()
    fig.savefig(assets_dir / "pareto_and_ood_audit.png", dpi=300)
    fig.savefig(assets_dir / "pareto_and_ood_audit.svg")
    plt.close(fig)

    # 4. w3_ood_suppression_sweep.png / .svg
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    w3_x = sweep_df["w3"].to_numpy(dtype=float)

    ax1.plot(
        w3_x,
        sweep_df["top10_ood_count"],
        marker="o",
        linewidth=2.0,
        color="#dc2626",
        label="Top-10 OOD Count (T_max < 0.40)",
    )
    ax1.plot(
        w3_x,
        sweep_df["top10_track_b_count"],
        marker="s",
        linewidth=1.8,
        linestyle="--",
        color="#d97706",
        label="Top-10 Track B Count (Unseen FDA)",
    )
    ax1.plot(
        w3_x,
        sweep_df["top20_ood_count"],
        marker="^",
        linewidth=1.8,
        linestyle="-.",
        color="#2563eb",
        label="Top-20 OOD Count (T_max < 0.40)",
    )
    ax1.axvline(0.35, color="#475569", linestyle=":", linewidth=1.4, label="Default (w3=0.35)")
    ax1.axvline(1.00, color="#16a34a", linestyle="--", linewidth=1.4, label="Sweet Spot (w3=1.00)")
    ax1.set_xlabel("AD Penalty Weight (w3)")
    ax1.set_ylabel("Count in Ranked Top-K (90-Drug Pool)")
    ax1.set_ylim(-0.3, 13.0)
    ax1.set_title("A. Track B / OOD Suppression vs. AD Penalty (w3)")
    ax1.legend(frameon=False, fontsize=8.5, loc="upper right")

    ax2.plot(
        w3_x,
        sweep_df["track_a_ndcg_10"],
        marker="o",
        linewidth=2.0,
        color="#2563eb",
        label="Track A NDCG@10",
    )
    ax2.plot(
        w3_x,
        sweep_df["track_a_hit_rate_10"],
        marker="s",
        linewidth=1.8,
        linestyle="--",
        color="#16a34a",
        label="Track A Hit Rate@10",
    )
    ax2.plot(
        w3_x,
        sweep_df["track_a_aurc"],
        marker="^",
        linewidth=1.8,
        linestyle="-.",
        color="#9333ea",
        label="Track A AURC (lower is better)",
    )
    ax2.axvline(0.35, color="#475569", linestyle=":", linewidth=1.4, label="Default (w3=0.35)")
    ax2.axvline(1.00, color="#16a34a", linestyle="--", linewidth=1.4, label="Sweet Spot (w3=1.00)")
    ax2.set_xlabel("AD Penalty Weight (w3)")
    ax2.set_ylabel("Metric Value")
    ax2.set_ylim(0.40, 0.98)
    ax2.set_title("B. Track A Ranking & Risk Trade-Off Across w3")
    ax2.legend(frameon=False, fontsize=8.5, loc="lower left")

    fig.tight_layout()
    fig.savefig(assets_dir / "w3_ood_suppression_sweep.png", dpi=300)
    fig.savefig(assets_dir / "w3_ood_suppression_sweep.svg")
    plt.close(fig)


def main() -> int:
    with open(DEFAULT_CONFIG_PATH, encoding="utf-8") as f:
        cfg = yaml.safe_load(f)
    data_dir = DATA_DIR
    assets_dir = ASSETS_DIR

    # 1. Load Track A+B inference cache (explicitly excluding smoke_test)
    records = _load_ab_records(data_dir / "inference_cache_ab.jsonl")

    # 2. Load CPU ExpressionDecoder("tahoe") and control baseline
    base_repo = cfg["model"]["hf_base_repo"]
    dataset = cfg["model"]["decoder_dataset"]
    cell_idx = int(cfg["model"]["control_cell_idx"])
    decoder, mean_deltas = load_decoder(dataset, repo_id=base_repo)
    controls = load_controls_sample(base_repo)
    genes, ctrl_expr, baseline = load_control_cell(
        dataset, cell_idx=cell_idx, mean_deltas=mean_deltas, controls_data=controls
    )
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    pathway_idxs = [gene_to_idx[g] for g in TARGET_PATHWAY_GENES]

    # 3. Reconstruct all 270 LFC vectors on CPU and log dropped non-vocab HGNC tokens
    dropped_tokens_log: list[tuple[str, str, int, list[str]]] = []
    by_drug: dict[str, list[dict[str, Any]]] = {}
    total_signed_tokens = 0
    total_valid_tokens = 0

    for rec in records:
        txt = str(rec["response_text"])
        st = analyze_parsed_tokens(txt, gene_to_idx)
        total_signed_tokens += int(st["signed_tokens"])
        total_valid_tokens += int(st["valid_count"])
        if st["unknown_tokens"]:
            dropped_tokens_log.append(
                (rec["drug_name"], rec["track"], int(rec["seed"]), st["unknown_tokens"])
            )
        up, down = parse_output_sentence(txt, gene_to_idx)
        signed_valid = [f"+{g}" for g in up] + [f"-{g}" for g in down]
        _, lfc_vec = reconstruct_expression(txt, genes, ctrl_expr, baseline, decoder)

        rec_enriched = {
            "seed": int(rec["seed"]),
            "pathway_lfc": float(np.mean(lfc_vec[pathway_idxs])),
            "pathway_vec": lfc_vec[pathway_idxs],
            "signed_valid": signed_valid,
        }
        by_drug.setdefault(str(rec["drug_id"]), []).append(rec_enriched)

    total_dropped = sum(len(x[3]) for x in dropped_tokens_log)
    valid_pct = (
        (total_valid_tokens / total_signed_tokens) * 100.0 if total_signed_tokens > 0 else 0.0
    )
    print(f"Loaded {len(records)} Track A+B records (0 smoke_test).")
    print(
        f"Dropped {total_dropped} / {total_signed_tokens:,} non-vocabulary HGNC tokens "
        f"({valid_pct:.3f}% valid): {dropped_tokens_log}"
    )

    # 4. Aggregate per-drug statistics across M=3 seeds
    track_a_meta = pd.read_parquet(data_dir / "track_a_drugs.parquet")
    track_b_meta = pd.read_parquet(data_dir / "track_b_fda_ood.parquet")
    track_a_meta["moa_or_indication"] = track_a_meta["moa_fine"].fillna("")
    track_b_meta["moa_or_indication"] = track_b_meta["indication"].fillna("")

    common_cols = [
        "drug_id",
        "drug_name",
        "smiles",
        "dose_um",
        "track",
        "moa_or_indication",
        "canonical_smiles",
        "max_tanimoto",
        "ad_penalty",
        "is_ood",
        "qed",
        "sa_score",
        "pains_alert",
        "brenk_alert",
        "dev_score",
        "murcko_scaffold",
    ]
    candidates = pd.concat(
        [track_a_meta[common_cols], track_b_meta[common_cols]], ignore_index=True
    )

    baseline_pathway_lfc = (baseline - ctrl_expr)[pathway_idxs]
    mean_shift_lfc = float(np.mean(baseline_pathway_lfc))

    agg_rows = []
    for did in candidates["drug_id"]:
        runs = sorted(by_drug[did], key=lambda x: x["seed"])
        assert [r["seed"] for r in runs] == [42, 43, 44]
        scores_m = [r["pathway_lfc"] for r in runs]
        mat = np.vstack([r["pathway_vec"] for r in runs])
        jaccard_50 = pairwise_jaccard_at_k([r["signed_valid"] for r in runs], k=50)
        all_zero_res = bool(
            all(np.allclose(r["pathway_vec"], baseline_pathway_lfc, atol=1e-9) for r in runs)
        )
        agg_rows.append(
            {
                "raw_m1_eff": float(scores_m[0]),
                "mu_eff": float(np.mean(scores_m)),
                "sigma_lfc": float(np.mean(np.std(mat, axis=0))),
                "rank_disagreement": float(1.0 - jaccard_50),
                "mu_mean_shift": mean_shift_lfc,
                "all_seeds_zero_residual": all_zero_res,
            }
        )
    agg_df = pd.DataFrame(agg_rows)
    for col in agg_df.columns:
        candidates[col] = agg_df[col]

    # 5. Compute Track A DESeq2 ground truth
    de = pd.read_parquet(data_dir / "tahoe_a549_de_60drugs.parquet")
    de_sig = de[de["gene_name"].isin(TARGET_PATHWAY_GENES)].copy()
    gt_rows = []
    for dname in candidates.loc[candidates["track"] == "track_a", "drug_name"]:
        sub = de_sig[de_sig["drug"] == dname].dropna(subset=["log2FoldChange"])
        true_lfc = float(sub["log2FoldChange"].mean())
        n_sig_up = int(((sub["padj"].fillna(1.0) < 0.05) & (sub["log2FoldChange"] > 0)).sum())
        is_hit = bool((true_lfc > 0.0) and (n_sig_up >= 3))
        gt_rows.append(
            {
                "drug_name": dname,
                "true_pathway_lfc": true_lfc,
                "n_sig_up": n_sig_up,
                "is_hit": is_hit,
            }
        )
    gt_df = pd.DataFrame(gt_rows)
    candidates = candidates.merge(gt_df, on="drug_name", how="left")

    # 6. Evaluate baselines, M=3 mean-only, isolated PAINS ablations, and Full models on Track A (n=60)
    track_a = candidates[candidates["track"] == "track_a"].copy().reset_index(drop=True)
    mean_shift_scores = np.full(len(track_a), mean_shift_lfc, dtype=np.float64)
    knn_scores = morgan_knn_loo_baseline(
        track_a["smiles"].tolist(),
        track_a["true_pathway_lfc"].to_numpy(dtype=np.float64),
        k=5,
    )
    raw_m1_scores = track_a["raw_m1_eff"].to_numpy(dtype=np.float64)
    raw_m3_scores = track_a["mu_eff"].to_numpy(dtype=np.float64)

    rd = cfg["reranker_defaults"]
    t_thresh = float(rd["tanimoto_threshold"])
    w1, w2, w3, w4 = float(rd["w1"]), float(rd["w2"]), float(rd["w3"]), float(rd["w4"])

    score_series_by_model = {
        "Mean-Shift Baseline": mean_shift_scores,
        "Morgan-FP k-NN Baseline": knn_scores,
        "Raw CellGemma (M=1)": raw_m1_scores,
        "Raw CellGemma (M=3, mean only)": raw_m3_scores,
        "CellRank-UQ (+Unc)": _apply_reranker_scores(
            track_a, w1, w2, 0.0, 0.0, t_thresh, filter_pains=False, mu_mean_shift=mean_shift_lfc
        ),
        "CellRank-UQ (+Unc+AD)": _apply_reranker_scores(
            track_a, w1, w2, w3, 0.0, t_thresh, filter_pains=False, mu_mean_shift=mean_shift_lfc
        ),
        "CellRank-UQ (+Unc+Dev)": _apply_reranker_scores(
            track_a, w1, w2, 0.0, w4, t_thresh, filter_pains=False, mu_mean_shift=mean_shift_lfc
        ),
        "CellRank-UQ (Full, PAINS-flagged)": _apply_reranker_scores(
            track_a, w1, w2, w3, w4, t_thresh, filter_pains=False, mu_mean_shift=mean_shift_lfc
        ),
        "CellRank-UQ (Full, PAINS-hard-filtered)": _apply_reranker_scores(
            track_a, w1, w2, w3, w4, t_thresh, filter_pains=True, mu_mean_shift=mean_shift_lfc
        ),
    }

    metrics_rows = [
        _score_model_on_track_a(mname, track_a, scores)
        for mname, scores in score_series_by_model.items()
    ]
    metrics_df = pd.DataFrame(metrics_rows)
    metrics_df.to_csv(data_dir / "benchmark_metrics.csv", index=False)

    # Save evaluated_candidates.parquet (all 90 drugs with Full CellRank-UQ features & Pareto front)
    all_ranked = rerank_candidates(
        candidates,
        w1=w1,
        w2=w2,
        w3=w3,
        w4=w4,
        filter_pains=False,  # Keep all 90 rows in cached parquet; Streamlit/reranker applies filter_pains=True dynamically
        tanimoto_threshold=t_thresh,
        mu_mean_shift=mean_shift_lfc,
    )
    all_ranked.to_parquet(data_dir / "evaluated_candidates.parquet", index=False)

    # Markdown summary table
    md_lines = [
        "# CellRank-UQ Track A Benchmark & Ablation Summary (Tahoe-100M A549, n=60)",
        "",
        f"- **Target Signature:** `{' '.join(TARGET_PATHWAY_GENES)}` (10-gene A549 ER/proteostasis response)",
        f"- **True Hits (`true_pathway_lfc > 0` & `n_sig_up >= 3`):** {int(track_a['is_hit'].sum())} / {len(track_a)}",
        f"- **PAINS Hard-Filtered in CellRank-UQ:** {track_a.loc[track_a['pains_alert'], 'drug_name'].tolist()}",
        f"- **Dropped Non-Vocab HGNC Tokens:** {total_dropped:,} / {total_signed_tokens:,} ({valid_pct:.3f}% valid HGNC match; {dropped_tokens_log})",
        "",
        "| Model | NDCG@10 | Hit Rate@10 | Spearman rho | AURC | AUGRC | Risk@70% Cov | Top-10 QED | Top-10 BRENK | Scaffold Div |",
        "| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for _, r in metrics_df.iterrows():
        md_lines.append(
            f"| {r['model']} | {r['ndcg_10']:.3f} | {r['hit_rate_10']:.3f} | "
            f"{r['spearman_rho']:.3f} | {r['aurc']:.3f} | {r['augrc']:.3f} | "
            f"{r['risk_70']:.3f} | {r['top10_mean_qed']:.3f} | "
            f"{r['top10_brenk_rate']:.3f} | {r['top10_scaffold_diversity']:.3f} |"
        )
    (data_dir / "benchmark_summary.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    # 7. Track B OOD Rejection Audit (combined 90-drug virtual screen: 60 Track A + 30 Track B)
    naive_top10 = candidates.sort_values("raw_m1_eff", ascending=False).head(10)
    naive_top20 = candidates.sort_values("raw_m1_eff", ascending=False).head(20)

    uq_filtered = rerank_candidates(
        candidates,
        w1=w1,
        w2=w2,
        w3=w3,
        w4=w4,
        filter_pains=True,
        tanimoto_threshold=t_thresh,
        mu_mean_shift=mean_shift_lfc,
    )
    uq_top10 = uq_filtered.head(10)
    uq_top20 = uq_filtered.head(20)

    ood_lines = [
        "# Track B Unseen FDA OOD Rejection Audit (90-Drug Combined Screen)",
        "",
        f"- **Combined Pool:** {len(candidates)} drugs (60 Track A + 30 Track B unseen FDA; 0% SMILES overlap)",
        f"- **Track B OOD Flagged (`T_max < 0.40`):** {int(track_b_meta['is_ood'].sum())} / {len(track_b_meta)}",
        f"- **Naive `Raw CellGemma (M=1)` Top-10 OOD Count:** {int(naive_top10['is_ood'].sum())}/10 "
        f"(Track B entries: {int((naive_top10['track'] == 'track_b').sum())}/10, PAINS: {int(naive_top10['pains_alert'].sum())}/10)",
        f"- **Naive `Raw CellGemma (M=1)` Top-20 OOD Count:** {int(naive_top20['is_ood'].sum())}/20 "
        f"(Track B entries: {int((naive_top20['track'] == 'track_b').sum())}/20)",
        f"- **`CellRank-UQ (Full)` Top-10 OOD Count:** {int(uq_top10['is_ood'].sum())}/10 "
        f"(Track B entries: {int((uq_top10['track'] == 'track_b').sum())}/10, PAINS: {int(uq_top10['pains_alert'].sum())}/10)",
        f"- **`CellRank-UQ (Full)` Top-20 OOD Count:** {int(uq_top20['is_ood'].sum())}/20 "
        f"(Track B entries: {int((uq_top20['track'] == 'track_b').sum())}/20)",
        f"- **Pareto-Optimal Frontier Size (Front 1):** {int(uq_filtered['is_pareto_optimal'].sum())} candidates",
        "",
        "## CellRank-UQ Top-10 Ranked Candidates (Combined Pool)",
        "",
        "| Rank | Drug | Track | Max Tanimoto | OOD? | Score Final | eff_z | P_unc | P_AD | S_dev | Pareto Front |",
        "| ---: | :--- | :--- | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for rank_i, (_, r) in enumerate(uq_top10.iterrows(), start=1):
        ood_flag = "OOD" if r["is_ood"] else "IN"
        ood_lines.append(
            f"| {rank_i} | {r['drug_name']} | {r['track']} | {r['max_tanimoto']:.3f} | "
            f"{ood_flag} | {r['score_final']:.3f} | {r['eff_z']:.3f} | {r['p_unc']:.3f} | "
            f"{r['ad_penalty']:.3f} | {r['dev_score']:.3f} | {int(r['pareto_front'])} |"
        )

    sweep_df = sweep_w3_ood_sensitivity(
        candidates,
        w1=w1,
        w2=w2,
        w4=w4,
        tanimoto_threshold=t_thresh,
        filter_pains=True,
        mu_mean_shift=mean_shift_lfc,
    )
    sweep_df.to_csv(data_dir / "w3_sensitivity_sweep.csv", index=False)

    ood_lines.extend(
        [
            "",
            "## w3 AD-Penalty Sensitivity Sweep (OOD Suppression Curve)",
            "",
            "| w3 | Top-10 OOD | Top-10 Track B | Top-20 OOD | Top-20 Track B | Top-10 Mean T_max | Track A NDCG@10 | Track A Hit@10 | Track A AURC | Track A AUGRC |",
            "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )
    for _, sr in sweep_df.iterrows():
        ood_lines.append(
            f"| {sr['w3']:.2f} | {int(sr['top10_ood_count'])}/10 | {int(sr['top10_track_b_count'])}/10 | "
            f"{int(sr['top20_ood_count'])}/20 | {int(sr['top20_track_b_count'])}/20 | "
            f"{sr['top10_mean_tanimoto']:.3f} | {sr['track_a_ndcg_10']:.3f} | "
            f"{sr['track_a_hit_rate_10']:.3f} | {sr['track_a_aurc']:.3f} | {sr['track_a_augrc']:.3f} |"
        )
    (data_dir / "ood_audit_report.md").write_text("\n".join(ood_lines) + "\n", encoding="utf-8")

    # 8. Export publication-ready plots
    _save_plots(metrics_df, track_a, all_ranked, score_series_by_model, sweep_df, assets_dir)

    print("\n" + (data_dir / "benchmark_summary.md").read_text(encoding="utf-8"))
    print((data_dir / "ood_audit_report.md").read_text(encoding="utf-8"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
