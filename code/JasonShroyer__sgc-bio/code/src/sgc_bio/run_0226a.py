"""Directive 0226a: Frozen CellGemma A_prior + Leakage-Free Norman CRISPRa Baselines & Distributional Audit.

Outputs saved under results/0226a_norman_baseline/:
  - cellgemma_aprior_cache.jsonl  (raw Stage-1 +GENE/-GENE rank lists, incremental resume)
  - cellgemma_aprior_cache.npz    (all 236 perturbations' true/pred deltas, splits, gene names for 0226b)
  - summary.json                  (telemetry, leakage-free scoreboard, SVD spectrum, bimodality/EMD audit)
  - summary.csv                   (scoreboard CSV)
  - norman_epistasis_and_bimodality.png (4-panel diagnostic figure)
"""

from __future__ import annotations

import csv
import json
import time
from pathlib import Path

import anndata as ad
import numpy as np

from sgc_bio.cellgemma_prior import (
    load_kg_sentences,
    load_norman_decoder,
    reconstruct_expression,
    run_batched_cellgemma_cache,
)
from sgc_bio.eval_harness import (
    assert_zero_split_leakage,
    build_norman_splits,
    compute_additive_prediction,
    compute_train_mean_shift,
    evaluate_prediction_dict,
    parse_perturbation_genes,
)
from sgc_bio.paths import repo_root
from sgc_bio.truth_proxy import (
    compute_distributional_collapse_audit,
    compute_residual_svd_spectrum,
)

ROOT = repo_root()
OUT_DIR = ROOT / "results/0226a_norman_baseline"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def make_diagnostic_plot(
    scoreboard_rows: list[dict],
    svd_add: dict,
    svd_cg: dict,
    dist_audit: dict,
    silent_failures: list[dict],
) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(13, 9.5))

    # Panel 1: Pearson Delta across the 3 Norman combinatorial holdout splits
    ax = axes[0, 0]
    splits = ["both_genes_seen", "one_gene_seen", "both_genes_unseen"]
    x = np.arange(len(splits))
    w = 0.25
    for offset, method, col in ((-w, "mean_shift", "#777777"), (0.0, "additive", "#1f77b4"), (w, "cellgemma", "#2ca02c")):
        vals = [next(r["pearson_all"] for r in scoreboard_rows if r["split"] == sp and r["method"] == method) for sp in splits]
        ax.bar(x + offset, vals, width=w, label=method, color=col, alpha=0.88)
    ax.set_xticks(x)
    ax.set_xticklabels(["Both Seen", "One Seen", "Both Unseen"])
    ax.set_ylabel("Mean Pearson Delta (all 17k genes)")
    ax.set_title("Norman CRISPRa Leakage-Free Baselines")
    ax.set_ylim(0.0, 0.90)
    ax.legend(fontsize=8)
    ax.grid(axis="y", alpha=0.25)

    # Panel 2: Cumulative SVD Residual Energy (R_add vs R_CellGemma)
    ax = axes[0, 1]
    if svd_add.get("cum_energy"):
        ax.plot(range(1, len(svd_add["cum_energy"]) + 1), svd_add["cum_energy"], label=f"R_add (r80={svd_add['rank_80']}, r90={svd_add['rank_90']})", color="#1f77b4", linewidth=2.0)
    if svd_cg.get("cum_energy"):
        ax.plot(range(1, len(svd_cg["cum_energy"]) + 1), svd_cg["cum_energy"], label=f"R_CellGemma (r80={svd_cg['rank_80']}, r90={svd_cg['rank_90']})", color="#2ca02c", linewidth=2.0)
    ax.axhline(0.80, color="#ff7f0e", linestyle="--", linewidth=1.1, label="80% variance")
    ax.axhline(0.90, color="#d62728", linestyle=":", linewidth=1.1, label="90% variance")
    ax.set_xlabel("SVD Rank k")
    ax.set_ylabel("Cumulative Residual Variance")
    ax.set_title("Epistasis Residual Low-Rank Spectrum (Doubles)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    # Panel 3: Single-Cell 1D Wasserstein-1 / EMD vs Sarle Bimodality
    ax = axes[1, 0]
    pp = dist_audit.get("per_pert", [])
    if pp:
        xs_e = [r["mean_emd_vs_scalar_cg"] for r in pp]
        ys_b = [r["n_bimodal_de20"] for r in pp]
        cs = ["#d62728" if r["has_strong_bimodality"] else "#1f77b4" for r in pp]
        ax.scatter(xs_e, ys_b, c=cs, alpha=0.72, s=36)
        ax.axhline(3, color="#d62728", linestyle="--", linewidth=1.0, label="Strong bimodality (>=3/20 DE genes)")
    ax.set_xlabel("Mean 1D Wasserstein/EMD (True vs Scalar-Shifted CellGemma)")
    ax.set_ylabel("# Bimodal DE20 Genes (Sarle b > 5/9)")
    ax.set_title(f"Single-Cell Collapse ({dist_audit.get('pct_strong_bimodal_ge3_de20', 0):.1f}% strong bimodal)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    # Panel 4: Top-10 Highest-Error Silent Failure Targets for B1 Abstention
    ax = axes[1, 1]
    top_sf = silent_failures[:10]
    if top_sf:
        labels = [f"{r['perturbation']} ({r['split'][:4]})" for r in top_sf][::-1]
        rvals = [r["pearson_all"] for r in top_sf][::-1]
        ax.barh(labels, rvals, color="#d62728", alpha=0.82)
    ax.set_xlabel("CellGemma Pearson Delta (Lowest = Silent Failure)")
    ax.set_title("Top-10 CellGemma Failure Targets (B1 Abstention Candidates)")
    ax.grid(axis="x", alpha=0.25)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "norman_epistasis_and_bimodality.png", dpi=150)
    plt.close(fig)


def main() -> None:
    t0 = time.time()
    print("=== Directive 0226a: Norman CRISPRa + Frozen CellGemma A_prior ===", flush=True)

    # 1) Load official Norman decoder & KG sentences
    decoder, dec_mean_deltas = load_norman_decoder()
    kg_sentences = load_kg_sentences()

    # 2) Load full single-cell Norman AnnData (normalize_total(1e4) + log1p matched at r=0.9622, std_ratio=1.012)
    adata = ad.read_h5ad(ROOT / "data/NormanWeissman2019_filtered.h5ad")
    adata_g2i = {str(g).upper(): i for i, g in enumerate(adata.var_names)}
    gene_names = [g for g in dec_mean_deltas.keys() if g in adata_g2i]
    sub_idx = [adata_g2i[g] for g in gene_names]

    X = adata.X[:, sub_idx]
    if hasattr(X, "toarray"):
        X = X.toarray()
    X = np.asarray(X, dtype=np.float32)
    row_sums = np.maximum(X.sum(axis=1, keepdims=True), 1.0)
    X_norm = np.log1p(X / row_sums * 1e4).astype(np.float32)
    pert_labels = adata.obs["perturbation"].astype(str).values

    ctrl_expr = X_norm[pert_labels == "control"].mean(axis=0).astype(np.float32)
    dec_mean_vec = np.array([dec_mean_deltas[g] for g in gene_names], dtype=np.float32)
    # Official CellGemma Stage-1/2 baseline uses decoder's mean_delta_global
    cg_baseline = np.maximum(0.0, ctrl_expr + dec_mean_vec).astype(np.float32)

    all_perts = sorted([str(p) for p in np.unique(pert_labels) if str(p) != "control"])
    true_exprs: dict[str, np.ndarray] = {}
    true_deltas: dict[str, np.ndarray] = {}
    pert_cell_counts: dict[str, int] = {}
    for p in all_perts:
        mask = pert_labels == p
        pert_cell_counts[p] = int(mask.sum())
        mu = X_norm[mask].mean(axis=0).astype(np.float32)
        true_exprs[p] = mu
        true_deltas[p] = (mu - ctrl_expr).astype(np.float32)

    # 3) Strict leakage-free perturbation splits
    splits = build_norman_splits(all_perts, seed=42, unseen_gene_frac=0.25, seen_double_test_frac=0.50)
    assert_zero_split_leakage(splits)
    print("SPLITS:", {k: len(v) for k, v in splits.items()}, flush=True)

    # 4) Run & cache frozen CellGemma A_prior for ALL 236 Norman perturbations (reusable in 0226b!)
    cache_jsonl = OUT_DIR / "cellgemma_aprior_cache.jsonl"
    cg_records, telemetry = run_batched_cellgemma_cache(
        pert_names=all_perts,
        gene_names=gene_names,
        ctrl_expr=ctrl_expr,
        baseline=cg_baseline,
        decoder=decoder,
        kg_sentences=kg_sentences,
        cache_jsonl=cache_jsonl,
        batch_size=12,
        max_new_tokens=2048,
        temperature=0.7,
        seed=42,
        prefix="Gene activation:",
    )

    cg_pred_exprs: dict[str, np.ndarray] = {}
    cg_pred_deltas: dict[str, np.ndarray] = {}
    for p in all_perts:
        pe, pd, _, _ = reconstruct_expression(cg_records[p]["response_text"], gene_names, ctrl_expr, cg_baseline, decoder)
        cg_pred_exprs[p] = pe
        cg_pred_deltas[p] = pd

    # 5) Leakage-free baselines (mean_shift & additive use STRICTLY train split ONLY!)
    train_mean_delta = compute_train_mean_shift(true_deltas, splits["train"])
    train_single_deltas = {
        parse_perturbation_genes(p)[0]: true_deltas[p]
        for p in splits["train"]
        if len(parse_perturbation_genes(p)) == 1
    }
    ms_preds = {p: train_mean_delta for p in all_perts}
    add_preds = {p: compute_additive_prediction(p, train_single_deltas, train_mean_delta) for p in all_perts}

    eval_splits = ["both_genes_seen", "one_gene_seen", "both_genes_unseen"]
    scoreboard_rows = []
    per_pert_cg_eval = []
    for sp in eval_splits:
        perts_sp = splits[sp]
        for mname, pdict in (("mean_shift", ms_preds), ("additive", add_preds), ("cellgemma", cg_pred_deltas)):
            ev = evaluate_prediction_dict(perts_sp, pdict, true_deltas, de_k=20)
            scoreboard_rows.append({
                "split": sp,
                "method": mname,
                "n": ev["n"],
                "pearson_all": ev["pearson_all"],
                "pearson_all_se": ev.get("pearson_all_se"),
                "pearson_de20": ev["pearson_de20"],
                "mse_all": ev["mse_all"],
                "mse_de20": ev["mse_de20"],
                "dir_acc_de20": ev["dir_acc_de20"],
            })
            if mname == "cellgemma":
                for row in ev["per_pert"]:
                    per_pert_cg_eval.append({**row, "split": sp, "ms_pearson_all": evaluate_prediction_dict([row["perturbation"]], ms_preds, true_deltas)["pearson_all"]})

    # 6) Step 3a: Epistasis Residual SVD-Rank Spectrum
    # Collect all double perturbations (and test-split doubles) where both singles exist in dataset
    all_single_deltas = {
        parse_perturbation_genes(p)[0]: true_deltas[p]
        for p in all_perts
        if len(parse_perturbation_genes(p)) == 1
    }
    doubles_with_singles = [
        p for p in all_perts
        if len(parse_perturbation_genes(p)) == 2 and all(g in all_single_deltas for g in parse_perturbation_genes(p))
    ]
    R_add_mat = np.stack(
        [true_deltas[p] - (all_single_deltas[parse_perturbation_genes(p)[0]] + all_single_deltas[parse_perturbation_genes(p)[1]]) for p in doubles_with_singles],
        axis=0,
    )
    all_doubles = [p for p in all_perts if len(parse_perturbation_genes(p)) >= 2]
    R_cg_all_doubles = np.stack([true_deltas[p] - cg_pred_deltas[p] for p in all_doubles], axis=0)
    test_doubles = splits["both_genes_seen"] + splits["one_gene_seen"] + splits["both_genes_unseen"]
    R_cg_test_doubles = np.stack([true_deltas[p] - cg_pred_deltas[p] for p in test_doubles], axis=0)

    svd_add = compute_residual_svd_spectrum(R_add_mat)
    svd_cg_all = compute_residual_svd_spectrum(R_cg_all_doubles)
    svd_cg_test = compute_residual_svd_spectrum(R_cg_test_doubles)

    # Top non-additive synergistic/epistatic gene pairs where CellGemma drops sharply
    epistasis_ranking = []
    for p in doubles_with_singles:
        g1, g2 = parse_perturbation_genes(p)
        epi_vec = true_deltas[p] - (all_single_deltas[g1] + all_single_deltas[g2])
        cg_err = float(np.linalg.norm(true_deltas[p] - cg_pred_deltas[p]))
        epi_norm = float(np.linalg.norm(epi_vec))
        sp_tag = next((k for k, v in splits.items() if p in v), "other")
        epistasis_ranking.append({
            "perturbation": p,
            "split": sp_tag,
            "epistasis_l2": round(epi_norm, 4),
            "cg_residual_l2": round(cg_err, 4),
            "cg_pearson_all": evaluate_prediction_dict([p], cg_pred_deltas, true_deltas)["pearson_all"],
        })
    epistasis_ranking.sort(key=lambda r: (-r["epistasis_l2"], r["cg_pearson_all"]))

    # Top silent failures on held-out test splits (B1 abstention targets)
    silent_failures = sorted(per_pert_cg_eval, key=lambda r: (r["pearson_all"], -r["mse_de20"]))

    # 7) Step 3b: Single-Cell Distributional Collapse Audit (Wasserstein-1 / EMD + Sarle Bimodality)
    print("Running Single-Cell Wasserstein/EMD & Bimodality Audit across all 236 perturbations...", flush=True)
    dist_audit_all = compute_distributional_collapse_audit(
        X_norm=X_norm,
        pert_labels=pert_labels,
        target_perts=all_perts,
        true_deltas=true_deltas,
        pred_deltas=cg_pred_deltas,
        gene_names=gene_names,
        de_k=20,
    )
    dist_audit_test = compute_distributional_collapse_audit(
        X_norm=X_norm,
        pert_labels=pert_labels,
        target_perts=test_doubles,
        true_deltas=true_deltas,
        pred_deltas=cg_pred_deltas,
        gene_names=gene_names,
        de_k=20,
    )

    # 8) Save complete NPZ cache for 0226b (zero repeated LLM inference in 0226b!)
    pert_to_split = {p: sp for sp, plist in splits.items() for p in plist}
    np.savez_compressed(
        OUT_DIR / "cellgemma_aprior_cache.npz",
        pert_names=np.array(all_perts),
        pert_splits=np.array([pert_to_split[p] for p in all_perts]),
        pert_cell_counts=np.array([pert_cell_counts[p] for p in all_perts], dtype=np.int32),
        gene_names=np.array(gene_names),
        ctrl_expr=ctrl_expr,
        dec_mean_delta=dec_mean_vec,
        train_mean_delta=train_mean_delta,
        true_exprs=np.stack([true_exprs[p] for p in all_perts], axis=0),
        true_deltas=np.stack([true_deltas[p] for p in all_perts], axis=0),
        cg_pred_exprs=np.stack([cg_pred_exprs[p] for p in all_perts], axis=0),
        cg_pred_deltas=np.stack([cg_pred_deltas[p] for p in all_perts], axis=0),
        add_pred_deltas=np.stack([add_preds[p] for p in all_perts], axis=0),
    )

    # 9) Save summary.json, summary.csv, and diagnostic figure
    summary = {
        "directive": "0226a",
        "model": "google/cellgemma-e4b",
        "decoder": "decoders/norman",
        "dataset": "NormanWeissman2019_filtered.h5ad",
        "n_cells": int(X_norm.shape[0]),
        "n_shared_genes": len(gene_names),
        "n_perturbations": len(all_perts),
        "splits_counts": {k: len(v) for k, v in splits.items()},
        "telemetry": telemetry,
        "total_wall_s": round(time.time() - t0, 2),
        "scoreboard": scoreboard_rows,
        "epistasis_svd": {
            "R_add_all_doubles_with_singles": svd_add,
            "R_CellGemma_all_doubles": svd_cg_all,
            "R_CellGemma_test_doubles": svd_cg_test,
            "top10_non_additive_pairs": epistasis_ranking[:10],
        },
        "distributional_collapse": {
            "all_236_perts": {k: v for k, v in dist_audit_all.items() if k != "per_pert"},
            "test_doubles": {k: v for k, v in dist_audit_test.items() if k != "per_pert"},
        },
        "top10_silent_failures_b1_targets": silent_failures[:10],
    }
    (OUT_DIR / "summary.json").write_text(json.dumps(summary, indent=2), encoding="ascii")

    with (OUT_DIR / "summary.csv").open("w", newline="", encoding="ascii") as f:
        w = csv.DictWriter(f, fieldnames=list(scoreboard_rows[0].keys()))
        w.writeheader()
        w.writerows(scoreboard_rows)

    make_diagnostic_plot(scoreboard_rows, svd_add, svd_cg_all, dist_audit_all, silent_failures)
    print("=== DONE 0226a SUMMARY ===", flush=True)
    print(json.dumps({k: v for k, v in summary.items() if k != "distributional_collapse"}, indent=2), flush=True)
    print("DIST_COLLAPSE:", json.dumps(summary["distributional_collapse"], indent=2), flush=True)


if __name__ == "__main__":
    main()
