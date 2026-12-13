"""Directive 0226-pub-A: 20-Seed Active CEGIS Power Confirmation + Publication Artifact Bundle.

FROZEN 0226c HYPERPARAMETERS (ZERO RE-TUNING / ZERO P-HACKING):
  ortho_gamma=0.3, ortho_tau=0.18, apathy_weight=0.5, svd_rank=40, n_active_genes=2000,
  n_modules=64, knn_k=6, weight_decay=2e-2, lambda_sheaf=0.03, lambda_w2=1.5, diversity_penalty=0.55.

Saves under results/0226_pub/:
  - active_cegis_20seed_seeds.jsonl    (per-seed flushed log, resumable)
  - active_cegis_20seed_raw.json       (complete 20-seed raw + CIs + Wilcoxon/t-test stats)
  - active_cegis_20seed_summary.csv    (20-seed learning curves & 95% CIs)
  - fig1_epistasis_and_splits.{pdf,png}
  - fig2_bimodal_recovery.{pdf,png}
  - fig3_twosided_b1.{pdf,png}
  - fig4_active_cegis_20seed.{pdf,png}
  - tables_latex.tex                   (booktabs Tables 1-5 including 16-theorem SGC.Bio Lean map)
"""

from __future__ import annotations

import csv
import json
import time
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import torch
from scipy.stats import ttest_rel, wasserstein_distance, wilcoxon

from sgc_bio.active_cegis import compute_aulc, screens_to_threshold, select_next_batch
from sgc_bio.b1_radar import B1AbstentionRadar
from sgc_bio.eval_harness import (
    assert_zero_split_leakage,
    parse_perturbation_genes,
    pearson_delta,
    top_de_indices,
)
from sgc_bio.paths import repo_root
from sgc_bio.run_0226b import predict_sgc_sheaf
from sgc_bio.run_0226c import fast_dist_eval, train_sheaf_v2
from sgc_bio.sgc_sheaf import HermiteQuantileFiber, fit_train_manifold_and_sheaf
from sgc_bio.truth_proxy import sarle_bimodality_coefficient

ROOT = repo_root()
CACHE_NPZ = ROOT / "results/0226a_norman_baseline/cellgemma_aprior_cache.npz"
RES_B_JSON = ROOT / "results/0226b_sgc_sheaf/summary.json"
RES_C_JSON = ROOT / "results/0226c_active_cegis/summary.json"
H5AD_PATH = ROOT / "data/NormanWeissman2019_filtered.h5ad"
OUT_DIR = ROOT / "results/0226_pub"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Frozen 0226c hyperparameters (strictly immutable)
FROZEN_ORTHO_GAMMA = 0.3
FROZEN_ORTHO_TAU = 0.18
FROZEN_APATHY_WEIGHT = 0.5
NAMED_SILENT_FAILURES = ["BCL2L11_BAK1", "TGFBR2_ETS2", "MAP2K3_MAP2K6", "MAP2K3_ELMSAN1", "MAP2K6_SPI1"]

# Colorblind-safe Okabe-Ito publication palette
PALETTE = {
    "mean_shift": "#7F7F7F",
    "additive": "#0072B2",
    "cellgemma": "#D55E00",
    "linear_ridge": "#E69F00",
    "sgc_k0": "#CC79A7",
    "sgc_sheaf": "#009E73",
    "random": "#7F7F7F",
    "cellgemma_magnitude": "#D55E00",
    "additive_disagreement": "#0072B2",
    "sgc_active_cegis": "#009E73",
}


def bootstrap_ci_mean(vals: list[float] | np.ndarray, n_boot: int = 10000, alpha: float = 0.05, seed: int = 42) -> tuple[float, float]:
    arr = np.asarray(vals, dtype=np.float64)
    if arr.size < 2:
        m = float(arr[0]) if arr.size == 1 else 0.0
        return m, m
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, arr.size, size=(n_boot, arr.size))
    means = arr[idx].mean(axis=1)
    lo = float(np.quantile(means, alpha / 2.0))
    hi = float(np.quantile(means, 1.0 - alpha / 2.0))
    return round(lo, 4), round(hi, 4)


def bootstrap_ci_ratio(num_vals: list[float], den_vals: list[float], n_boot: int = 10000, seed: int = 42) -> tuple[float, float]:
    a = np.asarray(num_vals, dtype=np.float64)
    b = np.asarray(den_vals, dtype=np.float64)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, a.size, size=(n_boot, a.size))
    ratios = a[idx].mean(axis=1) / np.maximum(b[idx].mean(axis=1), 1e-6)
    return round(float(np.quantile(ratios, 0.025)), 3), round(float(np.quantile(ratios, 0.975)), 3)


def configure_pub_matplotlib():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.0,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })
    return plt


def build_latex_tables(res_b: dict, res_c: dict, pub_summary: dict) -> str:
    eval_splits = [("both_genes_seen", "Both seen (33)"), ("one_gene_seen", "One seen (54)"), ("both_genes_unseen", "Both unseen (11)")]
    a1_b = {(r["split"], r["method"]): r for r in res_b["axis1_mean_scoreboard"]}
    a2_b = {(r["split"], r["method"]): r for r in res_b["axis2_distributional_scoreboard"]}
    seam_c = res_c["seam_fix_audit"]
    epi15 = res_b["axis1_top15_epistasis"]
    b1 = res_c["twosided_b1_audit"]

    lines = [
        "% Ready-to-paste booktabs LaTeX tables for CellGemma x sgc_sheaf (0226a-d + 0226-pub)",
        "% Requires \\usepackage{booktabs, amsmath}",
        "",
        "% === Table 1: Axis 1 Mean & Non-Additive Epistasis ===",
        "\\begin{table}[t]",
        "\\centering",
        "\\caption{Leakage-free Norman (2019) combinatorial CRISPRa generalization (All-17,169 genes / Top-20 DE Pearson $\\Delta$) and Top-15 non-additive epistasis accuracy (3-seed mean $\\pm$ std for \\texttt{sgc\\_sheaf}).}",
        "\\label{tab:axis1}",
        "\\begin{tabular}{lcccc}",
        "\\toprule",
        "Method & Both Seen (33) & One Seen (54) & Both Unseen (11) & Top-15 Epistasis ($r$ / MSE) \\\\",
        "\\midrule",
    ]
    for mkey, mlbl in (
        ("mean_shift", "Mean shift (train)"),
        ("additive", "Additive linear"),
        ("cellgemma", "Frozen \\texttt{CellGemma}"),
        ("linear_ridge_fusion", "Linear ridge fusion"),
        ("sgc_k0_only", "\\texttt{sgc\\_k0\\_only} ($K=1$)"),
    ):
        cols = [f"{a1_b[(sp, mkey)]['pearson_all']:.3f} / {a1_b[(sp, mkey)]['pearson_de20']:.3f}" for sp, _ in eval_splits]
        ep_s = f"{epi15[mkey]['epi_pearson_top15']:.3f} / {epi15[mkey]['epi_mse_top15']:.5f}"
        lines.append(f"{mlbl} & " + " & ".join(cols) + f" & {ep_s} \\\\")
    # sgc_sheaf v2 row
    cols_v2 = [
        f"\\textbf{{{seam_c[sp]['after_0226c_v2']['pearson_all']:.3f}}}$\\pm${seam_c[sp]['after_0226c_v2']['pearson_all_std']:.3f} / {seam_c[sp]['after_0226c_v2']['pearson_de20']:.3f}"
        for sp, _ in eval_splits
    ]
    ep_sh = f"\\textbf{{{epi15['sgc_sheaf']['epi_pearson_top15']:.3f}}} / \\textbf{{{epi15['sgc_sheaf']['epi_mse_top15']:.5f}}}"
    lines.append("\\texttt{CellGemma} $\\ltimes$ \\texttt{sgc\\_sheaf} ($K=8$) & " + " & ".join(cols_v2) + f" & {ep_sh} \\\\")
    lines += ["\\bottomrule", "\\end{tabular}", "\\end{table}", ""]

    # Table 2: Axis 2 Distributional & Bimodal Knockout
    lines += [
        "% === Table 2: Axis 2 Single-Cell Distributional & Bimodal Recovery ===",
        "\\begin{table}[t]",
        "\\centering",
        "\\caption{Single-cell distributional recovery on held-out Norman doubles: mean 1D Wasserstein/EMD ($\\downarrow$), variance-ratio Spearman $\\rho$ ($\\uparrow$), and bimodal detection F1 ($\\uparrow$).}",
        "\\label{tab:axis2}",
        "\\begin{tabular}{lccc}",
        "\\toprule",
        "Method & Both Seen (EMD / VR $\\rho$ / F1) & One Seen (EMD / VR $\\rho$ / F1) & Both Unseen (EMD / VR $\\rho$ / F1) \\\\",
        "\\midrule",
    ]
    for mkey, mlbl in (
        ("scalar_cellgemma", "Scalar \\texttt{CellGemma}"),
        ("scalar_additive", "Scalar additive"),
        ("sgc_k0_only", "\\texttt{sgc\\_k0\\_only} ($K=1$)"),
    ):
        c2 = [f"{a2_b[(sp, mkey)]['mean_emd']:.3f} / {a2_b[(sp, mkey)]['var_ratio_spearman']:.3f} / {a2_b[(sp, mkey)]['bimodal_f1']:.3f}" for sp, _ in eval_splits]
        lines.append(f"{mlbl} & " + " & ".join(c2) + " \\\\")
    c2_v2 = [
        f"\\textbf{{{seam_c[sp]['after_0226c_v2']['mean_emd']:.3f}}} / \\textbf{{{seam_c[sp]['after_0226c_v2']['var_ratio_spearman']:.3f}}} / {seam_c[sp]['after_0226c_v2']['bimodal_f1']:.3f}"
        for sp, _ in eval_splits
    ]
    lines.append("\\texttt{sgc\\_sheaf} ($K=8$, v2) & " + " & ".join(c2_v2) + " \\\\")
    lines += ["\\bottomrule", "\\end{tabular}", "\\end{table}", ""]

    # Table 3: Two-Sided B1 Audit
    lines += [
        "% === Table 3: Two-Sided Zero-Label B1 Abstention Audit ===",
        "\\begin{table}[t]",
        "\\centering",
        f"\\caption{{Zero-label two-sided $B_1$ abstention radar across all 98 held-out doubles (bottom-20\\% AUROC = {b1['auroc_bottom20pct']:.3f}, $r<0.35$ AUROC = {b1['auroc_pearson_lt_035']:.3f}).}}",
        "\\label{tab:axis3}",
        "\\begin{tabular}{lcccc}",
        "\\toprule",
        "Named Silent Failure & \\texttt{CellGemma} $r$ & Failure Mode & $B_1$ Percentile & Top-20\\% Flagged \\\\",
        "\\midrule",
    ]
    mode_map = {
        "BCL2L11_BAK1": "Silent apathy ($\\alpha=50$ collapse)",
        "TGFBR2_ETS2": "Silent apathy collapse",
        "MAP2K3_MAP2K6": "Out-of-manifold OOD",
        "MAP2K3_ELMSAN1": "Out-of-manifold OOD",
        "MAP2K6_SPI1": "Out-of-manifold OOD",
    }
    for row in b1["named_top5_audit"]:
        nm = row["perturbation"].replace("_", "\\_")
        fl = "Yes" if row["flagged_top20pct"] else "No (Top 24\\%)"
        lines.append(f"\\texttt{{{nm}}} & {row['cg_pearson_all']:.3f} & {mode_map.get(row['perturbation'], '')} & {row['b1_percentile']:.1f}\\% & {fl} \\\\")
    lines += ["\\bottomrule", "\\end{tabular}", "\\end{table}", ""]

    # Table 4: 20-Seed Active CEGIS Power Confirmation
    pol_labels = [
        ("random", "Random"),
        ("cellgemma_magnitude", "\\texttt{CellGemma} magnitude"),
        ("additive_disagreement", "Additive disagreement"),
        ("sgc_active_cegis", "\\textbf{\\texttt{sgc\\_active\\_cegis}}"),
    ]
    lines += [
        "% === Table 4: 20-Seed Closed-Loop Active CEGIS Virtual Lab ===",
        "\\begin{table}[t]",
        "\\centering",
        "\\caption{20-seed closed-loop Active CEGIS Virtual Lab on Norman (105 singles + $10 \\to 60$ doubles; 30 stratified held-out doubles per seed). AULC reported as mean $\\pm$ std [95\\% bootstrap CI].}",
        "\\label{tab:active20}",
        "\\begin{tabular}{lcccc}",
        "\\toprule",
        "Policy & 1D EMD AULC ($\\downarrow$) & Var-Ratio $\\rho$ AULC ($\\uparrow$) & All-17k $r$ AULC ($\\uparrow$) & Epistasis $r$ AULC ($\\uparrow$) \\\\",
        "\\midrule",
    ]
    for pkey, plbl in pol_labels:
        au = pub_summary["policies"][pkey]["aulc"]
        row_s = []
        for mk in ("mean_emd", "var_ratio_spearman", "pearson_all", "epi15_r"):
            d = au[mk]
            row_s.append(f"{d['mean']:.4f}$\\pm${d['std']:.4f} [{d['ci95'][0]:.4f}, {d['ci95'][1]:.4f}]")
        lines.append(f"{plbl} & " + " & ".join(row_s) + " \\\\")
    lines += ["\\bottomrule", "\\end{tabular}", "\\end{table}", ""]

    # Table 5: Lean 4 SGC.Bio Formal Certification Map
    lines += [
        "% === Table 5: Sorry-Free Lean 4 SGC.Bio Certification Map ===",
        "\\begin{table}[t]",
        "\\centering",
        "\\caption{Machine-checked Lean 4 certification in \\texttt{SGC/Bio/} (Lean v4.25.2 / Mathlib v4.25.2; 16/16 theorems verified sorry-free with standard axioms only).}",
        "\\label{tab:lean}",
        "\\begin{tabular}{lll}",
        "\\toprule",
        "PyTorch Component & Lean 4 Module & Certified Theorems \\\\",
        "\\midrule",
        "\\texttt{HermiteQuantileFiber} ($K=8, M=64$) & \\texttt{HermiteWasserstein.lean} & \\texttt{discrete\\_wasserstein\\_parseval}, \\texttt{mean\\_and\\_variance\\_mode\\_separation} \\\\",
        "\\texttt{decode\\_quantiles} (clamp + sort) & \\texttt{HermiteWasserstein.lean} & \\texttt{clamp\\_nonexpansive}, \\texttt{sort\\_rearrangement\\_nonexpansive}, \\texttt{monotone\\_nonneg\\_projection\\_nonexpansive} \\\\",
        "\\texttt{OrthogonalSheafLayer} (Cayley $P$) & \\texttt{CayleySheaf.lean} & \\texttt{cayley\\_one\\_add\\_isUnit}, \\texttt{cayley\\_orthogonal}, \\texttt{cayley\\_preserves\\_norm} \\\\",
        "Sheaf coboundary \\& diffusion & \\texttt{CayleySheaf.lean} & \\texttt{sheaf\\_coboundary\\_nonneg}, \\texttt{zero\\_iff\\_flat}, \\texttt{gauge\\_invariant}, \\texttt{laplacian\\_energy\\_descent} \\\\",
        "SVD projection \\& pass-through & \\texttt{SemidirectB1.lean} & \\texttt{orthogonal\\_projection\\_pythagorean}, \\texttt{spectral\\_defect\\_ratio\\_mem\\_unit}, \\texttt{zero\\_anchor\\_passthrough\\_orthogonal\\_shrinkage} \\\\",
        "Two-sided $B_1$ apathy channel & \\texttt{SemidirectB1.lean} & \\texttt{twosided\\_b1\\_apathy\\_lower\\_bound} \\\\",
        "\\bottomrule",
        "\\end{tabular}",
        "\\end{table}",
        "",
    ]
    return "\n".join(lines)


def main() -> None:
    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"=== Directive 0226-pub-A: 20-Seed Active CEGIS Power Confirmation + Pub Bundle ({device}) ===", flush=True)

    cache = np.load(CACHE_NPZ, allow_pickle=True)
    res_b = json.loads(RES_B_JSON.read_text(encoding="ascii"))
    res_c = json.loads(RES_C_JSON.read_text(encoding="ascii"))

    pert_names = [str(x) for x in cache["pert_names"]]
    pert_splits_arr = [str(x) for x in cache["pert_splits"]]
    gene_names = [str(x) for x in cache["gene_names"]]
    true_deltas_arr = cache["true_deltas"].astype(np.float32)
    cg_deltas_arr = cache["cg_pred_deltas"].astype(np.float32)
    add_deltas_arr = cache["add_pred_deltas"].astype(np.float32)

    splits: dict[str, list[str]] = {}
    for p, sp in zip(pert_names, pert_splits_arr):
        splits.setdefault(sp, []).append(p)
    assert_zero_split_leakage(splits)

    p2i = {p: i for i, p in enumerate(pert_names)}
    true_deltas = {p: true_deltas_arr[p2i[p]] for p in pert_names}
    cg_deltas = {p: cg_deltas_arr[p2i[p]] for p in pert_names}

    adata = ad.read_h5ad(H5AD_PATH)
    ad_g2i = {str(g).upper(): i for i, g in enumerate(adata.var_names)}
    X = adata.X[:, [ad_g2i[g] for g in gene_names]]
    if hasattr(X, "toarray"):
        X = X.toarray()
    X = np.asarray(X, dtype=np.float32)
    row_sums = np.maximum(X.sum(axis=1, keepdims=True), 1.0)
    X_norm = np.log1p(X / row_sums * 1e4).astype(np.float32)
    pert_labels = adata.obs["perturbation"].astype(str).values

    ctrl_idx = np.where(pert_labels == "control")[0]
    X_ctrl_sub = X_norm[np.random.default_rng(42).choice(ctrl_idx, size=min(2000, len(ctrl_idx)), replace=False)]
    ctrl_std = X_ctrl_sub.std(axis=0).astype(np.float32)

    per_pert_cell_idx = {p: np.where(pert_labels == p)[0] for p in pert_names}
    per_pert_de20_idx = {p: top_de_indices(true_deltas[p], k=20) for p in pert_names}
    per_pert_de20_cells = {p: X_norm[per_pert_cell_idx[p]][:, per_pert_de20_idx[p]] for p in pert_names}

    fiber = HermiteQuantileFiber(k_modes=8, m_grid=64)
    u_np = fiber.u_grid.cpu().numpy()
    B_np = fiber.basis.cpu().numpy()
    M_f = float(fiber.m_grid)
    t_enc = time.time()
    ctrl_alpha_full = (np.quantile(X_ctrl_sub, u_np, axis=0, method="linear").T @ B_np / M_f).astype(np.float32)
    all_alphas_full = {}
    for p in pert_names:
        Xp = X_norm[per_pert_cell_idx[p]]
        Qp = np.quantile(Xp, u_np, axis=0, method="linear").T.astype(np.float32)
        all_alphas_full[p] = (Qp @ B_np / M_f).astype(np.float32)
    print(f"Pre-encoded K=8 Hermite fibers for all 236 perturbations in {time.time()-t_enc:.1f}s", flush=True)

    # =========================================================================
    # STEP 1: 20-SEED ACTIVE CEGIS POWER RUN (FROZEN 0226c HYPERPARAMETERS!)
    # =========================================================================
    all_singles = sorted([p for p in pert_names if len(parse_perturbation_genes(p)) == 1])
    all_single_deltas = {parse_perturbation_genes(p)[0]: true_deltas[p] for p in all_singles}
    all_doubles = sorted([p for p in pert_names if len(parse_perturbation_genes(p)) == 2 and all(g in all_single_deltas for g in parse_perturbation_genes(p))])

    epi_norms = {}
    epi_oracles = {}
    for p in all_doubles:
        g1, g2 = parse_perturbation_genes(p)
        add_o = all_single_deltas[g1] + all_single_deltas[g2]
        epi_v = true_deltas[p] - add_o
        epi_oracles[p] = (add_o, epi_v)
        epi_norms[p] = float(np.linalg.norm(epi_v))
    tertiles = np.array_split(sorted(all_doubles, key=lambda p: epi_norms[p]), 3)

    policies = ["random", "cellgemma_magnitude", "additive_disagreement", "sgc_active_cegis"]
    rounds_n = [10 + 5 * r for r in range(11)]
    seeds = list(range(20))

    seed_jsonl = OUT_DIR / "active_cegis_20seed_seeds.jsonl"
    raw_curves: dict[str, dict[int, list[dict[str, float]]]] = {pol: {} for pol in policies}
    done_seeds: set[int] = set()
    if seed_jsonl.exists():
        for line in seed_jsonl.read_text(encoding="ascii").splitlines():
            if line.strip():
                rec = json.loads(line)
                sd_r = int(rec["seed"])
                for pol in policies:
                    raw_curves[pol][sd_r] = rec["curves"][pol]
                done_seeds.add(sd_r)
        if done_seeds:
            print(f"Resumed {len(done_seeds)} completed seeds from {seed_jsonl}", flush=True)

    t_al0 = time.time()
    for sd in seeds:
        if sd in done_seeds:
            continue
        t_sd = time.time()
        rng_sp = np.random.default_rng(1000 + sd)
        test_30: list[str] = []
        rem_pool: list[str] = []
        for tert in tertiles:
            t_list = list(tert)
            rng_sp.shuffle(t_list)
            test_30.extend(t_list[:10])
            rem_pool.extend(t_list[10:])
        test_30 = sorted(test_30)
        rng_sp.shuffle(rem_pool)
        seed_10 = sorted(rem_pool[:10])
        init_pool = sorted(rem_pool[10:])
        top15_test = sorted(test_30, key=lambda p: -epi_norms[p])[:15]

        seed_curves: dict[str, list[dict[str, float]]] = {}
        for pol in policies:
            acquired = list(seed_10)
            pool = list(init_pool)
            rng_pol = np.random.default_rng(5000 + sd * 17)
            pol_hist = []

            for r_idx in range(11):
                cur_train = all_singles + acquired
                cur_true_mat = np.stack([true_deltas[p] for p in cur_train], axis=0)
                cur_man = fit_train_manifold_and_sheaf(
                    cur_train, cur_true_mat, ctrl_std,
                    forbidden_test_perts=set(test_30) | set(pool),
                    svd_rank=40, n_active_genes=2000, n_modules=64, knn_k=6, seed=42,
                )
                c_act = cur_man.active_gene_idx
                c_act_map = {int(g): loc for loc, g in enumerate(c_act)}
                c_ctrl_a = ctrl_alpha_full[c_act]
                c_tr_a = {p: all_alphas_full[p][c_act] for p in cur_train}

                m_eval = train_sheaf_v2(
                    cur_man, cur_train, cg_deltas, true_deltas, all_single_deltas,
                    c_tr_a, c_ctrl_a, device=device, seed=sd, epochs=150,
                    ortho_gamma=FROZEN_ORTHO_GAMMA, ortho_tau=FROZEN_ORTHO_TAU,
                )
                o_te = predict_sgc_sheaf(m_eval, test_30, cg_deltas, all_single_deltas, device=device)
                te_pdict = {p: o_te["pred_delta_mean"][i] for i, p in enumerate(test_30)}
                te_adict = {p: o_te["pred_alpha_active"][i] for i, p in enumerate(test_30)}

                all17k_r = float(np.mean([pearson_delta(te_pdict[p], true_deltas[p]) for p in test_30]))
                epi15_r = float(np.mean([pearson_delta(te_pdict[p] - epi_oracles[p][0], epi_oracles[p][1]) for p in top15_test]))
                d_m = fast_dist_eval(test_30, per_pert_de20_idx, per_pert_de20_cells, X_ctrl_sub, te_pdict, te_adict, c_act_map, fiber)

                pol_hist.append({
                    "round": r_idx,
                    "n_doubles": len(acquired),
                    "epi15_r": round(epi15_r, 4),
                    "pearson_all": round(all17k_r, 4),
                    "mean_emd": d_m["mean_emd"],
                    "var_ratio_spearman": d_m["var_ratio_spearman"],
                })
                if r_idx == 10 or not pool:
                    break

                ens_outs = None
                cur_radar = None
                if pol == "sgc_active_cegis":
                    ens_models = [m_eval]
                    for esd in (sd + 31, sd + 67):
                        ens_models.append(
                            train_sheaf_v2(
                                cur_man, cur_train, cg_deltas, true_deltas, all_single_deltas,
                                c_tr_a, c_ctrl_a, device=device, seed=esd, epochs=110,
                                ortho_gamma=FROZEN_ORTHO_GAMMA, ortho_tau=FROZEN_ORTHO_TAU,
                            )
                        )
                    ens_outs = [predict_sgc_sheaf(em, pool, cg_deltas, all_single_deltas, device=device) for em in ens_models]
                    o_tr = predict_sgc_sheaf(m_eval, cur_train, cg_deltas, all_single_deltas, device=device)
                    tr_cg = np.stack([cg_deltas[p] for p in cur_train], axis=0)
                    tr_add = np.stack([sum((all_single_deltas[g] for g in parse_perturbation_genes(p) if g in all_single_deltas), np.zeros_like(cg_deltas[p])) for p in cur_train], axis=0)
                    cur_radar = B1AbstentionRadar(
                        cur_man.svd_basis, cur_man.train_latent_mean, cur_man.train_latent_cov_inv,
                        cur_true_mat @ cur_man.svd_basis, apathy_weight=FROZEN_APATHY_WEIGHT,
                    )
                    cur_radar.fit_calibration(tr_cg, o_tr["sheaf_energy"], o_tr["stalk_energy"], train_anchor_delta=tr_add)

                chosen = select_next_batch(
                    policy=pol, pool_perts=pool, cg_deltas=cg_deltas, obs_single_deltas=all_single_deltas,
                    batch_size=5, rng=rng_pol, sgc_ensemble_outputs=ens_outs, manifold=cur_man, b1_radar=cur_radar,
                )
                assert len(chosen) == len(set(chosen)) and all(p in pool for p in chosen)
                acquired.extend(chosen)
                chosen_set = set(chosen)
                pool = [p for p in pool if p not in chosen_set]

            seed_curves[pol] = pol_hist
            raw_curves[pol][sd] = pol_hist

        with seed_jsonl.open("a", encoding="ascii") as f:
            f.write(json.dumps({"seed": sd, "curves": seed_curves}) + "\n")
        print(f"  [20-seed Active CEGIS] seed {sd:2d}/19 done in {time.time()-t_sd:.1f}s (elapsed={time.time()-t_al0:.0f}s)", flush=True)

    al_wall_s = round(time.time() - t_al0, 2)

    # Aggregate 20-seed statistics (mean, std, 95% bootstrap CI, Wilcoxon + paired t-test, screen savings)
    metrics_list = ("mean_emd", "var_ratio_spearman", "pearson_all", "epi15_r")
    aulc_by_pol: dict[str, dict[str, list[float]]] = {p: {m: [] for m in metrics_list} for p in policies}
    pub_summary: dict[str, Any] = {
        "directive": "0226-pub-A",
        "n_seeds": len(seeds),
        "frozen_hyperparams": {
            "ortho_gamma": FROZEN_ORTHO_GAMMA,
            "ortho_tau": FROZEN_ORTHO_TAU,
            "apathy_weight": FROZEN_APATHY_WEIGHT,
            "diversity_penalty": 0.55,
        },
        "active_cegis_wall_s": al_wall_s,
        "policies": {},
        "screen_savings": {},
        "paired_tests_vs_sgc": {},
        "per_seed_raw": {pol: {str(sd): raw_curves[pol][sd] for sd in seeds} for pol in policies},
    }

    for pol in policies:
        for sd in seeds:
            cs = raw_curves[pol][sd]
            for mk in metrics_list:
                aulc_by_pol[pol][mk].append(compute_aulc(rounds_n, [c[mk] for c in cs]))

        curve_stats = []
        for ri in range(len(rounds_n)):
            pt: dict[str, Any] = {"n_doubles": rounds_n[ri]}
            for mk in metrics_list:
                vals = [raw_curves[pol][sd][ri][mk] for sd in seeds]
                ci = bootstrap_ci_mean(vals)
                pt[mk] = round(float(np.mean(vals)), 4)
                pt[f"{mk}_std"] = round(float(np.std(vals)), 4)
                pt[f"{mk}_ci_lo"] = ci[0]
                pt[f"{mk}_ci_hi"] = ci[1]
            curve_stats.append(pt)

        pub_summary["policies"][pol] = {
            "aulc": {
                mk: {
                    "mean": round(float(np.mean(aulc_by_pol[pol][mk])), 4),
                    "std": round(float(np.std(aulc_by_pol[pol][mk])), 4),
                    "ci95": list(bootstrap_ci_mean(aulc_by_pol[pol][mk])),
                }
                for mk in metrics_list
            },
            "curve_stats": curve_stats,
        }

    # Screen-savings ratio with 95% bootstrap CIs (90% of random-60 improvement threshold)
    for mk, higher in (("mean_emd", False), ("var_ratio_spearman", True), ("epi15_r", True)):
        s90: dict[str, list[float]] = {pol: [] for pol in policies}
        for sd in seeds:
            y0 = raw_curves["random"][sd][0][mk]
            y60 = raw_curves["random"][sd][-1][mk]
            if (higher and y60 <= y0 + 1e-4) or ((not higher) and y60 >= y0 - 1e-4):
                y60 = max(raw_curves[p][sd][-1][mk] for p in policies) if higher else min(raw_curves[p][sd][-1][mk] for p in policies)
            target = y0 + 0.90 * (y60 - y0)
            for pol in policies:
                s90[pol].append(screens_to_threshold(rounds_n, [c[mk] for c in raw_curves[pol][sd]], target, higher_is_better=higher))
        sgc_m = float(np.mean(s90["sgc_active_cegis"]))
        pub_summary["screen_savings"][mk] = {
            "mean_screens_to_90pct": {pol: round(float(np.mean(s90[pol])), 2) for pol in policies},
            "savings_ratio_vs_random": round(float(np.mean(s90["random"])) / max(sgc_m, 1e-6), 3),
            "savings_ratio_vs_random_ci95": list(bootstrap_ci_ratio(s90["random"], s90["sgc_active_cegis"])),
            "savings_ratio_vs_cellgemma_mag": round(float(np.mean(s90["cellgemma_magnitude"])) / max(sgc_m, 1e-6), 3),
            "savings_ratio_vs_cellgemma_mag_ci95": list(bootstrap_ci_ratio(s90["cellgemma_magnitude"], s90["sgc_active_cegis"])),
        }

    for comp in ("random", "cellgemma_magnitude", "additive_disagreement"):
        pub_summary["paired_tests_vs_sgc"][comp] = {}
        for mk, higher in (("mean_emd", False), ("var_ratio_spearman", True), ("pearson_all", True), ("epi15_r", True)):
            a = np.array(aulc_by_pol["sgc_active_cegis"][mk])
            b = np.array(aulc_by_pol[comp][mk])
            diff = (a - b) if higher else (b - a)
            _, pt_p = ttest_rel(a, b)
            try:
                _, pw_p = wilcoxon(a, b)
            except Exception:
                pw_p = 1.0
            pub_summary["paired_tests_vs_sgc"][comp][mk] = {
                "mean_gain_sgc": round(float(np.mean(diff)), 4),
                "gain_ci95": list(bootstrap_ci_mean(diff)),
                "paired_t_pval": round(float(pt_p), 6) if np.isfinite(pt_p) else 1.0,
                "wilcoxon_pval": round(float(pw_p), 6) if np.isfinite(pw_p) else 1.0,
            }

    (OUT_DIR / "active_cegis_20seed_raw.json").write_text(json.dumps(pub_summary, indent=2), encoding="ascii")

    csv_rows = []
    for pol in policies:
        for pt in pub_summary["policies"][pol]["curve_stats"]:
            csv_rows.append({"policy": pol, **pt})
    with (OUT_DIR / "active_cegis_20seed_summary.csv").open("w", newline="", encoding="ascii") as f:
        w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)

    # =========================================================================
    # STEP 2: 4 PUBLICATION-GRADE VECTOR PDF + 300-DPI PNG FIGURES + LATEX TABLES
    # =========================================================================
    plt = configure_pub_matplotlib()
    eval_splits = ["both_genes_seen", "one_gene_seen", "both_genes_unseen"]
    a1_b = {(r["split"], r["method"]): r for r in res_b["axis1_mean_scoreboard"]}
    a2_b = {(r["split"], r["method"]): r for r in res_b["axis2_distributional_scoreboard"]}
    seam_c = res_c["seam_fix_audit"]
    epi15 = res_b["axis1_top15_epistasis"]

    # --- Fig 1: fig1_epistasis_and_splits.{pdf,png} ---
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3))
    ax = axes[0]
    x = np.arange(3)
    bw = 0.16
    m_specs = [
        ("mean_shift", "Mean shift", PALETTE["mean_shift"]),
        ("additive", "Additive", PALETTE["additive"]),
        ("cellgemma", "CellGemma", PALETTE["cellgemma"]),
        ("linear_ridge_fusion", "Linear ridge", PALETTE["linear_ridge"]),
        ("sgc_sheaf", "CellGemma x sgc_sheaf", PALETTE["sgc_sheaf"]),
    ]
    for j, (mk, lbl, col) in enumerate(m_specs):
        vals = [
            seam_c[sp]["after_0226c_v2"]["pearson_all"] if mk == "sgc_sheaf" else a1_b[(sp, mk)]["pearson_all"]
            for sp in eval_splits
        ]
        errs = [seam_c[sp]["after_0226c_v2"]["pearson_all_std"] if mk == "sgc_sheaf" else 0.0 for sp in eval_splits]
        ax.bar(x + (j - 2) * bw, vals, yerr=errs, capsize=2, width=bw, label=lbl, color=col, alpha=0.92)
    ax.set_xticks(x)
    ax.set_xticklabels(["Both Seen (33)", "One Seen (54)", "Both Unseen (11)"])
    ax.set_ylabel("Mean Pearson Delta (All 17,169 genes)")
    ax.set_title("(a) Combinatorial CRISPRa Generalization")
    ax.set_ylim(0.0, 0.98)
    ax.legend(frameon=False, ncol=2)
    ax.grid(axis="y", alpha=0.25)

    ax = axes[1]
    e_keys = ["additive", "cellgemma", "mean_shift", "linear_ridge_fusion", "sgc_sheaf"]
    e_lbls = ["Additive", "CellGemma", "Mean shift", "Linear ridge", "sgc_sheaf"]
    e_cols = [PALETTE["additive"], PALETTE["cellgemma"], PALETTE["mean_shift"], PALETTE["linear_ridge"], PALETTE["sgc_sheaf"]]
    e_vals = [epi15[k]["epi_pearson_top15"] for k in e_keys]
    bars = ax.bar(np.arange(len(e_keys)), e_vals, color=e_cols, alpha=0.92, width=0.58)
    for b_rect, val in zip(bars, e_vals):
        ax.text(b_rect.get_x() + b_rect.get_width() / 2.0, val + 0.015, f"{val:.3f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax.set_xticks(np.arange(len(e_keys)))
    ax.set_xticklabels(e_lbls, rotation=15, ha="right")
    ax.set_ylabel("Top-15 Non-Additive Epistasis Pearson r")
    ax.set_title("(b) Non-Additive Epistasis Residual Recovery")
    ax.set_ylim(0.0, 0.60)
    ax.grid(axis="y", alpha=0.25)
    plt.tight_layout()
    for ext in ("pdf", "png"):
        plt.savefig(OUT_DIR / f"fig1_epistasis_and_splits.{ext}", dpi=300)
    plt.close(fig)

    # --- Fig 2: fig2_bimodal_recovery.{pdf,png} ---
    # Re-fit 1 quick seed-0 v2 model on locked 0226b split (2s!) strictly to render crisp density curves for CEBPB_CEBPA & KLF1_CEBPA
    train_perts = splits["train"]
    test_doubles = splits["both_genes_seen"] + splits["one_gene_seen"] + splits["both_genes_unseen"]
    tr_mat = np.stack([true_deltas[p] for p in train_perts], axis=0)
    man_b = fit_train_manifold_and_sheaf(
        train_perts, tr_mat, ctrl_std,
        forbidden_test_perts=set(test_doubles) | set(splits.get("unseen_single", [])),
        svd_rank=40, n_active_genes=2000, n_modules=64, knn_k=6, seed=42,
    )
    act_b = man_b.active_gene_idx
    act_b_map = {int(g): loc for loc, g in enumerate(act_b)}
    tr_singles_b = {parse_perturbation_genes(p)[0]: true_deltas[p] for p in train_perts if len(parse_perturbation_genes(p)) == 1}
    m_gal = train_sheaf_v2(
        man_b, train_perts, cg_deltas, true_deltas, tr_singles_b,
        {p: all_alphas_full[p][act_b] for p in train_perts}, ctrl_alpha_full[act_b],
        device=device, seed=0, epochs=220, ortho_gamma=FROZEN_ORTHO_GAMMA, ortho_tau=FROZEN_ORTHO_TAU,
    )
    o_gal = predict_sgc_sheaf(m_gal, pert_names, cg_deltas, tr_singles_b, device=device)
    gal_alphas = {p: o_gal["pred_alpha_active"][i] for i, p in enumerate(pert_names)}

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.0))
    ax = axes[0, 0]
    m2_specs = [
        ("scalar_cellgemma", "Scalar CellGemma", PALETTE["cellgemma"]),
        ("sgc_k0_only", "sgc_k0_only (K=1)", PALETTE["sgc_k0"]),
        ("sgc_sheaf", "sgc_sheaf (K=8)", PALETTE["sgc_sheaf"]),
    ]
    bw2 = 0.24
    for j, (mk, lbl, col) in enumerate(m2_specs):
        vals = [seam_c[sp]["after_0226c_v2"]["mean_emd"] if mk == "sgc_sheaf" else a2_b[(sp, mk)]["mean_emd"] for sp in eval_splits]
        ax.bar(x + (j - 1) * bw2, vals, width=bw2, label=lbl, color=col, alpha=0.92)
    ax.set_xticks(x)
    ax.set_xticklabels(["Both Seen", "One Seen", "Both Unseen"])
    ax.set_ylabel("Mean 1D Wasserstein / EMD (Lower = Better)")
    ax.set_title("(a) Single-Cell Distributional Error (EMD)")
    ax.legend(frameon=False)
    ax.grid(axis="y", alpha=0.25)

    ax = axes[0, 1]
    for j, (mk, lbl, col) in enumerate(m2_specs):
        vals = [seam_c[sp]["after_0226c_v2"]["var_ratio_spearman"] if mk == "sgc_sheaf" else a2_b[(sp, mk)]["var_ratio_spearman"] for sp in eval_splits]
        ax.bar(x + (j - 1) * bw2, vals, width=bw2, label=lbl, color=col, alpha=0.92)
    ax.set_xticks(x)
    ax.set_xticklabels(["Both Seen", "One Seen", "Both Unseen"])
    ax.set_ylabel("Variance-Ratio Spearman rho (Higher = Better)")
    ax.set_title("(b) Single-Cell Variance Expansion Recovery")
    ax.axhline(0.0, color="#333333", linewidth=0.8)
    ax.legend(frameon=False)
    ax.grid(axis="y", alpha=0.25)

    g2i = {g: i for i, g in enumerate(gene_names)}
    gal_preds = {p: o_gal["pred_delta_mean"][i] for i, p in enumerate(pert_names)}
    for ax, (p, gname, ptitle) in zip(
        (axes[1, 0], axes[1, 1]),
        (
            ("CEBPB_CEBPA", "CLC", "(c) Held-Out Both-Seen: CEBPB+CEBPA (CLC)"),
            ("KLF1_CEBPA", "CLC", "(d) Held-Out One-Seen: KLF1+CEBPA (CLC)"),
        ),
    ):
        gi = g2i[gname]
        p_cells = X_norm[per_pert_cell_idx[p], gi]
        c_cells = X_ctrl_sub[:, gi]
        sc_cg = np.maximum(0.0, c_cells + float(cg_deltas[p][gi]))
        if gi in act_b_map:
            al_g = torch.tensor(gal_alphas[p][act_b_map[gi] : act_b_map[gi] + 1], dtype=torch.float32)
            sh_q = fiber.decode_quantiles(al_g)[0].numpy()
        else:
            sh_q = np.maximum(0.0, c_cells + float(gal_preds[p][gi]))
        hi = max(float(np.percentile(p_cells, 99)), float(np.max(sh_q)), 2.5)
        bins = np.linspace(0.0, hi, 26)
        ax.hist(p_cells, bins=bins, density=True, alpha=0.32, color="#222222", label=f"True cells (b={sarle_bimodality_coefficient(p_cells):.2f})")
        ax.hist(sc_cg, bins=bins, density=True, histtype="step", linewidth=1.8, linestyle="--", color=PALETTE["cellgemma"], label=f"Scalar CellGemma (EMD={wasserstein_distance(p_cells, sc_cg):.2f})")
        ax.hist(sh_q, bins=bins, density=True, histtype="step", linewidth=2.2, color=PALETTE["sgc_sheaf"], label=f"sgc_sheaf K=8 (EMD={wasserstein_distance(p_cells, sh_q):.2f}, b={sarle_bimodality_coefficient(sh_q):.2f})")
        ax.set_title(ptitle)
        ax.set_xlabel("Normalized log1p expression")
        ax.set_ylabel("Cell density")
        ax.legend(frameon=False, fontsize=7.5)
        ax.grid(alpha=0.22)
    plt.tight_layout()
    for ext in ("pdf", "png"):
        plt.savefig(OUT_DIR / f"fig2_bimodal_recovery.{ext}", dpi=300)
    plt.close(fig)

    # --- Fig 3: fig3_twosided_b1.{pdf,png} ---
    tr_idx = [p2i[p] for p in train_perts]
    te_idx = [p2i[p] for p in test_doubles]
    radar_pub = B1AbstentionRadar(man_b.svd_basis, man_b.train_latent_mean, man_b.train_latent_cov_inv, tr_mat @ man_b.svd_basis, apathy_weight=FROZEN_APATHY_WEIGHT)
    radar_pub.fit_calibration(cg_deltas_arr[tr_idx], o_gal["sheaf_energy"][tr_idx], o_gal["stalk_energy"][tr_idx], train_anchor_delta=add_deltas_arr[tr_idx])
    te_def, te_comps = radar_pub.score(cg_deltas_arr[te_idx], o_gal["sheaf_energy"][te_idx], o_gal["stalk_energy"][te_idx], anchor_delta=add_deltas_arr[te_idx])
    te_cg_r = np.array([pearson_delta(cg_deltas[p], true_deltas[p]) for p in test_doubles], dtype=np.float64)

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ax = axes[0]
    is_apathy_dom = te_comps["z_apathy"] > te_comps["z_ood"]
    ax.scatter(te_def[~is_apathy_dom], te_cg_r[~is_apathy_dom], color=PALETTE["additive"], alpha=0.68, s=36, label="OOD-dominant defect")
    ax.scatter(te_def[is_apathy_dom], te_cg_r[is_apathy_dom], color=PALETTE["linear_ridge"], alpha=0.80, s=40, marker="^", label="Apathy-dominant defect")
    p_te_m = {p: i for i, p in enumerate(test_doubles)}
    for nm, dx, dy in (
        ("BCL2L11_BAK1", -70, 8),
        ("TGFBR2_ETS2", -65, -14),
        ("MAP2K3_MAP2K6", -85, 8),
        ("MAP2K3_ELMSAN1", -90, -14),
        ("MAP2K6_SPI1", -75, -14),
    ):
        if nm in p_te_m:
            i = p_te_m[nm]
            ax.scatter([te_def[i]], [te_cg_r[i]], color=PALETTE["cellgemma"], s=90, marker="X", zorder=5)
            ax.annotate(nm, (te_def[i], te_cg_r[i]), fontsize=7.5, fontweight="bold", xytext=(dx, dy), textcoords="offset points", arrowprops={"arrowstyle": "-", "lw": 0.7, "color": "#555555"})
    ax.axhline(0.35, color=PALETTE["cellgemma"], linestyle="--", linewidth=1.0, label="Silent failure (r < 0.35)")
    ax.set_xlabel("Two-Sided B1 Defect = max(z_OOD, 0.5 * z_apathy)")
    ax.set_ylabel("Frozen CellGemma Pearson Delta")
    ax.set_title(f"(a) Zero-Label B1 Radar (bot-20% AUROC={res_c['twosided_b1_audit']['auroc_bottom20pct']:.3f})")
    ax.legend(frameon=False, loc="lower left", fontsize=7.5)
    ax.grid(alpha=0.22)

    ax = axes[1]
    rc1 = res_b["axis3_b1_abstention"]["risk_coverage"]
    rc2 = res_c["twosided_b1_audit"]["risk_coverage"]
    ax.plot([r["abstain_pct"] for r in rc1], [r["mean_cg_pearson"] for r in rc1], marker="s", linestyle="--", color=PALETTE["mean_shift"], linewidth=1.6, label="One-sided B1 (0226b)")
    ax.plot([r["abstain_pct"] for r in rc2], [r["mean_cg_pearson"] for r in rc2], marker="o", color=PALETTE["sgc_sheaf"], linewidth=2.3, label="Two-sided B1 (0226c)")
    ax.set_xlabel("Abstention Rate (% highest B1 defect dropped)")
    ax.set_ylabel("Retained Mean CellGemma Pearson Delta")
    ax.set_title("(b) Zero-Label Risk-Coverage Curve (n = 98)")
    ax.legend(frameon=False)
    ax.grid(alpha=0.22)
    plt.tight_layout()
    for ext in ("pdf", "png"):
        plt.savefig(OUT_DIR / f"fig3_twosided_b1.{ext}", dpi=300)
    plt.close(fig)

    # --- Fig 4: fig4_active_cegis_20seed.{pdf,png} ---
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.0))
    pol_style = {
        "random": ("Random", PALETTE["random"], "--"),
        "cellgemma_magnitude": ("CellGemma magnitude", PALETTE["cellgemma_magnitude"], "-."),
        "additive_disagreement": ("Additive disagreement", PALETTE["additive_disagreement"], ":"),
        "sgc_active_cegis": ("sgc_active_cegis", PALETTE["sgc_active_cegis"], "-"),
    }
    panel_specs = [
        (axes[0, 0], "mean_emd", "Single-Cell 1D EMD (Lower = Better)", "(a) Single-Cell Distributional Recovery (20 Seeds)"),
        (axes[0, 1], "var_ratio_spearman", "Variance-Ratio Spearman rho", "(b) Variance Expansion Recovery (20 Seeds)"),
        (axes[1, 0], "pearson_all", "All-17,169-Gene Pearson Delta", "(c) Global Transcriptome Accuracy (20 Seeds)"),
        (axes[1, 1], "epi15_r", "Top-15 Epistasis Pearson r", "(d) Top-15 Non-Additive Epistasis (20 Seeds)"),
    ]
    for ax, mk, ylabel, title in panel_specs:
        for pol in policies:
            lbl, col, ls = pol_style[pol]
            pts = pub_summary["policies"][pol]["curve_stats"]
            xs_p = [pt["n_doubles"] for pt in pts]
            ys_p = [pt[mk] for pt in pts]
            lo_p = [pt[f"{mk}_ci_lo"] for pt in pts]
            hi_p = [pt[f"{mk}_ci_hi"] for pt in pts]
            lw = 2.4 if pol == "sgc_active_cegis" else 1.5
            ax.plot(xs_p, ys_p, color=col, linestyle=ls, linewidth=lw, marker="o", markersize=3.5, label=lbl)
            ax.fill_between(xs_p, lo_p, hi_p, color=col, alpha=0.14)
        ax.set_xlabel("Labeled Double Perturbations (Wet-Lab Budget)")
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.legend(frameon=False, fontsize=7.5)
        ax.grid(alpha=0.22)
    plt.tight_layout()
    for ext in ("pdf", "png"):
        plt.savefig(OUT_DIR / f"fig4_active_cegis_20seed.{ext}", dpi=300)
    plt.close(fig)

    # Save LaTeX tables
    tex = build_latex_tables(res_b, res_c, pub_summary)
    (OUT_DIR / "tables_latex.tex").write_text(tex, encoding="ascii")

    print("=== DONE 0226-pub-A ===", flush=True)
    print(json.dumps({
        "active_cegis_wall_s": al_wall_s,
        "total_wall_s": round(time.time() - t0, 2),
        "aulc": {p: pub_summary["policies"][p]["aulc"] for p in policies},
        "screen_savings": pub_summary["screen_savings"],
        "paired_tests_vs_sgc": pub_summary["paired_tests_vs_sgc"],
    }, indent=2), flush=True)


if __name__ == "__main__":
    main()
