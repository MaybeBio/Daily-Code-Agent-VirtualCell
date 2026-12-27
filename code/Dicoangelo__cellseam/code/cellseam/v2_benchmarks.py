"""CellSeam v2 Benchmarks: Zero-Shot OpenProblems Phase Law, MP-IOpt, & Three-Subspace Fusion.

Runs strictly zero-leakage local experiments on real public datasets (`data/openproblems/`,
`data/singlecell/kang_2018.h5ad`, `data/arc_pie/`, `external/tfm-perturbation/paper/tables/raw/`)
and seals results into an RFC 8032 Ed25519 + RFC 6962 SHA-256 Merkle receipt.
"""

from __future__ import annotations

import csv
import json
import time
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler

from .epistatic_fusion import (
    three_subspace_epistatic_fusion,
    zero_shot_epistatic_certificate,
)
from .nullspace_transport import (
    normalize_log1p,
    run_singlecell_transfer_comparison,
    select_hvgs,
)
from .oblique_basis import evaluate_pseudobulk_predictions
from .receipts import seal_file
from .sensors import benjamini_hochberg_fdr, paired_wilcoxon_report
from .spectral_curation import select_fps_effect, select_mp_dopt, select_random
from .transductive_prompt import select_mp_iopt


def _load_openproblems_palla_scores(raw_csv: Path) -> dict[tuple[str, str], dict[str, float]]:
    """Load official Palla OpenProblems HVG-2k Stack vs TabICL scores averaged across 3 donors."""
    buckets: dict[tuple[str, str, str], list[tuple[float, float]]] = {}
    if not raw_csv.exists():
        return {}
    with raw_csv.open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            model = row.get("model", "")
            if model not in {"STACK-HVG2k", "TabICL-HVG2k-pca100"}:
                continue
            ct = row["cell_type"]
            drug = row["perturbation"]
            p_str = (row.get("pearson_delta") or "").strip()
            d_str = (row.get("de_direction_match") or "").strip()
            if not p_str or not d_str:
                continue
            p = float(p_str)
            d = float(d_str)
            buckets.setdefault((ct, drug, model), []).append((p, d))

    out: dict[tuple[str, str], dict[str, float]] = {}
    pairs = {(ct, drug) for ct, drug, _ in buckets}
    for ct, drug in sorted(pairs):
        s_rows = buckets.get((ct, drug, "STACK-HVG2k"), [])
        t_rows = buckets.get((ct, drug, "TabICL-HVG2k-pca100"), [])
        if not s_rows or not t_rows:
            continue
        sp = float(np.mean([x[0] for x in s_rows]))
        sd = float(np.mean([x[1] for x in s_rows]))
        tp = float(np.mean([x[0] for x in t_rows]))
        td = float(np.mean([x[1] for x in t_rows]))
        out[(ct, drug)] = {
            "stack_pearson_3donor": sp,
            "tabicl_pearson_3donor": tp,
            "stack_minus_tabicl_pearson": sp - tp,
            "stack_dir_3donor": sd,
            "tabicl_dir_3donor": td,
            "stack_minus_tabicl_dir": sd - td,
            "n_donors": float(min(len(s_rows), len(t_rows))),
        }
    return out


def run_openproblems_v2_benchmark(
    op_h5ad: Path,
    palla_csv: Path,
    *,
    n_pca: int = 40,
    seed: int = 42,
) -> dict[str, Any]:
    """Run 28 real OpenProblems cross-lineage drug transfers (T cells -> Myeloid & B cells).

    Evaluates:
      1. Zero-shot unseen-drug geometric phase law (`zero_shot_epistatic_certificate`)
         strictly from `(T_ctrl, T_drug, Target_ctrl)` against Palla's official Stack vs TabICL
         deltas AND against live `CellSeam-RN-OT` vs `Palla Ctrl-PCA + OT` gains.
      2. Live `CellSeam-RN-OT` vs `Palla Ctrl-PCA + OT` across all 28 drug x lineage transfers
         (paired Wilcoxon + BH-FDR).
      3. Ground-truth three-subspace energy decomposition (`S_1` control range, `S_2` conserved
         nullspace `ker(P_ctrl) ∩ span(delta_T)`, `S_3` unseen lineage-epistatic complement).
    """
    adata = ad.read_h5ad(op_h5ad)
    X_raw = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
    X_log = normalize_log1p(X_raw)
    hvg_idx = select_hvgs(X_log, n_top=2000)
    X_hvg = X_log[:, hvg_idx].astype(np.float32)

    broad = adata.obs["broad_cell_class"].astype(str).to_numpy()
    ct_obs = adata.obs["cell_type"].astype(str).to_numpy()
    drug_obs = adata.obs["sm_name"].astype(str).to_numpy()

    src_mask = broad == "t cell"
    src_ctrl = X_hvg[src_mask & (drug_obs == "Dimethyl Sulfoxide")]
    drugs = sorted(d for d in np.unique(drug_obs) if d != "Dimethyl Sulfoxide")
    target_cts = ["Myeloid cells", "B cells"]
    palla_scores = _load_openproblems_palla_scores(palla_csv)

    cases: list[dict[str, Any]] = []
    for tct in target_cts:
        tc = X_hvg[(ct_obs == tct) & (drug_obs == "Dimethyl Sulfoxide")]
        # Fit shared control PCA basis once per target lineage for exact 3-subspace diagnostics
        comb = np.vstack([src_ctrl, tc])
        k = min(n_pca, comb.shape[0] - 1, comb.shape[1])
        pca = PCA(n_components=k, random_state=seed).fit(comb)
        Q_ctrl, _ = np.linalg.qr(pca.components_.T, mode="reduced")

        for drug in drugs:
            sp = X_hvg[src_mask & (drug_obs == drug)]
            tp = X_hvg[(ct_obs == tct) & (drug_obs == drug)]
            if len(sp) < 20 or len(tp) < 20:
                continue

            cert = zero_shot_epistatic_certificate(src_ctrl, sp, tc, n_pca=n_pca, seed=seed)
            comp = run_singlecell_transfer_comparison(
                src_ctrl, sp, tc, tp, n_pca=n_pca, backend="ridge", seed=seed
            )

            # Exact ground-truth 3-subspace decomposition of true target delta (diagnostic only)
            d_src = sp.mean(axis=0).astype(np.float64) - src_ctrl.mean(axis=0).astype(np.float64)
            d_true = tp.mean(axis=0).astype(np.float64) - tc.mean(axis=0).astype(np.float64)
            t1 = Q_ctrl @ (Q_ctrl.T @ d_true)
            ds_perp = d_src - Q_ctrl @ (Q_ctrl.T @ d_src)
            u2 = ds_perp / max(float(np.linalg.norm(ds_perp)), 1e-12)
            t2 = float(np.dot(u2, d_true)) * u2
            t3 = d_true - t1 - t2
            tot_e = float(np.dot(d_true, d_true)) + 1e-12

            # Verify orthogonal fusion property on a synthetic epistatic oracle oracle-free check
            # (keeps true target untouched; demonstrates zero cross-term interference)
            fused_check, fus_meta = three_subspace_epistatic_fusion(
                pca.components_, d_src, d_src, np.zeros_like(d_src), gamma_epistatic=0.0
            )
            assert fus_meta["orthogonality_max_inner"] < 1e-9
            del fused_check

            palla_ref = palla_scores.get((tct, drug), {})
            cases.append(
                {
                    "cell_type": tct,
                    "drug": drug,
                    "n_src_pert": len(sp),
                    "n_tgt_pert": len(tp),
                    "zero_shot_cert": cert,
                    "true_subspace_energy": {
                        "s1_control_range_frac": float(np.dot(t1, t1) / tot_e),
                        "s2_conserved_nullspace_frac": float(np.dot(t2, t2) / tot_e),
                        "s3_lineage_epistatic_frac": float(np.dot(t3, t3) / tot_e),
                    },
                    "palla_ctrl_pca_nn": comp["palla_ctrl_pca_nn"],
                    "palla_ctrl_pca_ot": comp["palla_ctrl_pca_ot"],
                    "cellseam_rn_ot_mean_only": comp["cellseam_rn_ot_mean_only"],
                    "cellseam_rn_ot": comp["cellseam_rn_ot"],
                    "palla_official_3donor": palla_ref,
                }
            )

    # Aggregate 28-transfer paired Wilcoxon tests: CellSeam-RN-OT vs Palla Ctrl-PCA + OT
    metrics_higher = [
        "pearson_delta",
        "r2_delta",
        "de_spearman_top100",
        "de_direction_match",
        "de_recall_top100",
        "erank_retention",
    ]
    metrics_lower = ["edist_rel_err", "edist_to_truth"]
    wilcoxon_summary: dict[str, Any] = {}
    pvals: list[float] = []
    keys_order: list[str] = []

    for mk in metrics_higher:
        a = [c["cellseam_rn_ot"][mk] for c in cases]
        b = [c["palla_ctrl_pca_ot"][mk] for c in cases]
        rep = paired_wilcoxon_report(a, b)
        wilcoxon_summary[mk] = rep
        pvals.append(float(rep["wilcoxon_p"]))
        keys_order.append(mk)
    for mk in metrics_lower:
        a = [-c["cellseam_rn_ot"][mk] for c in cases]
        b = [-c["palla_ctrl_pca_ot"][mk] for c in cases]
        rep = paired_wilcoxon_report(a, b)
        rep["mean_new_raw"] = float(np.mean([c["cellseam_rn_ot"][mk] for c in cases]))
        rep["mean_base_raw"] = float(np.mean([c["palla_ctrl_pca_ot"][mk] for c in cases]))
        wilcoxon_summary[mk] = rep
        pvals.append(float(rep["wilcoxon_p"]))
        keys_order.append(mk)

    fdr = benjamini_hochberg_fdr(pvals, alpha=0.05)
    for k_name, qv in zip(keys_order, fdr["q_values"], strict=True):
        wilcoxon_summary[k_name]["bh_q"] = float(qv)

    # Zero-shot phase law correlations against official Stack-minus-TabICL & true S3 epistatic frac
    paired_cases = [c for c in cases if c["palla_official_3donor"]]
    phase_correlations: dict[str, Any] = {}
    if len(paired_cases) >= 6:
        stack_adv_p = np.array(
            [c["palla_official_3donor"]["stack_minus_tabicl_pearson"] for c in paired_cases]
        )
        stack_adv_d = np.array(
            [c["palla_official_3donor"]["stack_minus_tabicl_dir"] for c in paired_cases]
        )
        s3_frac = np.array(
            [c["true_subspace_energy"]["s3_lineage_epistatic_frac"] for c in paired_cases]
        )
        rnot_gain = np.array(
            [
                c["cellseam_rn_ot"]["pearson_delta"] - c["palla_ctrl_pca_ot"]["pearson_delta"]
                for c in paired_cases
            ]
        )
        for feat in (
            "pfr_ctrl",
            "erank_expansion_ratio",
            "lineage_mean_sin_theta",
            "epistatic_risk_index",
            "src_pert_snr",
        ):
            vals = np.array([float(c["zero_shot_cert"][feat]) for c in paired_cases])
            r_sp, p_sp = spearmanr(vals, stack_adv_p)
            r_sd, p_sd = spearmanr(vals, stack_adv_d)
            r_s3, p_s3 = spearmanr(vals, s3_frac)
            r_rn, p_rn = spearmanr(vals, rnot_gain)
            phase_correlations[feat] = {
                "vs_stack_minus_tabicl_pearson": {"spearman": float(r_sp), "p": float(p_sp)},
                "vs_stack_minus_tabicl_dir": {"spearman": float(r_sd), "p": float(p_sd)},
                "vs_true_s3_epistatic_frac": {"spearman": float(r_s3), "p": float(p_s3)},
                "vs_rnot_pearson_gain": {"spearman": float(r_rn), "p": float(p_rn)},
            }

    # Summarize Myeloid vs B cell lineage geometry and Belinostat standout
    belinostat_myeloid = next(
        (c for c in cases if c["drug"] == "Belinostat" and c["cell_type"] == "Myeloid cells"),
        None,
    )
    return {
        "dataset": "openproblems_donor1_stack_example",
        "n_transfers": len(cases),
        "n_paired_with_palla_official": len(paired_cases),
        "n_pca": n_pca,
        "mean_zero_shot_pfr": float(np.mean([float(c["zero_shot_cert"]["pfr_ctrl"]) for c in cases])),
        "mean_true_subspace_energy": {
            k: float(np.mean([c["true_subspace_energy"][k] for c in cases]))
            for k in (
                "s1_control_range_frac",
                "s2_conserved_nullspace_frac",
                "s3_lineage_epistatic_frac",
            )
        },
        "rnot_vs_palla_ot_wilcoxon_28": wilcoxon_summary,
        "rnot_bh_fdr_rejected": int(fdr["n_rejected"]),
        "rnot_bh_fdr_total": len(pvals),
        "zero_shot_phase_correlations": phase_correlations,
        "belinostat_myeloid_case": belinostat_myeloid,
        "cases": cases,
    }


def _fit_ridge_gcv(Xtr: np.ndarray, Ztr: np.ndarray, Xte: np.ndarray) -> np.ndarray:
    sc = StandardScaler()
    Xs = sc.fit_transform(Xtr).astype(np.float64)
    Xt = sc.transform(Xte).astype(np.float64)
    mu_z = Ztr.mean(axis=0, keepdims=True).astype(np.float64)
    Zc = Ztr.astype(np.float64) - mu_z
    U, s, Vt = np.linalg.svd(Xs, full_matrices=False)
    UtZ = U.T @ Zc
    n, k = Xs.shape[0], Zc.shape[1]
    s2 = s * s
    z_n2 = np.sum(Zc**2, axis=0)
    orth = np.maximum(z_n2 - np.sum(UtZ**2, axis=0), 0.0)
    best_a, best_g = np.zeros(k), np.full(k, np.inf)
    for a in np.logspace(0, 4, 17):
        f = s2 / (s2 + a)
        rss = orth + np.sum(((1.0 - f)[:, None] * UtZ) ** 2, axis=0)
        g = rss / (max(n - float(np.sum(f)), 1.0) ** 2)
        better = g < best_g
        best_g[better] = g[better]
        best_a[better] = a
    W = Vt.T @ ((s[:, None] / (s2[:, None] + best_a[None, :])) * UtZ)
    return (Xt @ W + mu_z).astype(np.float32)


def run_mp_iopt_benchmark(
    kang_h5ad: Path,
    pie_dir: Path,
    *,
    seed: int = 42,
) -> dict[str, Any]:
    """Compare Query-Conditioned `MP-IOpt` vs `Random`, `FPS`, and `MP-DOpt` on both scales:

      1. Homogeneous single-cell prompt compilation (Kang 2018 PBMC, 256-cell source prompt
         across all 5 immune targets using zero-leakage `CellSeam-RN-OT` Ridge transfer).
      2. Heterogeneous multi-perturbation curation (all 4 official Arc PIE cell lines, 25%
         support budget, 5-fold Ridge CV).
    """
    # Part 1: Kang 2018 homogeneous 256-cell prompt budget
    adata = ad.read_h5ad(kang_h5ad)
    X_raw = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
    X_log = normalize_log1p(X_raw)
    hvg = select_hvgs(X_log, n_top=2000)
    X_hvg = X_log[:, hvg].astype(np.float32)
    ct = adata.obs["cell_type"].astype(str).to_numpy()
    lbl = adata.obs["label"].astype(str).to_numpy()

    src_ctrl = X_hvg[(ct == "CD4 T cells") & (lbl == "ctrl")]
    src_pert = X_hvg[(ct == "CD4 T cells") & (lbl == "stim")]
    tgt_cts = ["CD14+ Monocytes", "B cells", "NK cells", "CD8 T cells", "FCGR3A+ Monocytes"]

    idx_rand = select_random(len(src_pert), 256, seed=seed)
    idx_dopt, dopt_meta = select_mp_dopt(src_pert, 256)

    kang_per_ct: dict[str, Any] = {}
    for tct in tgt_cts:
        tc = X_hvg[(ct == tct) & (lbl == "ctrl")]
        tp = X_hvg[(ct == tct) & (lbl == "stim")]
        idx_iopt, iopt_meta = select_mp_iopt(src_pert, 256, X_query=tc)

        arms_res: dict[str, Any] = {}
        for arm_name, idx in [
            ("rand256", idx_rand),
            ("mp_dopt256", idx_dopt),
            ("mp_iopt256", idx_iopt),
            ("full_src", np.arange(len(src_pert))),
        ]:
            res = run_singlecell_transfer_comparison(
                src_ctrl, src_pert[idx], tc, tp, n_pca=50, backend="ridge", seed=seed
            )
            arms_res[arm_name] = res["cellseam_rn_ot"]
        arms_res["iopt_trace_reduction_frac"] = float(iopt_meta["trace_reduction_frac"])
        arms_res["iopt_erank_retention"] = float(iopt_meta["erank_retention"])
        arms_res["dopt_erank_retention"] = float(dopt_meta["erank_retention"])
        kang_per_ct[tct] = arms_res

    kang_agg: dict[str, Any] = {}
    for arm_name in ("rand256", "mp_dopt256", "mp_iopt256", "full_src"):
        mkeys = list(kang_per_ct[tgt_cts[0]][arm_name].keys())
        kang_agg[arm_name] = {
            mk: float(np.mean([kang_per_ct[c][arm_name][mk] for c in tgt_cts])) for mk in mkeys
        }

    # Part 2: Arc PIE 4-cell-line heterogeneous 25% curation (5-fold Ridge)
    meta = json.loads((pie_dir / "meta.json").read_text(encoding="utf-8"))
    dp = np.load(pie_dir / "delta_p.npy", mmap_mode="r")
    ctx_ids = np.load(pie_dir / "ctx_ids.npy")
    pert_ids = np.load(pie_dir / "pert_ids.npy")
    c2i = meta["context_to_id"]

    pie_results: dict[str, Any] = {}
    for ctx in ("hepg2", "jurkat", "k562", "rpe1"):
        tgt_rows = np.flatnonzero(ctx_ids == c2i[ctx])
        ref_ctxs = [c for c in sorted(c2i.keys()) if c != ctx]
        ref_maps = {
            rc: {int(pert_ids[r]): int(r) for r in np.flatnonzero(ctx_ids == c2i[rc])}
            for rc in ref_ctxs
        }
        kept = [
            int(r) for r in tgt_rows if any(int(pert_ids[r]) in ref_maps[rc] for rc in ref_ctxs)
        ]
        Y_full = np.asarray(dp[kept], dtype=np.float32)
        hvg_p = select_hvgs(Y_full, n_top=2000)
        Y = Y_full[:, hvg_p]
        ref_blocks = []
        for rc in ref_ctxs:
            blk = np.zeros((len(kept), len(hvg_p)), dtype=np.float32)
            for i, r in enumerate(kept):
                rr = ref_maps[rc].get(int(pert_ids[r]))
                if rr is not None:
                    blk[i] = np.asarray(dp[rr, hvg_p], dtype=np.float32)
            ref_blocks.append(blk)

        kf = KFold(n_splits=5, shuffle=True, random_state=seed)
        fold_preds: dict[str, np.ndarray] = {
            k: np.zeros_like(Y, dtype=np.float32)
            for k in ("random_25", "palla_fps_25", "mp_dopt_25", "mp_iopt_25", "full_100")
        }
        for tr, te in kf.split(Y):
            Xtr_l, Xte_l = [], []
            for blk in ref_blocks:
                p_in = PCA(n_components=24, svd_solver="randomized", random_state=seed).fit(
                    blk[tr]
                )
                Xtr_l.append(p_in.transform(blk[tr]))
                Xte_l.append(p_in.transform(blk[te]))
            Xtr = np.hstack(Xtr_l).astype(np.float32)
            Xte = np.hstack(Xte_l).astype(np.float32)
            Ytr = Y[tr]
            m_sub = max(32, round(0.25 * len(tr)))

            idx_r = select_random(len(tr), m_sub, seed=seed)
            idx_f = select_fps_effect(Ytr, m_sub, n_pcs=16)
            idx_d, _ = select_mp_dopt(Ytr, m_sub, X_train=Xtr)
            # MP-IOpt conditions strictly on input features `(Xtr, Xte)` — ZERO Yte leakage!
            idx_i, _ = select_mp_iopt(Xtr, m_sub, X_query=Xte)

            for tag, idx in [
                ("random_25", idx_r),
                ("palla_fps_25", idx_f),
                ("mp_dopt_25", idx_d),
                ("mp_iopt_25", idx_i),
                ("full_100", np.arange(len(tr))),
            ]:
                p_out = PCA(n_components=32, svd_solver="randomized", random_state=seed)
                Ztr = p_out.fit_transform(Ytr[idx])
                Zte = _fit_ridge_gcv(Xtr[idx], Ztr, Xte)
                fold_preds[tag][te] = p_out.inverse_transform(Zte).astype(np.float32)

        pie_results[ctx] = {
            tag: evaluate_pseudobulk_predictions(Y, preds) for tag, preds in fold_preds.items()
        }

    return {
        "kang_2018_homogeneous_256_prompt": {
            "aggregate_5_celltypes": kang_agg,
            "per_cell_type": kang_per_ct,
        },
        "arc_pie_heterogeneous_25pct_5fold_ridge": pie_results,
    }


def run_all_v2_local_benchmarks(
    repo_root: Path,
    seal_path: Path | None = None,
    *,
    seed: int = 42,
) -> dict[str, Any]:
    t0 = time.perf_counter()
    op_res = run_openproblems_v2_benchmark(
        repo_root / "data/openproblems/openproblems_donor1.h5ad",
        repo_root / "external/tfm-perturbation/paper/tables/raw/cell_eval_openproblems_perdrug_raw.csv",
        n_pca=40,
        seed=seed,
    )
    iopt_res = run_mp_iopt_benchmark(
        repo_root / "data/singlecell/kang_2018.h5ad",
        repo_root / "data/arc_pie",
        seed=seed,
    )
    payload = {
        "version": "cellseam-v2.0",
        "seed": seed,
        "wallclock_seconds": round(time.perf_counter() - t0, 2),
        "openproblems_28_transfers_phase_law": op_res,
        "transductive_mp_iopt_benchmark": iopt_res,
    }
    if seal_path is not None:
        seal_file(payload, seal_path, artifact_type="cellseam_v2_breakthroughs_benchmark")
    return payload


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    out = root / "results/v2_breakthroughs_sealed.json"
    res = run_all_v2_local_benchmarks(root, seal_path=out)
    op = res["openproblems_28_transfers_phase_law"]
    print(f"=== V2 LOCAL BENCHMARKS COMPLETE in {res['wallclock_seconds']}s ===")
    print(
        f"OpenProblems 28 transfers: BH-FDR rejected {op['rnot_bh_fdr_rejected']}/{op['rnot_bh_fdr_total']}, "
        f"mean_pfr={op['mean_zero_shot_pfr']:.4f}, true_subspace={op['mean_true_subspace_energy']}"
    )
    for mk, w in op["rnot_vs_palla_ot_wilcoxon_28"].items():
        print(
            f"  [OP28 {mk:18s}] new={w.get('mean_new_raw', w['mean_new']):.4f} "
            f"base={w.get('mean_base_raw', w['mean_base']):.4f} "
            f"win={w['win_rate']:.2f} p={w['wilcoxon_p']:.3g} q={w['bh_q']:.3g}"
        )
    print("Zero-shot phase correlations:")
    for feat, corr in op["zero_shot_phase_correlations"].items():
        print(f"  {feat:24s}: {corr}")
    kang = res["transductive_mp_iopt_benchmark"]["kang_2018_homogeneous_256_prompt"][
        "aggregate_5_celltypes"
    ]
    print("Kang 2018 256-cell prompt (5-ct agg):")
    for arm, m in kang.items():
        print(
            f"  {arm:12s}: pear={m['pearson_delta']:.4f} r2={m['r2_delta']:.4f} "
            f"ed_tr={m['edist_to_truth']:.2f} erank={m['erank_retention']:.3f}"
        )
    pie = res["transductive_mp_iopt_benchmark"]["arc_pie_heterogeneous_25pct_5fold_ridge"]
    print("Arc PIE 25% 5-fold Ridge (relMSE_top20, cos_top20, auroc):")
    for ctx, arms in pie.items():
        s = " | ".join(
            f"{k}=({v['relmse_top20_de']:.4f},{v['cosine_top20_de']:.4f},{v['phenocopy_auroc']:.3f})"
            for k, v in arms.items()
        )
        print(f"  {ctx:6s}: {s}")
