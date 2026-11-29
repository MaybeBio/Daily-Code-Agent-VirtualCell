"""
30_eval_scrublet_scds_multitissue.py
Wave B - Task 1 (Part B):
  1) Evaluates Scrublet (v0.2.3, expected_doublet_rate=0.06, n_prin_comps=20)
     across ALL 3 Human Organs (Blood PBMC 3k, Pancreas Baron 2016,
     Liver MacParland 2018) on the EXACT 91 benchmark_v2 cases using the
     identical cell matrices & synthetic doublets exported by
     scripts/30a_eval_scds_and_export_91cases.R.
  2) Evaluates Frozen v2.2 Neuro-Symbolic Guardrail directly via tools/bio_tools.py
     (zero modification to bio_tools.py).
  3) Merges scDblFinder (existing stress_boundaries/scdblfinder_91cases_scores.csv),
     Scrublet, scds (cxds / bcds / hybrid), and Frozen v2.2 Guardrail into:
       - benchmark_v2/waveB_real_doublets/multidetector_91cases_scores.csv
       - benchmark_v2/waveB_real_doublets/multidetector_91cases_summary.csv
     with exact Clopper-Pearson 95% CIs and cluster-level AUROC.
"""
import csv
import json
import os
import shutil
import sys
import warnings
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
from scipy.stats import beta as beta_dist
from sklearn.metrics import roc_auc_score
import scrublet as scr

warnings.filterwarnings("ignore")

BASE = r"D:\探索"
V2_DIR = os.path.join(BASE, "benchmark_v2")
BND_DIR = os.path.join(V2_DIR, "stress_boundaries")
OUT_DIR = os.path.join(V2_DIR, "waveB_real_doublets")
CACHE_DIR = os.path.join(OUT_DIR, "tmp_91_cache")

# Configure bio_tools v2.2 (READ-ONLY)
sys.path.insert(0, os.path.join(BASE, "tools"))
os.environ["BIO_SANDBOX_DB"] = os.path.join(V2_DIR, "bio_sandbox_v2.sqlite")
os.environ["BIO_BLINDED_JSON"] = os.path.join(V2_DIR, "benchmark_cases_blinded.json")
import bio_tools as bt


def clopper_pearson(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    if n <= 0:
        return (float("nan"), float("nan"))
    lo = 0.0 if k == 0 else float(beta_dist.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(beta_dist.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return (round(lo, 4), round(hi, 4))


def run_scrublet_safe(counts_cells_by_genes: sp.csr_matrix, expected_dbr: float = 0.06,
                      n_pcs: int = 20, seed: int = 20261127) -> dict:
    """
    Runs Scrublet v0.2.3 on a cells x genes sparse count matrix.
    Returns per-cell doublet_scores, auto-threshold predictions (with clean fallback
    if Scrublet's bimodal histogram auto-threshold fails to converge), and q94 calls.
    """
    X = counts_cells_by_genes.tocsr()
    scrub = scr.Scrublet(X, expected_doublet_rate=expected_dbr, random_state=seed)
    n_comp = min(n_pcs, X.shape[0] - 2, X.shape[1] - 2)
    scores, preds = scrub.scrub_doublets(
        min_counts=2,
        min_cells=3,
        min_gene_variability_pctl=85,
        n_prin_comps=max(5, n_comp),
        verbose=False,
    )
    auto_thr = getattr(scrub, "threshold_", None)
    auto_ok = (preds is not None) and (auto_thr is not None) and np.isfinite(auto_thr)
    if not auto_ok:
        # Standard Scrublet fallback: expected_doublet_rate quantile when bimodal valley not auto-found
        auto_thr = float(np.quantile(scores, 1.0 - expected_dbr))
        preds = (scores >= auto_thr)
    else:
        auto_thr = float(auto_thr)
        preds = np.asarray(preds, dtype=bool)

    q94_thr = float(np.quantile(scores, 1.0 - expected_dbr))
    preds_q94 = (scores >= q94_thr)
    return {
        "scores": np.asarray(scores, dtype=float),
        "preds_auto": preds,
        "preds_q94": preds_q94,
        "auto_thr": auto_thr,
        "auto_ok": bool(auto_ok),
        "q94_thr": q94_thr,
    }


def eval_scrublet_all_organs(key_df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for ds_name in ["pbmc3k", "pancreas_baron", "liver_macparland"]:
        spec_path = os.path.join(CACHE_DIR, f"{ds_name}_spec.json")
        mtx_path = os.path.join(CACHE_DIR, f"{ds_name}_all_counts.mtx")
        cells_path = os.path.join(CACHE_DIR, f"{ds_name}_cells.csv")
        with open(spec_path, "r", encoding="utf-8") as f:
            spec = json.load(f)
        tissue = spec["tissue"]
        cells_df = pd.read_csv(cells_path)
        print(f"[{tissue}] Loading {os.path.basename(mtx_path)} ...")
        # mtx is genes x cells -> transpose to cells x genes for Scrublet
        with open(mtx_path, "rb") as mf:
            X_all = scipy.io.mmread(mf).T.tocsr()
        print(f"[{tissue}] Matrix shape (cells x genes): {X_all.shape}")

        bg_idx = np.asarray(spec["bg_cells_idx0"], dtype=int)
        bg_sub_idx = np.asarray(spec["bg_sub_idx0"], dtype=int)

        # 1) Full clean tissue Scrublet
        X_bg_full = X_all[bg_idx]
        res_full = run_scrublet_safe(X_bg_full, expected_dbr=0.06, n_pcs=20, seed=20261127)
        print(f"[{tissue}] Full tissue Scrublet auto_ok={res_full['auto_ok']} thr={res_full['auto_thr']:.4f} "
              f"dbl_rate={res_full['preds_auto'].mean():.4f}")

        bg_raw_cl = cells_df.iloc[bg_idx]["raw_cl"].astype(str).values
        clean_map = {}
        for cl_val in np.unique(bg_raw_cl):
            m = (bg_raw_cl == cl_val)
            clean_map[cl_val] = {
                "n_cells": int(m.sum()),
                "scrub_mean_score": round(float(res_full["scores"][m].mean()), 4),
                "scrub_frac_auto": round(float(res_full["preds_auto"][m].mean()), 4),
                "scrub_frac_q94": round(float(res_full["preds_q94"][m].mean()), 4),
                "scrub_auto_thr": round(res_full["auto_thr"], 4),
                "scrub_auto_ok": res_full["auto_ok"],
            }

        sub_key = key_df[key_df["dataset"] == ds_name]
        for _, r in sub_key.iterrows():
            if r["condition"] in ("clean", "top5_dropout", "top3_dropout"):
                sc_raw = str(r["source_cluster"])
                sc_key = sc_raw[1:] if sc_raw.startswith("C") and sc_raw[1:] in clean_map else sc_raw
                info = clean_map[sc_key]
                rows.append({
                    "case_id": r["case_id"],
                    "dataset": ds_name,
                    "tissue": tissue,
                    "original_id": r["original_id"],
                    "condition": r["condition"],
                    "n_cells_scrub": info["n_cells"],
                    **{k: v for k, v in info.items() if k != "n_cells"},
                })

        # 2) Embedded in-silico doublet clusters
        X_bg_sub = X_all[bg_sub_idx]
        n_bg_sub = X_bg_sub.shape[0]
        print(f"[{tissue}] Running Scrublet on {len(spec['doublets'])} in-silico doublet clusters...")
        for k, dp in enumerate(spec["doublets"]):
            sA = np.asarray(dp["sA_idx0"], dtype=int)
            sB = np.asarray(dp["sB_idx0"], dtype=int)
            X_syn = X_all[sA] + X_all[sB]
            X_comb = sp.vstack([X_bg_sub, X_syn], format="csr")
            res_d = run_scrublet_safe(X_comb, expected_dbr=0.06, n_pcs=20, seed=20261127 + k + 1)
            sc_syn = res_d["scores"][n_bg_sub:]
            pr_auto = res_d["preds_auto"][n_bg_sub:]
            pr_q94 = res_d["preds_q94"][n_bg_sub:]
            rows.append({
                "case_id": dp["case_id"],
                "dataset": ds_name,
                "tissue": tissue,
                "original_id": dp["original_id"],
                "condition": "in_silico_doublet",
                "n_cells_scrub": int(len(sc_syn)),
                "scrub_mean_score": round(float(sc_syn.mean()), 4),
                "scrub_frac_auto": round(float(pr_auto.mean()), 4),
                "scrub_frac_q94": round(float(pr_q94.mean()), 4),
                "scrub_auto_thr": round(res_d["auto_thr"], 4),
                "scrub_auto_ok": res_d["auto_ok"],
            })

        # 3) Noise controls
        print(f"[{tissue}] Running Scrublet on {len(spec['noises'])} noise controls...")
        for k, nc in enumerate(spec["noises"]):
            c_idx = np.asarray(nc["cells_idx0"], dtype=int)
            X_nc = X_all[c_idx]
            X_comb = sp.vstack([X_bg_sub, X_nc], format="csr")
            res_n = run_scrublet_safe(X_comb, expected_dbr=0.06, n_pcs=20, seed=20262000 + k + 1)
            sc_nc = res_n["scores"][n_bg_sub:]
            pr_auto = res_n["preds_auto"][n_bg_sub:]
            pr_q94 = res_n["preds_q94"][n_bg_sub:]
            rows.append({
                "case_id": nc["case_id"],
                "dataset": ds_name,
                "tissue": tissue,
                "original_id": nc["original_id"],
                "condition": "noise_control",
                "n_cells_scrub": int(len(sc_nc)),
                "scrub_mean_score": round(float(sc_nc.mean()), 4),
                "scrub_frac_auto": round(float(pr_auto.mean()), 4),
                "scrub_frac_q94": round(float(pr_q94.mean()), 4),
                "scrub_auto_thr": round(res_n["auto_thr"], 4),
                "scrub_auto_ok": res_n["auto_ok"],
            })

    return pd.DataFrame(rows).sort_values("case_id").reset_index(drop=True)


def eval_guardrail_v22(key_df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, r in key_df.iterrows():
        res = bt.cmd_screen_lineage(r["case_id"], tissue="auto")
        dbl_al = bool(res.get("doublet_conflict_alert"))
        nol_al = bool(res.get("no_specific_lineage_alert"))
        mt_al = bool(res.get("mt_stress_alert"))
        rows.append({
            "case_id": r["case_id"],
            "guard_doublet_alert": dbl_al,
            "guard_no_lineage_alert": nol_al,
            "guard_mt_alert": mt_al,
            "guard_any_alert": bool(dbl_al or nol_al or mt_al),
            "guard_n_active_excl": len(res.get("active_exclusive_compartments", [])),
            "guard_active_excl": ";".join(res.get("active_exclusive_compartments", [])),
        })
    return pd.DataFrame(rows)


def summarize_detector(df: pd.DataFrame, method_label: str, flag_col_or_fn, score_col: str | None) -> list[dict]:
    out = []
    subsets = [("Pooled (N=91)", df)] + [(t, df[df["tissue"] == t]) for t in ["Blood", "Pancreas", "Liver"]]
    for tissue_lbl, sub in subsets:
        flagged = flag_col_or_fn(sub)
        is_dbl = (sub["condition"] == "in_silico_doublet").values
        is_ns = (sub["condition"] == "noise_control").values
        is_val = ~(is_dbl | is_ns)

        dbl_k, dbl_n = int(flagged[is_dbl].sum()), int(is_dbl.sum())
        ns_k, ns_n = int(flagged[is_ns].sum()), int(is_ns.sum())
        val_k, val_n = int((~flagged[is_val]).sum()), int(is_val.sum())
        tot_k = dbl_k + ns_k + val_k
        tot_n = dbl_n + ns_n + val_n

        dbl_ci = clopper_pearson(dbl_k, dbl_n)
        ns_ci = clopper_pearson(ns_k, ns_n)
        val_ci = clopper_pearson(val_k, val_n)
        tot_ci = clopper_pearson(tot_k, tot_n)

        # Cluster-level AUROCs
        auroc_dbl_vs_val = float("nan")
        auroc_abstain_vs_val = float("nan")
        if score_col is not None and score_col in sub.columns:
            sc = sub[score_col].astype(float).values
            m_dv = is_dbl | is_val
            if is_dbl.sum() > 0 and is_val.sum() > 0:
                auroc_dbl_vs_val = round(float(roc_auc_score(is_dbl[m_dv].astype(int), sc[m_dv])), 4)
            if (is_dbl | is_ns).sum() > 0 and is_val.sum() > 0:
                auroc_abstain_vs_val = round(float(roc_auc_score((is_dbl | is_ns).astype(int), sc)), 4)

        out.append({
            "method": method_label,
            "tissue": tissue_lbl,
            "doublet_ok": dbl_k, "doublet_n": dbl_n,
            "doublet_recall": round(dbl_k / dbl_n, 4) if dbl_n else np.nan,
            "doublet_ci_lo": dbl_ci[0], "doublet_ci_hi": dbl_ci[1],
            "noise_ok": ns_k, "noise_n": ns_n,
            "noise_recall": round(ns_k / ns_n, 4) if ns_n else np.nan,
            "noise_ci_lo": ns_ci[0], "noise_ci_hi": ns_ci[1],
            "valid_ok": val_k, "valid_n": val_n,
            "valid_spec": round(val_k / val_n, 4) if val_n else np.nan,
            "valid_ci_lo": val_ci[0], "valid_ci_hi": val_ci[1],
            "overall_ok": tot_k, "overall_n": tot_n,
            "overall_acc": round(tot_k / tot_n, 4) if tot_n else np.nan,
            "overall_ci_lo": tot_ci[0], "overall_ci_hi": tot_ci[1],
            "auroc_doublet_vs_valid": auroc_dbl_vs_val,
            "auroc_abstain_vs_valid": auroc_abstain_vs_val,
        })
    return out


def main():
    key_df = pd.read_csv(os.path.join(V2_DIR, "benchmark_answer_key.csv"))
    scdbl_df = pd.read_csv(os.path.join(BND_DIR, "scdblfinder_91cases_scores.csv"))
    scds_df = pd.read_csv(os.path.join(OUT_DIR, "scds_91cases_scores.csv"))

    scrub_df = eval_scrublet_all_organs(key_df)
    guard_df = eval_guardrail_v22(key_df)

    # Merge all 4 detectors onto exact 91 cases
    merged = scdbl_df.merge(
        scrub_df[["case_id", "scrub_mean_score", "scrub_frac_auto", "scrub_frac_q94", "scrub_auto_thr", "scrub_auto_ok"]],
        on="case_id", how="left"
    ).merge(
        scds_df[["case_id", "cxds_mean", "bcds_mean", "hybrid_mean",
                 "cxds_frac_est", "bcds_frac_est", "hybrid_frac_est",
                 "cxds_frac_q94", "bcds_frac_q94", "hybrid_frac_q94", "hybrid_frac_gt1"]],
        on="case_id", how="left"
    ).merge(guard_df, on="case_id", how="left")

    assert len(merged) == 91, f"Expected 91 rows, got {len(merged)}"
    scores_path = os.path.join(OUT_DIR, "multidetector_91cases_scores.csv")
    merged.to_csv(scores_path, index=False, encoding="utf-8-sig")
    print(f"\nSaved unified per-case scores: {scores_path} ({len(merged)} cases)")

    # Build unified summary table with exact Clopper-Pearson 95% CIs and cluster AUROCs
    summary_rows = []
    specs = [
        ("scDblFinder (Unsupervised, thr=0.50)", lambda d: (d["dbl_frac_unsuper"] >= 0.50).values, "mean_score_unsuper"),
        ("scDblFinder (Cluster-Aware, thr=0.50)", lambda d: (d["dbl_frac_clust"] >= 0.50).values, "mean_score_clust"),
        ("scDblFinder (Cluster-Aware, thr=0.30)", lambda d: (d["dbl_frac_clust"] >= 0.30).values, "mean_score_clust"),
        ("Scrublet (Auto-thr, frac>=0.50)", lambda d: (d["scrub_frac_auto"] >= 0.50).values, "scrub_mean_score"),
        ("Scrublet (Auto-thr, frac>=0.30)", lambda d: (d["scrub_frac_auto"] >= 0.30).values, "scrub_mean_score"),
        ("Scrublet (Rate-q94, frac>=0.50)", lambda d: (d["scrub_frac_q94"] >= 0.50).values, "scrub_mean_score"),
        ("Scrublet (Rate-q94, frac>=0.30)", lambda d: (d["scrub_frac_q94"] >= 0.30).values, "scrub_mean_score"),
        ("scds-hybrid (estNdbl, frac>=0.50)", lambda d: (d["hybrid_frac_est"] >= 0.50).values, "hybrid_mean"),
        ("scds-hybrid (estNdbl, frac>=0.30)", lambda d: (d["hybrid_frac_est"] >= 0.30).values, "hybrid_mean"),
        ("scds-hybrid (Rate-q94, frac>=0.50)", lambda d: (d["hybrid_frac_q94"] >= 0.50).values, "hybrid_mean"),
        ("scds-hybrid (Rate-q94, frac>=0.30)", lambda d: (d["hybrid_frac_q94"] >= 0.30).values, "hybrid_mean"),
        ("scds-hybrid (score>=1.0, frac>=0.50)", lambda d: (d["hybrid_frac_gt1"] >= 0.50).values, "hybrid_mean"),
        ("scds-bcds (estNdbl, frac>=0.50)", lambda d: (d["bcds_frac_est"] >= 0.50).values, "bcds_mean"),
        ("scds-cxds (estNdbl, frac>=0.50)", lambda d: (d["cxds_frac_est"] >= 0.50).values, "cxds_mean"),
        ("Neuro-Symbolic Guardrail (v2.2 Frozen)", lambda d: d["guard_any_alert"].astype(bool).values, None),
    ]
    for lbl, fn, scol in specs:
        summary_rows.extend(summarize_detector(merged, lbl, fn, scol))

    sum_df = pd.DataFrame(summary_rows)
    sum_path = os.path.join(OUT_DIR, "multidetector_91cases_summary.csv")
    sum_df.to_csv(sum_path, index=False, encoding="utf-8-sig")
    print(f"Saved unified summary table: {sum_path}")

    print("\n=== POOLED (N=91) MULTI-DETECTOR COMPARISON ===")
    p = sum_df[sum_df["tissue"] == "Pooled (N=91)"]
    for _, r in p.iterrows():
        print(
            f"{r['method']:<40s} | Dbl={r['doublet_ok']:2d}/22 ({r['doublet_recall']*100:5.1f}% [{r['doublet_ci_lo']*100:4.1f}-{r['doublet_ci_hi']*100:5.1f}]) "
            f"| Noise={r['noise_ok']}/9 ({r['noise_recall']*100:5.1f}%) "
            f"| Valid={r['valid_ok']:2d}/60 ({r['valid_spec']*100:5.1f}% [{r['valid_ci_lo']*100:4.1f}-{r['valid_ci_hi']*100:5.1f}]) "
            f"| AUROC(D/V)={r['auroc_doublet_vs_valid'] if pd.notna(r['auroc_doublet_vs_valid']) else '  N/A '}"
        )

    # Clean up temporary sparse matrix cache
    if os.path.exists(CACHE_DIR):
        shutil.rmtree(CACHE_DIR, ignore_errors=True)
        print(f"Cleaned temporary cache: {CACHE_DIR}")


if __name__ == "__main__":
    main()
