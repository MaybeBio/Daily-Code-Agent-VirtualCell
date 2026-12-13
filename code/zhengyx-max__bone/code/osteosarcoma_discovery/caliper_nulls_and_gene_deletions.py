#!/usr/bin/env python3
"""Patient-as-unit caliper-matched random gene-set nulls, exhaustive 98 gene-deletion
sensitivity analysis, and within-state vs between-state Law of Total Covariance decomposition
across 21 primary human osteosarcomas (12,467 tumor-associated macrophages).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from utils.paths import CONFIG_DIR, DATA_ROOT, OUTPUT_ROOT


def _rank_cols(arr: np.ndarray) -> np.ndarray:
    return rankdata(np.round(np.asarray(arr, dtype=np.float64), 12), axis=0)


def _nuisance_design(df: pd.DataFrame) -> np.ndarray:
    z = np.column_stack([
        np.log1p(df["native_total_RNA_counts"].to_numpy(dtype=np.float64)),
        df["native_recorded_MT_percent"].to_numpy(dtype=np.float64),
    ])
    z = rankdata(z, axis=0)
    keep = z.std(axis=0) > 0
    z = z[:, keep]
    if z.shape[1]:
        z = (z - z.mean(axis=0)) / z.std(axis=0)
    return np.column_stack([np.ones(len(df)), z])


def _residualize(x: np.ndarray, z: np.ndarray) -> np.ndarray:
    return x - z @ np.linalg.lstsq(z, x, rcond=None)[0]


def run_caliper_nulls(cfg: dict, obs: pd.DataFrame, genes: np.ndarray, X_full: sp.csr_matrix, out_dir: Path) -> None:
    """Draw 1,000 expression- and detection-matched random background modules per family."""
    a15, b5 = cfg["A15"], cfg["B5"]
    targets = a15 + b5
    cal = cfg["caliper_matching"]
    feat_path = DATA_ROOT / "primary_osteosarcoma/common_expression/discovery_gene_matching_features.tsv"
    feat = pd.read_csv(feat_path, sep="\t").set_index("gene", drop=False)

    excluded_prefixes = tuple(cal["excluded_prefixes"])
    mask = np.array([g not in set(targets) and not g.startswith(excluded_prefixes) for g in genes])
    mask &= feat["mean_logcp10k_equal_discovery_patient"].to_numpy(dtype=float) > 0
    pool = feat.loc[mask].copy()

    pools: dict[str, list[str]] = {}
    for gene in targets:
        t = feat.loc[gene]
        dx = pool["log2_mean_plus_1e_4"].to_numpy(dtype=float) - float(t["log2_mean_plus_1e_4"])
        dy = pool["detection_fraction_equal_discovery_patient"].to_numpy(dtype=float) - float(t["detection_fraction_equal_discovery_patient"])
        found = None
        for caliper in cal["absolute_log2_mean_caliper_ladder"]:
            ii = np.flatnonzero((np.abs(dx) <= caliper) & (np.abs(dy) <= cal["absolute_detection_caliper"]))
            if len(ii) >= cal["minimum_candidates"]:
                dist = (dx[ii] / caliper) ** 2 + (dy[ii] / cal["absolute_detection_caliper"]) ** 2
                order = np.lexsort((pool.index.to_numpy()[ii], dist))
                found = ii[order[: cal["maximum_candidates"]]]
                break
        if found is None:
            raise RuntimeError(f"Caliper matching failed for {gene}")
        pools[gene] = pool.index.to_numpy()[found].tolist()

    gene_to_idx = {g: i for i, g in enumerate(genes.tolist())}
    a_idx = [gene_to_idx[g] for g in a15]
    b_idx = [gene_to_idx[g] for g in b5]
    score_a = np.asarray(X_full[:, a_idx].mean(axis=1)).ravel()
    score_b = np.asarray(X_full[:, b_idx].mean(axis=1)).ravel()

    records = []
    for family, fam_targets in [("replace_A15_keep_B5", a15), ("replace_B5_keep_A15", b5)]:
        rng = np.random.default_rng(np.random.SeedSequence([cal["seed"], cal["seed_offsets"][family]]))
        draw_sets = []
        for _ in range(cal["n_draws_per_family"]):
            chosen, used = {}, set()
            for j in rng.permutation(len(fam_targets)):
                avail = [g for g in pools[fam_targets[j]] if g not in used]
                val = str(rng.choice(avail))
                chosen[int(j)] = val
                used.add(val)
            draw_sets.append([gene_to_idx[chosen[j]] for j in range(len(fam_targets))])

        rand_scores = np.column_stack([np.asarray(X_full[:, idxs].mean(axis=1)).ravel() for idxs in draw_sets])
        for pkey, g in obs.groupby("patient_key", sort=True):
            if len(g) < cfg["minimum_cells"]:
                continue
            ii = g.index.to_numpy()
            z = _nuisance_design(g)
            fixed = score_b[ii] if family == "replace_A15_keep_B5" else score_a[ii]
            obs_other = score_a[ii] if family == "replace_A15_keep_B5" else score_b[ii]
            rf = _residualize(_rank_cols(fixed), z)
            ro = _residualize(_rank_cols(obs_other), z)
            rr = _residualize(_rank_cols(rand_scores[ii]), z)
            rf -= rf.mean()
            ro -= ro.mean()
            rr -= rr.mean(axis=0)
            obs_r = float(np.dot(rf, ro) / np.sqrt(np.dot(rf, rf) * np.dot(ro, ro)))
            null_rs = (rf[:, None] * rr).sum(axis=0) / np.sqrt(np.dot(rf, rf) * (rr * rr).sum(axis=0))
            records.append({
                "patient_key": pkey,
                "family": family,
                "n_cells": len(g),
                "observed_partial_rank": obs_r,
                "null_median": float(np.median(null_rs)),
                "null_q95": float(np.quantile(null_rs, 0.95)),
                "empirical_exceedance_p": float((1 + np.sum(null_rs >= obs_r)) / (len(null_rs) + 1)),
            })
    pd.DataFrame(records).to_csv(out_dir / "caliper_matched_null_patient_summary.tsv", sep="\t", index=False)


def run_gene_deletions_and_covariance(cfg: dict, obs: pd.DataFrame, genes: np.ndarray, X_full: sp.csr_matrix, out_dir: Path) -> None:
    """Evaluate 99 deletion specifications (original + 98 single/paired/joint removals) and covariance decomposition."""
    a15, b5 = cfg["A15"], cfg["B5"]
    names = a15 + b5
    gene_to_idx = {g: i for i, g in enumerate(genes.tolist())}
    X_prog = X_full[:, [gene_to_idx[g] for g in names]].toarray().astype(np.float64)

    specs = [{"specification": "original_A15_B5", "family": "original", "remove_A": [], "remove_B": []}]
    specs += [{"specification": f"drop_A_{g}", "family": "single_A", "remove_A": [g], "remove_B": []} for g in a15]
    specs += [{"specification": f"drop_B_{g}", "family": "single_B", "remove_A": [], "remove_B": [g]} for g in b5]
    specs += [
        {"specification": r["label"], "family": "prespecified_joint", "remove_A": r["remove_A"], "remove_B": r["remove_B"]}
        for r in cfg["joint_removals"]
    ]
    specs += [
        {"specification": f"drop_A_{ga}__B_{gb}", "family": "paired_A_B", "remove_A": [ga], "remove_B": [gb]}
        for ga in a15 for gb in b5
    ]

    A_mat = np.column_stack([X_prog[:, [names.index(g) for g in a15 if g not in s["remove_A"]]].mean(axis=1) for s in specs])
    B_mat = np.column_stack([X_prog[:, [names.index(g) for g in b5 if g not in s["remove_B"]]].mean(axis=1) for s in specs])

    del_rows = []
    for pkey, g in obs.groupby("patient_key", sort=True):
        if len(g) < cfg["minimum_cells"]:
            continue
        ii = g.index.to_numpy()
        z = _nuisance_design(g)
        for metric, design in [("raw_Spearman", None), ("depth_MT_partial_rank", z)]:
            ra, rb = _rank_cols(A_mat[ii]), _rank_cols(B_mat[ii])
            if design is not None:
                ra, rb = _residualize(ra, design), _residualize(rb, design)
            ra -= ra.mean(axis=0)
            rb -= rb.mean(axis=0)
            den = np.sqrt((ra * ra).sum(axis=0) * (rb * rb).sum(axis=0))
            cors = np.divide((ra * rb).sum(axis=0), den, out=np.full(len(specs), np.nan), where=den > 1e-9)
            for j, sp_meta in enumerate(specs):
                del_rows.append({
                    "patient_key": pkey,
                    "stratum": g.iloc[0]["stratum"],
                    "n_cells": len(g),
                    "specification": sp_meta["specification"],
                    "family": sp_meta["family"],
                    "metric": metric,
                    "correlation": float(cors[j]),
                    "delta_from_original": float(cors[j] - cors[0]),
                })
    pd.DataFrame(del_rows).to_csv(out_dir / "patient_program_deletions.tsv", sep="\t", index=False)

    # Exact Law of Total Covariance decomposition if state assignments are present
    state_col = "accepted_state" if "accepted_state" in obs.columns else None
    if state_col is not None:
        cov_rows = []
        for pkey, g in obs[obs["stratum"] == "main_prechemotherapy"].groupby("patient_key", sort=True):
            if len(g) < cfg["minimum_cells"]:
                continue
            ii = g.index.to_numpy()
            z = _nuisance_design(g)
            u = _residualize(np.column_stack([_rank_cols(A_mat[ii, 0]), _rank_cols(B_mat[ii, 0])]), z)
            u -= u.mean(axis=0)
            den = float(np.sqrt(np.mean(u[:, 0] ** 2) * np.mean(u[:, 1] ** 2)))
            total = float(np.mean(u[:, 0] * u[:, 1]) / den)
            within, between = 0.0, 0.0
            st = g[state_col].to_numpy()
            for lbl in np.unique(st):
                v = u[st == lbl]
                mu = v.mean(axis=0)
                w = len(v) / len(u)
                within += float(w * np.mean((v[:, 0] - mu[0]) * (v[:, 1] - mu[1])) / den)
                between += float(w * mu[0] * mu[1] / den)
            cov_rows.append({
                "patient_key": pkey,
                "total_partial_rank": total,
                "within_state_contribution": within,
                "between_state_contribution": between,
                "within_fraction": within / total if abs(total) > 1e-9 else np.nan,
            })
        pd.DataFrame(cov_rows).to_csv(out_dir / "patient_covariance_decomposition.tsv", sep="\t", index=False)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run primary osteosarcoma caliper nulls and 98 gene-deletion specifications.")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_ROOT / "osteosarcoma_discovery/robustness")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    cfg = json.loads((CONFIG_DIR / "dual_axis_programs.json").read_text(encoding="utf-8"))
    expr_dir = DATA_ROOT / "primary_osteosarcoma/common_expression"
    obs_all = pd.read_csv(expr_dir / "cells.tsv.gz", sep="\t")
    genes = pd.read_csv(expr_dir / "genes.tsv", sep="\t")["gene"].to_numpy()
    X_all = sp.load_npz(expr_dir / "logcp10k_common_genes_float64.npz").tocsr()

    mac_mask = obs_all["lineage"].eq("macrophage").to_numpy()
    obs = obs_all.loc[mac_mask].copy().reset_index(drop=True)
    X_mac = X_all[mac_mask, :]

    run_caliper_nulls(cfg, obs, genes, X_mac, args.output_dir)
    run_gene_deletions_and_covariance(cfg, obs, genes, X_mac, args.output_dir)
    print(f"[done] Wrote robustness and caliper-null tables to {args.output_dir}")


if __name__ == "__main__":
    main()
