#!/usr/bin/env python3
"""Continuous response-profile error decomposition evaluator (Section 3.4, Eq. 3, Tables 4 & 5).

Decomposes held-out test response-profile MSE exactly into:
    MSE = Gene-level offset error + Unexplained contrast error + Amplitude error
        = mean((m_hat - m)^2) + sigma_delta^2 * (1 - rho^2) + sigma_delta^2 * (eta - rho)^2

Supports two modes:
  1. ``relay-checkpoint``: directly predicts continuous profiles using a verified
     RELAY checkpoint (`RelayEngine.predict_profiles`) and compares against observed
     test response `.npz` matrices.
  2. ``predicted-npz``: evaluates ANY model's predicted continuous profile `.npz`
     (containing arrays `profiles`, `perturbations`, `genes`) against observed test
     response `.npz` matrices (with optional `train_gene_means`).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO_SRC = Path(__file__).resolve().parents[1] / "src"
if REPO_SRC.is_dir() and str(REPO_SRC) not in sys.path:
    sys.path.insert(0, str(REPO_SRC))

from relay import DEFAULT_HF_REPO, RelayEngine, compute_profile_decomposition, equal_cell_mean


def _load_profile_npz(path: Path) -> tuple[np.ndarray, list[str], list[str], np.ndarray | None]:
    with np.load(path, allow_pickle=False) as data:
        profiles = np.asarray(data["profiles"], dtype=np.float64)
        perts = [str(x).strip().upper() for x in data["perturbations"].tolist()]
        genes = [str(x).strip().upper() for x in data["genes"].tolist()]
        train_means = (
            np.asarray(data["train_gene_means"], dtype=np.float64)
            if "train_gene_means" in data.files
            else None
        )
    return profiles, perts, genes, train_means


def _align_matrix(
    src_mat: np.ndarray,
    src_perts: list[str],
    src_genes: list[str],
    tgt_perts: list[str],
    tgt_genes: list[str],
) -> np.ndarray:
    p_idx = {p: i for i, p in enumerate(src_perts)}
    g_idx = {g: i for i, g in enumerate(src_genes)}
    rows = [p_idx[p] for p in tgt_perts]
    cols = [g_idx[g] for g in tgt_genes]
    return src_mat[np.ix_(rows, cols)]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)

    p_relay = sub.add_parser("relay-checkpoint", help="Evaluate RELAY checkpoint continuous profiles")
    p_relay.add_argument("--model-root", default="perturbqa-samecell-v1")
    p_relay.add_argument("--repo-id", default=DEFAULT_HF_REPO)
    p_relay.add_argument("--cells", nargs="+", default=["k562", "hepg2", "jurkat", "rpe1"])
    p_relay.add_argument("--observed-pattern", required=True, help="Path template with {cell} to observed test .npz")
    p_relay.add_argument("--threads", type=int, default=8)
    p_relay.add_argument("--report-out", type=Path, default=None)

    p_npz = sub.add_parser("predicted-npz", help="Evaluate arbitrary predicted .npz response matrices")
    p_npz.add_argument("--cells", nargs="+", required=True)
    p_npz.add_argument("--observed-pattern", required=True)
    p_npz.add_argument("--predicted-pattern", required=True)
    p_npz.add_argument("--report-out", type=Path, default=None)

    args = parser.parse_args()
    per_cell: dict[str, dict[str, float]] = {}

    if args.mode == "relay-checkpoint":
        engine = RelayEngine.from_pretrained(
            args.model_root,
            repo_id=args.repo_id,
            verify_sha256=True,
            threads=args.threads,
        )
        for cell in args.cells:
            obs, obs_perts, obs_genes, obs_tr_means = _load_profile_npz(
                Path(args.observed_pattern.format(cell=cell))
            )
            pred_bundle = engine.predict_profiles(cell, obs_perts)
            pred_genes = [g.upper() for g in pred_bundle["genes"]]  # type: ignore[union-attr]
            g_idx = {g: i for i, g in enumerate(pred_genes)}
            cols = [g_idx[g] for g in obs_genes]
            pred_mat = np.asarray(pred_bundle["signed_profile"], dtype=np.float64)[:, cols]
            tr_means = (
                obs_tr_means
                if obs_tr_means is not None
                else np.asarray(pred_bundle["signed_mean"], dtype=np.float64)[cols]
            )
            per_cell[cell] = compute_profile_decomposition(obs, pred_mat, train_gene_means=tr_means)
    else:
        for cell in args.cells:
            obs, obs_perts, obs_genes, tr_means = _load_profile_npz(
                Path(args.observed_pattern.format(cell=cell))
            )
            pred_raw, pred_perts, pred_genes, _ = _load_profile_npz(
                Path(args.predicted_pattern.format(cell=cell))
            )
            pred_mat = _align_matrix(pred_raw, pred_perts, pred_genes, obs_perts, obs_genes)
            per_cell[cell] = compute_profile_decomposition(obs, pred_mat, train_gene_means=tr_means)

    summary_keys = (
        "mse_x1e3",
        "mae_x1e2",
        "gene_level_error_x1e3",
        "amplitude_error_x1e3",
        "unexplained_error_x1e3",
        "slope",
        "rho",
        "eta",
        "eta_over_rho",
        "per_perturbation_r",
        "per_gene_r",
        "mse_mean_restored_x1e3",
        "mse_mean_and_oracle_amplitude_x1e3",
    )
    report = {
        "mode": args.mode,
        "cells": args.cells,
        "per_cell": per_cell,
        "equal_cell_mean": equal_cell_mean(per_cell, summary_keys),
    }

    lines = [
        "| Cell | MSE (x1e3) | Gene-level | Amplitude | Unexplained | Slope | rho | eta | Per-pert r | Per-gene r |",
        "| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for cell in args.cells:
        r = per_cell[cell]
        lines.append(
            f"| {cell.upper()} | {r['mse_x1e3']:.3f} | {r['gene_level_error_x1e3']:.3f} | "
            f"{r['amplitude_error_x1e3']:.3f} | {r['unexplained_error_x1e3']:.3f} | "
            f"{r['slope']:.3f} | {r['rho']:.3f} | {r['eta']:.3f} | "
            f"{r['per_perturbation_r']:.4f} | {r['per_gene_r']:.4f} |"
        )
    m = report["equal_cell_mean"]
    lines.append(
        f"| **Mean** | **{m['mse_x1e3']:.3f}** | **{m['gene_level_error_x1e3']:.3f}** | "
        f"**{m['amplitude_error_x1e3']:.3f}** | **{m['unexplained_error_x1e3']:.3f}** | "
        f"**{m['slope']:.3f}** | **{m['rho']:.3f}** | **{m['eta']:.3f}** | "
        f"**{m['per_perturbation_r']:.4f}** | **{m['per_gene_r']:.4f}** |"
    )
    print("\n".join(lines))

    if args.report_out is not None:
        args.report_out.parent.mkdir(parents=True, exist_ok=True)
        args.report_out.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"\n[eval_profile] Wrote full JSON report -> {args.report_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
