"""Add negative controls (no_change, context_mean) to SOTA LODO comparison outputs.

Reads ``selected_drugs.json`` and the existing ``sota_lodo_per_drug_metrics.csv``
from ``--sota-dir`` (without modifying or interrupting any running SOTA job),
reconstructs the exact same fold splits, non-floor 2,000 fold-train HVGs, and
dataset-specific ``(floor, cap)`` parameters used by ``compare_lodo_sota_models.py``,
and computes:

  - ``no_change``    (Sci-Plex-3 & D-SPIN): predict all-zero LFC
  - ``context_mean`` (Sci-Plex-3 & D-SPIN): fold-train mean LFC on the same HVGs

Writes non-destructive merged tables under ``--sota-dir``:
  - ``sota_lodo_controls_only.csv``
  - ``sota_lodo_per_drug_with_controls.csv``
  - ``sota_lodo_macro_with_controls.csv``

Run from EPPT root (after or alongside ``compare_lodo_sota_models.py``)::

    .venv/bin/python scripts/model_result_comparison/helpers/add_sota_controls.py
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from eppt.utils import compute_split_lfc_targets  # noqa: E402
from scripts.model_result_comparison.compare_lodo_sota_models import (  # noqa: E402
    DSPIN_DEFAULTS,
    SCIPLEX_DEFAULTS,
    DatasetSpec,
    discover_dataset_folds,
    load_dataset_drugs,
    load_lfc_compression_params,
    read_fold_indices,
    select_fold_hvgs,
)
from scripts.model_result_comparison.compare_loso_baselines import (  # noqa: E402
    evaluate_predictions,
)

METHOD_ORDER = (
    "eppt",
    "scbalflow",
    "chemcpa",
    "context_mean",
    "no_change",
)


def build_macro_with_controls(df: pd.DataFrame) -> pd.DataFrame:
    scopes = [("all_drugs", df)]
    for ds_name in ("sciplex3", "dspin"):
        sub = df[df["dataset"] == ds_name]
        if not sub.empty:
            scopes.append((ds_name, sub))

    rows = []
    seen_methods = list(METHOD_ORDER) + [
        m for m in df["method"].unique() if m not in METHOD_ORDER
    ]
    for scope_name, scope_df in scopes:
        for method in seen_methods:
            m_df = scope_df[scope_df["method"] == method]
            if m_df.empty:
                continue
            entry = {
                "scope": scope_name,
                "method": method,
                "n_drugs": int(len(m_df)),
            }
            for metric in ("huber", "spearman", "pearson", "mse", "changed_huber"):
                vals = m_df[metric].dropna().to_numpy(dtype=np.float64)
                entry[f"{metric}_mean"] = float(np.mean(vals)) if len(vals) else float("nan")
                entry[f"{metric}_std"] = (
                    float(np.std(vals, ddof=1))
                    if len(vals) > 1
                    else (0.0 if len(vals) == 1 else float("nan"))
                )
            rows.append(entry)
    return pd.DataFrame(rows)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sota-dir",
        default=str(ROOT / "model_output/baseline_comparison/lodo_sota_comparison"),
        help="Directory containing selected_drugs.json and sota_lodo_per_drug_metrics.csv",
    )
    parser.add_argument("--n-hvgs", type=int, default=2000)
    parser.add_argument("--sciplex-phase", choices=["1", "2"], default="1")
    parser.add_argument("--sciplex-lodo-dir", default=SCIPLEX_DEFAULTS["lodo_dir"])
    parser.add_argument("--dspin-lodo-dir", default=DSPIN_DEFAULTS["lodo_dir"])
    parser.add_argument("--sciplex-lfc-params", default=SCIPLEX_DEFAULTS["lfc_params_json"])
    parser.add_argument("--dspin-lfc-params", default=DSPIN_DEFAULTS["lfc_params_json"])
    return parser.parse_args()


def main():
    args = parse_args()
    sota_dir = Path(args.sota_dir)
    sel_path = sota_dir / "selected_drugs.json"
    if not sel_path.is_file():
        raise FileNotFoundError(f"Missing {sel_path}")
    with open(sel_path) as f:
        selected = json.load(f)["drugs"]

    specs = {
        "sciplex3": DatasetSpec(
            name="sciplex3",
            h5ad_path=SCIPLEX_DEFAULTS["h5ad"],
            genelist_dir=SCIPLEX_DEFAULTS["genelist_dir"],
            split_json=SCIPLEX_DEFAULTS["split_json"],
            smiles_json=SCIPLEX_DEFAULTS["smiles_json"],
            scgpt_embeddings=SCIPLEX_DEFAULTS["scgpt_embeddings"],
            lodo_dir=args.sciplex_lodo_dir,
            bulkformer_paths=SCIPLEX_DEFAULTS["bulkformer_paths"],
            condition_col="perturbation",
            control_value="control",
            sample_col="plate",
            celltype_col="cell_line",
            checkpoint_filename=f"phase{args.sciplex_phase}.pt",
            signif_csv=SCIPLEX_DEFAULTS["signif_csv"],
            lfc_params_json=args.sciplex_lfc_params,
            default_floor=SCIPLEX_DEFAULTS["default_floor"],
            default_cap=SCIPLEX_DEFAULTS["default_cap"],
        ),
        "dspin": DatasetSpec(
            name="dspin",
            h5ad_path=DSPIN_DEFAULTS["h5ad"],
            genelist_dir=DSPIN_DEFAULTS["genelist_dir"],
            split_json=DSPIN_DEFAULTS["split_json"],
            smiles_json=DSPIN_DEFAULTS["smiles_json"],
            scgpt_embeddings=DSPIN_DEFAULTS["scgpt_embeddings"],
            lodo_dir=args.dspin_lodo_dir,
            bulkformer_paths=DSPIN_DEFAULTS["bulkformer_paths"],
            condition_col="condition_merged",
            control_value="CONTROL",
            sample_col="sample_batch",
            celltype_col="cell_type_coarse",
            checkpoint_filename="checkpoint.pt",
            signif_csv=DSPIN_DEFAULTS["signif_csv"],
            lfc_params_json=args.dspin_lfc_params,
            default_floor=DSPIN_DEFAULTS["default_floor"],
            default_cap=DSPIN_DEFAULTS["default_cap"],
        ),
    }

    control_rows = []
    for ds_name, chosen_drugs in selected.items():
        if ds_name not in specs or not chosen_drugs:
            continue
        spec = specs[ds_name]
        print(f"\n=== Computing controls for {ds_name.upper()}: {chosen_drugs} ===")
        lfc_floor, lfc_cap = load_lfc_compression_params(spec)
        all_drugs, _ = load_dataset_drugs(spec)
        available_folds = discover_dataset_folds(spec, all_drugs)

        adata = sc.read_h5ad(spec.h5ad_path)
        adata.obs[spec.condition_col] = (
            adata.obs[spec.condition_col].astype(str).str.strip()
        )
        adata.obs[spec.celltype_col] = (
            adata.obs[spec.celltype_col].astype(str).str.strip()
        )
        perturbations = np.asarray(adata.obs[spec.condition_col], dtype=str)
        cell_types = np.asarray(adata.obs[spec.celltype_col], dtype=str)

        for heldout_drug in chosen_drugs:
            _, assignments_path = available_folds[heldout_drug]
            fold_train_indices, _, heldout_indices = read_fold_indices(
                spec,
                assignments_path,
                perturbations,
                heldout_drug,
                all_drugs,
                cell_types,
            )
            train_control_indices = fold_train_indices[
                perturbations[fold_train_indices] == spec.control_value
            ]

            eval_indices = np.concatenate([train_control_indices, heldout_indices])
            n_ctrl = len(train_control_indices)
            eval_split_masks = {
                "train": np.arange(len(eval_indices)) < n_ctrl,
                "heldout": np.arange(len(eval_indices)) >= n_ctrl,
            }
            heldout_targets, ctrl_ref = compute_split_lfc_targets(
                adata=adata[eval_indices].copy(),
                condition_col=spec.condition_col,
                control_value=spec.control_value,
                perturbed_value=[heldout_drug],
                sample_col=spec.sample_col,
                celltype_col=spec.celltype_col,
                split_masks=eval_split_masks,
                return_control=True,
                floor=lfc_floor,
                cap=lfc_cap,
            )
            hvg_idx = select_fold_hvgs(
                adata,
                fold_train_indices,
                args.n_hvgs,
                ctrl_ref=ctrl_ref,
                lfc_floor=lfc_floor,
            )
            test_y_hvg = heldout_targets[n_ctrl:].numpy()[:, hvg_idx]
            heldout_groups = perturbations[heldout_indices]

            # 1) no_change (all-zero baseline)
            t0 = time.time()
            m_zero = evaluate_predictions(
                np.zeros_like(test_y_hvg), test_y_hvg, heldout_groups
            )
            control_rows.append(
                {
                    "dataset": ds_name,
                    "heldout_drug": heldout_drug,
                    "method": "no_change",
                    "n_cells": int(len(heldout_indices)),
                    "n_genes_eval": int(len(hvg_idx)),
                    "huber": float(np.mean(m_zero["huber"])),
                    "spearman": float(np.mean(m_zero["spearman"])),
                    "pearson": float(np.mean(m_zero["pearson"])),
                    "mse": float(np.mean(m_zero["mse"])),
                    "changed_huber": float(np.nanmean(m_zero["changed_huber"])),
                    "elapsed_seconds": float(time.time() - t0),
                }
            )

            # 2) context_mean (fold-train mean LFC on the same 2,000 HVGs)
            t0 = time.time()
            train_drugs_present = sorted(
                {
                    d
                    for d in perturbations[fold_train_indices]
                    if d != spec.control_value
                }
            )
            train_y_hvg = compute_split_lfc_targets(
                adata=adata[fold_train_indices, hvg_idx].copy(),
                condition_col=spec.condition_col,
                control_value=spec.control_value,
                perturbed_value=train_drugs_present,
                sample_col=spec.sample_col,
                celltype_col=spec.celltype_col,
                split_masks={"train": np.ones(len(fold_train_indices), dtype=bool)},
                floor=lfc_floor,
                cap=lfc_cap,
            ).numpy()
            cm_pred = np.broadcast_to(
                train_y_hvg.mean(axis=0, keepdims=True), test_y_hvg.shape
            ).copy()
            m_cm = evaluate_predictions(cm_pred, test_y_hvg, heldout_groups)
            control_rows.append(
                {
                    "dataset": ds_name,
                    "heldout_drug": heldout_drug,
                    "method": "context_mean",
                    "n_cells": int(len(heldout_indices)),
                    "n_genes_eval": int(len(hvg_idx)),
                    "huber": float(np.mean(m_cm["huber"])),
                    "spearman": float(np.mean(m_cm["spearman"])),
                    "pearson": float(np.mean(m_cm["pearson"])),
                    "mse": float(np.mean(m_cm["mse"])),
                    "changed_huber": float(np.nanmean(m_cm["changed_huber"])),
                    "elapsed_seconds": float(time.time() - t0),
                }
            )

            print(
                f"  [{heldout_drug}] no_change Huber={control_rows[-2]['huber']:.4f} | "
                f"context_mean Huber={control_rows[-1]['huber']:.4f} "
                f"rho={control_rows[-1]['spearman']:.4f} r={control_rows[-1]['pearson']:.4f}"
            )

    df_ctrl = pd.DataFrame(control_rows)
    df_ctrl.to_csv(sota_dir / "sota_lodo_controls_only.csv", index=False)

    existing_path = sota_dir / "sota_lodo_per_drug_metrics.csv"
    if existing_path.is_file():
        df_sota = pd.read_csv(existing_path)
        df_sota = df_sota[
            ~df_sota["method"].isin(["no_change", "context_mean"])
        ]
        df_merged = pd.concat([df_sota, df_ctrl], ignore_index=True)
    else:
        df_merged = df_ctrl

    order_rank = {m: i for i, m in enumerate(METHOD_ORDER)}
    df_merged["_rank"] = df_merged["method"].map(lambda m: order_rank.get(m, 99))
    df_merged = (
        df_merged.sort_values(["dataset", "heldout_drug", "_rank"])
        .drop(columns=["_rank"])
        .reset_index(drop=True)
    )
    df_macro = build_macro_with_controls(df_merged)

    df_merged.to_csv(sota_dir / "sota_lodo_per_drug_with_controls.csv", index=False)
    df_macro.to_csv(sota_dir / "sota_lodo_macro_with_controls.csv", index=False)

    print("\n" + "=" * 96)
    print("MERGED PER-DRUG METRICS (with negative controls)")
    print("=" * 96)
    print(
        df_merged[
            ["dataset", "heldout_drug", "method", "n_cells", "huber", "spearman", "pearson"]
        ].to_string(index=False, float_format=lambda v: f"{v:.4f}")
    )

    print("\n" + "=" * 96)
    print("MACRO STATS PER METHOD (mean ± sample SD across held-out drugs)")
    print("=" * 96)
    print(
        f"  {'Scope':10s}  {'Method':18s}  {'N':>2s}  "
        f"{'Huber':>15s}  {'Spearman rho':>15s}  {'Pearson r':>15s}"
    )
    print(f"  {'-' * 10}  {'-' * 18}  {'-' * 2}  {'-' * 15}  {'-' * 15}  {'-' * 15}")
    for _, row in df_macro.iterrows():
        hub = f"{row['huber_mean']:.4f}±{row['huber_std']:.4f}"
        rho = f"{row['spearman_mean']:.4f}±{row['spearman_std']:.4f}"
        pr = f"{row['pearson_mean']:.4f}±{row['pearson_std']:.4f}"
        print(
            f"  {row['scope']:10s}  {row['method']:18s}  {int(row['n_drugs']):>2d}  "
            f"{hub:>15s}  {rho:>15s}  {pr:>15s}"
        )

    print(f"\nSaved control & merged CSVs under {sota_dir}")


if __name__ == "__main__":
    main()
