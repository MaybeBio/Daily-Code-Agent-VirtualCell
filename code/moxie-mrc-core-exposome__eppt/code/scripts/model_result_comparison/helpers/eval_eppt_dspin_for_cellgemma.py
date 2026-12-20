#!/usr/bin/env python3
"""Evaluate EPPT V5 LODO checkpoints across all 33 D-SPIN folds on all 3 metric suites.

Strictly isolated helper script for the CellGemma vs EPPT D-SPIN investigation.
Runs under the main EPPT ``.venv`` and writes ONLY under:
  ``model_output/baseline_comparison/lodo_sota_comparison/cellgemma_dspin/``

Outputs:
  - ``eppt_dspin_33fold_3suite_metrics.csv`` — all 3 metric suites per fold:
      * Suite 1 (SOTA 2,000 non-floor fold-train HVGs: Huber, Pearson, Spearman)
      * Suite 2 (EPPT full 21,145-gene ``|true LFC| > 1.0`` + 14.5k protein-coding sensitivity)
      * Suite 3 (CellGemma / cell-eval 14.5k protein-coding expression shifts:
        Pearson Δ, Wilcoxon & |delta| DEG20/DEG100, DE Spearman LFC, ROC-AUC/PR-AUC,
        Overlap@100/@50/@20)
  - ``eppt_pseudobulk_preds.npz`` — compact per-(fold, cell_type) mean LFC predictions
    (~11 MB) so EPPT inference never needs to be repeated for future post-hoc metrics.

Run from EPPT root (use ``--device cpu`` if CellGemma is concurrently using MPS)::

    .venv/bin/python scripts/model_result_comparison/helpers/eval_eppt_dspin_for_cellgemma.py --device cpu
"""

from __future__ import annotations

import argparse
import gc
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from scipy import sparse

from eppt.utils import compute_split_lfc_targets, load_scgpt_embeddings  # noqa: E402
from scripts.model_result_comparison.compare_lodo_baselines import (  # noqa: E402
    STRING_NPZ,
    TRRUST_NPZ,
    evaluate_checkpoint,
)
from scripts.model_result_comparison.compare_lodo_sota_models import (  # noqa: E402
    DSPIN_DEFAULTS,
    DatasetSpec,
    discover_dataset_folds,
    load_dataset_drugs,
    load_lfc_compression_params,
    make_gnn_inputs,
    read_fold_indices,
    select_fold_hvgs,
)
from scripts.model_result_comparison.helpers.cellgemma_dspin_3suite_lib import (  # noqa: E402
    DEFAULT_CG_VOCAB_JSON,
    DEFAULT_DEG_CACHE,
    DEFAULT_OUT_DIR,
    DSPIN_LFC_PARAMS_JSON,
    DSPIN_LODO_DIR,
    build_wilcoxon_deg_cache,
    evaluate_suite1_sota_hvg,
    evaluate_suite2_eppt_full_lfc,
    evaluate_suite3_cellgemma_celleval,
    get_protein_mask,
    load_cellgemma_protein_vocab,
    load_wilcoxon_deg_cache,
    safe_key,
)

DEFAULT_OUTPUT = DEFAULT_OUT_DIR / "eppt_dspin_33fold_3suite_metrics.csv"
DEFAULT_PRED_CACHE = DEFAULT_OUT_DIR / "eppt_pseudobulk_preds.npz"


def resolve_device(choice: str) -> torch.device:
    if choice == "auto":
        if torch.cuda.is_available():
            return torch.device("cuda")
        if torch.backends.mps.is_available():
            return torch.device("mps")
        return torch.device("cpu")
    return torch.device(choice)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--pred-cache", type=Path, default=DEFAULT_PRED_CACHE)
    parser.add_argument("--deg-cache", type=Path, default=DEFAULT_DEG_CACHE)
    parser.add_argument("--cg-vocab-json", type=Path, default=DEFAULT_CG_VOCAB_JSON)
    parser.add_argument("--n-hvgs", type=int, default=2000)
    parser.add_argument("--batch-size", type=int, default=256)
    parser.add_argument(
        "--device", choices=["auto", "cuda", "mps", "cpu"], default="cpu"
    )
    parser.add_argument("--dspin-lodo-dir", default=str(DSPIN_LODO_DIR))
    parser.add_argument("--dspin-lfc-params", default=str(DSPIN_LFC_PARAMS_JSON))
    parser.add_argument("--string-npz", default=STRING_NPZ)
    parser.add_argument("--trrust-npz", default=TRRUST_NPZ)
    parser.add_argument(
        "--drugs",
        nargs="*",
        default=None,
        help="Optional subset of held-out D-SPIN drugs (default: all 33 LODO folds)",
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Skip drugs already saved in --output and append remaining folds",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    device = resolve_device(args.device)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.pred_cache.parent.mkdir(parents=True, exist_ok=True)

    # Auto-build Wilcoxon DEG cache if it does not exist yet
    if not args.deg_cache.is_file():
        print(f"Wilcoxon DEG cache not found at {args.deg_cache}; building now...")
        build_wilcoxon_deg_cache(
            cache_path=args.deg_cache,
            lodo_dir=Path(args.dspin_lodo_dir),
            vocab_json=args.cg_vocab_json,
            drugs=args.drugs,
        )

    spec = DatasetSpec(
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
    )

    lfc_floor, lfc_cap = load_lfc_compression_params(spec)
    all_drugs, pool_33 = load_dataset_drugs(spec)
    available_folds = discover_dataset_folds(spec, all_drugs)

    if args.drugs:
        target_drugs = [d.strip() for d in args.drugs if d.strip()]
    else:
        target_drugs = sorted(d for d in pool_33 if d in available_folds)

    print(
        f"EPPT D-SPIN 3-Suite LODO eval: {len(target_drugs)} folds | device={device} | "
        f"output={args.output}"
    )

    cg_protein_genes = load_cellgemma_protein_vocab(args.cg_vocab_json)

    print(f"Loading {spec.h5ad_path} and scGPT embeddings...")
    sc_emb_tensor, embedding_dim, adata = load_scgpt_embeddings(
        h5ad_path=spec.h5ad_path,
        cache_path=spec.scgpt_embeddings,
    )
    sc_embeddings = sc_emb_tensor.cpu().numpy()
    adata.obs[spec.condition_col] = (
        adata.obs[spec.condition_col].astype(str).str.strip()
    )
    adata.obs[spec.celltype_col] = adata.obs[spec.celltype_col].astype(str).str.strip()
    perturbations = np.asarray(adata.obs[spec.condition_col], dtype=str)
    cell_types = np.asarray(adata.obs[spec.celltype_col], dtype=str)

    protein_mask = get_protein_mask(adata, cg_protein_genes)
    print(
        f"  D-SPIN genes matching CellGemma protein-coding vocab: "
        f"{int(protein_mask.sum()):,} / {adata.n_vars:,}"
    )

    deg_cache = load_wilcoxon_deg_cache(
        cache_path=args.deg_cache, expected_protein_mask=protein_mask
    )

    cell_types_sorted = sorted(set(cell_types))
    cell_line_to_idx = {ct: i for i, ct in enumerate(cell_types_sorted)}

    print("Loading EPPT GNN + BulkFormer inputs...")
    compound_mask, control_idx, perturb_name_to_idx, base_gnn_x, gnn_x = (
        make_gnn_inputs(spec, all_drugs, args.string_npz, args.trrust_npz)
    )
    idx_to_tissue = {
        i: ct
        for ct, i in cell_line_to_idx.items()
        if not isinstance(gnn_x, dict) or ct in gnn_x
    }

    rows: list[dict] = []
    done_drugs: set[str] = set()
    pb_arrays: dict[str, np.ndarray] = {}
    pb_manifest: list[dict] = []

    if args.resume and args.output.is_file():
        prev = pd.read_csv(args.output)
        rows = prev.to_dict(orient="records")
        done_drugs = set(prev["heldout_drug"].astype(str))
        print(f"  Resuming with {len(done_drugs)} completed folds from {args.output.name}")
        if args.pred_cache.is_file():
            with np.load(args.pred_cache, allow_pickle=False) as old_pb:
                for k in old_pb.files:
                    if k != "manifest_json":
                        pb_arrays[k] = np.asarray(old_pb[k])
                if "manifest_json" in old_pb.files:
                    pb_manifest = json.loads(str(old_pb["manifest_json"]))

    eppt_bsz = min(args.batch_size, 64) if device.type == "mps" else args.batch_size

    for f_idx, heldout_drug in enumerate(target_drugs, start=1):
        if heldout_drug in done_drugs:
            print(
                f"[eppt {f_idx:2d}/{len(target_drugs)}] Skipping already completed: {heldout_drug}"
            )
            continue

        t0 = time.time()
        ckpt_path, assignments_path = available_folds[heldout_drug]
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
        test_y_full = heldout_targets[n_ctrl:].numpy()
        heldout_groups = perturbations[heldout_indices]
        heldout_cts = cell_types[heldout_indices]
        present_cts = sorted(set(heldout_cts))

        hvg_idx = select_fold_hvgs(
            adata,
            fold_train_indices,
            args.n_hvgs,
            ctrl_ref=ctrl_ref,
            lfc_floor=lfc_floor,
        )
        test_y_hvg = test_y_full[:, hvg_idx]

        ctrl_matrix = torch.stack(
            [
                torch.as_tensor(ctrl_ref[ct], dtype=torch.float32)
                for ct in sorted(cell_line_to_idx, key=cell_line_to_idx.get)
            ]
        )
        heldout_x = torch.as_tensor(
            sc_embeddings[heldout_indices], dtype=torch.float32
        )
        heldout_y_t = torch.as_tensor(test_y_full, dtype=torch.float32)
        heldout_pidx = torch.as_tensor(
            [perturb_name_to_idx.get(d, control_idx) for d in heldout_groups],
            dtype=torch.long,
        )
        heldout_cl_idx = torch.as_tensor(
            [cell_line_to_idx[ct] for ct in heldout_cts], dtype=torch.long
        )

        eppt_raw = evaluate_checkpoint(
            checkpoint_path=ckpt_path,
            heldout_indices=heldout_indices,
            heldout_x=heldout_x,
            heldout_y=heldout_y_t,
            heldout_perturb_idx=heldout_pidx,
            heldout_cell_line_idx=heldout_cl_idx,
            embedding_dim=embedding_dim,
            n_genes=adata.n_vars,
            compound_mask=compound_mask,
            base_gnn_x=base_gnn_x,
            gnn_x=gnn_x,
            idx_to_tissue=idx_to_tissue,
            ctrl_matrix=ctrl_matrix,
            device=device,
            batch_size=eppt_bsz,
            collect_preds=True,
        )
        eppt_preds_full = eppt_raw.pop("preds")

        # Suite 1: SOTA 2,000 non-floor fold-train HVGs
        s1_met = evaluate_suite1_sota_hvg(
            preds_hvg=eppt_preds_full[:, hvg_idx],
            true_hvg=test_y_hvg,
            is_no_change=False,
        )

        # Suite 2: EPPT Full 21,145-gene |LFC| > 1.0 (+ 14.5k PC sensitivity & full-panel)
        s2_met = evaluate_suite2_eppt_full_lfc(
            preds_full=eppt_preds_full,
            true_full=test_y_full,
            heldout_cts=heldout_cts,
            protein_mask=protein_mask,
            thresh=1.0,
        )

        # Suite 3: Verbatim CellGemma / cell-eval (14,501 PC genes, native PB counts -> CP10K -> log1p)
        protein_idx = np.flatnonzero(protein_mask)
        counts_pc = adata.layers["counts"][:, protein_idx]
        if sparse.issparse(counts_pc):
            counts_pc = counts_pc.tocsr()

        def _counts_to_pb_log1p(sub_c, target_sum: float = 10000.0) -> np.ndarray:
            c_sum = np.asarray(sub_c.sum(axis=0), dtype=np.float64).ravel()
            tot = float(c_sum.sum())
            if tot <= 0.0:
                return np.zeros_like(c_sum, dtype=np.float32)
            return np.log1p(c_sum * (target_sum / tot)).astype(np.float32)

        ctrl_by_ct: dict[str, np.ndarray] = {}
        true_by_ct: dict[str, np.ndarray] = {}
        pred_by_ct: dict[str, np.ndarray] = {}
        counts_by_ct: dict[str, int] = {}
        eps = 1e-6
        for ct in present_cts:
            ct_ctrl_idx = train_control_indices[cell_types[train_control_indices] == ct]
            ct_held_mask = heldout_cts == ct
            ct_held_idx = heldout_indices[ct_held_mask]

            ctrl_pb_pc = _counts_to_pb_log1p(counts_pc[ct_ctrl_idx])
            true_pb_pc = _counts_to_pb_log1p(counts_pc[ct_held_idx])
            lfc_pred_ct = eppt_preds_full[ct_held_mask].mean(axis=0).astype(np.float32)
            pred_pb_pc = np.maximum(
                0.0,
                (ctrl_pb_pc.astype(np.float64) + eps)
                * np.power(2.0, lfc_pred_ct[protein_idx].astype(np.float64))
                - eps,
            ).astype(np.float32)

            ctrl_expr_full = np.zeros(adata.n_vars, dtype=np.float32)
            true_expr_full = np.zeros(adata.n_vars, dtype=np.float32)
            pred_expr_full = np.zeros(adata.n_vars, dtype=np.float32)
            ctrl_expr_full[protein_idx] = ctrl_pb_pc
            true_expr_full[protein_idx] = true_pb_pc
            pred_expr_full[protein_idx] = pred_pb_pc

            ctrl_by_ct[ct] = ctrl_expr_full
            true_by_ct[ct] = true_expr_full
            pred_by_ct[ct] = pred_expr_full
            counts_by_ct[ct] = int(len(ct_held_idx))

            # Cache compact pseudobulk LFC prediction per (drug, cell_type)
            pk = f"lfc__{safe_key(heldout_drug)}__{safe_key(ct)}"
            pb_arrays[pk] = lfc_pred_ct
            pb_manifest.append(
                {
                    "heldout_drug": heldout_drug,
                    "cell_type": ct,
                    "key": pk,
                    "n_cells": int(len(ct_held_idx)),
                }
            )

        s3_met = evaluate_suite3_cellgemma_celleval(
            heldout_drug=heldout_drug,
            pred_by_ct=pred_by_ct,
            true_by_ct=true_by_ct,
            ctrl_by_ct=ctrl_by_ct,
            cell_counts_by_ct=counts_by_ct,
            protein_mask=protein_mask,
            deg_cache=deg_cache,
        )

        elapsed = time.time() - t0
        row = {
            "dataset": "dspin",
            "heldout_drug": heldout_drug,
            "method": "eppt",
            "n_cells": int(len(heldout_indices)),
            "n_genes_hvg": int(len(hvg_idx)),
            **s1_met,
            **s2_met,
            **s3_met,
            "elapsed_seconds": float(elapsed),
        }
        rows.append(row)
        pd.DataFrame(rows).to_csv(args.output, index=False)

        # Save incremental compact pseudobulk cache
        pb_save = dict(pb_arrays)
        pb_save["manifest_json"] = np.array(json.dumps(pb_manifest))
        np.savez_compressed(args.pred_cache, **pb_save)

        print(
            f"[eppt {f_idx:2d}/{len(target_drugs)}] {heldout_drug:30s} | "
            f"S1(2kHVG): H={row['huber']:.4f} r={row['pearson']:.3f} ρ={row['spearman']:.3f} | "
            f"S2(|LFC|>1): H={row['eppt_changed_huber']:.4f} r={row['eppt_changed_pearson']:.3f} ρ={row['eppt_changed_spearman']:.3f} | "
            f"S3(CG): PΔ={row['pearson_delta_all']:.3f} DEρ={row['de_spearman_lfc']:.3f} "
            f"AUC={row['de_roc_auc']:.3f} Ov100={row['overlap_at_100']:.3f} ({elapsed:.1f}s)"
        )

        gc.collect()
        if device.type == "mps":
            torch.mps.empty_cache()
        elif device.type == "cuda":
            torch.cuda.empty_cache()

    df_res = pd.DataFrame(rows)
    df_res.to_csv(args.output, index=False)
    sd = lambda c: df_res[c].std(ddof=1) if len(df_res) > 1 else float("nan")
    print("\n" + "=" * 112)
    print(f"EPPT D-SPIN 3-SUITE SUMMARY (n = {len(df_res)} folds, mean ± sample SD)")
    print("=" * 112)
    print(
        f"  Suite 1 (SOTA 2,000 HVGs) : Huber={df_res['huber'].mean():.4f}±{sd('huber'):.4f}  "
        f"Pearson={df_res['pearson'].mean():.4f}±{sd('pearson'):.4f}  "
        f"Spearman={df_res['spearman'].mean():.4f}±{sd('spearman'):.4f}"
    )
    print(
        f"  Suite 2 (Full 21k |LFC|>1): Huber={df_res['eppt_changed_huber'].mean():.4f}±{sd('eppt_changed_huber'):.4f}  "
        f"Pearson={df_res['eppt_changed_pearson'].mean():.4f}±{sd('eppt_changed_pearson'):.4f}  "
        f"Spearman={df_res['eppt_changed_spearman'].mean():.4f}±{sd('eppt_changed_spearman'):.4f}"
    )
    print(
        f"  Suite 3 (CellGemma 14.5k) : PearsonΔ={df_res['pearson_delta_all'].mean():.4f}±{sd('pearson_delta_all'):.4f}  "
        f"DE_Spearman={df_res['de_spearman_lfc'].mean():.4f}±{sd('de_spearman_lfc'):.4f}  "
        f"ROC-AUC={df_res['de_roc_auc'].mean():.4f}±{sd('de_roc_auc'):.4f}  "
        f"Overlap@100={df_res['overlap_at_100'].mean():.4f}±{sd('overlap_at_100'):.4f}"
    )
    print(f"\nSaved EPPT 3-suite metrics  : {args.output}")
    print(f"Saved EPPT pseudobulk cache : {args.pred_cache}")


if __name__ == "__main__":
    main()
