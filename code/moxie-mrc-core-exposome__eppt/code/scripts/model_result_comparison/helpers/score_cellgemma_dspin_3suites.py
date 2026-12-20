#!/usr/bin/env python3
"""Post-hoc 3-suite scorer for CellGemma & baselines on D-SPIN from cached Stage-1 JSONL.

Performs ZERO LLM generation — reads cached Stage-1 outputs from
``cellgemma_dspin_generations.jsonl`` (528 records: 33 folds x 4 cell types x 4 micro-PBs)
and the shared single-cell Wilcoxon DEG cache ``wilcoxon_deg_cache.npz``, then scores:
  - ``cellgemma_dspin_fit`` (fold-train Eq. M.10 micro-PB calibrated MLP decoder)
  - ``cellgemma_tahoe`` (official pretrained Tahoe decoder; or ``parse``/``dong`` via ``--decoders``)
  - ``mean_shift_expr`` (CellGemma's exact equal-condition fold-train Mean Global prior, residual = 0)
  - ``context_mean`` (EPPT's fold-train global compressed-LFC mean baseline)
  - ``no_change`` (all-zero shift; correlations undefined, ROC-AUC = 0.50, Overlap@K = 0.0)

Computes all 3 metric suites identically to ``run_cellgemma_dspin_lodo.py`` and
``eval_eppt_dspin_for_cellgemma.py`` using Best Practice #3 preprocessing
(raw UMI counts -> 14,501 PC genes -> CP10K -> log1p):
  - Suite 1: SOTA 2,000 non-floor fold-train HVGs (Huber, Pearson, Spearman)
  - Suite 2: EPPT full 21,145-gene ``|true LFC| > 1.0`` (+ 14.5k PC sensitivity & full panel)
  - Suite 3: Verbatim CellGemma / cell-eval 14.5k protein-coding metrics in native PB log1p space

Run from EPPT root (works in either ``.venv`` or ``.venv_cellgemma``)::

    .venv/bin/python scripts/model_result_comparison/helpers/score_cellgemma_dspin_3suites.py

Optional post-hoc sensitivity checks (zero LLM inference)::

    # Check PBMC cytokine pretrained decoders:
    .venv/bin/python scripts/model_result_comparison/helpers/score_cellgemma_dspin_3suites.py \\
      --decoders parse dong --no-baselines \\
      --output model_output/baseline_comparison/lodo_sota_comparison/cellgemma_dspin/cellgemma_dspin_pbmc_decoders_3suite_metrics.csv

    # Check 2k-token truncation sensitivity:
    .venv/bin/python scripts/model_result_comparison/helpers/score_cellgemma_dspin_3suites.py \\
      --max-tokens 2000 --no-baselines \\
      --output model_output/baseline_comparison/lodo_sota_comparison/cellgemma_dspin/cellgemma_dspin_2k_trunc_3suite_metrics.csv
"""

from __future__ import annotations

import argparse
import gc
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from scripts.model_result_comparison.helpers.cellgemma_dspin_3suite_lib import (  # noqa: E402
    CELLTYPE_COL,
    CONDITION_COL,
    CONTROL_VALUE,
    DEFAULT_CG_VOCAB_JSON,
    DEFAULT_DEG_CACHE,
    DEFAULT_OUT_DIR,
    DSPIN_H5AD,
    DSPIN_LFC_PARAMS_JSON,
    DSPIN_LODO_DIR,
    DSPIN_SIGNIF_CSV,
    DSPIN_SPLIT_JSON,
    REPORT_TO_DATASET_DRUG,
    build_wilcoxon_deg_cache,
    evaluate_suite1_sota_hvg,
    evaluate_suite2_eppt_full_lfc,
    evaluate_suite3_cellgemma_celleval,
    get_protein_mask,
    load_cellgemma_protein_vocab,
    load_wilcoxon_deg_cache,
)
from scripts.model_result_comparison.helpers.run_cellgemma_dspin_lodo import (  # noqa: E402
    SAMPLE_COL,
    ExpressionDecoder,
    compute_fold_train_priors_pb,
    compute_split_lfc_targets,
    counts_to_pb_log1p,
    discover_dspin_folds,
    load_cached_generations,
    load_lfc_params,
    load_local_pretrained_decoder,
    pb_pc_pred_to_full_lfc,
    read_dspin_fold_indices,
    reconstruct_expression_pc,
    sample_micro_pseudobulk_indices,
    select_fold_hvgs,
    train_dspin_fold_decoder,
)

DEFAULT_JSONL = DEFAULT_OUT_DIR / "cellgemma_dspin_generations.jsonl"
DEFAULT_OUTPUT = DEFAULT_OUT_DIR / "cellgemma_dspin_33fold_3suite_metrics.csv"


def truncate_text_tokens(text: str, max_tokens: int | None) -> str:
    if max_tokens is None or max_tokens <= 0:
        return text
    toks = text.split()
    return " ".join(toks[:max_tokens])


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jsonl", type=Path, default=DEFAULT_JSONL)
    parser.add_argument("--deg-cache", type=Path, default=DEFAULT_DEG_CACHE)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--cg-vocab-json", type=Path, default=DEFAULT_CG_VOCAB_JSON)
    parser.add_argument("--dspin-lodo-dir", type=Path, default=DSPIN_LODO_DIR)
    parser.add_argument(
        "--decoders",
        nargs="+",
        default=["dspin_fit", "tahoe"],
        choices=["tahoe", "dspin_fit", "parse", "dong", "sciplex", "l1000", "emeraldbay"],
        help="CellGemma Stage-2 decoders to score on cached Stage-1 generations",
    )
    parser.add_argument(
        "--max-tokens",
        type=int,
        default=None,
        help="Optional whitespace-token truncation cutoff for sensitivity analysis (e.g. 2000)",
    )
    parser.add_argument(
        "--no-baselines",
        action="store_true",
        help="Skip scoring mean_shift_expr / context_mean / no_change",
    )
    parser.add_argument("--n-samples", type=int, default=4)
    parser.add_argument("--cells-per-pb", type=int, default=20)
    parser.add_argument("--n-hvgs", type=int, default=2000)
    parser.add_argument("--decoder-alpha", type=float, default=50.0)
    parser.add_argument("--decoder-epochs", type=int, default=5)
    parser.add_argument("--z-thresh", type=float, default=2.0)
    parser.add_argument("--min-abs-delta", type=float, default=0.05)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--drugs", nargs="*", default=None)
    return parser.parse_args()


def main():
    args = parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)

    if not args.deg_cache.is_file():
        print(f"Wilcoxon DEG cache not found at {args.deg_cache}; building now...")
        build_wilcoxon_deg_cache(
            cache_path=args.deg_cache,
            lodo_dir=args.dspin_lodo_dir,
            vocab_json=args.cg_vocab_json,
            drugs=args.drugs,
        )

    lfc_floor, lfc_cap = load_lfc_params(DSPIN_LFC_PARAMS_JSON)

    with open(DSPIN_SPLIT_JSON, encoding="utf-8") as f:
        split_data = json.load(f)
    all_drugs = [d.strip() for d in split_data["drugs"]]
    sig_df = pd.read_csv(DSPIN_SIGNIF_CSV)
    col = "heldout_drug" if "heldout_drug" in sig_df.columns else "fold"
    pool_33 = sorted(
        {
            REPORT_TO_DATASET_DRUG.get(str(d).strip(), str(d).strip())
            for d in sig_df[col].dropna().unique()
        }
    )
    available_folds = discover_dspin_folds(args.dspin_lodo_dir, all_drugs)

    if args.drugs:
        target_drugs = [
            REPORT_TO_DATASET_DRUG.get(d.strip(), d.strip()) for d in args.drugs
        ]
    else:
        target_drugs = sorted(d for d in pool_33 if d in available_folds)

    gen_cache = load_cached_generations(args.jsonl)
    print(f"Loaded {len(gen_cache)} cached Stage-1 generations from {args.jsonl}")

    pretrained_decoders: dict[str, ExpressionDecoder] = {}
    for dname in args.decoders:
        if dname != "dspin_fit":
            pretrained_decoders[dname] = load_local_pretrained_decoder(dname)

    cg_vocab = load_cellgemma_protein_vocab(args.cg_vocab_json)
    print(f"Loading {DSPIN_H5AD}...")
    adata = sc.read_h5ad(DSPIN_H5AD)
    if "counts" not in adata.layers:
        raise KeyError("Expected raw integer UMI counts in adata.layers['counts']")

    perturbations = adata.obs[CONDITION_COL].astype(str).str.strip().to_numpy(dtype=str)
    cell_types = adata.obs[CELLTYPE_COL].astype(str).str.strip().to_numpy(dtype=str)

    protein_mask = get_protein_mask(adata, cg_vocab)
    protein_idx = np.flatnonzero(protein_mask)
    n_genes_full = adata.n_vars
    gene_symbols_upper = [str(g).strip().upper() for g in adata.var["gene_name"]]
    pc_gene_symbols_upper = [gene_symbols_upper[i] for i in protein_idx]
    pc_gene_to_idx = {g: i for i, g in enumerate(pc_gene_symbols_upper)}

    counts_pc = adata.layers["counts"][:, protein_idx]
    if sparse.issparse(counts_pc):
        counts_pc = counts_pc.tocsr()

    deg_cache = load_wilcoxon_deg_cache(
        cache_path=args.deg_cache, expected_protein_mask=protein_mask
    )

    rows: list[dict] = []

    for f_idx, heldout_drug in enumerate(target_drugs):
        t_fold = time.time()
        assignments_path = available_folds[heldout_drug]
        fold_train_indices, heldout_indices = read_dspin_fold_indices(
            assignments_path, perturbations, cell_types, heldout_drug, all_drugs
        )
        heldout_cts = cell_types[heldout_indices]
        present_cts = sorted(set(heldout_cts))

        train_control_indices = fold_train_indices[
            perturbations[fold_train_indices] == CONTROL_VALUE
        ]

        eval_indices = np.concatenate([train_control_indices, heldout_indices])
        n_ctrl = len(train_control_indices)
        eval_split_masks = {
            "train": np.arange(len(eval_indices)) < n_ctrl,
            "heldout": np.arange(len(eval_indices)) >= n_ctrl,
        }
        heldout_targets, ctrl_ref = compute_split_lfc_targets(
            adata=adata[eval_indices].copy(),
            condition_col=CONDITION_COL,
            control_value=CONTROL_VALUE,
            perturbed_value=[heldout_drug],
            sample_col=SAMPLE_COL,
            celltype_col=CELLTYPE_COL,
            split_masks=eval_split_masks,
            return_control=True,
            floor=lfc_floor,
            cap=lfc_cap,
        )
        test_y_full = heldout_targets[n_ctrl:].numpy()
        hvg_idx = select_fold_hvgs(
            adata,
            fold_train_indices,
            args.n_hvgs,
            ctrl_ref=ctrl_ref,
            lfc_floor=lfc_floor,
        )
        test_y_hvg = test_y_full[:, hvg_idx]

        mean_delta_global, ctrl_pb_by_ct, _ = compute_fold_train_priors_pb(
            counts_pc=counts_pc,
            fold_train_indices=fold_train_indices,
            perturbations=perturbations,
            cell_types=cell_types,
        )

        micro_ctrls_by_ct: dict[str, list[np.ndarray]] = {}
        micro_bases_by_ct: dict[str, list[np.ndarray]] = {}
        true_pb_by_ct: dict[str, np.ndarray] = {}
        counts_by_ct: dict[str, int] = {}

        for ct_idx, ct in enumerate(present_cts):
            ct_ctrl = train_control_indices[cell_types[train_control_indices] == ct]
            ct_held = heldout_indices[heldout_cts == ct]
            true_pb_by_ct[ct] = counts_to_pb_log1p(counts_pc[ct_held])
            counts_by_ct[ct] = int(len(ct_held))

            rng_ct = np.random.default_rng(args.seed + f_idx * 1000 + ct_idx * 100)
            micro_groups = sample_micro_pseudobulk_indices(
                ct_ctrl,
                n_samples=args.n_samples,
                cells_per_pb=args.cells_per_pb,
                rng=rng_ct,
            )
            micro_ctrls_by_ct[ct] = []
            micro_bases_by_ct[ct] = []
            for grp in micro_groups:
                c_pb = counts_to_pb_log1p(counts_pc[grp])
                b_pb = np.maximum(0.0, c_pb + mean_delta_global).astype(np.float32)
                micro_ctrls_by_ct[ct].append(c_pb)
                micro_bases_by_ct[ct].append(b_pb)

        def _pc_dict_to_full(d_pc: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
            out = {}
            for ct, v in d_pc.items():
                full = np.zeros(n_genes_full, dtype=np.float32)
                full[protein_idx] = v
                out[ct] = full
            return out

        true_full_pb = _pc_dict_to_full(true_pb_by_ct)
        ctrl_full_pb = _pc_dict_to_full(ctrl_pb_by_ct)

        def _score_and_append(
            method_name: str,
            preds_full_lfc: np.ndarray,
            pred_pc_by_ct: dict[str, np.ndarray] | None,
            is_no_change: bool = False,
            mean_up: float = float("nan"),
            mean_dn: float = float("nan"),
        ):
            s1 = evaluate_suite1_sota_hvg(
                preds_hvg=preds_full_lfc[:, hvg_idx],
                true_hvg=test_y_hvg,
                is_no_change=is_no_change,
            )
            s2 = evaluate_suite2_eppt_full_lfc(
                preds_full=preds_full_lfc,
                true_full=test_y_full,
                heldout_cts=heldout_cts,
                protein_mask=protein_mask,
                thresh=1.0,
            )
            s3 = (
                evaluate_suite3_cellgemma_celleval(
                    heldout_drug=heldout_drug,
                    pred_by_ct=_pc_dict_to_full(pred_pc_by_ct),
                    true_by_ct=true_full_pb,
                    ctrl_by_ct=ctrl_full_pb,
                    cell_counts_by_ct=counts_by_ct,
                    protein_mask=protein_mask,
                    deg_cache=deg_cache,
                )
                if pred_pc_by_ct is not None
                else {}
            )
            rows.append(
                {
                    "dataset": "dspin",
                    "heldout_drug": heldout_drug,
                    "method": method_name,
                    "n_cells": int(len(heldout_indices)),
                    "n_genes_hvg": int(len(hvg_idx)),
                    **s1,
                    **s2,
                    **s3,
                    "mean_up_tokens": mean_up,
                    "mean_down_tokens": mean_dn,
                }
            )

        fold_decoders: dict[str, ExpressionDecoder] = {}
        for dname in args.decoders:
            if dname == "dspin_fit":
                dec, _ = train_dspin_fold_decoder(
                    counts_pc=counts_pc,
                    fold_train_indices=fold_train_indices,
                    perturbations=perturbations,
                    cell_types=cell_types,
                    mean_delta_global=mean_delta_global,
                    cells_per_pb=args.cells_per_pb,
                    z_thresh=args.z_thresh,
                    min_abs_delta=args.min_abs_delta,
                    alpha=args.decoder_alpha,
                    epochs=args.decoder_epochs,
                    seed=args.seed + f_idx,
                )
                fold_decoders[dname] = dec
            else:
                fold_decoders[dname] = pretrained_decoders[dname]

        for dname, dec in fold_decoders.items():
            pred_pc_by_ct: dict[str, np.ndarray] = {}
            up_counts, dn_counts = [], []
            for ct in present_cts:
                delta_samples = []
                for s_idx in range(args.n_samples):
                    raw_text = gen_cache[(heldout_drug, ct, s_idx)]["text"]
                    text = truncate_text_tokens(raw_text, args.max_tokens)
                    pred_s, diag = reconstruct_expression_pc(
                        text=text,
                        pc_gene_to_idx=pc_gene_to_idx,
                        baseline_pc=micro_bases_by_ct[ct][s_idx],
                        decoder=dec,
                    )
                    delta_samples.append(pred_s - micro_ctrls_by_ct[ct][s_idx])
                    up_counts.append(diag["n_up"])
                    dn_counts.append(diag["n_down"])
                mean_delta_pred = np.mean(delta_samples, axis=0).astype(np.float32)
                pred_pc_by_ct[ct] = np.clip(
                    ctrl_pb_by_ct[ct] + mean_delta_pred, 0.0, None
                ).astype(np.float32)

            cg_lfc_full = pb_pc_pred_to_full_lfc(
                pred_pc_by_ct=pred_pc_by_ct,
                ctrl_pc_by_ct=ctrl_pb_by_ct,
                heldout_cts=heldout_cts,
                protein_idx=protein_idx,
                n_genes_full=n_genes_full,
                floor=lfc_floor,
                cap=lfc_cap,
            )
            suffix = f"_{args.max_tokens}tok" if args.max_tokens else ""
            _score_and_append(
                method_name=f"cellgemma_{dname}{suffix}",
                preds_full_lfc=cg_lfc_full,
                pred_pc_by_ct=pred_pc_by_ct,
                mean_up=float(np.mean(up_counts)),
                mean_dn=float(np.mean(dn_counts)),
            )

        if not args.no_baselines:
            mg_pc_by_ct = {
                ct: np.clip(ctrl_pb_by_ct[ct] + mean_delta_global, 0.0, None).astype(
                    np.float32
                )
                for ct in present_cts
            }
            _score_and_append(
                "mean_shift_expr",
                pb_pc_pred_to_full_lfc(
                    mg_pc_by_ct,
                    ctrl_pb_by_ct,
                    heldout_cts,
                    protein_idx,
                    n_genes_full,
                    lfc_floor,
                    lfc_cap,
                ),
                mg_pc_by_ct,
            )
            _score_and_append(
                "no_change",
                np.zeros_like(test_y_full),
                ctrl_pb_by_ct,
                is_no_change=True,
            )
            train_drugs_present = sorted(
                {d for d in perturbations[fold_train_indices] if d != CONTROL_VALUE}
            )
            train_y_full = compute_split_lfc_targets(
                adata=adata[fold_train_indices].copy(),
                condition_col=CONDITION_COL,
                control_value=CONTROL_VALUE,
                perturbed_value=train_drugs_present,
                sample_col=SAMPLE_COL,
                celltype_col=CELLTYPE_COL,
                split_masks={"train": np.ones(len(fold_train_indices), dtype=bool)},
                floor=lfc_floor,
                cap=lfc_cap,
            ).numpy()
            cm_pred_full = np.broadcast_to(
                train_y_full.mean(axis=0, keepdims=True), test_y_full.shape
            ).copy()
            _score_and_append("context_mean", cm_pred_full, None)

        pd.DataFrame(rows).to_csv(args.output, index=False, encoding="utf-8-sig")
        print(
            f"[cg-3suite {f_idx + 1:2d}/{len(target_drugs)}] {heldout_drug:30s}  "
            f"({time.time() - t_fold:.1f}s)"
        )
        gc.collect()

    df_res = pd.DataFrame(rows)
    df_res.to_csv(args.output, index=False, encoding="utf-8-sig")
    print(
        f"\nSaved {len(df_res)} rows ({df_res['heldout_drug'].nunique()} folds) to {args.output}"
    )


if __name__ == "__main__":
    main()
