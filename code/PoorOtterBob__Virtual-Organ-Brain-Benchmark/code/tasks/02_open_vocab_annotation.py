"""Zero-shot outputs of a checkpoint on an evaluation subset, saved for scoring.

    python scripts/predict_eval.py --checkpoint runs/cajal_1m/latest.pt --data /data/brainwm/eval_10k \
        --out runs/eval/cajal_step30000.npz

Writes the latent mean (integration), per-level label logits (annotation) and the cells'
true labels and batches, so scoring needs no GPU or model code.

--task genes: the training gene mask (fixed seed) on every cell, imputed by the gene head.
--task spatial: every centre with a full neighbourhood hidden and rebuilt from its neighbours
(an eval set of whole spatial tiles, e.g. /data/brainwm/eval_spatial).
--task spatial_genes: the standard spatial imputation (Tangram / SpaGE / CellPLM): the targeted-panel genes of
every spatial cell are split into --folds folds (masking.gene_fold); each fold is hidden in turn and predicted
from the cell's other panel genes (renormalised to their own library), every panel gene scored once.
All store per-cell sufficient statistics (brainwm_unified.impute_metrics; spatial_genes also per gene) and
are scored by eval_imputation.py.
"""

import argparse
import dataclasses
import os
import time

import numpy as np
import torch

from brainwm_unified import data as data_mod
from brainwm_unified import impute_metrics, infer, masking
from brainwm_unified.config import DataConfig
from brainwm_unified.data import Subset, mask_resources


def age_arrays(res: dict, data: str, cfg) -> dict:
    """The age head's two outputs and how to read them, plus the evaluation set's age labels and donors."""
    if "age" not in res:
        return {}
    out = {"age_raw": res["age"], "age_kind": cfg.age_head, "age_alpha": cfg.age_alpha}
    for name in ("age_lower_dpf", "age_upper_dpf", "donor"):
        path = os.path.join(data, name + ".npy")
        if os.path.exists(path):
            out[name] = np.load(path)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--checkpoint", required=True)
    ap.add_argument("--data", default="/data/brainwm/eval_10k")
    ap.add_argument("--out", required=True)
    ap.add_argument("--token-budget", type=int, default=1 << 19)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument(
        "--unbiased-zero-tokens", action="store_true", help="DataConfig.unbiased_zero_tokens for the evaluation batches"
    )
    ap.add_argument("--max-nonzero-tokens", type=int, default=None, help="DataConfig.max_nonzero_tokens (default: the config default)")
    ap.add_argument("--task", choices=["embed", "genes", "spatial", "panel", "spatial_genes"], default="embed")
    ap.add_argument("--panel-index", type=int, default=0, help="panel: which targeted spatial panel of --panel-root")
    ap.add_argument("--panel-root", default="/data/brainwm/unified_1m", help="panel: the pretraining set's panels")
    ap.add_argument("--folds", type=int, default=5, help="spatial_genes: gene folds")
    ap.add_argument("--readout", choices=["mean", "expected_log"], default="mean", help="spatial: point estimate")
    ap.add_argument(
        "--source",
        choices=["neighbours", "self", "neighbour_mean"],
        default="neighbours",
        help="spatial: latent decoded (self / neighbour_mean are diagnostics, not the task)",
    )
    args = ap.parse_args()

    ds = Subset(args.data)
    cells = np.arange(ds.n_cells)
    model, state = infer.load_model(args.checkpoint)
    if args.task != "embed":
        return save_imputation(args, ds, model, state)
    t = time.perf_counter()
    res = infer.predict(
        model,
        ds,
        cells,
        DataConfig(root=args.data, unbiased_zero_tokens=args.unbiased_zero_tokens, **({} if args.max_nonzero_tokens is None else {"max_nonzero_tokens": args.max_nonzero_tokens})),
        args.token_budget,
        seed=args.seed,
    )
    torch.cuda.synchronize()
    seconds = time.perf_counter() - t
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    np.savez_compressed(
        args.out,
        mu=res["mu"],
        **{f"cell_type_logits_{i}": x for i, x in enumerate(res["cell_type"])},
        **{f"anatomy_logits_{i}": x for i, x in enumerate(res["anatomy"])},
        cell_type=ds.cell_type,
        anatomy=ds.anatomy,
        batch=ds.integration_batch,
        **{k: np.load(os.path.join(args.data, k + ".npy")) for k in ("dataset", "technology", "assay")},
        step=state["step"],
        seconds=seconds,
        **age_arrays(res, args.data, model.cfg),
    )
    print(f"{len(cells)} cells in {seconds:.1f} s (step {state['step']}) -> {args.out}")


def mask_path(out: str, data: str, seed: int, task: str = "genes", panel: int = 0) -> str:
    """Where an imputation task's masked tokens are kept, next to the predictions."""
    stem = task if task in ("genes", "spatial_genes") else f"panel{panel}"
    return os.path.join(os.path.dirname(os.path.abspath(out)), f"{stem}_mask_{os.path.basename(data)}_seed{seed}.npz")


def panel_setup(ds, args):
    """Cross-platform imputation: whole-transcriptome cells see only panel --panel-index of the pretraining set's
    targeted spatial panels (data.mask_resources); every other measured token is a target."""
    res = mask_resources(Subset(args.panel_root), DataConfig(root=args.panel_root))
    if not 0 <= args.panel_index < len(res.panels):
        raise SystemExit(f"--panel-index {args.panel_index}: {args.panel_root} has {len(res.panels)} targeted panels")
    spec = masking.Panel(target_ratio=1.0, min_visible=1, panel=args.panel_index)
    plan = masking.MaskPlan(masking.Mixture([spec]), masking.load_plan("cajal_v0").groups)
    sizes = np.diff(ds.panel_gene_ptr)
    cells = np.flatnonzero(sizes[ds.panel_id] >= data_mod.WHOLE_TRANSCRIPTOME)
    return cells, plan, res, res.panels[args.panel_index]


def spatial_gene_cells(ds) -> np.ndarray:
    """Cells of a targeted (spatial) panel."""
    return np.flatnonzero(np.diff(ds.panel_gene_ptr)[ds.panel_id] < data_mod.WHOLE_TRANSCRIPTOME)


def predict_spatial_genes(args, ds, model, cfg) -> dict:
    """Every panel gene of every spatial cell predicted once, its fold hidden; tokens sorted by (cell, gene)."""
    cells = spatial_gene_cells(ds)
    if not len(cells):
        raise SystemExit(f"{args.data} has no targeted-panel cells")
    every_zero = dataclasses.replace(cfg, zero_tokens=cfg.max_nonzero_tokens)  # every panel zero is a token
    groups = masking.load_plan("cajal_v0").groups
    context = infer.spatial_context(model, ds, cfg, args.token_budget, args.seed) if model.cfg.impute_context else None
    parts = []
    for f in range(args.folds):
        spec = masking.GeneFold(folds=args.folds, fold=f, seed=args.seed)
        plan = masking.MaskPlan(masking.Mixture([spec]), groups)
        r = infer.predict_genes(
            model, ds, cells, every_zero, args.token_budget, seed=args.seed, masks=plan, context=context
        )
        parts.append((r["cell"], r["gene"], r["target"], r["pred"]))
    cell, gene, target, pred = (np.concatenate(x) for x in zip(*parts))
    rank = np.empty(ds.n_cells, np.int64)
    rank[cells] = np.arange(len(cells))
    order = np.lexsort((gene, rank[cell]))
    counts = np.bincount(rank[cell], minlength=len(cells))
    return {
        "cells": cells,
        "gene": gene[order].astype(np.int32),
        "target": target[order],
        "pred": pred[order],
        "ptr": np.r_[0, np.cumsum(counts)],
    }


def save_imputation(args, ds, model, state):
    cfg = DataConfig(root=args.data, unbiased_zero_tokens=args.unbiased_zero_tokens)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    t = time.perf_counter()
    extra = {}
    if args.task == "spatial_genes":
        res = predict_spatial_genes(args, ds, model, cfg)
        rows, pred, true = res["cells"], res["pred"], res["target"]
        per_gene = impute_metrics.gene_stats(pred, true, res["gene"])
        extra = {"folds": args.folds, **{f"g_{k}": v for k, v in per_gene.items()}}
        mask = mask_path(args.out, args.data, args.seed, args.task)
        if not os.path.exists(mask):  # the targets depend on data, seed and folds only: baselines reuse them
            np.savez_compressed(mask, gene=res["gene"], target=true, ptr=res["ptr"], rows=rows, folds=args.folds)
    elif args.task in ("genes", "panel"):
        cells, masks, mres, extra = np.arange(ds.n_cells), "cajal_v0", None, {}
        if args.task == "panel":
            cells, masks, mres, genes = panel_setup(ds, args)
            extra = {"panel_index": args.panel_index, "panel_genes": genes}
        res = infer.predict_genes(model, ds, cells, cfg, args.token_budget, seed=args.seed, masks=masks, res=mres)
        rows, pred, true = res["cells"], res["pred"], res["target"]
        mask = mask_path(args.out, args.data, args.seed, args.task, args.panel_index)
        if not os.path.exists(mask):  # the masked tokens depend on data, seed (and panel) only: baselines reuse them
            np.savez_compressed(
                mask, cell=res["cell"], gene=res["gene"], target=res["target"], ptr=res["ptr"], rows=rows, **extra
            )
    else:
        if not len(ds.spatial_centers):
            raise SystemExit(f"{args.data} has no spatial centres with neighbours")
        res = infer.predict_spatial(
            model,
            ds,
            ds.spatial_centers,
            cfg,
            args.token_budget,
            seed=args.seed,
            readout=args.readout,
            source=args.source,
        )
        rows, pred, true = res["centers"], res["pred"], res["true"]
        extra = {f"cell_type_logits_{i}": x for i, x in enumerate(res["cell_type"])}
        extra["cell_type"] = ds.cell_type[rows]
    torch.cuda.synchronize()
    seconds = time.perf_counter() - t
    stats = impute_metrics.row_stats(pred, true, res["ptr"])
    np.savez_compressed(
        args.out, task=args.task, rows=rows, seed=args.seed, step=state["step"], seconds=seconds, **stats, **extra
    )
    print(f"{args.task}: {len(rows)} rows in {seconds:.1f} s (step {state['step']}) {impute_metrics.summarize(stats)}")


if __name__ == "__main__":
    main()
