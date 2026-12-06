"""Standalone checkpoint evaluation CLI for MARF."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from marf.data import discover_cohort_splits, load_hest_slide
from marf.engine import evaluate_slides, load_checkpoint, resolve_device, seed_everything


def main() -> None:
    parser = argparse.ArgumentParser(description="Evaluate a trained MARF checkpoint on a HEST-1k fold.")
    parser.add_argument("--ckpt", type=Path, required=True, help="Path to saved MARF checkpoint (.pt)")
    parser.add_argument("--cohort", type=str, required=True, help="Cohort name (e.g., LUNG, LYMPH_IDC)")
    parser.add_argument("--fold", type=int, default=0, help="Official HEST-1k fold index to evaluate")
    parser.add_argument("--source-root", type=str, default=None, help="Override HEST source directory")
    parser.add_argument("--embed-root", type=str, default=None, help="Override patch embeddings directory")
    parser.add_argument("--steps", type=int, default=5, help="Number of ODE integration steps")
    parser.add_argument("--solver", type=str, default="euler", choices=["euler", "heun"])
    parser.add_argument("--num-samples", type=int, default=5, help="Trajectory draws for ensemble & uncertainty")
    parser.add_argument("--device", type=str, default="cuda:0")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--out", type=Path, default=None, help="Optional JSON output path")
    args = parser.parse_args()

    seed_everything(args.seed)
    device = resolve_device(args.device)
    model, cfg, _ = load_checkpoint(args.ckpt, device=device)

    if args.source_root is not None:
        cfg.data.source_root = args.source_root
    if args.embed_root is not None:
        cfg.data.embed_root = args.embed_root

    folds = dict((idx, test_ids) for idx, _, test_ids in discover_cohort_splits(cfg.data.source_root, args.cohort))
    if args.fold not in folds:
        raise ValueError(f"Fold {args.fold} not found for cohort {args.cohort}. Available: {sorted(folds.keys())}")

    eval_slides = [load_hest_slide(sid, args.cohort, cfg.data) for sid in folds[args.fold]]

    full_res = evaluate_slides(
        model=model,
        eval_slides=eval_slides,
        device=device,
        num_steps=args.steps,
        solver=args.solver,
        num_samples=args.num_samples,
        compute_mechanistic=True,
    )
    euler1 = evaluate_slides(
        model=model,
        eval_slides=eval_slides,
        device=device,
        num_steps=args.steps,
        solver="euler",
        num_samples=1,
        compute_mechanistic=False,
    )
    nfe1 = evaluate_slides(
        model=model,
        eval_slides=eval_slides,
        device=device,
        num_steps=1,
        solver="euler",
        num_samples=1,
        compute_mechanistic=False,
    )

    summary = full_res["all"]
    summary["euler_1sample_pcc"] = euler1["all"]["pearson_mean"]
    summary["nfe1_pcc"] = nfe1["all"]["pearson_mean"]
    summary["delta_ode_pcc"] = summary["pearson_mean"] - nfe1["all"]["pearson_mean"]

    print(
        f"[{args.cohort} fold {args.fold}] "
        f"pcc={summary['pearson_mean']:.4f} | euler1={summary['euler_1sample_pcc']:.4f} "
        f"| nfe1={summary['nfe1_pcc']:.4f} | dODE={summary['delta_ode_pcc']:+.4f} "
        f"| boundary_pcc={summary['boundary_pcc']:.4f} | coexp={summary['gene_coexp_corr']:.4f} "
        f"| morans_i_mae={summary['morans_i_mae']:.4f} | unc_sp={summary['uncertainty_err_spearman']:.4f}"
    )

    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with open(args.out, "w", encoding="utf-8") as fh:
            json.dump(full_res, fh, sort_keys=True, indent=2)
        print(f"Saved evaluation results to {args.out}")


if __name__ == "__main__":
    main()
