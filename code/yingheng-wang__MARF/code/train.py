"""CLI entrypoint for training MARF across HEST-1k spatial transcriptomics cohorts."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any, Dict, List

from marf.config import ALL_COHORTS, CORE6_COHORTS, list_presets, load_preset
from marf.engine import run_cohort_kfold, seed_everything, timestamp_tag


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Train MARF (Morphology-Anchored Anisotropic Bridge Flow) on HEST-1k cohorts."
    )
    parser.add_argument("--preset", type=str, default="marf_full", help="Named preset from configs/presets.yaml")
    parser.add_argument("--presets-file", type=Path, default=None, help="Optional custom YAML preset registry")
    parser.add_argument("--list-presets", action="store_true", help="Print available presets and exit")
    parser.add_argument(
        "--cohorts",
        nargs="+",
        default=["LUNG"],
        help="One or more HEST-1k cohort names, or 'core6' / 'all'",
    )

    # Data paths and encoder settings
    parser.add_argument("--source-root", type=str, default="data/hest")
    parser.add_argument("--embed-root", type=str, default="data/embeddings")
    parser.add_argument("--encoder", type=str, default="uni_v1_official")
    parser.add_argument("--gene-panel", type=str, default="var_50genes.json")
    parser.add_argument("--normalize", type=str, default="log1p", choices=["log1p", "cpm_log1p", "none"])
    parser.add_argument("--crop-distribution", type=str, default="uniform")
    parser.add_argument("--crops-per-slide", type=int, default=10)
    parser.add_argument("--num-workers", type=int, default=2)

    # Training overrides
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--device", type=str, default="cuda:0")
    parser.add_argument("--epochs", type=int, default=None)
    parser.add_argument("--patience", type=int, default=None)
    parser.add_argument("--batch-size", type=int, default=None)
    parser.add_argument("--lr", type=float, default=None)
    parser.add_argument("--weight-decay", type=float, default=None)
    parser.add_argument("--use-cosine-lr", action="store_true", default=None)
    parser.add_argument("--output-dir", type=str, default="runs")
    parser.add_argument("--run-name", type=str, default=None)
    parser.add_argument("--resume-dir", type=str, default=None)

    # Model / flow / loss overrides
    parser.add_argument("--flow-mode", type=str, default=None, choices=["conditional_bridge", "direct", "residual"])
    parser.add_argument("--prediction-target", type=str, default=None, choices=["x1", "v"])
    parser.add_argument("--time-schedule", type=str, default=None, choices=["uniform", "logit_normal"])
    parser.add_argument("--sigma-scale", type=float, default=None)
    parser.add_argument("--sample-steps", type=int, default=None)
    parser.add_argument("--eval-solver", type=str, default=None, choices=["euler", "heun"])
    parser.add_argument("--num-layers", type=int, default=None)
    parser.add_argument("--hidden-dim", type=int, default=None)
    parser.add_argument("--num-neighbors", type=int, default=None)
    parser.add_argument("--num-niches", type=int, default=None)
    parser.add_argument("--no-niche-bridge", action="store_true", help="Disable global niche bridge")
    parser.add_argument("--allow-self-state", action="store_true", help="Disable j != i neighbor-only firewall")
    parser.add_argument("--pcc-weight", type=float, default=None)
    parser.add_argument("--spatial-grad-weight", type=float, default=None)
    return parser


def resolve_cohorts(raw: List[str]) -> List[str]:
    if len(raw) == 1 and raw[0].lower() in {"all", "all10"}:
        return list(ALL_COHORTS)
    if len(raw) == 1 and raw[0].lower() == "core6":
        return list(CORE6_COHORTS)
    return [c.upper() for c in raw]


def collect_overrides(args: argparse.Namespace) -> Dict[str, Any]:
    overrides: Dict[str, Any] = {
        "cohorts": resolve_cohorts(args.cohorts),
        "data": {
            "source_root": args.source_root,
            "embed_root": args.embed_root,
            "encoder": args.encoder,
            "gene_panel": args.gene_panel,
            "normalize": args.normalize,
            "crop_distribution": args.crop_distribution,
            "crops_per_slide": args.crops_per_slide,
            "num_workers": args.num_workers,
        },
        "train": {
            "seed": args.seed,
            "device": args.device,
            "output_dir": args.output_dir,
            "run_name": args.run_name or args.preset,
            "resume_dir": args.resume_dir,
        },
        "model": {},
        "flow": {},
        "loss": {},
    }

    optional_train = {
        "epochs": args.epochs,
        "patience": args.patience,
        "batch_size": args.batch_size,
        "lr": args.lr,
        "weight_decay": args.weight_decay,
        "use_cosine_lr": args.use_cosine_lr,
    }
    overrides["train"].update({k: v for k, v in optional_train.items() if v is not None})

    optional_flow = {
        "mode": args.flow_mode,
        "prediction_target": args.prediction_target,
        "time_schedule": args.time_schedule,
        "sigma_scale": args.sigma_scale,
        "sample_steps": args.sample_steps,
        "eval_solver": args.eval_solver,
    }
    overrides["flow"].update({k: v for k, v in optional_flow.items() if v is not None})

    optional_model = {
        "num_layers": args.num_layers,
        "hidden_dim": args.hidden_dim,
        "num_neighbors": args.num_neighbors,
        "num_niches": args.num_niches,
    }
    overrides["model"].update({k: v for k, v in optional_model.items() if v is not None})
    if args.no_niche_bridge:
        overrides["model"]["use_niche_bridge"] = False
    if args.allow_self_state:
        overrides["model"]["neighbor_only_state"] = False

    optional_loss = {
        "pcc_weight": args.pcc_weight,
        "spatial_grad_weight": args.spatial_grad_weight,
    }
    overrides["loss"].update({k: v for k, v in optional_loss.items() if v is not None})

    return overrides


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    if args.list_presets:
        for name, desc in list_presets(args.presets_file).items():
            print(f"{name:20s}  {desc}")
        return

    cfg = load_preset(args.preset, presets_path=args.presets_file, overrides=collect_overrides(args))
    seed_everything(cfg.train.seed)

    if cfg.train.resume_dir:
        run_root = Path(cfg.train.resume_dir)
    else:
        run_tag = f"{cfg.train.run_name}_{cfg.data.encoder}_s{cfg.train.seed}_{timestamp_tag()}"
        run_root = Path(cfg.train.output_dir) / run_tag
    run_root.mkdir(parents=True, exist_ok=True)
    print(f"Output directory: {run_root}", flush=True)

    for cohort in cfg.cohorts:
        run_cohort_kfold(cfg, cohort=cohort, cohort_dir=run_root / cohort)


if __name__ == "__main__":
    main()
