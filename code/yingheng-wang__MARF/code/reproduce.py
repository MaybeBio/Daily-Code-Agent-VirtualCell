"""Experiment reproduction registry and runner for the MARF HEST-1k benchmark."""

from __future__ import annotations

import argparse
import subprocess
import sys
from typing import Dict, List

from marf.config import ALL_COHORTS, CORE6_COHORTS


SUITES: Dict[str, Dict[str, object]] = {
    "hest10_full": {
        "preset": "marf_full",
        "cohorts": ALL_COHORTS,
        "seeds": [1],
        "description": "Main 10-cohort HEST-1k benchmark for Full MARF (E2).",
    },
    "hest10_neighbor_only": {
        "preset": "marf_neighbor_only",
        "cohorts": ALL_COHORTS,
        "seeds": [1],
        "description": "10-cohort HEST-1k benchmark for MARF Neighbor-Only with ZINB prior (E1).",
    },
    "core6_multiseed": {
        "preset": "marf_full",
        "cohorts": CORE6_COHORTS,
        "seeds": [1, 2, 3],
        "description": "3-seed statistical reproducibility study on 6 core cancer cohorts.",
    },
    "ablation_no_niche": {
        "preset": "marf_no_niche",
        "cohorts": CORE6_COHORTS,
        "seeds": [1],
        "description": "Ablation (F1): remove hierarchical global niche bridge.",
    },
    "ablation_pure_mse": {
        "preset": "marf_pure_mse",
        "cohorts": CORE6_COHORTS,
        "seeds": [1],
        "description": "Ablation (F2): remove PCC and spatial gradient structure losses.",
    },
    "ablation_self_bridge": {
        "preset": "marf_self_bridge",
        "cohorts": CORE6_COHORTS,
        "seeds": [1],
        "description": "Ablation (D1): conditional bridge with self-state token enabled.",
    },
    "ablation_self_zinb": {
        "preset": "marf_self_zinb",
        "cohorts": CORE6_COHORTS,
        "seeds": [1],
        "description": "Ablation (D3): ZINB prior with self-state token enabled.",
    },
}


def build_commands(
    suite_name: str,
    source_root: str,
    embed_root: str,
    output_dir: str,
    encoder: str,
    device: str,
) -> List[List[str]]:
    if suite_name not in SUITES:
        raise KeyError(f"Unknown suite '{suite_name}'. Available: {', '.join(SUITES.keys())}")
    spec = SUITES[suite_name]
    preset = str(spec["preset"])
    cohorts = list(spec["cohorts"])
    seeds = list(spec["seeds"])

    commands: List[List[str]] = []
    for seed in seeds:
        # IDC slides have up to ~20.8k spots; run IDC at batch_size=1 so it fits in 10-16GB VRAM.
        normal_cohorts = [c for c in cohorts if c != "IDC"]
        if normal_cohorts:
            commands.append(
                [
                    sys.executable,
                    "train.py",
                    "--preset", preset,
                    "--cohorts", *normal_cohorts,
                    "--source-root", source_root,
                    "--embed-root", embed_root,
                    "--output-dir", output_dir,
                    "--encoder", encoder,
                    "--seed", str(seed),
                    "--device", device,
                    "--run-name", f"{suite_name}_s{seed}",
                ]
            )
        if "IDC" in cohorts:
            commands.append(
                [
                    sys.executable,
                    "train.py",
                    "--preset", preset,
                    "--cohorts", "IDC",
                    "--batch-size", "1",
                    "--source-root", source_root,
                    "--embed-root", embed_root,
                    "--output-dir", output_dir,
                    "--encoder", encoder,
                    "--seed", str(seed),
                    "--device", device,
                    "--run-name", f"{suite_name}_idc_s{seed}",
                ]
            )
    return commands


def main() -> None:
    parser = argparse.ArgumentParser(description="List or launch MARF benchmark reproduction suites.")
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("list", help="List available reproduction suites")

    run_p = sub.add_parser("run", help="Run one or more reproduction suites")
    run_p.add_argument("suites", nargs="+", help="Suite names from `reproduce.py list`")
    run_p.add_argument("--source-root", type=str, default="data/hest")
    run_p.add_argument("--embed-root", type=str, default="data/embeddings")
    run_p.add_argument("--output-dir", type=str, default="runs")
    run_p.add_argument("--encoder", type=str, default="uni_v1_official")
    run_p.add_argument("--device", type=str, default="cuda:0")
    run_p.add_argument("--dry-run", action="store_true", help="Print commands without executing")

    args = parser.parse_args()
    if args.command == "list":
        for name, spec in SUITES.items():
            print(f"{name:22s}  {spec['description']}")
        return

    for suite in args.suites:
        cmds = build_commands(
            suite_name=suite,
            source_root=args.source_root,
            embed_root=args.embed_root,
            output_dir=args.output_dir,
            encoder=args.encoder,
            device=args.device,
        )
        for cmd in cmds:
            print("$ " + " ".join(cmd), flush=True)
            if not args.dry_run:
                subprocess.run(cmd, check=True)


if __name__ == "__main__":
    main()
