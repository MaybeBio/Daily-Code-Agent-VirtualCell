"""Command-line interface (`afriperturb`) for auditing and calibrating CellGemma on local cohorts.

Subcommands:
    afriperturb audit      Run Work Package 1 Source: rank-shift & Hallmark baseline audit on .h5ad files.
    afriperturb verify     Verify a local AfriDecoder directory (config.json, model.safetensors, mean_delta_global.json).
    afriperturb report     Compute Holm-corrected paired bootstrap contrasts from a tidy metrics file.
    afriperturb figures    Regenerate publication figures into docs/figures/.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

from . import config, decoder

ROOT = Path(__file__).resolve().parents[2]


def _run_script(script_name: str, extra_args: list[str]) -> int:
    script = ROOT / "scripts" / script_name
    if not script.exists():
        raise SystemExit(f"Script not found: {script}")
    return subprocess.run([sys.executable, str(script), *extra_args], check=False).returncode


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        prog="afriperturb",
        description="AfriPerturb-Bench CLI: audit and calibrate google/cellgemma-e4b on local scRNA-seq cohorts.",
    )
    sub = ap.add_subparsers(dest="cmd", required=True)

    sub.add_parser("audit", help="Run baseline Source: rank-shift & Hallmark audit (forwards args to 01_baseline_audit.py)")
    p_ver = sub.add_parser("verify", help="Verify a local AfriDecoder checkpoint directory")
    p_ver.add_argument("--dir", required=True, help="Path to decoder directory (e.g. results/decoders/afri_pbmc_malaria)")
    sub.add_parser("report", help="Run paired bootstrap + Holm report (forwards args to 04_report.py)")
    sub.add_parser("figures", help="Regenerate publication figures (runs 05_make_figures.py)")
    sub.add_parser("info", help="Print pinned CellGemma revision and verified cohort registry")

    args, rest = ap.parse_known_args(argv)

    if args.cmd == "info":
        print(f"Model:    {config.MODEL_ID} @ {config.MODEL_REVISION}")
        print(f"Decoder:  {config.PRIMARY_WESTERN_DECODER} (primary platform-matched Western reference)")
        print(f"Cohorts:  {', '.join(config.COHORTS.keys())}")
        return 0
    if args.cmd == "verify":
        import numpy as np

        bundle = decoder.load_local_decoder(args.dir)
        genes = list(bundle.mean_deltas.keys())
        ctrl = np.ones(len(genes), dtype=np.float32)
        base = np.maximum(0.0, ctrl + np.array([bundle.mean_deltas[g] for g in genes], dtype=np.float32))
        pred, _ = decoder.reconstruct("", genes, ctrl, base, bundle.model)
        assert np.array_equal(pred, base), "Empty Stage 1 output did not reconstruct baseline exactly"
        print(
            f"OK: {bundle.name} | input_dim={bundle.input_dim} | hidden_dims={bundle.hidden_dims} | "
            f"n_genes={len(genes):,} | prior_only_exact=True"
        )
        return 0
    if args.cmd == "audit":
        return _run_script("01_baseline_audit.py", rest)
    if args.cmd == "report":
        return _run_script("04_report.py", rest)
    if args.cmd == "figures":
        return _run_script("05_make_figures.py", rest)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
