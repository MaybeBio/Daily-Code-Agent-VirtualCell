"""CellSeam Universal Drop-In Scientific CLI.

Commands:
  cellseam verify-formal       Run Tier-A Lean 4.12 + Tier-B Z3 QF_NRA formal suite
  cellseam audit-palla         Audit all 21 Palla et al. raw tables + LODO Stack-vs-TabICL router
  cellseam audit-stack         Audit ArcInstitute/stack source invariants
  cellseam bench-perturbseq    Run live 4-cell-line Arc PIE Perturb-seq benchmark (Oblique NMF + MP-DOpt)
  cellseam bench-singlecell    Run live Kang 2018 PBMC & Haber 2017 single-cell Nullspace-OT benchmark
  cellseam bench-simplex       Run live Smillie UC & Haber compositional simplex CLR benchmark
  cellseam verify-receipts     Offline verify Ed25519 + RFC 6962 Merkle sealed receipts
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

from .auditor import audit_arc_stack_codebase, audit_palla_raw_tables
from .benchmarks import (
    run_perturbseq_benchmark,
    run_simplex_benchmark,
    run_singlecell_benchmark,
)
from .formal_z3 import run_z3_formal_suite
from .receipts import seal_file, verify_file

REPO_ROOT = Path(__file__).resolve().parent.parent


def _print_json(data: dict[str, Any]) -> None:
    print(json.dumps(data, indent=2, sort_keys=True))


def _count_lean_theorems(lean_src_dir: Path) -> int:
    """Count verified `theorem` declarations across all Lean 4 modules."""
    if not lean_src_dir.exists():
        return 0
    total = 0
    for lf in sorted(lean_src_dir.glob("*.lean")):
        for line in lf.read_text(encoding="utf-8").splitlines():
            if line.lstrip().startswith("theorem "):
                total += 1
    return total


def cmd_verify_formal(args: argparse.Namespace) -> int:
    z3_res = run_z3_formal_suite()
    lean_dir = REPO_ROOT / "lean"
    lean_ok = False
    lean_stdout = ""
    if lean_dir.exists() and shutil.which("lake") is not None:
        proc = subprocess.run(
            ["lake", "build"],
            cwd=str(lean_dir),
            capture_output=True,
            text=True,
            check=False,
        )
        lean_ok = proc.returncode == 0
        lean_stdout = (proc.stdout + "\n" + proc.stderr).strip()
    elif lean_dir.exists():
        lean_stdout = "lake binary not found on PATH; install elan/Lean 4.12 to run Tier-A build."

    n_theorems = _count_lean_theorems(lean_dir / "CellSeam")
    out = {
        "lean4_build_passed": lean_ok,
        "lean4_theorems": n_theorems,
        "lean4_modules": [
            "Prelude",
            "NullspaceSeam",
            "ObliqueNMFParadox",
            "SimplexAndRouting",
            "V2TransductiveAndFusion",
        ],
        "lean4_log_tail": lean_stdout.splitlines()[-6:] if lean_stdout else [],
        "z3_suite": z3_res,
        "all_verified": bool(lean_ok and z3_res["all_verified"]),
    }
    if args.seal:
        seal_file(out, args.seal, artifact_type="cellseam_formal_verification")
    _print_json(out)
    return 0 if out["all_verified"] else 1


def cmd_audit_palla(args: argparse.Namespace) -> int:
    raw_dir = Path(args.raw_dir)
    res = audit_palla_raw_tables(raw_dir)
    if args.seal:
        seal_file(res, args.seal, artifact_type="cellseam_palla_audit")
    _print_json(res)
    return 0


def cmd_audit_stack(args: argparse.Namespace) -> int:
    res = audit_arc_stack_codebase(Path(args.stack_dir))
    if args.seal:
        seal_file(res, args.seal, artifact_type="cellseam_stack_code_audit")
    _print_json(res)
    return 0


def cmd_verify_receipts(args: argparse.Namespace) -> int:
    all_ok = True
    reports = []
    for p in args.files:
        rep = verify_file(p, expected_public_key_hex=args.public_key)
        reports.append({"file": str(p), **rep.to_dict()})
        if not rep.valid:
            all_ok = False
    _print_json({"all_valid": all_ok, "count": len(reports), "reports": reports})
    return 0 if all_ok else 1


def cmd_bench_perturbseq(args: argparse.Namespace) -> int:
    res = run_perturbseq_benchmark(
        Path(args.pie_dir),
        cell_lines=tuple(args.cell_lines.split(",")),
        backends=tuple(args.backends.split(",")),
        n_folds=args.folds,
        n_components=args.components,
        seed=args.seed,
    )
    if args.seal:
        seal_file(res, args.seal, artifact_type="cellseam_perturbseq_benchmark")
    _print_json(res)
    return 0


def cmd_bench_singlecell(args: argparse.Namespace) -> int:
    res = run_singlecell_benchmark(
        Path(args.kang_path),
        Path(args.haber_path),
        backends=tuple(args.backends.split(",")),
        n_pca=args.n_pca,
        seed=args.seed,
    )
    if args.seal:
        seal_file(res, args.seal, artifact_type="cellseam_singlecell_benchmark")
    _print_json(res)
    return 0


def cmd_bench_simplex(args: argparse.Namespace) -> int:
    res = run_simplex_benchmark(
        Path(args.smillie_path),
        backends=tuple(args.backends.split(",")),
        n_folds=args.folds,
        seed=args.seed,
    )
    if args.seal:
        seal_file(res, args.seal, artifact_type="cellseam_simplex_benchmark")
    _print_json(res)
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="cellseam", description="CellSeam Scientific Compiler CLI")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_f = sub.add_parser("verify-formal")
    p_f.add_argument("--seal", default=None)
    p_f.set_defaults(func=cmd_verify_formal)

    p_ap = sub.add_parser("audit-palla")
    p_ap.add_argument(
        "--raw-dir",
        default=str(REPO_ROOT / "external/tfm-perturbation/paper/tables/raw"),
    )
    p_ap.add_argument("--seal", default=None)
    p_ap.set_defaults(func=cmd_audit_palla)

    p_as = sub.add_parser("audit-stack")
    p_as.add_argument("--stack-dir", default=str(REPO_ROOT / "external/arc-stack"))
    p_as.add_argument("--seal", default=None)
    p_as.set_defaults(func=cmd_audit_stack)

    p_vr = sub.add_parser("verify-receipts")
    p_vr.add_argument("files", nargs="+")
    p_vr.add_argument("--public-key", default=None)
    p_vr.set_defaults(func=cmd_verify_receipts)

    p_bp = sub.add_parser("bench-perturbseq")
    p_bp.add_argument("--pie-dir", default=str(REPO_ROOT / "data/arc_pie"))
    p_bp.add_argument("--cell-lines", default="hepg2,jurkat,k562,rpe1")
    p_bp.add_argument("--backends", default="ridge,catboost,tabicl")
    p_bp.add_argument("--folds", type=int, default=5)
    p_bp.add_argument("--components", type=int, default=32)
    p_bp.add_argument("--seed", type=int, default=42)
    p_bp.add_argument("--seal", default=None)
    p_bp.set_defaults(func=cmd_bench_perturbseq)

    p_bs = sub.add_parser("bench-singlecell")
    p_bs.add_argument("--kang-path", default=str(REPO_ROOT / "data/singlecell/kang_2018.h5ad"))
    p_bs.add_argument("--haber-path", default=str(REPO_ROOT / "data/zscape/haber_2017_regions.h5ad"))
    p_bs.add_argument("--backends", default="ridge,catboost,tabicl")
    p_bs.add_argument("--n-pca", type=int, default=50)
    p_bs.add_argument("--seed", type=int, default=42)
    p_bs.add_argument("--seal", default=None)
    p_bs.set_defaults(func=cmd_bench_singlecell)

    p_bx = sub.add_parser("bench-simplex")
    p_bx.add_argument("--smillie-path", default=str(REPO_ROOT / "data/zscape/tasccoda_smillie.h5ad"))
    p_bx.add_argument("--backends", default="ridge,catboost,tabicl")
    p_bx.add_argument("--folds", type=int, default=5)
    p_bx.add_argument("--seed", type=int, default=42)
    p_bx.add_argument("--seal", default=None)
    p_bx.set_defaults(func=cmd_bench_simplex)

    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    sys.exit(main())
