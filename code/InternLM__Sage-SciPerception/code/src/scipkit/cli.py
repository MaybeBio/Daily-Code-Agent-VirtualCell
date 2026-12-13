"""Unified `scip` CLI for Sage-SciPerception (`scipkit`)."""

import argparse
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
import sys

from evalkit import cli as eval_cli
from trainkit import cli as train_cli


def _version() -> str:
    try:
        return version("scipkit")
    except PackageNotFoundError:
        return "0.2.2"


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="scip",
        description="Unified CLI for Sage-SciPerception (evaluation, training, and projector weights).",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {_version()}")
    sub = parser.add_subparsers(dest="command")
    sub.add_parser("eval", add_help=False, help="evaluate predictions (forwards to scip-eval)")
    sub.add_parser("train", add_help=False, help="preflight and training helpers (forwards to scip-train)")
    sub.add_parser("list", add_help=False, help="list registered benchmark datasets and protocols")
    sub.add_parser("doctor", add_help=False, help="check installed packages and optional runtime dependencies")
    dl = sub.add_parser("download", help="download a projector checkpoint from Hugging Face")
    dl.add_argument("projector_id", help="backbone/modality/task, e.g. glm-5.3-flash/cif/jarvis")
    dl.add_argument("--repo-id", default="internlm/Sage-SciPerception")
    dl.add_argument("--revision", default="main")
    dl.add_argument("--local-dir", type=Path)
    return parser


def main(argv: list[str] | None = None) -> None:
    raw = list(sys.argv[1:] if argv is None else argv)
    if raw and raw[0] in {"eval", "list", "doctor"}:
        eval_cli.main(raw[1:] if raw[0] == "eval" else raw)
        return
    if raw and raw[0] == "train":
        train_cli.main(raw[1:])
        return

    args = _build_parser().parse_args(raw)
    if args.command == "download":
        from load_projector import download_projector

        path = download_projector(
            args.projector_id, repo_id=args.repo_id, revision=args.revision, local_dir=args.local_dir,
        )
        print(path)
        return
    _build_parser().print_help()


if __name__ == "__main__":
    main()
