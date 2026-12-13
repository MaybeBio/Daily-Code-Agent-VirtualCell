"""Console entry point for TrainKit."""

import argparse
from collections.abc import Sequence
from importlib.metadata import PackageNotFoundError, version
import json
from pathlib import Path

PACK_MAX_LENGTHS = "4096,8192,16384,32768,65536"
GLOBAL_BATCH_SIZES = "1,2,4,8,16,32"
PACK_MAX_LENGTH = 16384
GLOBAL_BATCH_SIZE = 2
PACK_CHUNK_SIZE = 100_000
SP_SIZE = 8


def sizes(value: str) -> tuple[int, ...]:
    return tuple(int(item) for item in value.split(","))


def _add_preflight_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--manifest", type=Path, required=True, help="sage-training-data-v1 dataset.json")
    parser.add_argument("--model", type=Path, required=True, help="GLM-5.3-Flash checkpoint directory")
    parser.add_argument("--projector-config", type=Path, required=True, help="released projector config.json")
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--split", default="train")
    parser.add_argument("--pack-max-length", type=int, default=PACK_MAX_LENGTH)
    parser.add_argument("--global-batch-size", type=int, default=GLOBAL_BATCH_SIZE)
    parser.add_argument("--total-epoch", type=int, default=1)
    parser.add_argument("--pack-chunk-size", type=int, default=PACK_CHUNK_SIZE)
    parser.add_argument(
        "--sp-size",
        type=int,
        default=None,
        help="SCIP_SP_SIZE of the run being sized (default: the recipe's default)",
    )
    parser.add_argument("--pack-max-lengths", type=sizes, default=sizes(PACK_MAX_LENGTHS))
    parser.add_argument("--global-batch-sizes", type=sizes, default=sizes(GLOBAL_BATCH_SIZES))


def _package_version() -> str:
    for dist in ("trainkit", "scipkit"):
        try:
            return version(dist)
        except PackageNotFoundError:
            continue
    return "0.0.0"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="scip-train", description="Train scientific projectors.")
    parser.add_argument("--version", action="version", version=f"%(prog)s {_package_version()}")
    commands = parser.add_subparsers(dest="command")
    _add_preflight_arguments(
        commands.add_parser("preflight", help="measure tokens, XTuner packing and collate alignment")
    )
    _add_preflight_arguments(
        commands.add_parser("neu06-preflight", help="backward-compatible alias for `preflight`")
    )
    return parser


def main(argv: Sequence[str] | None = None) -> None:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command not in ("preflight", "neu06-preflight"):
        parser.print_help()
        return

    from trainkit.xtuner_ext import packing
    from trainkit.xtuner_ext import preflight as runner

    report = runner.run(
        args.manifest,
        args.split,
        args.model,
        args.projector_config,
        args.work_dir,
        args.pack_max_lengths,
        args.global_batch_sizes,
        args.pack_max_length,
        args.global_batch_size,
        args.total_epoch,
        args.sp_size if args.sp_size is not None else packing.SP_SIZE,
        pack_chunk_size=args.pack_chunk_size,
    )
    keys = ("manifest_revision", "tokens", "packing", "sizing", "collate")
    print(json.dumps({key: report[key] for key in keys}, indent=2, ensure_ascii=False))
