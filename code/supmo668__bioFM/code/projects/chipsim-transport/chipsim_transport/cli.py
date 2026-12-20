"""`chipsim-transport` — the command line over the pipeline.

Subcommands mirror the stages, so a run can be resumed or inspected a stage at
a time. `sanity` is the PVR's experiment item 1 shape: 5 compounds through the
whole pipeline, which is what must work before any full-corpus pass is
attempted.
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

from chipsim_transport.eval.harness import METRIC_RMSE
from chipsim_transport.obs.checkpoint import CheckpointStore
from chipsim_transport.obs.stage import StageContext
from chipsim_transport.pipeline import PipelineConfig, build_split, ingest, run
from chipsim_transport.runners.base import GpuLeg
from chipsim_transport.runners.molab import MolabRunner

#: The sanity case size the PVR fixes.
SANITY_COMPOUNDS = 5


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="chipsim-transport",
        description="LBM-vs-fallback transport surrogate on public Caco-2 data.",
    )
    parser.add_argument(
        "--no-trace",
        action="store_true",
        help="run without W&B Weave tracing (deliberate, and on the record)",
    )
    parser.add_argument("-v", "--verbose", action="store_true")

    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("probe", help="classify the GPU runner's state; no spend, no side effects")
    sub.add_parser("ingest", help="build the corpus and the scaffold split")
    sub.add_parser(
        "sanity",
        help=f"run the whole pipeline on {SANITY_COMPOUNDS} compounds (PVR item 1)",
    )
    full = sub.add_parser("run", help="run the whole pipeline on the full corpus")
    full.add_argument("--limit", type=int, default=None, help="cap the corpus size")
    for p in (sub.choices["sanity"], full):
        p.add_argument("--out", type=Path, default=None, help="write the report here")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(levelname)s %(name)s: %(message)s",
    )

    if args.command == "probe":
        return _probe()

    config = PipelineConfig.default()
    config = _replace(config, trace=not args.no_trace)

    if args.command == "ingest":
        ctx = StageContext(CheckpointStore(config.checkpoint_dir), trace=config.trace)
        records = ingest(config, ctx=ctx)
        split = build_split(records, config=config, ctx=ctx)
        distinct = len({r.compound_id for r in records})
        print(f"{len(records)} records over {distinct} distinct compounds")
        print(f"split: {split.sizes}")
        return 0

    if args.command == "sanity":
        # RMSE only. The sanity case exists to prove the pipeline runs end to
        # end and to measure per-compound GPU cost (PVR item 1), not to produce
        # statistics: with 5 compounds the held-out fold has too few points for
        # a rank correlation to be defined.
        config = _replace(config, limit=SANITY_COMPOUNDS, metrics=(METRIC_RMSE,))
    else:
        config = _replace(config, limit=args.limit)

    result, text = run(config)

    if getattr(args, "out", None):
        args.out.write_text(text, encoding="utf-8")
        print(f"report written to {args.out}")
    else:
        print(text)

    # An incomplete run is reported honestly and is not a crash -- but it is
    # also not a success, so it gets a distinct exit code a caller can act on.
    return 0 if result.complete else 2


def _probe() -> int:
    runner = MolabRunner()
    health = runner.probe()
    print(f"runner      : {runner.name} ({runner.host})")
    print(f"state       : {health.state.value}")
    print(f"usable      : {health.usable}")
    print(f"justifies a finding: {health.justifies_finding}")
    print(f"detail      : {health.detail}")
    if health.state.value == "terminated":
        print()
        print(
            "NOTE: a terminated sandbox is a CREDENTIAL problem (refresh "
            "MOLAB_M8_URL / MOLAB_M8_TOKEN in Infisical /dev/molab), not an "
            "availability finding. Do not escalate to Vertex on this."
        )
    print()
    print(f"legs that would run on molab: {[leg.value for leg in GpuLeg]}")
    return 0 if health.usable else 1


def _replace(config: PipelineConfig, **changes: object) -> PipelineConfig:
    from dataclasses import replace

    return replace(config, **changes)  # type: ignore[arg-type]


if __name__ == "__main__":
    sys.exit(main())
