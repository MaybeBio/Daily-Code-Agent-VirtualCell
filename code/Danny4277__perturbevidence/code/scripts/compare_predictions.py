"""Compare two verified predictions' outputs, offline.

    python scripts/compare_predictions.py --registry /path/to/registry \
        --left fixture-compare-base --right fixture-compare-partial

Both predictions are selected through the ordinary verification path, so an unregistered,
modified or invalid artifact fails here rather than being compared. The reference prediction
is named by its own id (or by omitting the side). Nothing is fetched, no model is loaded and
no provider is contacted: the comparison is arithmetic over two ranked token lists.

``--allow-synthetic`` is required to compare a labelled test fixture, matching the
application's engineering-test opt-in; a comparison involving one is labelled synthetic in
every output. ``--json PATH`` writes the complete structured result.

The methodology, including what the metrics do not establish, is
docs/phase6c/comparison-protocol.md. Read it before quoting a number from here.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.pipelines.prediction_comparison import (  # noqa: E402
    ComparisonConfig,
    ComparisonError,
    ComparisonResult,
    Unavailable,
    compare_selections,
)
from src.pipelines.prediction_selection import (  # noqa: E402
    REFERENCE_ID,
    PredictionSelectionError,
    available_selections,
    select_prediction,
)


def _value(v) -> str:
    if isinstance(v, Unavailable):
        return f"unavailable ({v.kind})"
    if isinstance(v, float):
        return f"{v:.4f}"
    return str(v)


def summarize(result: ComparisonResult) -> str:
    """The human-readable summary. Every unavailable metric prints its reason in full: a
    comparison whose reasons are collapsed to "n/a" is the failure mode this phase exists to
    avoid."""
    m = result.metrics
    lines = [
        f"Comparison ({result.comparison_version}), protocol docs/phase6c/comparison-protocol.md",
        "",
        f"  left:  {result.left['prediction_id']}  [{result.left['origin']}]"
        + ("  SYNTHETIC FIXTURE" if result.left["synthetic"] else ""),
        f"         {result.left['label']}",
        f"  right: {result.right['prediction_id']}  [{result.right['origin']}]"
        + ("  SYNTHETIC FIXTURE" if result.right["synthetic"] else ""),
        f"         {result.right['label']}",
        "",
        f"  class: {result.classification}",
        f"         {result.classification_reason}",
        "",
        "Recorded conditions",
    ]
    for f in result.fields:
        mark = {"match": "=", "differ": "≠", "unknown": "?"}[f.status]
        # How well each side is established, where it is not simply recorded: a value a
        # source note asserts cannot make a match, and the line has to show that.
        tiers = ""
        if {f.left_establishment, f.right_establishment} - {"recorded", "not_applicable"}:
            tiers = f"   [{f.left_establishment} | {f.right_establishment}]"
        lines.append(f"  {mark} {f.field_name}: {f.left}  |  {f.right}{tiers}")
    lines += [
        "",
        "Descriptive metrics (two generated token lists, nothing more)",
        f"  lengths: left {m.left_length}, right {m.right_length}",
        f"  shared ({m.shared_count}): {', '.join(m.shared) or 'none'}",
        f"  unique to left ({len(m.unique_left)}): {', '.join(m.unique_left) or 'none'}",
        f"  unique to right ({len(m.unique_right)}): {', '.join(m.unique_right) or 'none'}",
        f"  Jaccard: {_value(m.jaccard)}",
    ]
    if isinstance(m.top_k, Unavailable):
        lines.append(f"  top-k overlap: unavailable — {m.top_k.reason}")
    else:
        for o in m.top_k:
            # Both prefix lengths, always: when they differ there is no single depth at
            # which the overlap was taken, and one number would imply there was.
            prefixes = f"prefixes left {o.left_prefix_length}, right {o.right_prefix_length}"
            if o.asymmetric:
                note = f"  ({prefixes} — different depths)"
            elif o.truncated:
                note = f"  ({prefixes})"
            else:
                note = ""
            lines.append(f"  top-{o.requested_k}: {o.overlap}/{o.denominator}{note}")
    lines += [
        f"  signed tokens identical: {_value(m.identical_signs)} / {m.shared_count}",
        f"  signed tokens opposite:  {_value(m.opposite_signs)} / {m.shared_count}",
        f"  mean |rank difference|:  {_value(m.mean_absolute_rank_difference)}",
        f"  Spearman rho: {_value(m.spearman)}  (shared genes: {m.shared_count}, no p-value)",
        "",
        "Unavailable",
    ]
    for name, v in (
        ("jaccard", m.jaccard),
        ("top_k_overlap", m.top_k),
        ("signed_token_agreement", m.identical_signs),
        ("mean_absolute_rank_difference", m.mean_absolute_rank_difference),
        ("spearman_rank_correlation", m.spearman),
    ):
        if isinstance(v, Unavailable):
            lines.append(f"  {name}: [{v.kind}] {v.reason}")
    magnitude = result.as_dict()["quantitative_magnitude_comparison"]
    if magnitude["available"]:
        lines.append("  quantitative magnitude comparison: available")
    else:
        lines.append(f"  quantitative magnitude comparison: [not_licensed] {magnitude['reason']}")
        for req in magnitude["requirements"]:
            if not req["satisfied"]:
                lines.append(f"    - {req['requirement']}: {req['detail']}")
    directional = result.metrics.as_dict()["biological_directional_agreement"]
    lines.append(f"  biological directional agreement: [not_licensed] {directional['reason']}")
    lines += ["", "Limitations"]
    lines += [f"  - {text}" for text in result.limitations]
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(errors="replace")
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--left", default=None, help=f"prediction id; default {REFERENCE_ID}")
    p.add_argument("--right", default=None, help=f"prediction id; default {REFERENCE_ID}")
    p.add_argument("--registry", default=None, help="registry root holding the artifacts")
    p.add_argument(
        "--allow-synthetic",
        action="store_true",
        help="compare labelled synthetic fixtures (engineering test only)",
    )
    p.add_argument("--top-k", default="5,10,25", help="comma-separated top-k cut-offs")
    p.add_argument("--json", dest="json_path", default=None, help="write the full result here")
    p.add_argument("--list", action="store_true", help="list selectable predictions and exit")
    args = p.parse_args(argv)

    if args.list:
        for entry in available_selections(args.registry, allow_synthetic=args.allow_synthetic):
            print(f"{entry['prediction_id']}\t{entry['label']}")
        return 0

    try:
        top_k = tuple(int(part) for part in args.top_k.split(",") if part.strip())
    except ValueError:
        print(f"--top-k must be whole numbers, got {args.top_k!r}", file=sys.stderr)
        return 2
    try:
        # The library validates the configuration; the CLI only turns text into one and
        # reports what the library refused, so the two can never disagree.
        config = ComparisonConfig(top_k=top_k)
    except ComparisonError as e:
        print(f"--top-k is not usable: {e}", file=sys.stderr)
        return 2

    try:
        left = select_prediction(
            args.left, registry_root=args.registry, allow_synthetic=args.allow_synthetic
        )
        right = select_prediction(
            args.right, registry_root=args.registry, allow_synthetic=args.allow_synthetic
        )
    except PredictionSelectionError as e:
        # Fail closed, exactly as the application does: no substitution, no partial compare.
        print(f"cannot select a prediction: {e}", file=sys.stderr)
        return 1

    try:
        result = compare_selections(left, right, config)
    except ComparisonError as e:
        print(f"cannot compare: {e}", file=sys.stderr)
        return 1

    print(summarize(result))
    if args.json_path:
        out = Path(args.json_path)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(result.to_json(), encoding="utf-8")
        print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
