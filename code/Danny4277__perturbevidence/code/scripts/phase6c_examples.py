"""Regenerate the Phase 6C example comparisons under docs/phase6c/examples/.

    python scripts/phase6c_examples.py            # rewrite the committed examples
    python scripts/phase6c_examples.py --check    # fail if they are out of date

Every example compares two **labelled synthetic fixtures** built into a temporary registry by
`scripts/phase6a_fixtures.py`. No fixture is written into the repository: only the comparison
outputs are, and each one carries the synthetic label and the invented-numbers warning of the
fixtures it was computed from. Nothing here contacts a provider, a search service or a model.

The outputs are deterministic -- the comparison carries no clock and no randomness -- so
``--check`` is a meaningful test that the committed examples match the current code.
"""

from __future__ import annotations

import argparse
import shutil
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts import phase6a_fixtures as fx  # noqa: E402
from scripts.compare_predictions import summarize  # noqa: E402

from src.pipelines.prediction_artifacts import PredictionRegistry  # noqa: E402
from src.pipelines.prediction_comparison import compare_selections  # noqa: E402
from src.pipelines.prediction_selection import artifact_selection  # noqa: E402

EXAMPLES_DIR = ROOT / "docs" / "phase6c" / "examples"

#: name -> (left fixture, right fixture, what the example is for). The fixture names are
#: builder names in ``phase6a_fixtures``; their prediction ids come from their manifests.
EXAMPLES = {
    "identical-signatures": (
        "compare_base",
        "compare_identical",
        "Two artifacts with the same five tokens in the same order and every recorded "
        "condition matching: the only pair here that reaches the matched-conditions class.",
    ),
    "partial-overlap": (
        "compare_base",
        "compare_partial_overlap",
        "Three of five symbols shared, two unique to each side, and the shared ones at "
        "different ranks.",
    ),
    "opposite-token-signs": (
        "compare_base",
        "compare_opposite_signs",
        "The same symbols at the same ranks with every sign flipped: signed-token agreement "
        "0/5 and opposition 5/5, which is a string comparison and not a biological claim.",
    ),
    "disjoint-genes": (
        "compare_base",
        "compare_disjoint",
        "No shared symbol: Jaccard 0 is defined here (the union is not empty), while every "
        "per-gene metric is undefined rather than zero.",
    ),
    "unequal-lengths": (
        "compare_base",
        "compare_short",
        "Five tokens against three: the top-5, top-10 and top-25 denominators shrink to 3 "
        "and the shorter list is not padded.",
    ),
    "different-cell-lines": (
        "compare_base",
        "compare_other_cell_line",
        "Identical tokens recorded in K562 and HepG2: a cross-context comparison, where the "
        "overlap says nothing about either cell line.",
    ),
    "incompatible-representations": (
        "genetic_perturbation",
        "lfc_perturbation",
        "Both artifacts record decoded values, in different representations and against "
        "different baselines: the magnitude comparison is refused and says which "
        "requirements failed.",
    ),
    "matched-recorded-conditions": (
        "drug_perturbation",
        "drug_perturbation_twin",
        "Two chemical perturbations recording the same concentration and the same exposure "
        "duration: the only class here where every field in the recorded-condition list "
        "matches, which asserts that those fields agree and nothing more.",
    ),
    "near-identical-dose": (
        "drug_perturbation",
        "drug_near_duplicate_dose",
        "0.5 uM against 0.5000001 uM: two concentrations that any six-significant-figure "
        "display rounds together, compared as the numbers that were recorded.",
    ),
    "different-decoders": (
        "lfc_perturbation",
        "other_decoder_identity",
        "The same quantity from two different decoders at two different revisions: the "
        "decoder requirement fails even though the representation strings match.",
    ),
    "insufficient-shared-genes": (
        "compare_base",
        "signed_tokens_only",
        "One shared gene: the rank correlation is unavailable for insufficient data, not "
        "reported as zero.",
    ),
}


def _registry(root: Path) -> dict[str, str]:
    """Build every fixture the examples need into one temporary registry."""
    registry = PredictionRegistry(root)
    needed = sorted({name for pair in EXAMPLES.values() for name in pair[:2]})
    ids = {}
    for name in needed:
        folder = fx.BUILDERS[name](root)
        entry = registry.register(folder, registered_utc="2026-12-21T00:00:00Z")
        ids[name] = entry.prediction_id
    return ids


def build() -> dict[str, tuple[str, str]]:
    """Every example's (summary text, JSON), computed fresh. Writes nothing."""
    out = {}
    scratch = Path(tempfile.mkdtemp(prefix="phase6c-examples-"))
    try:
        ids = _registry(scratch)
        registry = PredictionRegistry(scratch)
        for name, (left_name, right_name, purpose) in EXAMPLES.items():
            left = artifact_selection(registry, ids[left_name], allow_synthetic=True)
            right = artifact_selection(registry, ids[right_name], allow_synthetic=True)
            result = compare_selections(left, right)
            header = (
                f"# Example: {name}\n#\n# {purpose}\n#\n"
                "# Both sides are labelled SYNTHETIC FIXTURES with invented numbers. This "
                "output is an\n# engineering demonstration and is evidence about no gene. "
                "Regenerate with\n# python scripts/phase6c_examples.py\n\n"
            )
            out[name] = (header + summarize(result), result.to_json())
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
    return out


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--check", action="store_true", help="verify, do not write")
    args = p.parse_args(argv)
    built = build()
    EXAMPLES_DIR.mkdir(parents=True, exist_ok=True)
    stale = []
    for name, (text, blob) in sorted(built.items()):
        for suffix, content in ((".txt", text), (".json", blob)):
            path = EXAMPLES_DIR / f"{name}{suffix}"
            if args.check:
                current = path.read_text(encoding="utf-8") if path.is_file() else None
                if current != content:
                    stale.append(path.relative_to(ROOT).as_posix())
            else:
                path.write_text(content, encoding="utf-8")
                print(f"wrote {path.relative_to(ROOT).as_posix()}")
    if args.check and stale:
        print("out of date: " + ", ".join(stale), file=sys.stderr)
        return 1
    if args.check:
        print(f"OK: {len(built)} examples match the current code")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
