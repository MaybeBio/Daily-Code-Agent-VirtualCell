"""Stand-ins for a genuinely imported artifact. Test infrastructure, not a fixture builder.

Every builder in ``scripts/phase6a_fixtures.py`` is marked ``synthetic: true``, which the
application treats as a fixture: it is labelled wherever it appears, kept out of the genuine
prediction list unless an explicit local opt-in is set, and refused by the execution path
before it can reach a provider. That protection is exactly what makes those builders useless
for testing the *imported real artifact* path -- the path a researcher's own prediction would
take.

The doubles here fill that gap, and they live here rather than in the fixture generator so
that the ordinary fixture-generation command cannot produce one: every artifact that command
writes is explicitly synthetic. These are written into a pytest temporary directory, are
never committed, and are never registered in a registry a person uses. Their numbers are
invented and their ``scientific_limitations`` say so. They are not predictions of anything.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

# The shared manifest shape and array writers, reused so a double stays a valid artifact
# when the manifest schema changes. Nothing here calls a synthetic builder.
from scripts.phase6a_fixtures import (  # noqa: E402
    GENES,
    _base,
    _manifest,
    _tokens,
    _write_arrays,
)

from src.pipelines.prediction_artifacts import MANIFEST_NAME  # noqa: E402

#: Identical in both doubles: two predictions whose signed tokens match exactly must still
#: have separate identities.
DOUBLE_TOKENS = (
    ("HBZ", "up"),
    ("HBG1", "up"),
    ("GATA1", "up"),
    ("WDR43", "down"),
    ("NOP56", "down"),
)


def _import_double(root: Path, name: str, pid: str, cell_line: str, control: str) -> Path:
    """One double, in the named cell line. See this module's docstring."""
    folder = root / name
    folder.mkdir(parents=True)
    values = np.array([0.9, 0.7, 0.5, -0.6, -0.8, 0.1, 0.0, 0.2])
    files = _write_arrays(folder, values=values, baseline=np.full(len(GENES), 0.0))
    data = _base(pid, "unused")
    data.update(
        {
            "synthetic": False,
            "synthetic_note": "",
            "model": {
                "name": "test-double/not-a-real-model",
                "revision": "d" * 40,
                "decoding": "greedy",
                "generation_settings": {"max_new_tokens": 50},
            },
            "perturbation": {"kind": "genetic", "type": "CRISPRi knockdown", "target": "MYC"},
            "context": {
                "cell_line": cell_line,
                "dataset": "test-double dataset",
                "control_cell_id": control,
                "organism": "human",
                "notes": f"Test double in {cell_line}; the numbers are invented.",
            },
            "decoder": {
                "name": "test-double/decoder",
                "revision": "e" * 40,
                "files_sha256": {},
                "baseline_description": "Invented zero baseline.",
            },
            "signed_tokens": _tokens(DOUBLE_TOKENS),
            "decoded_values_available": True,
            "decoded_values_representation": "log2_fold_change",
            "baseline_representation": "log2_fold_change",
            "files": files,
            "source": {"operator": "tests/imported_doubles.py (test double)"},
            "scientific_limitations": [
                "Test double: the numbers are invented and support no scientific claim. "
                "This artifact exists only to exercise the imported-artifact code path."
            ],
            "metadata_not_recorded": [],
        }
    )
    return _manifest(folder, data)


def import_double_a(root: Path) -> Path:
    """An imported-artifact test double in K562."""
    return _import_double(root, "import_double_a", "double-k562", "K562", "11")


def import_double_b(root: Path) -> Path:
    """The same signed tokens as ``import_double_a``, in another cell line."""
    return _import_double(root, "import_double_b", "double-hepg2", "HepG2", "12")


def restate_biology(folder: Path, *, cell_line: str, control_cell_id: str) -> Path:
    """Rewrite one double's recorded biology, keeping its prediction id and its files.

    A valid artifact with the same id and the same checksums but a different experiment:
    what a re-registration under a reused id looks like from the application's side.
    """
    path = folder / MANIFEST_NAME
    data = json.loads(path.read_text(encoding="utf-8"))
    data["context"]["cell_line"] = cell_line
    data["context"]["control_cell_id"] = control_cell_id
    data["context"]["notes"] = f"Test double restated in {cell_line}; the numbers are invented."
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    return folder


BUILDERS = {"import_double_a": import_double_a, "import_double_b": import_double_b}
DOUBLES = tuple(BUILDERS)
