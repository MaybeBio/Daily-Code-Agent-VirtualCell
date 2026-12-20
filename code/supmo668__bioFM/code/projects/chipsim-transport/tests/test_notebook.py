"""The marimo notebook is the surface the owner follows along (R9).

A notebook that has quietly stopped running is worse than no notebook, so
these guard two things: that it still compiles, and that it is a *view* over
the pipeline rather than a second implementation that can disagree with it.

The end-to-end execution check is marked `slow` -- it runs the real pipeline
over 50 compounds. Run it with `-m slow`, and in the pre-PR gate.
"""

from __future__ import annotations

import ast
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

NOTEBOOK = Path(__file__).resolve().parents[1] / "notebooks" / "chipsim_transport_poc.py"


def test_notebook_exists_and_compiles() -> None:
    source = NOTEBOOK.read_text(encoding="utf-8")
    compile(source, str(NOTEBOOK), "exec")


def test_notebook_is_a_view_over_the_pipeline() -> None:
    """It must import the real stages, not re-implement them.

    A notebook that recomputes a score its own way can agree with itself while
    disagreeing with every other surface, which is the failure mode this test
    exists to prevent.
    """
    tree = ast.parse(NOTEBOOK.read_text(encoding="utf-8"))
    imported: set[str] = set()
    called: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and (node.module or "").startswith("chipsim_transport"):
            imported.update(a.name for a in node.names)
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            called.add(node.func.id)

    for required in ("ingest", "build_split", "featurize", "evaluate", "render_report"):
        assert required in imported, f"notebook does not use the real {required}"
        # Importing is not enough: a notebook could import `evaluate` and still
        # compute its own score. The real stage must actually be CALLED.
        assert required in called, f"notebook imports {required} but never calls it"


#: Scoring/metric primitives a notebook must route through the pipeline, never
#: call inline. A direct call here is the "recomputes its own score" failure
#: mode -- it would not define a function named `rmse`, it would just call
#: `spearmanr(...)` in a cell and diverge silently from every other surface.
SCORING_PRIMITIVES = frozenset(
    {
        "spearmanr",
        "roc_auc_score",
        "mean_squared_error",
        "r2_score",
        "pearsonr",
        "corrcoef",
    }
)


def test_notebook_does_not_define_its_own_scoring() -> None:
    """No cell in the notebook may compute a metric itself.

    Two shapes are banned: a function the notebook *defines* with a scoring
    name, and a *direct call* to a scoring primitive (by bare name or by
    attribute, e.g. `scipy.stats.spearmanr(...)`). Both are inline
    recomputation that can disagree with the pipeline.
    """
    tree = ast.parse(NOTEBOOK.read_text(encoding="utf-8"))
    banned_defs = {"rmse", "spearman", "roc_auc", "score_arm", "fit"}
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.name.lower() in banned_defs:
            pytest.fail(f"notebook defines its own {node.name}; it must call the pipeline")
        if isinstance(node, ast.Call):
            name = None
            if isinstance(node.func, ast.Name):
                name = node.func.id
            elif isinstance(node.func, ast.Attribute):
                name = node.func.attr
            if name in SCORING_PRIMITIVES:
                pytest.fail(
                    f"notebook calls the scoring primitive {name!r} inline; "
                    "metrics must come from the pipeline (evaluate/score_arm)"
                )


@pytest.mark.slow
def test_notebook_runs_end_to_end(tmp_path: Path) -> None:
    """R9: runnable end to end, not an afterthought."""
    if shutil.which("marimo") is None:
        try:
            import marimo  # noqa: F401
        except ImportError:
            pytest.skip("marimo not installed; run with --extra notebook")

    env = {**os.environ, "CHIPSIM_TRACING": "off", "MPLBACKEND": "Agg"}
    out = tmp_path / "nb.html"
    result = subprocess.run(
        [sys.executable, "-m", "marimo", "export", "html", str(NOTEBOOK), "-o", str(out)],
        capture_output=True,
        text=True,
        env=env,
        timeout=1800,
        check=False,
    )
    combined = result.stdout + result.stderr
    assert "MarimoExceptionRaisedError" not in combined, combined[-3000:]
    assert result.returncode == 0, combined[-3000:]
    assert out.exists()
