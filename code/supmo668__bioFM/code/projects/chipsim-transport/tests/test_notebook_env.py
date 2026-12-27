"""P4.1 — the organ-chip-sim env notebook is R12's Phase A surface (R12, R2, R6).

These guard three things the notebook must keep true, hermetically (no network,
no GPU):

* it compiles and is a *view* over the `env` library — it drives the five verbs
  and renders through `report.render_env_outcome`, never re-implementing the
  physics, the surrogate or a score (S7);
* all three R12 Phase A display elements are present — the **inputs** (compound
  picker + dose slider), the **within-ensemble U1 readout**, and the
  **LBM-vs-baseline anchor-metric surface**; and
* it is a **scoring-free** view — no cell defines or calls a scoring primitive.

The end-to-end execution (fallback arm, LBM `UNAVAILABLE`) is the `slow` check,
matching `test_notebook.py`.
"""

from __future__ import annotations

import ast
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

NOTEBOOK = Path(__file__).resolve().parents[1] / "notebooks" / "organ_chip_sim_env.py"


def _tree() -> ast.Module:
    return ast.parse(NOTEBOOK.read_text(encoding="utf-8"))


def _source() -> str:
    return NOTEBOOK.read_text(encoding="utf-8")


def test_notebook_exists_and_compiles() -> None:
    source = _source()
    compile(source, str(NOTEBOOK), "exec")


def test_notebook_is_a_view_driving_the_five_verbs() -> None:
    """It imports the env library and CALLS all five verbs + the renderer.

    Importing is not enough: a notebook could import the env and still recompute
    its own numbers. The verbs and the renderer must actually be called.
    """
    tree = _tree()
    imported: set[str] = set()
    name_calls: set[str] = set()
    attr_calls: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and (node.module or "").startswith("chipsim_transport"):
            imported.update(a.name for a in node.names)
        if isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name):
                name_calls.add(node.func.id)
            elif isinstance(node.func, ast.Attribute):
                attr_calls.add(node.func.attr)

    for required in ("EnvConfig", "TransportEnv", "render_env_outcome"):
        assert required in imported, f"notebook does not import {required}"

    # The five verbs, as method calls on the configured env / class.
    for verb in ("configure", "reset", "step", "observe", "score"):
        assert verb in attr_calls, f"notebook never calls the {verb!r} verb"

    # The result surface is rendered by the library renderer, not hand-built.
    assert "render_env_outcome" in name_calls, "notebook does not call render_env_outcome"


def test_notebook_shows_the_three_r12_elements() -> None:
    src = _source()

    # 1. Inputs: a compound picker and a dose slider.
    assert "mo.ui.text" in src, "no compound picker (mo.ui.text) in the notebook"
    assert "mo.ui.slider" in src, "no dose slider (mo.ui.slider) in the notebook"
    assert "compound picker" in src.lower()

    # 2. The within-ensemble uncertainty (U1) readout.
    low = src.lower()
    assert "within-ensemble" in low, "no within-ensemble (U1) label"
    assert "log_papp_sd" in src, "the U1 readout does not show the between-member SD"
    assert "uncertainty_kind" in src, "the U1 readout does not show the pinned U1 kind"

    # 3. The on-demand LBM-vs-baseline anchor-metric surface.
    assert "include_anchor=True" in src, "the notebook never requests the anchor metric"
    assert "unavailable" in low, "the Phase A LBM UNAVAILABLE state is not surfaced"


#: A notebook must never compute a metric itself; metrics come from the library.
SCORING_PRIMITIVES = frozenset(
    {"spearmanr", "roc_auc_score", "mean_squared_error", "r2_score", "pearsonr", "corrcoef"}
)
#: Engine behaviours the notebook must call, never re-define (S7).
BANNED_DEFS = frozenset(
    {"rmse", "spearman", "roc_auc", "score_arm", "fit", "simulate", "featurize", "predict"}
)


def test_notebook_is_scoring_free_and_defines_no_second_implementation() -> None:
    tree = _tree()
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.name.lower() in BANNED_DEFS:
            pytest.fail(f"notebook defines its own {node.name}; it must call the library")
        if isinstance(node, ast.Call):
            name = None
            if isinstance(node.func, ast.Name):
                name = node.func.id
            elif isinstance(node.func, ast.Attribute):
                name = node.func.attr
            if name in SCORING_PRIMITIVES:
                pytest.fail(
                    f"notebook calls the scoring primitive {name!r} inline; a score "
                    "must come from the library (env.score / the harness)"
                )


@pytest.mark.slow
def test_notebook_runs_end_to_end(tmp_path: Path) -> None:
    """R12: runnable end to end on the fallback arm, with the LBM arm UNAVAILABLE."""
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
